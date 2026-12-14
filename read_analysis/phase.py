from direct import *
import ahocorasick
from concurrent.futures import ProcessPoolExecutor
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def setup():
 row=next(x for x in csv.DictReader(open(data/'shared_balanced.tsv',encoding='utf8'),delimiter='\t')if x['gene']=='DPH5')
 dna=(root/'region.txt').read_text().strip().upper()
 assert len(dna)==40000
 chains=[[tuple(map(int,u.split(':')))for u in part.split(',')]for part in row['chains'].split(';')]
 def take(u,v):return rc(dna[-v-100988001:-u-100988000])
 ac=ahocorasick.Automaton()
 labels={};refs={}
 for k,s in zip('abcd',chains):
    ex=list(zip([-101025784]+[b for a,b in s],[a for a,b in s]+[-100989623]))
    seq=''.join(take(u,v)for u,v in ex)
    refs[k]=seq
    for index,(u,v)in enumerate(s[3:]):
        name=['early' if k in 'cd' else 'late','middle','include' if k in 'bd' else 'skip','exit'][index]
        for n in [8,10,14]:
            mer=take(u-n+1,u)+take(v,v+n-1)
            assert len(mer)==2*n and mer in seq
            for strand,pat in [('+',mer),('-',rc(mer))]:
                tag=(n,name,strand)
                assert pat not in labels or labels[pat]==tag
                labels[pat]=tag;ac.add_word(pat,tag)
 for pat,(n,name,strand)in labels.items():
    expected={'early':'cd','late':'ab','middle':'abcd','skip':'ac','include':'bd','exit':'bd'}[name]
    found=''.join(k for k,seq in refs.items()if pat in seq or rc(pat)in seq)
    assert found==expected,(n,name,found)
 ac.make_automaton()
 return ac
def one(job):
 run,start,end=job;folder=cache/run
 out=folder/f'hits_{start}_{end}.csv';log=folder/f'count_{start}_{end}.json'
 if log.exists():return
 ac=setup()
 f=folder/(run+'.sra')
 exe=root/'vdb-dump-orig.exe'
 proc=subprocess.Popen([str(exe),str(f),'-C','READ','-f','tab','-R',f'{start}-{end}'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,bufsize=2**20)
 digest=hashlib.sha256();n=start-1
 records=[]
 for b in proc.stdout:
    seq=b.strip().upper();n+=1
    assert seq and seq[:1]in [b'A',b'C',b'G',b'T',b'N'],seq[:14]
    digest.update(seq+b'\n')
    hits=list(ac.iter(seq.decode()))
    if len(hits)<2:continue
    for anchor in [8,10,14]:
        v=[(label,sign,i)for i,(k,label,sign)in hits if k==anchor]
        if len(v)<2:continue
        pos={a:i for a,b,i in v}
        if len(v)!=len(pos)or len(set(b for a,b,i in v))!=1:continue
        sign=v[0][1]
        if ('early'in pos)==('late'in pos) or ('include'in pos)==('skip'in pos):continue
        if 'skip'in pos and 'exit'in pos:continue
        left='early'if 'early'in pos else 'late';right='include'if 'include'in pos else 'skip'
        names=[z for z in [left,'middle',right,'exit']if z in pos]
        test=[pos[z]for z in names]
        if test!=sorted(test,reverse=(sign=='-')):continue
        gaps=[abs(j-i)for i,j in zip(test,test[1:])]
        expected=([78 if left=='early'else 121,40]if 'middle'in pos else[118 if left=='early'else 161])+([104]if'exit'in pos else[])
        if any(abs(a-b)>3 for a,b in zip(gaps,expected)):continue
        full='middle'in pos and (right=='skip'or 'exit'in pos)
        form='abcd'[2*int(left=='early')+int(right=='include')]
        records.append([run,samples[run],n,len(seq),anchor,form,sign,full,','.join(map(str,gaps))])
 _,err=proc.communicate()
 assert proc.returncode==0 and n==end,(run,n,end,err[:200])
 with out.open('w',newline='')as f:csv.writer(f).writerows(records)
 log.write_text(json.dumps(dict(run=run,sample=samples[run],start=start,end=end,sha256_sequence_lines=digest.hexdigest())))
 print('counted',run,start,end,time.ctime(),flush=True)
def act(run):
 for i in range(4):
    start=1+i*250000;end=start+249999
    lim=[9,18,27,36][i]
    for _ in range(210):
        if (cache/run/f'{lim}.txt').exists():break
        if (cache/'stop.txt').exists():return
        time.sleep(3)
    if not (cache/run/f'{lim}.txt').exists():return
    one((run,start,end))
if __name__=='__main__':
 setup()
 with ProcessPoolExecutor(7)as pool:
    jobs=[pool.submit(act,r)for r in samples]
    for j in as_completed(jobs):
        try:j.result()
        except Exception as e:print('ERROR',e,flush=True)
