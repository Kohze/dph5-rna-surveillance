from phase import rc
from direct import *
import pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
q=pd.read_table(data/'read_calls.tsv')
chains=[[tuple(map(int,u.split(':')))for u in part.split(',')]for part in pd.read_table(data/'shared_balanced.tsv').query('gene=="DPH5"').iloc[0].chains.split(';')]
dna=(root/'region.txt').read_text().strip().upper()
def take(u,v):return rc(dna[-v-100988001:-u-100988000])
def job(run):
 ix=q[q.run==run].copy()
 spots=sorted(ix.spot.unique())
 folder=cache/run
 f=folder/(run+'.sra')
 exe=root/'vdb-dump-orig.exe'
 proc=subprocess.run([str(exe),str(f),'-C','READ','-f','tab','-R',','.join(map(str,spots))],capture_output=True,check=True)
 seqs=proc.stdout.decode().splitlines()
 assert len(seqs)==len(spots)
 seqs=dict(zip(spots,seqs))
 records=[]
 for v in ix.itertuples():
    seq=seqs[v.spot]
    if v.strand=='-':seq=rc(seq)
    assert len(seq)==v.length
    chain=chains['abcd'.index(v.form)]
    pos=[]
    for i,(u,w)in enumerate(chain):
        pat=take(u-v.anchor+1,u)+take(w,w+v.anchor-1)
        pos.append(seq.find(pat))
    assert pos[3]>=0 and pos[5]>=0
    assert (all(x>=0 for x in pos[3:]))==v.full
    length=[chain[i+1][0]-chain[i][1]+1 for i in range(len(chain)-1)]
    delta=[y-x-n if min(x,y)>=0 else np.nan for x,y,n in zip(pos,pos[1:],length)]
    full=all(x>=0 for x in pos)and max(abs(x)for x in delta)<=3
    cds=all(x>=0 for x in pos[1:])and max(abs(x)for x in delta[1:])<=3
    records.append([run,v.spot,v.anchor,v.form,full,cds,','.join(map(str,pos))])
 print('verified',run,len(spots),flush=True)
 return records
if __name__=='__main__':
 with ThreadPoolExecutor(4)as pool:rec=sum(pool.map(job,samples),[])
 t=pd.DataFrame(rec,columns='run spot anchor form all_junctions from_coding_exon splice_offsets'.split())
 t.to_csv(data/'read_chain_check.tsv',sep='\t',index=False)
 rows=[]
 for run,label in samples.items():
    for anchor in (8,10,14):
        for key in ['all_junctions','from_coding_exon']:
            z=t[(t.run==run)&(t.anchor==anchor)&t[key]]
            rows.append([run,*label.split('_'),anchor,key,*z.form.value_counts().reindex(list('abcd'),fill_value=0)])
 v=pd.DataFrame(rows,columns='run panel condition library anchor level a b c d'.split())
 v.to_csv(data/'read_chain_counts.tsv',sep='\t',index=False)
 w=v.groupby(['panel','level','anchor','condition'])[list('abcd')].sum()
 w['L']=np.log2(w+.5).values@np.array([1,-1,-1,1]);w['late']=w.b/(w.a+w.b);w['early']=w.d/(w.c+w.d)
 print(w.round(3).to_string())
