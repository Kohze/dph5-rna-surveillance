from full_chain import *
from collections import Counter
import sys
exe=root/'minimap2-wgse.exe'
def run():
 v=q[q.anchor==10].copy()
 with (cache/'calls.fa').open('w')as fa:
    for run in samples:
        spots=sorted(v[v.run==run].spot.unique())
        seqs=subprocess.check_output([str(root/'vdb-dump-orig.exe'),str(cache/run/(run+'.sra')),'-C','READ','-f','tab','-R',','.join(map(str,spots))]).decode().splitlines()
        assert len(spots)==len(seqs)
        for i,s in zip(spots,seqs):fa.write(f'>{run}.{i}\n{s}\n')
 (cache/'gene.fa').write_text('>chr1_segment\n'+dna+'\n')
 cmd=[str(exe),'-ax','splice:hq','-ub','--eqx','--secondary=no','-t','2',str(cache/'gene.fa'),str(cache/'calls.fa')]
 out=subprocess.run(cmd,capture_output=True,check=True)
 keys=[{(abs(y)+1,abs(x)-1)for x,y in c[3:]}for c in chains]
 rows=[]
 for line in out.stdout.decode().splitlines():
    if line.startswith('@'):continue
    a=line.split('\t')
    if int(a[1])&(4|256|2048):continue
    pos=100988000+int(a[3]);edges=set()
    for n,op in re.findall(r'(\d+)([MIDNSHP=X])',a[5]):
        n=int(n)
        if op=='N':edges.add((pos,pos+n-1))
        if op in 'MDN=X':pos+=n
    run,spot=a[0].split('.')
    local=[k for k,t in zip('abcd',keys)if t<=edges]
    pair=[k for k,t in zip('abcd',chains)if set((abs(y)+1,abs(x)-1)for x,y in [t[3],t[5]])<=edges]
    rows.append([run,int(spot),int(a[4]),''.join(local),''.join(pair),','.join(f'{x}:{y}'for x,y in sorted(edges))])
 z=v.merge(pd.DataFrame(rows,columns='run spot mapq local pair observed_introns'.split()),on=['run','spot'],how='left',validate='one_to_one')
 z.to_csv(data/'remap.tsv',index=False,sep='\t')
 print(len(z),(z.form==z.pair).sum(),(z.form==z.local).sum(),z.mapq.min());print(pd.crosstab(z.form,z.pair));print(pd.crosstab(z.form,z.local))
if __name__=='__main__':run()
