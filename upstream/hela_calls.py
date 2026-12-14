from hela_check import *
def anchors(cigar,pos):
 ops=[(int(n),op)for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
 hits={}
 for k,(n,op)in enumerate(ops):
    if op=='N':
        size=[]
        for step in (-1,1):
            j=k+step;a=0
            while 0<=j<len(ops)and ops[j][1]in '=XM':
                a+=ops[j][0];j+=step
            size.append(a)
        hits[(pos,pos+n-1)]=min(size)
    if op in 'MDN=X':pos+=n
 return hits
def run():
 keys={}
 for r in read('shared_balanced.tsv').itertuples():
    chains=[[(abs(y)+1,abs(x)-1)for x,y in (map(int,u.split(':'))for u in part.split(','))]for part in r.chains.split(';')]
    k=next(i for i in range(len(chains[0])) if chains[0][i]!=chains[2][i])
    keys[r.gene]=[set(row[k:]) for row in chains]
 rows=[];obs=[];meta=[]
 for f in sorted(raw.d.glob('ERR*/local.sam')):
    md=json.loads((f.parent/'checked.json').read_bytes());meta.append(md)
    sample=md['sample_title'];counts=Counter()
    for line in f.read_text().splitlines():
        if line.startswith('@'):continue
        row=line.split('\t');gene=row[2]
        if int(row[1])&(4|256|2048) or int(row[4])<20:continue
        pos=int(row[3])+raw.loci[gene][1]-1
        edges=anchors(row[5],pos)
        for anchor in (0,4,8,12):
            es={e for e,a in edges.items()if a>=anchor}
            hit=[k for k,t in zip('abcd',keys[gene])if t<=es]
            if len(hit)!=1:continue
            counts[gene,anchor,hit[0]]+=1
            rows.append([sample,gene,anchor,hit[0],row[0],row[4],pos,row[5]])
    for gene in keys:
        for anchor in (0,4,8,12):
            obs.append([sample,gene,anchor,*[counts[gene,anchor,k] for k in 'abcd']])
 assert len(meta)==6
 write(pd.DataFrame(meta),'hela_files.tsv')
 write(pd.DataFrame(rows,columns='sample gene anchor form read_name mapq position cigar'.split()),'hela_reads.tsv')
 v=pd.DataFrame(obs,columns='sample gene anchor a b c d'.split());write(v,'hela_counts.tsv')
 print(v[v.anchor==0].to_string(index=False))
if __name__=='__main__':run()


