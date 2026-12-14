from pathlib import Path
import pandas as pd,numpy as np,re,gzip
from collections import defaultdict, Counter
from isal import igzip
p=Path(__file__).resolve().parent
cache=p.parents[1]/'analysis_cache/dtu_switch_network'
h=cache/'human_Ints10'
# Introns are one-based inclusive. Internal calculations along transcription direction.
def make():
 tx={}; stop=defaultdict(list);exons=defaultdict(list);cds=defaultdict(list)
 with igzip.IGzipFile(h/'annotation.gz') as f:
    for l in f:
        if l.startswith(b'#'):continue
        if b'gene_type "protein_coding"' not in l:continue
        chr,_,feat,a,b,_,s,_,info=l.split(b'\t',8)
        if feat not in [b'transcript',b'exon',b'stop_codon',b'CDS']:continue
        if b'transcript_type "protein_coding"' not in info and b'transcript_type "nonsense_mediated_decay"' not in info:continue
        t=info.split(b'transcript_id "')[1].split(b'"')[0].decode()
        if feat==b'transcript':
            g=info.split(b'gene_name "')[1].split(b'"')[0].decode()
            tx[t]=(g,chr.decode(),s.decode(),int(b'tag "MANE_Select"' in info),int(b'tag "Ensembl_canonical"' in info),int(b'transcript_type "nonsense_mediated_decay"' in info));continue
        z=(int(a),int(b)) if s==b'+' else (-int(b),-int(a))
        if feat==b'stop_codon':stop[t].append(z)
        elif feat==b'exon':exons[t].append(z)
        else:cds[t].append(z)
 ref=[];rows=[]
 for t,(g,c,s,m,can,nmd) in tx.items():
    if len(stop[t])!=1 or stop[t][0][1]-stop[t][0][0]!=2 or not cds[t]:continue
    k=stop[t][0][1]
    ex=sorted(exons[t]);coding=sorted(cds[t])
    ix=[i for i,(l,r) in enumerate(ex) if l<=k-2<=k<=r]
    if len(ix)!=1:continue
    j=ix[0];u=ex[j][0]
    last=ex[j][1]-k+sum(r-l+1 for l,r in ex[j+1:-1]) if j+1<len(ex) else -1
    ref.append([g,c,s,t,m,can,nmd,k,u,ex[j][1],last,len(ex)-1-j,ex[-1][0],ex[-1][1],','.join('%d:%d'%x for x in coding),','.join('%d:%d'%x for x in ex[j:])])
    for n,((_,r),(l,_)) in enumerate(zip(ex,ex[1:])):
        if n>=j-1 or n==len(ex)-2:rows.append([g,c,s,t,n-j,n==len(ex)-2,r,l,k,nmd])
 z=pd.DataFrame(ref,columns='gene chrom strand tx mane canonical nmd stop left right distance trailing finalstart end coding path'.split())
 z.to_csv(p/'reference.tsv.gz',sep='\t',index=False)
 r=pd.DataFrame(rows,columns='gene chrom strand tx i last donor acceptor stop nmd'.split())
 r.to_csv(p/'edges.tsv.gz',sep='\t',index=False)
 print(z.shape,r.shape,z.mane.sum(),flush=True)
if __name__=='__main__':make()
