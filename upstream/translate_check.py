from chains import *
def verify(srcs):
 ref=pd.read_table(p/'reference.tsv.gz')
 init={(r.gene,r.chrom,r.strand):int(r.coding.split(':')[0])for r in ref[ref.mane==1].itertuples()}
 m=pd.concat([load(src+'_models.tsv.gz').assign(panel=src)for src in srcs])
 m=m[m.unique==True]
 records=[]
 def examine(ch,seq):
    def take(a,b):
        return seq[a-1:b] if a>0 else seq[-b-1:-a].translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
    for r in m[m.chrom==ch].itertuples():
        edges=[tuple(map(int,z.split(':')))for z in r.chain.split(',')]
        ex=list(zip([r.start]+[e[1] for e in edges],[e[0] for e in edges]+[r.end]))
        assert all(u<=v for u,v in ex)
        offsets=np.cumsum([0]+[v-u+1 for u,v in ex]).tolist()
        dna=b''.join(take(u,v)for u,v in ex)
        def decode(atg):
            if pd.isna(atg):return (None,)*3
            k=next((offsets[i]+int(atg)-a for i,(a,b)in enumerate(ex)if a<=atg<=b),None)
            if k is None or dna[k:k+3]!=b'ATG':return (None,)*3
            z=next((j+2 for j in range(k+3,len(dna),3)if dna[j:j+3]in {b'TAA',b'TGA',b'TAG'}),None)
            if z is None:return (None,)*3
            stop=next(a+z-offsets[i]for i,(a,b)in enumerate(ex)if offsets[i]<=z<offsets[i+1])
            dist=offsets[-2]-z-1
            return stop,dist,(-1 if 50<=dist<=55 else int(dist>=56))
        refstart=init.get((r.gene,r.chrom,r.strand))
        mine=decode(r.atg)
        records.append([r.panel,r.model,r.gene,r.tid,r.stop,r.risk,*mine,refstart,*decode(refstart)])
 with igzip.IGzipFile(h/'genome_audit/hg38.fa.gz')as f:
    ch=None;seq=bytearray();chroms=set(m.chrom)
    while True:
        z=f.read(4*2**20)
        if not z:break
        z+=f.readline()
        for i,k in enumerate(z.split(b'>')):
            if i:
                if seq:examine(ch,bytes(seq).upper());seq.clear()
                desc,k=k.split(b'\n',1);ch=desc.split()[0].decode()
            if ch in chroms:seq.extend(k.replace(b'\n',b'').replace(b'\r',b''))
    if seq:examine(ch,bytes(seq).upper())
 t=pd.DataFrame(records,columns='panel model gene tid original_stop risk observed_stop distance observed_risk mane_start mane_stop mane_distance mane_risk'.split())
 assert len(t)==len(m)
 t['verified']=(t.original_stop==t.observed_stop)&(t.risk==t.observed_risk)
 for src in srcs:
    s=t[t.panel==src]
    print(src,len(s),s[s.risk>=0].verified.value_counts())
    save(s,src+'_verification.tsv.gz')
if __name__=='__main__':verify(['hct','lung'])
