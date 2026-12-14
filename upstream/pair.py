from events import *
out=p.parents[1]/'output/human_geometry'
def exonmap():
 x=defaultdict(list)
 with igzip.IGzipFile(p/'atlas.gtf.gz')as f:
    for l in f:
        if l.startswith(b'#'):continue
        c,_,v,a,b,_,s,_,info=l.split(b'\t',8)
        if v!=b'exon':continue
        t=info.split(b'transcript_id "')[1].split(b'"')[0].decode()
        x[t].append((c.decode(),s.decode(),int(a),int(b)))
 return x
def codingpath(ex,l,r):
 return tuple((max(a,l),min(b,r))for a,b in ex if a<=r and b>=l)
def encode(box):return ','.join('%d:%d'%v for v in box)
def make():
 x=exonmap()
 t=pd.read_csv(p/'atlaslong.csv.gz',low_memory=False)
 m=read('atlasmeta.tsv.gz')
 assert set(t.transcript_id)==set(x)==set(m.transcript_id)
 ref=read('reference.tsv.gz')
 mane=set()
 for r in ref[ref.mane==1].itertuples():
    a,b=r.coding.rsplit(':',1)
    if int(b)==r.stop-3:mane.add((r.chrom,r.strand,a+':'+str(r.stop)))
 d=[]
 for z in t.itertuples():
    if z.cds_len<90 or z.cds_len%3 or z.utr3_len+z.cds_len+z.utr5_len!=z.tx_len:continue
    v=x[z.transcript_id];c,s=v[0][:2];ex=sorted((a,b)if s=='+'else(-b,-a)for _,_,a,b in v)
    assert sum(b-a+1 for a,b in ex)==z.tx_len
    def pos(idx):
        for j,(a,b) in enumerate(ex):
            if idx<b-a+1:return j,a+idx
            idx-=b-a+1
    i,start=pos(z.utr5_len);j,stop=pos(z.tx_len-z.utr3_len-1)
    if stop-ex[j][0]<2:continue
    code=encode(codingpath(ex,start,stop));isM=(c,s,code) in mane
    chain=[edgeid(c,s,r,l)for (_,r),(l,_)in zip(ex,ex[1:])]
    n=len(chain)-j
    dist=z.utr3_len-(ex[-1][1]-ex[-1][0]+1) if n else -1
    d.append([z.transcript_id,c,s,code,isM,stop,ex[0][0],ex[-1][1],','.join(chain[:i]),','.join(chain[i:j]),','.join(chain[j:]),n,dist])
 r=pd.DataFrame(d,columns='transcript_id chrom strand code mane stop tss end upstream internal downstream n dist'.split())
 r=r.merge(t.iloc[:,:9]).merge(t[['transcript_id','utr3_len','cds_len','gene_id','within_polyA_site','polyA_motif_found']]).merge(m)
 print('structures',len(r),'MANE paths',r.mane.sum(),'distance agreements', (r.query('n>0').eval('dist==stop_to_lastEJ')).value_counts())
 put(r,'mapped.tsv.gz')
 pairs=[]
 for key,b in r.groupby(['gene_id','chrom','strand','code']):
    if len(b)<2 or b.n.max()==0:continue
    for a,z in combinations(b.sort_values(['dist','transcript_id']).itertuples(),2):
        if a.dist>=50 or z.dist<0 or (50<=z.dist<=55)or a.downstream==z.downstream:continue
        l0=a.downstream.split(',')if a.downstream else []
        l1=z.downstream.split(',')
        simple=(a.n==0 and z.n==1 and a.end>int(l1[0].split(':')[1].split('-')[1])) if a.strand=='+' else (a.n==0 and z.n==1 and -a.end<int(l1[0].split(':')[1].split('-')[0]))
        case=('single' if simple else 'multi' if not a.n else 'switch')+('_far'if z.dist>=56 else '_near')
        u=np.array(a[14:22],float);v=np.array(z[14:22],float)
        assert np.allclose(u,r.iloc[a.Index,13:21].astype(float))
        total=u+v;psi=np.divide(100*v,total,out=np.full(8,np.nan),where=total>0)
        pairs.append([a.gene_name,a.transcript_id,z.transcript_id,case,a.mane,a.upstream==z.upstream,abs(a.tss-z.tss),abs(a.end-z.end),a.n,z.n,a.dist,z.dist,a.utr3_len,z.utr3_len,total.min(),min(u.sum(),v.sum()),*psi,*[t.L2FC_kdeg_tx for t in (a,z)],*[t.padj_kdeg_tx for t in (a,z)],a.downstream,z.downstream,a.internal])
 q=pd.DataFrame(pairs,columns='gene tx0 tx1 case mane same5 dtss dend n0 n1 d0 d1 len0 len1 minlib minor O01 O02 O121 O122 P01 P02 P121 P122 rate0 rate1 padj0 padj1 edge0 edge1 internal'.split())
 for met in 'OP':
    for hr in ('0','12'):q[met+hr]=q[[met+hr+k for k in '12']].mean(1,skipna=False)
    q[met+'diff']=q[met+'12']-q[met+'0']
 q['diff']=(q.Odiff+q.Pdiff)/2
 q['strict']=q.same5&(q.dtss<=100)&(q.dend<=100)
 q['passdepth']=(q.minlib>=5)&(q.minor>=5)
 q['delta_rate']=q.rate1-q.rate0
 print(q.groupby('case')[['strict','passdepth']].agg(['size','sum']))
 print(q[q.strict & q.passdepth].groupby('case')['diff'].agg(['count','median','mean']))
 put(q,'pairs.tsv')
if __name__=='__main__':make()
