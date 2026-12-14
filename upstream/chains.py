from reference import *
import zipfile,itertools as it, json,hashlib
d=p/'deep'; out=p.parents[1]/'output/human_geometry/genomewide';out.mkdir(exist_ok=True)
work=p/'genomewide';work.mkdir(exist_ok=True)
excluded={'PGS1','SLC39A9','IDH3B','ZNF346'}
def save(df,name):df.to_csv(out/name,sep='\t',index=False,float_format='%.9g',na_rep='NA')
def load(name):return pd.read_table(out/name,low_memory=False)
def models(file):
 store=defaultdict(list);last=None
 with igzip.IGzipFile(file)as f:
    for l in f:
        if b'\texon\t' not in l:continue
        c,_,feat,u,v,_,s,_,info=l.split(b'\t',8)
        tid=info.split(b'transcript_id "')[1].split(b'"')[0].decode()
        if tid!=last:
            if last is not None:store[key,last].extend(blocks)
            gn=info.split(b'gene_name "')[1].split(b'"')[0].decode()
            gi=info.split(b'gene_id "')[1].split(b'"')[0].decode().split('.')[0]
            key=(gn,gi,c.decode(),s.decode());blocks=[];last=tid
        blocks.append((int(u),int(v))if s==b'+'else(-int(v),-int(u)))
 if last is not None:store[key,last].extend(blocks)
 for (key,t),ex in store.items():yield key,t,sorted(ex)
def find(sets):
 # Single splice-site substitutions and skipping of one internal exon.
 groups=defaultdict(list);neighbors=defaultdict(list)
 for r in sets:
    for j,(a,b)in enumerate(r):
        for k in (0,1):
            groups[j,k,r[:j],r[j+1:],r[j][1-k]].append(r)
        if j+1<len(r):
            shorter=r[:j]+((a,r[j+1][1]),)+r[j+2:]
            if shorter in sets:neighbors[shorter].append((j,'E',r[j:j+2],r))
 for (j,k,*_),z in groups.items():
    if len(z)>1:
        for x,y in it.combinations(sorted(z),2):neighbors[x].append((j,'DA'[k],(y[j],),y))
 for base,nb in neighbors.items():
    if len(nb)<2:continue
    for (i,u,first,y),(j,v,second,z)in it.combinations(sorted(nb),2):
        if j<=i:continue
        both=base[:i]+first+base[i+1:j]+second+base[j+1:]
        if both in sets:
            yield [base,z,y,both],i,j,u,v
def chain(ex):return tuple((a,b)for (_,a),(b,_)in zip(ex,ex[1:]))
def event(tag,old,new):
 if tag=='E':return 'E'+str(new[0][1])+':'+str(new[1][0])
 k=int(tag=='A')
 return tag+str(old[k])+':'+str(new[0][k])+'@'+str(old[1-k])
def make(src):
 lung=src=='lung'
 if lung:
    with zipfile.ZipFile(d/'sqanti.zip')as z:
        a=pd.read_table(z.open('sqanti/nmd_lungcells_classification.txt'),usecols=['isoform','coding','CDS_genomic_start','CDS_genomic_end','CDS_end','CDS_length','length','predicted_NMD'],low_memory=False).set_index('isoform')
    with zipfile.ZipFile(d/'isopair.zip') as z:filtered=set(z.read('isopair/expressed_isoforms_4ct.txt').decode().splitlines())
    m=pd.read_csv(d/'nmd_isocall_counts_4ct.csv',index_col=0)
 else:
    a=pd.read_table(p/'mapped.tsv.gz',low_memory=False).set_index('transcript_id')
    m=pd.read_csv(p/'atlaslong.csv.gz',usecols=range(9),index_col=0)
    filtered=set(m.index)
 assert m.index.is_unique and a.index.is_unique
 print(src,len(a),len(m),flush=True)
 g=defaultdict(lambda:defaultdict(list));seen=set();lens=Counter()
 for key,tid,ex in models(d/'nmd_isocall_4ct.gtf.gz' if lung else p/'atlas.gtf.gz'):
    assert tid not in seen;seen.add(tid)
    if len(ex)<3:continue
    if not re.fullmatch('chr([0-9]+|X|Y)',key[2]):continue
    if tid not in m.index:continue
    g[key][chain(ex)].append((tid,ex[0][0],ex[-1][1]))
 print(src,'seen',len(seen),'loci',len(g),flush=True)
 rows=[];saved={};data=[];cache={}
 for (gene,gid,c,s),sets in g.items():
    if len(sets)<4:continue
    def resolve(r):
        if r in cache:return cache[r]
        tids=sets[r]
        tags=[]
        for t,lo,hi in tids:
            start=stop=dist=np.nan
            if t in a.index:
                v=a.loc[t]
                if lung and v.coding=='coding'and pd.notna(v.CDS_genomic_end):
                    start=int(v.CDS_genomic_start)*(1 if s=='+'else -1)
                    stop=int(v.CDS_genomic_end)*(1 if s=='+'else -1)
                    dist=v.length-v.CDS_end-(hi-r[-1][1]+1)
                    assert int(v.length)==hi-lo+1-sum(b-a1-1 for a1,b in r)
                if not lung:
                    start=int(v.code.split(':')[0]);stop=int(v.stop);dist=int(v.dist)
            tags.append((t,lo,hi,start,stop,dist,t in filtered))
        unique=len(tids)==1
        t,lo,hi,start,stop,dist,filt=tags[0]
        if not unique:start=stop=dist=np.nan
        score=-1 if pd.isna(dist)or 50<=dist<=55 else int(dist>=56)
        idx=len(data)
        data.append([idx,gene,gid,c,s,','.join(t[0]for t in tags),lo,hi,start,stop,dist,score,unique,filt,','.join('%d:%d'%e for e in r)])
        saved[idx]=m.loc[[t[0]for t in tags]].sum(axis=0).values
        cache[r]=idx
        return idx
    cache={}
    for paths,i,j,u,v in find(sets):
        a0,b0,c0,d0=paths
        ids=[resolve(l)for l in paths]
        first=event(u,a0[i],c0[i:i+1+int(u=='E')]);second=event(v,a0[j],b0[j:j+1+int(v=='E')])
        rows.append([len(rows),gene,gid,c,s,u+v,j-i-1,first,second,*ids])
 t=pd.DataFrame(data,columns='model gene gid chrom strand tid start end atg stop distance risk unique filtered chain'.split())
 df=pd.DataFrame(rows,columns='quartet gene gid chrom strand type gap upstream downstream a b c d'.split())
 print(src,t.shape,df.shape,df.gene.nunique(),flush=True)
 save(t,src+'_models.tsv.gz');save(df,src+'_sets.tsv.gz')
 save(pd.DataFrame.from_dict(saved,orient='index',columns=m.columns).rename_axis('model').reset_index(),src+'_counts.tsv.gz')
if __name__=='__main__':
 import sys
 for src in sys.argv[1:]:make(src)

