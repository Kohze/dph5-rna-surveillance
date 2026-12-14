from chains import *
import sys
results=out.parent/'system'; results.mkdir(exist_ok=True)
stage=p/'system_cache';stage.mkdir(exist_ok=True)
def write(t,name):t.to_csv(results/name,index=False,sep='\t',na_rep='NA',float_format='%.10g')
def read(name):return pd.read_table(results/name,low_memory=False)
def cohort(panel):
 if panel=='lung':
    md=pd.read_csv(d/'pheno_4ct.csv')
    return [(g,don,[x.set_index('treatment').sample_name.DMSO],[x.set_index('treatment').sample_name.Smg1i])for (g,don),x in md.groupby(['cell_type','donor'])]
 return [(g,g,[g+'_0h_IAA_1',g+'_0h_IAA_2'],[g+'_12h_IAA_1',g+'_12h_IAA_2'])for g in ['PacBio','ONT_dRNA']]
def make():
 ref=pd.read_table(p/'reference.tsv.gz')
 init={(r.gene,r.chrom,r.strand):(int(r.coding.split(':')[0]),int(r.stop))for r in ref[ref.mane==1].itertuples()}
 with zipfile.ZipFile(d/'sqanti.zip')as z:
    a=pd.read_table(z.open('sqanti/nmd_lungcells_classification.txt'),usecols=['isoform','coding','CDS_genomic_start','CDS_genomic_end','subcategory','length'],low_memory=False).set_index('isoform')
 with zipfile.ZipFile(d/'isopair.zip') as z:filtered=set(z.read('isopair/expressed_isoforms_4ct.txt').decode().splitlines())
 b=pd.read_table(p/'mapped.tsv.gz',low_memory=False).set_index('transcript_id')
 atgs={k:(int(x),int(y),s=='intron_retention',l)for k,x,y,s,l in zip(a.index,a.CDS_genomic_start,a.CDS_genomic_end,a.subcategory,a.length)if pd.notna(x)and pd.notna(y)}
 ht={r.Index:(abs(int(r.code.split(':')[0])),abs(int(r.stop)),False,-1)for r in b.itertuples()}
 rows=defaultdict(list)
 for panel,file,table in [('hct',p/'atlas.gtf.gz',ht),('lung',d/'nmd_isocall_4ct.gtf.gz',atgs)]:
    for (gene,gid,c,s),tid,ex in models(file):
        if (gene,c,s)not in init or tid not in table:continue
        start,origstop=init[gene,c,s]
        x,y,ir,L=table[tid]
        if x!=abs(start)or ir or len(ex)<2:continue
        rows[c].append((panel,gene,gid,c,s,tid,ex,start,origstop,y,L))
    print(panel,sum(map(len,rows.values())),flush=True)
 rec=[]
 def add(c,seq):
    def take(a,b):return seq[a-1:b] if a>0 else seq[-b-1:-a].translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
    for panel,gene,gid,ch,s,tid,ex,start,origstop,y,L in rows[c]:
        dna=b''.join(take(u,v)for u,v in ex)
        if L>0 and len(dna)!=L:continue
        n=0;k=None;ends=[]
        for u,v in ex:
            if u<=start<=v:k=n+start-u
            n+=v-u+1;ends.append(n)
        if k is None or dna[k:k+3]!=b'ATG':continue
        z=next((j+2 for j in range(k+3,len(dna),3)if dna[j:j+3]in {b'TAA',b'TGA',b'TAG'}),None)
        if z is None:continue
        stop=next(v-(j-1-z)for (u,v),j in zip(ex,ends)if z<j)
        if abs(stop)!=y:continue
        dist=ends[-2]-z-1
        if 50<=dist<=55:continue
        down=[j-z-1 for j in ends[:-1]if j>=z+1]
        hit=[v for v in down if v>=56]
        risk=int(bool(hit))
        rec.append([panel,gene,gid,ch,s,tid,ex[0][0],ex[-1][1],start,stop,origstop,stop==origstop,dist,len(down),len(hit),min(hit,default=0),risk,k,z+1-k,n-1-z,len(ex),dna[z-2:z+1].decode(),tid in filtered or panel=='hct'])
 with igzip.IGzipFile(h/'genome_audit/hg38.fa.gz')as f:
    ch=None;seq=bytearray()
    while True:
        z=f.read(4*2**20)
        if not z:break
        z+=f.readline()
        for i,k in enumerate(z.split(b'>')):
            if i:
                if seq:add(ch,bytes(seq).upper());seq.clear()
                desc,k=k.split(b'\n',1);ch=desc.split()[0].decode()
            if ch in rows:seq.extend(k.replace(b'\n',b'').replace(b'\r',b''))
    if seq:add(ch,bytes(seq).upper())
 t=pd.DataFrame(rec,columns='panel gene gid chrom strand tid start end atg stop refstop same_stop dist after hits nearest risk leader cds utr nexon codon expressed'.split())
 assert t.tid.is_unique
 print(t.groupby('panel').agg({'tid':'size','gene':'nunique','risk':'sum'}))
 write(t,'verified_paths.tsv.gz')
if __name__=='__main__':make()
