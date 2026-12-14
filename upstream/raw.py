from reference import *
import hashlib,sys,subprocess,ahocorasick,json
from concurrent.futures import ProcessPoolExecutor
d=p/'deep';d.mkdir(exist_ok=True)
sys.path.insert(0,str(p.parent/'dtu_switch_network'))
rc=str.maketrans('ACGT','TGCA')
loci={'PGS1':('chr17',78376000,78427000),'IDH3B':('chr20',2657200,2666000),'SLC39A9':('chr14',69395500,69468000),'ZNF346':('chr5',177020000,177069000)}
def reference():
 from pair import exonmap
 x=exonmap()
 t=pd.read_table(p/'mapped.tsv.gz')
 names=t[t.gene_name.isin(loci)].set_index('transcript_id').gene_name.to_dict()
 b=defaultdict(set)
 for tid,g in names.items():
    for _,_,a,z in x[tid]:b[g].add((a,z))
 def save(ch,seq):
    for g,(c,l,r) in loci.items():
        if c!=ch:continue
        region=seq[l-1:r].decode().upper()
        with open(d/(g+'.fa'),'w')as f:f.write('>'+g+'\n'+region+'\n')
        with open(d/(g+'.kmers'),'w')as f:
            for a,z in sorted(b[g]):
                st=region[max(0,a-l):z-l+1]
                for k in range(0,len(st)-15,4):
                    mer=st[k:k+16]
                    if len(set(mer))==4 and max(mer.count(i)for i in 'ACGT')<=8:f.write(mer+'\n')
 with igzip.IGzipFile(h/'genome_audit/hg38.fa.gz')as f:
    ch=None;seq=bytearray()
    while True:
        z=f.read(4*2**20)
        if not z:break
        z+=f.readline()
        for i,k in enumerate(z.split(b'>')):
            if i:
                if seq:save(ch,bytes(seq));seq.clear()
                desc,k=k.split(b'\n',1);ch=desc.split()[0].decode()
            if ch in {c[0]for c in loci.values()}:seq.extend(k.replace(b'\n',b'').replace(b'\r',b''))
 with (d/'genes.fa').open('wb')as f:
    for gene in loci:f.write((d/(gene+'.fa')).read_bytes())
class Parts:
 def __init__(self,paths):
    self.paths=iter(paths);self.f=None;self.digest=hashlib.md5();self.n=0
 def read(self,n):
    while True:
        if self.f is None:
            v=next(self.paths,None)
            if v is None:return b''
            self.f=v.open('rb')
        data=self.f.read(n)
        if data:
            self.digest.update(data);self.n+=len(data);return data
        self.f.close();self.f=None
 def readinto(self,b):
    data=self.read(len(b));b[:len(data)]=data;return len(data)
def run(row):
 dest=d/row['run_accession'];dest.mkdir(exist_ok=True)
 ac=ahocorasick.Automaton()
 for g in loci:
    for k in (d/(g+'.kmers')).read_text().splitlines():
        ac.add_word(k,1);ac.add_word(k.translate(rc)[::-1],1)
 ac.make_automaton()
 if not (dest/'checked.json').exists():
    paths=sorted((h/'original_HeLa_long'/row['run_accession']).glob('*.part'))
    src=Parts(paths);n=0;found=0
    with igzip.IGzipFile(fileobj=src) as rd,open(dest/'matches.fq','wb')as f:
        while title:=rd.readline():
            seq=rd.readline();plus=rd.readline();qual=rd.readline();n+=1
            assert title.startswith(b'@') and plus.startswith(b'+')and len(seq)==len(qual)
            hits=ac.iter(seq.decode().upper());hit=next(hits,None)
            if hit is not None and any(i-hit[0]>=25 for i,k in hits):
                f.write(title+seq+plus+qual);found+=1
    assert n==row['read_count'] and src.n==row['fastq_bytes']and src.digest.hexdigest()==row['fastq_md5']
    (dest/'checked.json').write_text(json.dumps({**row,'matches':found,'md5_checked':True}))
 tool=cache/'native_tools/minimap2-wgse.exe'
 comp=subprocess.run([str(tool),'-ax','splice','-k14','-ub','--eqx','--secondary=no','-t','2',str(d/'genes.fa'),str(dest/'matches.fq')],capture_output=True,check=True)
 (dest/'local.sam').write_bytes(comp.stdout)
 print(row['sample_title'],len(comp.stdout),flush=True)
if __name__=='__main__':
 if not (d/'genes.fa').exists():reference()
 t=pd.read_table(h/'hela_nanopore_ena.tsv')
 with ProcessPoolExecutor(max_workers=6)as pool:list(pool.map(run,t.to_dict('records')))
