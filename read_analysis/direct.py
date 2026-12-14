from pathlib import Path
import os,json,re,time,requests,struct,hashlib,subprocess,csv,shutil,itertools
from concurrent.futures import ThreadPoolExecutor,as_completed
root=Path(__file__).resolve().parent
cache=root/'raw';cache.mkdir(exist_ok=True)
data=root.parent/'data'
samples={f'ERR1590990{i}':f'HCT_{t}_{rep}'for i,t,rep in [(3,'0h',1),(4,'0h',2),(7,'12h',1),(8,'12h',2)]}
samples.update({f'SRR417545{i}':f'H838_{t}_{rep}'for i,t,rep in [(40,'DMSO',1),(38,'DMSO',2),(36,'DMSO',3),(34,'SMG1i',1),(32,'SMG1i',2),(30,'SMG1i',3)]})
step=16*1024**2
def request(run,i,j,tag=None):
 for t in range(6):
    try:
        headers={'Range':f'bytes={i}-{j}'}
        if tag:headers['If-Match']=tag
        r=requests.get(f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}',headers=headers,timeout=(8,35))
        assert r.status_code==206 and len(r.content)==j-i+1 and r.headers['Content-Range'].startswith(f'bytes {i}-{j}/'),(r.status_code,len(r.content))
        return r
    except Exception as e:
        print(run,i,str(e)[:165],flush=True);time.sleep(t+1)
 raise RuntimeError(run)
def prepare(run):
 folder=cache/run;folder.mkdir(exist_ok=True)
 f=folder/'header.json';path=folder/(run+'.sra')
 if f.exists():return json.loads(f.read_text())
 r=request(run,0,65535)
 b=r.content
 assert b[:8]==b'NCBI.sra'
 start=struct.unpack_from('<Q',b,16)[0]
 assert start<65536
 pool={}
 for m in re.finditer(rb'(?<=\x04\x00)data',b[:start]):
    name=re.findall(rb'(?:ORIGINAL_QUALITY|QUALITY|READ_LEN|READ|SPOT_GROUP|NAME|READ_TYPE|SPOT_FILTER)',b[:m.start()])[-1].decode()
    i,j=struct.unpack_from('<QQ',b,m.end()+13)
    pool[name]=[i+start,j]
 assert 'READ'in pool and 'READ_LEN'in pool and len(pool)<=4,pool
 size=int(r.headers['Content-Range'].split('/')[-1]);etag=r.headers['ETag']
 a=pool['READ']
 assert a[0]+a[1]<=size and pool['READ_LEN'][0]<100*1024**2
 lim=sum(pool['READ_LEN'])
 assert lim<100*1024**2
 m=dict(run=run,etag=etag,bytes=size,read_start=a[0],read_bytes=a[1],prefix=lim)
 path.touch()
 if os.name=='nt':subprocess.run(['fsutil','sparse','setflag',str(path)],check=True)
 head=b+request(run,len(b),lim-1,etag).content
 m['prefix_sha256']=hashlib.sha256(head).hexdigest()
 with path.open('r+b')as out:
    out.write(head);out.seek(size-1);out.write(b'\x00')
 f.write_text(json.dumps(m))
 return m
def download(run,nblocks):
 folder=cache/run;path=folder/(run+'.sra')
 m=prepare(run)
 for k in range(nblocks):
    if (cache/'stop.txt').exists():return
    if shutil.disk_usage(root).free<15*1024**3:raise IOError('low space')
    record=folder/f'{k}.txt'
    if record.exists():continue
    i=m['read_start']+k*step;j=i+step-1
    assert j<m['read_start']+m['read_bytes']
    b=request(run,i,j,m['etag']).content
    with path.open('r+b')as out:
        out.seek(i);out.write(b)
    record.write_text(hashlib.sha256(b).hexdigest())
    if k%10==0:print(run,k+1,time.ctime(),flush=True)
def main(blocks):
 with ThreadPoolExecutor(6)as pool:
    # service batches in accession order without using locus outcomes
    for level in range(1,blocks+1,4):
        jobs=[pool.submit(download,r,min(level+3,blocks))for r in samples]
        for j in as_completed(jobs):
            try:j.result()
            except Exception:raise
if __name__=='__main__':
 import sys
 main(int(sys.argv[1]))

