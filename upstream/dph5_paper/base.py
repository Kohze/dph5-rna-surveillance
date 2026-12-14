from pathlib import Path
import sys, os, requests, math
wd=Path(__file__).resolve().parent
sys.path.insert(0,str(wd.parent))
from system_inputs import *
src=results
paper=p.parents[1]/'output/manuscripts/DPH5_RNA_surveillance'
figdir=paper/'figures';data=paper/'data';tmp=wd/'cache'
def put(v,f):
 v.to_csv(data/f,sep='\t',na_rep='NA',index=False,float_format='%.10g')
def get(f):
 return pd.read_table(data/f)
def fetch(url,file):
 dest=tmp/file
 if not dest.exists():
    r=requests.get(url,timeout=60);r.raise_for_status()
    dest.write_bytes(r.content)
 return dest
def ena(project):
 url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+project+'&result=read_run&fields=run_accession,experiment_alias,sample_title,library_layout,read_count,fastq_ftp,fastq_md5,fastq_bytes,submitted_ftp,submitted_bytes&format=tsv'
 return pd.read_table(fetch(url,project+'.tsv'))
