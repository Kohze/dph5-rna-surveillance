"""Optional independent extraction from the two deposited matrices. See README."""
from pathlib import Path
import pandas as pd, numpy as np, hashlib,sys,gzip,re
root=Path(__file__).resolve().parent/'data'
def extract(folder):
    ann=pd.read_table(root/'annotated_paths.tsv')
    inputs=pd.read_table(root/'inputs.tsv')
    expected={Path(x.path.replace('\\','/')).name:x.sha256 for x in inputs.itertuples()}
    out=[]
    for panel,csv,gtf in [('lung','deep/nmd_isocall_counts_4ct.csv','deep/nmd_isocall_4ct.gtf.gz'),('hct','atlaslong.csv.gz','atlas.gtf.gz')]:
        for f in [folder/csv,folder/gtf]:
            with f.open('rb') as h:
                same=hashlib.file_digest(h,'sha256').hexdigest()==expected[f.name]
            # Both HCT116 files were locally compressed from Resources.zip.
            # Gzip metadata can differ between machines even for identical source bytes.
            payload={'atlas.gtf.gz':'72357d4e79b8ddb2f69c41b6c28089fb71ec8a3787475485b296cef0e85e338c',
                     'atlaslong.csv.gz':'0f8b946423ba80ba5d26bf8de906abecedada8f3b8d1033dec88ed361714543d'}
            if not same and f.name in payload:
                with gzip.open(f,'rb') as h:
                    same=hashlib.file_digest(h,'sha256').hexdigest()==payload[f.name]
            assert same, f'Input digest mismatch: {f}'
        genes=ann[ann.panel==panel].set_index('tid')
        exons={}
        with gzip.open(folder/gtf,'rb') as lines:
            for l in lines:
                if b'gene_name "DPH5"' not in l or b'\texon\t' not in l:continue
                a=l.decode().split('\t')
                assert a[0]=='chr1' and a[6]=='-'
                tid=re.search('transcript_id "([^"]+)"',a[8])[1]
                exons.setdefault(tid,[]).append((int(a[3]),int(a[4])))
        assert set(exons)==set(genes.index)
        for tid,ex in exons.items():
            ex.sort(reverse=True)
            introns=','.join(f'-{p[0]}:-{q[1]}' for p,q in zip(ex,ex[1:]))
            assert introns==genes.junctions.fillna('')[tid]
        parts=[]
        frozen=pd.read_table(root/(panel+'_screen_counts.tsv.gz'),index_col=0)
        screen=[]
        for z in pd.read_csv(folder/csv,chunksize=25000,index_col=0,usecols=list(range(27 if panel=='lung' else 9))):
            parts.append(z[z.index.isin(genes.index)])
            screen.append(z[z.index.isin(frozen.index)])
        derived=pd.concat(screen).loc[frozen.index]
        assert list(derived)==list(frozen) and np.allclose(derived,frozen,rtol=1e-10,atol=1e-10)
        print(panel,'verified',len(derived),'screen rows against source counts')
        x=pd.concat(parts).loc[genes.index]
        assert x.index.is_unique and np.array_equal(x.sum(axis=1),genes.total)
        x.index.name='tid'
        for name,val in x.items():
            if panel=='lung':
                donor,cond,cell=name.split('_')
                assert cond in ['DMSO','Smg1i']
                time=int(cond=='Smg1i')
            else:
                cell,cond,iaa,rep=name.rsplit('_',3)
                assert cond in ['0h','12h'] and iaa=='IAA'
                donor=cell
                time=int(cond=='12h')
            out.append(val.rename('count').reset_index().assign(panel=panel,sample=name,donor=donor,cell=cell,time=time))
    pd.concat(out).to_csv(root/'source_locus.tsv',index=False,sep='\t')
if __name__=='__main__':extract(Path(sys.argv[1]))
