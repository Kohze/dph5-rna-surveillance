from system_inputs import *
import raw
raw.d=stage/'HeLa'
raw.d.mkdir(exist_ok=True)
raw.loci={'DPH5':('chr1',100988000,101028000),'VCPKMT':('chr14',50107000,50118000)}
if __name__=='__main__':
 if not (raw.d/'genes.fa').exists():raw.reference()
 t=pd.read_table(h/'hela_nanopore_ena.tsv')
 with raw.ProcessPoolExecutor(max_workers=6)as pool:list(pool.map(raw.run,t.to_dict('records')))

