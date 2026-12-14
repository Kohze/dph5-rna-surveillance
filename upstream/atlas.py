from events import *
import sys,hashlib,openpyxl
sys.path.insert(0,str(p.parent/'dtu_switch_network'))
from ints10_prior_upf1 import remote
z=remote('Resources.zip')
for part,file in [('NMDRHT/NMDRHT_final_selection.sort.gtf','atlas.gtf.gz'),('NMDRHT/Bambu/Bambu_NMDRHT_quant_FLreads.csv','atlaslong.csv.gz')]:
 if not (p/file).exists():
    blob=z.read(part)
    print(file,len(blob),hashlib.sha256(blob).hexdigest(),blob[:250],flush=True)
    (p/file).write_bytes(gzip.compress(blob,compresslevel=2))

