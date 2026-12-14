from events import *
import openpyxl
f=next((h/'Boehm').glob('*S3.xlsx'))
s=openpyxl.load_workbook(f,read_only=True,data_only=True)['NMDRHT_MainTable']
it=s.values
c=next(it)
cols=['transcript_id','gene_name','GENCODE_transcript_id','NMD_tx_status','NMD_tx_source','NMD_tx_reason','NMD_50nt_rule','stop_to_lastEJ','num_of_downEJs','DTE_cluster','UpDown','L2FC_median_NMD_tx','padj_median_NMD_tx','L2FC_kdeg_tx','padj_kdeg_tx','kdeg_tx_conclusion','ORFquant_P_sites','GENCODE_transcript_type','UIC_LR_support']
idx=[c.index(k)for k in cols]
d=pd.DataFrame([[row[j]for j in idx]for row in it],columns=cols)
put(d,'atlasmeta.tsv.gz');print(d.shape,d.kdeg_tx_conclusion.value_counts())

