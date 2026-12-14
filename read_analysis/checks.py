from full_chain import *
def verify():
 src=pd.read_csv(root/'PRJNA1561847.csv').set_index('Run')
 geo=(root/'GSE354640.txt').read_text(encoding='utf8')
 labels=dict(re.findall(r'\^SAMPLE = (GSM\d+)\s*!Sample_title = ([^\n]+)',geo))
 ht=pd.read_table(root/'ERP167383.tsv').set_index('run_accession')
 manifest=pd.read_table(data/'run_prefixes.tsv')
 metadata=[]
 for run,label in samples.items():
    if run.startswith('SRR'):
        x=labels[src.loc[run,'SampleName']]
        assert x.replace('24h_','').replace('600nM_','').replace('SMG-1i','SMG1i').replace('rep','')==label,(x,label)
        n=src.loc[run,'spots']
    else:
        x=ht.loc[run,'sample_title']
        assert label.split('_')[1]in x and x[-1]==label[-1]and 'PacBio'in x
        n=ht.loc[run,'read_count']
    metadata.append([run,label,x,n])
    v=manifest[manifest.run==run]
    assert (v.end-v.start+1).sum()==1000000 and (v.end.values==np.arange(1,5)*250000).all()
 pd.DataFrame(metadata,columns='run label original_run_title available_spots'.split()).to_csv(data/'sample_map.tsv',sep='\t',index=False)
 g=pd.read_table(data/'read_chain_check.tsv')
 h=q.merge(g,on=['run','spot','anchor','form'],validate='one_to_one')
 assert len(h)==len(q)==len(g)
 h['exact']=h.apply(lambda row:row.gaps==('78'if row.form in 'cd'else'121')+',40'+(',104'if row.form in 'bd'else''),axis=1)
 assert h.groupby(['run','spot']).form.nunique().max()==1
 rows=[]
 for scope in ['local','full','exact','all_junctions','from_coding_exon']:
    t=h.copy()if scope=='local'else h[h[scope]].copy()
    for anchor in (8,10,14):
        for run,label in samples.items():
            w=t[(t.run==run)&(t.anchor==anchor)]
            rows.append([run,*label.split('_'),scope,anchor,*w.form.value_counts().reindex(list('abcd'),fill_value=0)])
 t=pd.DataFrame(rows,columns='run panel condition library scope anchor a b c d'.split())
 w=t.groupby(['panel','scope','anchor','condition'])[list('abcd')].sum()
 w['L']=np.log2(w+.5).values@np.array([1,-1,-1,1]);w['late']=w.b/(w.a+w.b);w['early']=w.d/(w.c+w.d)
 w.to_csv(data/'all_phasing.tsv',sep='\t',float_format='%.10g')
 print(w.query('anchor==10').round(3))
 x=pd.read_table(data/'locus_forms.tsv')
 z=[]
 for r in x[x.gene=='DPH5'].itertuples():
    s=chains['abcd'.index(r.form)]
    ex=list(zip([r.start]+[b for a,b in s],[a for a,b in s]+[r.end]))
    seq=''.join(take(u,v)for u,v in ex)
    assert seq[r.leader:r.leader+3]=='ATG'
    stop=next(i+3 for i in range(r.leader,len(seq)-2,3)if seq[i:i+3]in ['TAA','TAG','TGA'])
    ends=np.cumsum([v-u+1 for u,v in ex]);ds=ends[:-1]-stop
    pos=next(v-(j-stop)for (u,v),j in zip(ex,ends)if j>=stop)
    assert stop-r.leader==r.cds and pos==r.stop and int(sum(ds>=56))==r.hits and ds[-1]==r.dist
    z.append([r.panel,r.tid,r.form,pos,r.cds,seq[stop-3:stop],','.join(map(str,ds[ds>=0])),r.hits,hashlib.sha256(seq[r.leader:stop].encode()).hexdigest()])
 z=pd.DataFrame(z,columns='source tid form stop_signed coding_nt stop_triplet post_stop_distances qualifying coding_sha256'.split())
 assert z[z.form.isin(['c','d'])].coding_sha256.nunique()==1
 z.to_csv(data/'translation_check.tsv',sep='\t',index=False)
if __name__=='__main__':verify()
