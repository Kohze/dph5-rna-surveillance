from system_inputs import *
from response_model import raw
def metrics(c):
 a,b,x,y=c
 return [*c,np.log2((a+.5)*(y+.5)/((b+.5)*(x+.5))),b/(a+b)if a+b else np.nan,y/(x+y)if x+y else np.nan]
def run():
 rows=[];forms=[];summ=[]
 q=read('shared_balanced.tsv')
 for panel in ['lung','hct']:
    t=raw(panel);m=load(panel+'_models.tsv.gz').set_index('model')
    src=read(panel+'_balanced_obs.tsv.gz')
    ids={}
    x=pd.read_pickle(stage/(panel+'_panel.pkl')).set_index('tid')
    for _,r in q.iterrows():
        gene=r.gene
        tids=m.loc[[r[k+'_'+panel]for k in 'abcd']].tid.values
        assert ';'.join(m.loc[[r[k+'_'+panel]for k in 'abcd']].chain)==r.chains
        ids[gene]=tids
        forms.append(x.loc[tids, 'panel gene gid chrom strand start end atg stop refstop same_stop dist after hits nearest leader cds utr expressed'.split()].assign(form=list('abcd')).reset_index())
        z=src[src.quartet==r['quartet_'+panel]]
        for cell,donor,cn,tn in cohort(panel):
            for i,cols in enumerate((cn,tn)):
                c=t.loc[tids,cols].sum(axis=1).values
                v=z[(z.cell==cell)&(z.donor==donor)]
                if len(v):assert np.allclose(v[[s+str(i)for s in 'abcd']].values[0],c)
                rows.append([panel,gene,cell,donor,i,'pooled',bool(len(v)),*metrics(c)])
                if len(cols)>1:
                    for col in cols:rows.append([panel,gene,cell,donor,i,col[-1],bool(len(v)),*metrics(t.loc[tids,col].values)])
 for f in sorted(d.glob('*_4SU_*.isoforms.results')):
    tab=pd.read_table(f,usecols=['transcript_id','expected_count']).set_index('transcript_id')
    g,hr,iaa,_,rep=f.name.split('.')[0].split('_')
    for gene,tids in ids.items():rows.append(['rsem',gene,g,rep,int(hr[:-1]),'modelled',False,*metrics(tab.loc[tids,'expected_count'].values)])
 v=pd.DataFrame(rows,columns='panel gene cell donor time lib eligible a b c d logOR exon_ab exon_cd'.split())
 write(v,'locus_counts.tsv');write(pd.concat(forms),'locus_forms.tsv')
 a=v[v.panel=='rsem'].groupby(['gene','cell','time']).logOR.mean().unstack()
 print(a.round(3))
 print((a.sub(a[0],axis=0).xs('Nter',level=1)-a.sub(a[0],axis=0).xs('Ctrl',level=1)).round(3))
 print(v[(v.panel=='hct')&(v.lib!='pooled')].pivot(index=['gene','cell','lib'],columns='time',values='logOR').round(3))
 print(v[(v.panel=='lung')&v.eligible].groupby(['gene','time'])[['exon_ab','exon_cd','logOR']].mean().round(3))
 print(v[(v.panel=='hct')&(v.lib=='pooled')][['gene','donor','time','exon_ab','exon_cd']].round(3))
if __name__=='__main__':run()


