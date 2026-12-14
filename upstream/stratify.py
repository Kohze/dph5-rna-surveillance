from system_inputs import *
def growth(panel):
 t=pd.read_pickle(stage/(panel+'_panel.pkl'));t=t[~t.pilot].reset_index(drop=True)
 g=t.gene
 results1=[]
 for kind,keys in [('gene',['gene','gid']),('stop',['gene','gid','stop']),('stop_CDS_length',['gene','gid','stop','cds']),('ends',['gene','gid','stop','cds','leader','end'])]:
    group=t.groupby(keys).ngroup()
    s=t.copy();s['grp']=group
    labels=s.groupby('grp').first()
    ccols=[n for n in s if n.startswith('C_')or n.startswith('T_')]
    coll=s.groupby(['grp','hits'])[ccols].sum()
    for cut in ['0-1','1-2','2-3','1-2+','2-3+','3-4+','0-2+']:
        ia,ib=cut.split('-');ia=int(ia);right=int(ib.rstrip('+'))
        x=coll.loc[coll.index.get_level_values(1)==ia].droplevel(1)
        if ib.endswith('+'):y=coll[coll.index.get_level_values(1)>=right].groupby(level=0).sum()
        else:y=coll.loc[coll.index.get_level_values(1)==right].droplevel(1)
        ix=x.index.intersection(y.index)
        if not len(ix):continue
        X=x.loc[ix];Y=y.loc[ix]
        for cell,donor,_,_ in cohort(panel):
            c='C_'+cell+'_'+donor;v='T_'+cell+'_'+donor
            z=pd.DataFrame({'a':X[c],'b':Y[c],'c':X[v],'d':Y[v]})
            z['m']=np.minimum(z.a+z.b,z.c+z.d)
            z['marg']=np.minimum(z.a+z.c,z.b+z.d)
            z=z[(z.m>=10)&(z.marg>=5)].copy()
            if z.empty:continue
            z['gene']=labels.gene.reindex(z.index);z['stop']=labels.stop.reindex(z.index) if kind!='gene'else np.nan
            z['compare']=cut;z['cell']=cell;z['donor']=donor
            z['unit']=kind;z['panel']=panel;z['log2']=np.log2((z.d+.5)*(z.a+.5)/((z.b+.5)*(z.c+.5)))
            z['delta']=100*(z.d/(z.c+z.d)-z.b/(z.a+z.b))
            results1.append(z.reset_index())
 v=pd.concat(results1);write(v,panel+'_matched.tsv.gz')
 return v
def aggregate(v):
 lst=[]
 for (panel,kind,cm),x in v.groupby(['panel','unit','compare']):
    for depth in (5,20):
        w=x[x.marg>=depth]
        for each in (['all','LAE','nonLAE'] if panel=='lung' else ['all']):
            y=w if each=='all' else w[(w.cell=='LAE')==(each=='LAE')]
            s=y.groupby(['gene','grp','donor'])[['log2','delta']].mean().groupby(['gene','grp']).agg({'log2':['mean','size'],'delta':'mean'})
            s.columns=['log2','n','delta']
            s=s[s.n>=2].groupby('gene').median()
            if not len(s):continue
            lst.append([panel,kind,cm,depth,each,len(s),(s.log2>0).sum(),s.log2.median(),s.delta.median()])
 return pd.DataFrame(lst,columns='panel unit compare marginal subset genes positive log2 median_pp'.split())
def kinetic():
 t=pd.read_pickle(stage/'hct_panel.pkl')
 rr=pd.read_csv(d/'UPF1_NMDRHT_EZbakR_TEC_combined_TPM02.csv',usecols=range(13))
 r=rr.pivot(index='transcript_id',columns='condition',values='L2FC_kdeg_tx')
 z=t[~t.pilot].join(r,on='tid')
 rows=[];allsets=[]
 for hr in ['12h','24h']:
    z['rel']=z['UPF1_'+hr]-z.UPF1_0h-z['control_'+hr]
    for cut in ['0-1','0-2+','1-2','1-2+','2-3+','3-4+']:
        i,j=cut.split('-');c=int(j.rstrip('+'))
        f=z[z.hits==int(i)].groupby('gene').rel.median()
        g=z[z.hits>=c if j.endswith('+') else z.hits==c].groupby('gene').rel.median()
        h=pd.DataFrame(dict(low=f,high=g)).dropna();h['diff']=h.high-h.low
        h['time']=hr;h['compare']=cut;allsets.append(h.reset_index())
        rows.append([hr,cut,len(h),(h['diff']<0).sum(),h['diff'].median()])
 write(pd.concat(allsets),'rate_pairs.tsv')
 write(pd.DataFrame(rows,columns='time compare genes negative median_rate_delta'.split()),'kinetics.tsv')
if __name__=='__main__':
 v=pd.concat([growth(panel)for panel in ['lung','hct']]);write(aggregate(v),'matched_summary.tsv');kinetic()
