from combinations import *
def run(src):
 q=load(src+'_results.tsv.gz')
 q=q[q.eligible&q.distant&q.status.isin(['balanced','all_far'])&~q.gene.isin(excluded|set(read('train_genes.tsv.gz').gene))].copy()
 m=load(src+'_models.tsv.gz').set_index('model')
 x=pd.read_pickle(stage/(src+'_panel.pkl')).set_index('tid')
 ids=q[list('abcd')].values.astype(int)
 tids=m.tid.loc[ids.ravel()].values.reshape(-1,4)
 ok=np.isin(tids,x.index).all(axis=1)
 q=q[ok].copy();tids=tids[ok]
 h=x.hits.loc[tids.ravel()].values.reshape(-1,4)
 signs=np.array([1,-1,-1,1])
 assert np.all((h>0)@signs==0)
 q['hits']=[','.join(map(str,j))for j in h]
 q['chains']=[';'.join(j)for j in m.chain.loc[q[list('abcd')].values.ravel()].values.reshape(-1,4)]
 q['expected']=-((h>=2)@signs)*-1.319783
 q['first_stop']=x.stop.loc[tids[:,0]].values
 q['last_stop']=x.stop.loc[tids[:,3]].values
 q['pattern']=np.where((h>=2)@signs,'new','null')
 q=q.set_index('quartet')
 v=load(src+'_observations.tsv.gz');v=v[v.quartet.isin(q.index)].copy()
 for c in ['expected','pattern','filtered','hits']:v[c]=q[c].reindex(v.quartet).values
 v['aligned']=np.sign(v.expected)*v.delta
 rec=[]
 for row in v.itertuples():
    c=np.array([row.a0,row.b0,row.c0,row.d0]);t=np.array([row.a1,row.b1,row.c1,row.d1])
    if not (np.all(c==np.round(c)) and np.all(t==np.round(t))):rec.append([np.nan]*3);continue
    k=np.arange(-min(c[1],c[2],t[0],t[3]),min(c[0],c[3],t[1],t[2])+1)
    f=k[:,None]*signs
    b=-(gammaln(c-f+1)+gammaln(t+f+1)).sum(1)
    rec.append([len(k),logsumexp(b)-logsumexp(b+k*row.expected),-np.sum(k*np.exp(b-logsumexp(b)))*np.sign(row.expected)])
 v[['states','gain','residual']]=rec
 write(v,src+'_balanced_obs.tsv.gz')
 r=v.groupby(['quartet','donor'])[['aligned','delta','gain','residual','states']].mean().groupby('quartet').mean()
 q=q.join(r[['aligned','gain','residual','states']])
 write(q.reset_index(),src+'_balanced.tsv.gz')
 for filt in [False,True]:
    z=q[(q.pattern=='new') & (q.filtered| (not filt))]
    g=z.groupby('gene')[['aligned','gain','residual']].mean()
    print(src,filt,len(q),len(z),len(g),g.count().values,(g>0).sum().values,g.mean().round(3).values,g.median().round(3).values)
 print(q[q.gene=='DPH5'][['hits','pattern','expected','aligned','gain','residual']]);return q[q.pattern=='new'].reset_index()
if __name__=='__main__':
 a,b=[run(s)for s in ('lung','hct')]
 j=a.merge(b,on=['gene','chains','upstream','downstream','hits'],suffixes=['_lung','_hct'])
 write(j,'shared_balanced.tsv')
 print(j[['gene','quartet_lung','quartet_hct','hits','aligned_lung','aligned_hct','gain_lung','gain_hct']].round(2).head(30).to_string(index=False))

