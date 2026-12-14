from estimate import *
x=load('hct_tested_samples.tsv')
count=x[[c+k for k in '01'for c in 'abcd']].values
u=x.loc[(np.abs(count-count.round())<1.e-7).all(1)].copy()
s=[]
for r in u.itertuples():
    a,b=np.round([r.a0,r.b0,r.c0,r.d0]),np.round([r.a1,r.b1,r.c1,r.d1])
    shifted,weak,n=exact(a,b)
    s.append((0. if n==1 else np.sign(r.K)*(r.delta-shifted),0. if n==1 else r.weak-weak,n))
u['adj_direction'],u['adj_weak'],u['support']=np.array(s).T
g=u.groupby(['gene','quartet']).filter(lambda z:len(z)==2).groupby(['gene','quartet'])[['adj_direction','adj_weak']].mean().groupby('gene').median()
save(g.reset_index(),'hct_integer_sensitivity.tsv')
print(len(g),g.median(),(g>0).sum(),((g.adj_weak>0)&(g.adj_direction>0)).sum())
# Direct comparison of exactly matched paths with endpoint offsets.
pair=load('shared_events.tsv').query('same_chain')
print(pair[['gene','max_end_delta','adj_weak','weak_hct']].merge(g.reset_index(),on='gene',how='left').round(3))
# Missing paired kinetic measurements
v=pd.read_csv(d/'UPF1_NMDRHT_EZbakR_TEC_combined_TPM02.csv',usecols=range(13))
k=v[v.condition=='UPF1_12h'].set_index('transcript_id').L2FC_kdeg_tx
m=load('hct_models.tsv.gz')
q=load('hct_directional.tsv')
rates=m.tid.map(k).values[q[list('abcd')].values]
r=q[['gene','quartet']].copy()
r[['kdeg_'+c for c in 'abcd']]=rates
save(r,'hct_decay_coverage.tsv')
print(np.isfinite(rates).sum(1).max())
