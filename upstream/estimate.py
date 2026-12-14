from chains import *
from scipy.stats import binomtest
from scipy.special import gammaln,softmax
sign=np.array([1,-1,-1,1])
def structure(src):
 m=load(src+'_models.tsv.gz');x=load(src+'_counts.tsv.gz');q=load(src+'_sets.tsv.gz')
 assert np.array_equal(m.model,x.model)and np.array_equal(m.model,m.index)
 ids=q[['a','b','c','d']].values
 def val(k):return m[k].values[ids]
 k=val('risk')
 q['same_atg']=(np.ptp(val('atg'),axis=1)==0)
 q['tss_span']=np.ptp(val('start'),axis=1)
 q['end_span']=np.ptp(val('end'),axis=1)
 q['K']=k@sign
 q['n_risk']=k.sum(1)
 q['status']=np.select([(k<0).any(1),~q.same_atg,q.K!=0,q.n_risk==0,q.n_risk==4],['unknown','different_start','directional','protected','all_far'],default='balanced')
 q['filtered']=val('filtered').all(1)&val('unique').all(1)
 q['heldout']=q.gene.isin(excluded)
 q['distant']=q.gap>0
 q['min_form']=x.iloc[:,1:].values.sum(1)[ids].min(1)
 q['total']=x.iloc[:,1:].values.sum(1)[ids].sum(1)
 return q,x,ids
def margins(a):return np.stack([a[:,i]+a[:,j] for i,j in [(0,1),(2,3),(0,2),(1,3)]],axis=1).min(1)
def ratio(a,offset=.5):return np.log2(a+offset)@sign
def exact(c,t):
 # Under no three-way interaction condition on all pairwise margins.
 # One free integer k, with treated counts t + k*(1,-1,-1,1).
 lo=-min(t[0],t[3],c[1],c[2]);hi=min(c[0],c[3],t[1],t[2])
 if hi==lo:return ratio(t)-ratio(c),abs(ratio(c))-abs(ratio(t)),1
 k=np.arange(lo,hi+1,dtype=float)
 ct=c-k[:,None]*sign;tt=t+k[:,None]*sign
 prob=softmax(-(gammaln(ct+1)+gammaln(tt+1)).sum(1))
 l0=ratio(ct);l1=ratio(tt)
 return prob@(l1-l0),prob@(abs(l0)-abs(l1)),len(k)
def estimates(src):
 q,x,ids=structure(src)
 rows=[]
 if src=='lung':
    md=pd.read_csv(d/'pheno_4ct.csv')
    tests=[(cell,person,v.set_index('treatment').sample_name.DMSO,v.set_index('treatment').sample_name.Smg1i)for (cell,person),v in md.groupby(['cell_type','donor'])]
 else:
    tests=[(tech,tech,[s for s in x if s.startswith(tech+'_0h')],[s for s in x if s.startswith(tech+'_12h')])for tech in ('PacBio','ONT_dRNA')]
 for cell,person,ctr,trt in tests:
    def get(label):return (x[label].sum(axis=1).values if isinstance(label,list)else x[label].values)[ids]
    c=get(ctr);t=get(trt)
    depth=np.minimum(c.sum(1),t.sum(1));margin=np.minimum(margins(c),margins(t))
    sel=(depth>=20)&(margin>=2)&(q.min_form.values>=5)
    tab=q.loc[sel,['quartet','gene','status','K']].copy()
    tab['cell']=cell;tab['donor']=person;tab['depth']=depth[sel];tab['margin']=margin[sel]
    c=c[sel];t=t[sel]
    for k,j in enumerate('abcd'):
        tab[j+'0']=c[:,k];tab[j+'1']=t[:,k]
    tab['L0']=ratio(c);tab['L1']=ratio(t)
    tab['delta']=tab.L1-tab.L0;tab['weak']=abs(tab.L0)-abs(tab.L1)
    if src=='lung':
        assert np.all(c%1==0)and np.all(t%1==0)
        expected=np.array([exact(u,v)for u,v in zip(c,t)])
        tab['null_delta'],tab['null_weak'],tab['support']=expected.T
        tab['adjusted']=np.where(tab.support==1,0.,tab.delta-tab.null_delta)
        tab['adj_weak']=np.where(tab.support==1,0.,tab.weak-tab.null_weak)
    rows.append(tab)
 z=pd.concat(rows,ignore_index=True)
 save(z,src+'_observations.tsv.gz')
 metrics=['L0','L1','delta','weak']+(['null_delta','null_weak','adjusted','adj_weak']if src=='lung'else [])
 avg=z.groupby(['quartet','donor'])[metrics].mean().reset_index()
 q=q.join(avg.groupby('quartet')[metrics].mean(),on='quartet').join(avg.groupby('quartet').size().rename('n'),on='quartet')
 q.n=q.n.fillna(0).astype(int);q['eligible']=q.n>=(3 if src=='lung'else 2)
 q['direction']=q.delta*np.sign(q.K);q['aligned0']=q.L0*np.sign(q.K);q['aligned1']=q.L1*np.sign(q.K)
 if src=='lung':q['adj_direction']=q.adjusted*np.sign(q.K)
 save(q,src+'_results.tsv.gz')
 for gap in [True,False]:
    r=q[~q.heldout&q.eligible&(q.distant==gap)]
    print(src,gap,'available',len(r),r.gene.nunique(),flush=True)
    stats=r.groupby(['status','gene'])[['direction','weak']+(['adj_direction','adj_weak']if src=='lung'else[])].median().reset_index()
    print(stats.groupby('status').agg({'gene':'size',**{k:'median' for k in stats.columns[2:]}}).round(3))
    a=stats[stats.status=='directional']
    print('positive', (a.iloc[:,2:]>0).sum().to_list())
if __name__=='__main__':
 import sys
 for src in sys.argv[1:]:estimates(src)

