from system_inputs import *
from scipy.special import gammaln, logsumexp
from scipy.optimize import minimize_scalar
def weights(h):
 co=read('mechanism_coefficients.tsv');co=co[co.variant=='primary']
 get=lambda k:co.loc[co.model==k,'beta'].values
 return dict(unchanged=np.zeros_like(h),binary=get('binary')[0]*(h>0),per_junction=h*get('per_junction')[0],curve=np.r_[0,get('curve')][np.digitize(h,[1,2,3,4,6,10])],two_step=get('two_step')[0]*(h>0)+get('two_step')[1]*(h>=2))
def units(src,n):
 x=pd.read_pickle(stage/(src+'_panel.pkl')).set_index('tid')
 q=load(src+'_directional.tsv').set_index('quartet') if n==4 else read(src+'_eight_paths.tsv.gz')
 if n==8:q=q[q.same_start & q.risk_known & (q.nrisk==7)]
 q=q[~q.gene.isin(excluded)].copy()
 m=load(src+'_models.tsv.gz').set_index('model')
 ids=q[list('abcdefgh'[:n])].values.astype(int)
 tids=m.tid.loc[ids.ravel()].values.reshape(-1,n)
 ok=np.isin(tids,x.index).all(axis=1)
 q=q[ok].copy();tids=tids[ok]
 assert (m.risk.loc[ids[ok].ravel()].values==x.risk.loc[tids.ravel()].values).all()
 q['ids']=list(tids)
 return q,x
def exact(src):
 q,x=units(src,4)
 v=load(src+'_tested_samples.tsv')
 signs=np.array([1,-1,-1,1])
 rec=[]
 for row in v[v.quartet.isin(q.index)].itertuples():
    z=q.loc[row.quartet]
    s=x.loc[z.ids]
    assert s.prior.all()
    key=row.cell+'_'+row.donor
    c=s['C_'+key].values;t=s['T_'+key].values
    assert np.allclose(c,[row.a0,row.b0,row.c0,row.d0]) and np.allclose(t,[row.a1,row.b1,row.c1,row.d1])
    if not (np.all(c==np.round(c)) and np.all(t==np.round(t))):continue
    k=np.arange(-min(c[1],c[2],t[0],t[3]),min(c[0],c[3],t[1],t[2])+1)
    f=k[:,None]*signs
    b=-(gammaln(c-f+1)+gammaln(t+f+1)).sum(1)
    assert np.all(c-f>=0) and np.all(t+f>=0)
    r=dict(panel=src,gene=row.gene,quartet=row.quartet,donor=row.donor,cell=row.cell,states=len(k))
    for model,w in weights(s.hits.values).items():
        eta=-w@signs
        r['eta_'+model]=eta
        r['gain_'+model]=logsumexp(b)-logsumexp(b+k*eta)
    rec.append(r)
 v=pd.DataFrame(rec)
 write(v,src+'_exact.tsv')
 for sel in [v,v[v.states>1]]:
    g=sel.groupby(['gene','quartet','donor']).mean(numeric_only=True).groupby(['gene','quartet']).mean().groupby('gene').mean()
    print(src,len(sel),len(g),sel.quartet.nunique())
    print(g.filter(like='gain_').agg(['mean','median',lambda x:(x>1e-8).sum()]).round(4).to_string())
 return v
bits=np.array(list(it.product([0,1],repeat=3)))
def calc(g):
 return g.groupby(['gene','cube','donor']).mean(numeric_only=True).groupby(['gene','cube']).mean().groupby('gene').mean()
def cube(src):
 q,x=units(src,8)
 rec=[]
 for index,z in q.iterrows():
    s=x.loc[z.ids]
    assert s.prior.all() and s.risk.sum()==7
    h=s.hits.values;changes=np.sum(bits!=bits[np.argmin(h)],axis=1)
    for cell,donor,_,_ in cohort(src):
        key=cell+'_'+donor
        c=s['C_'+key].values;t=s['T_'+key].values
        if min(c.sum(),t.sum())<20:continue
        obs=c/c.sum();base=(t+.5)/(t.sum()+4)
        pm=base@bits;ind=np.prod(np.where(bits,pm,1-pm),axis=1)
        assert np.isclose(ind.sum(),1)
        rec.append(dict(panel=src,cube=index,gene=z.gene,cell=cell,donor=donor,distant=z.distant,h=h,changes=changes,base=base,ind=ind,obs=obs,C=c,T=t))
 a=pd.DataFrame(rec)
 if not len(a):return
 a=a[a.groupby('cube').donor.transform('nunique')>=2].reset_index(drop=True)
 if a.empty:return
 print(src,len(a),a.cube.nunique(),a.gene.nunique())
 base,obs,ind,changes,h=[np.vstack(a[k]) for k in ['base','obs','ind','changes','h']]
 factors=weights(h)
 def score(key,lp):
    l=lp-logsumexp(lp,axis=1)[:,None]
    a['loss_'+key]=-(obs*l).sum(1)
    a['tv_'+key]=abs(obs-np.exp(l)).sum(1)/2
 for key,fac in factors.items():
    score(key,np.log(base)+fac)
    if key!='per_junction':score('ind_'+key,np.log(ind)+fac)
 score('per_change',np.log(base)+changes*factors['binary'].min())
 if a.gene.nunique()>1:
    wg=1/(a.groupby(['gene','cube','donor']).cell.transform('size')*a.groupby(['gene','cube']).donor.transform('nunique')*a.groupby('gene').cube.transform('nunique'))
    for key,vector in [('shared',(h>=1).astype(int)),('changes',changes)]:
        beta=np.zeros(len(a))
        for gene in a.gene.unique():
            w=np.where(a.gene==gene,0,wg)
            def loss(b):
                u=np.log(base)+b*vector
                return (w*(logsumexp(u,axis=1)-(obs*u).sum(1))).sum()
            beta[a.gene==gene]=minimize_scalar(loss,bounds=(-10,2),method='bounded').x
        a['beta_'+key]=beta
        score('cv_'+key,np.log(base)+beta[:,None]*vector)
 g=calc(a)
 write(g.reset_index(),src+'_eight_genes.tsv')
 for sel in [a,a[a.distant]]:
    if len(sel):
        b=calc(sel)
        print(len(b),b.filter(like='tv_').mean().round(4).to_dict(),b.filter(like='loss_').mean().round(4).to_dict())
 for k in ['h','changes','base','ind','obs','C','T']:a[k]=a[k].map(lambda v:','.join(map(str,v)))
 write(a,src+'_eight_predictions.tsv')
if __name__=='__main__':
 for src in ['lung','hct']:
    exact(src);cube(src)

