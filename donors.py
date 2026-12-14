import itertools as it
import numpy as np
import pandas as pd
from pathlib import Path
data=Path(__file__).resolve().parent/'data'
def read(f): return pd.read_table(data/f)
def put(v,f): v.to_csv(data/f,sep='\t',na_rep='NA',index=False,float_format='%.10g')
from scipy.stats import t as student
from scipy.special import gammaln, logsumexp
from scipy.optimize import minimize_scalar,brentq
C=list('abcd')
def vals(v):
 a,b,c,d=v[C].to_numpy(dtype=float).T
 s=pd.DataFrame(index=v.index)
 s['late']=b/(a+b);s['early']=d/(c+d)
 s['p_diff']=s.early-s.late
 for r in [0,.05,.5,1.]:
    cols=f'L_{r}'
    with np.errstate(divide='ignore',invalid='ignore'):
        s[cols]=np.log2((a+r)*(d+r)/((b+r)*(c+r)))
 s['early_n']=c+d;s['late_n']=a+b
 return s
def table(v,nm):
 ix=['panel','donor','cell','lib','time']
 w=pd.concat([v[ix],vals(v)],axis=1)
 d=w.set_index(ix)
 diff=(d.xs(1,level=4)-d.xs(0,level=4)).reset_index()
 diff=diff.merge(d.xs(0,level=4).add_suffix('_base').reset_index(),on=ix[:-1]).merge(d.xs(1,level=4).add_suffix('_inhib').reset_index(),on=ix[:-1])
 put(diff,nm+'_effects.tsv')
 return diff
def pooled(z):
 return z.groupby('donor').mean(numeric_only=True)
def summary(z):
 b=pooled(z)
 groups=[['001V','027U','029T'],['010R','017Q','047N','066Q']]
 left,right=[list(it.product(b.index.get_indexer(ls), repeat=len(ls))) for ls in groups]
 idx=np.array([i+j for i in left for j in right],dtype=int).T
 assert idx.shape==(7,6912) and idx.min()==0 and idx.max()==6
 r=[]
 for nm in ['late','early','p_diff','L_0','L_0.05','L_0.5','L_1.0','late_base','late_inhib','early_base','early_inhib','L_0.5_base','L_0.5_inhib']:
    a=b[nm].values
    ci=np.quantile(a[idx].mean(0),[.025,.975])
    loo=(a.sum()-a)/(len(a)-1)
    r.append([nm,len(a),a.mean(),np.median(a),a.min(),a.max(),*ci,loo.min(),loo.max()])
 return pd.DataFrame(r,columns='metric n mean median minimum maximum lower upper leaveout_min leaveout_max'.split())
def family():
 a=read('lung_balanced_obs.tsv.gz')
 a=a[a.pattern=='new'].copy()
 e=a.groupby(['gene','quartet','donor']).aligned.mean().unstack()
 z=e.divide(e.count(axis=1),axis=0).fillna(0)
 g=z.groupby(level=0).mean()
 signs=np.array(list(it.product([-1,1],repeat=7)),float)
 assert np.allclose(g.sum(1).sort_index(),read('lung_balanced_genes.tsv').set_index('gene').aligned.sort_index())
 sims=signs@g.values.T
 est=g.sum(1).values
 pos=(sims>1e-8).sum(1)
 out=pd.DataFrame({'gene':g.index,'delta':est,'one_sided':(sims>=est[None,:]-1e-8).mean(0),'two_sided':(np.abs(sims)>=np.abs(est)[None,:]-1e-8).mean(0),'maxT_one':(sims.max(1)[:,None]>=est[None,:]-1e-8).mean(0),'maxT_two':(np.abs(sims).max(1)[:,None]>=np.abs(est)[None,:]-1e-8).mean(0)})
 put(out,'donor_family.tsv')
 put(pd.DataFrame({'signs':[''.join('+'if x==1 else '-'for x in s)for s in signs],'positive':pos,'avg':sims.mean(1),'absmax':abs(sims).max(1)}),'donor_null.tsv')
 print(out.sort_values('delta',ascending=False).head(6).to_string(index=False))
 print('overall',pos[-1],(pos>=pos[-1]).mean(),est.mean(),(sims.mean(1)>=est.mean()-1e-8).mean())
def conditional(z):
 signs=np.array([1,-1,-1,1])
 obs=[]
 for (donor,cell),v in z.groupby(['donor','cell']):
    c,t=v.sort_values('time')[C].values
    assert np.all(c%1==0)and np.all(t%1==0)
    k=np.arange(-min(c[1],c[2],t[0],t[3]),min(c[0],c[3],t[1],t[2])+1)
    f=k[:,None]*signs
    b=-(gammaln(c-f+1)+gammaln(t+f+1)).sum(1)
    obs.append((k,b))
 def ll(x):return sum(logsumexp(b+x*np.log(2)*k)-logsumexp(b)for k,b in obs)
 ans=minimize_scalar(ll,bounds=(-12,12),method='bounded')
 fn=lambda r:ll(r)-ans.fun-1.9207294
 return [len(obs),ans.x,brentq(fn,-12,ans.x),brentq(fn,ans.x,12),-ans.fun,-ll(1.319783/np.log(2))]
def main():
 family()
 z=read('locus_counts.tsv').query('gene=="DPH5" and eligible and lib=="pooled"')
 d=table(z,'DPH5')
 s=summary(d[d.panel=='lung']);print(s.round(4).to_string(index=False));put(s,'donor_summary.tsv')
 print(z.groupby(['panel','time'])[C].sum())
 r=[]
 for nm,v in z.groupby('panel'):
    r.append([nm,*conditional(v)])
 for nm,v in z[z.panel=='lung'].groupby('cell'):
    r.append([nm,*conditional(v)])
 k=pd.DataFrame(r,columns='group n estimate low high gain_free gain_fixed'.split());print(k.round(3));put(k,'conditional.tsv')
if __name__=='__main__':main()
