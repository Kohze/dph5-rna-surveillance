"""Recheck reported denominators and refit the principal models from extracted count rows.
The path universe, source coding annotations and gene splits are fixed inputs.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize
base=Path(__file__).resolve().parent/'data'
def get(k):
    f=base/(k+'.tsv')
    return pd.read_table(f if f.exists() else str(f)+'.gz',keep_default_na=False)
def samples(panel,x):
    if panel=='lung':
        for name in x:
            donor,cond,cell=name.split('_')
            if cond=='DMSO':
                yield donor,cell,x[name],x[name.replace('_DMSO_','_Smg1i_')]
    else:
        for tech in ('PacBio','ONT_dRNA'):
            c,t=[x[[f'{tech}_{hour}h_IAA_{n}' for n in (1,2)]].sum(axis=1) for hour in (0,12)]
            yield tech,tech,c,t
def population(panel,x,v):
    a=get('screen_population').query('panel==@panel')
    ids=a[list('abcd')].values.ravel()
    h=v.loc[ids,'hits'].values.reshape(-1,4)
    assert (np.ptp(v.loc[ids,'atg'].values.reshape(-1,4),axis=1)==0).all()
    assert (v.loc[ids,'gene'].values.reshape(-1,4)==a.gene.values[:,None]).all()
    assert x.sum(axis=1).loc[ids].min()>=5
    sign=np.array([1,-1,-1,1])
    assert np.array_equal((h>0)@sign,a.binary)
    assert np.array_equal((h>=2)@sign,a.step)
    counts={}
    for donor,cell,c,t in samples(panel,x):
        def valid(g):
            b=g.loc[ids].values.reshape(-1,2,2)
            return (b.sum((1,2))>=20)&(b.sum(1).min(1)>=2)&(b.sum(2).min(1)>=2)
        counts[donor]=counts.get(donor,False)|(valid(c)&valid(t))
    n=np.sum(list(counts.values()),axis=0)
    assert np.array_equal(a.n,n) and n.min()>=(3 if panel=='lung' else 2)
    zero=a.binary.eq(0)
    targeted=zero & (h.max(1)>0)
    divergent=zero & a.step.ne(0)
    assert set(a.quartet[targeted])==set(get(panel+'_balanced').quartet)
    report=(len(a),zero.sum(),targeted.sum(),divergent.sum(),a.gene[divergent].nunique())
    assert report==((7456,7210,1494,29,24) if panel=='lung' else (311,254,137,2,2))
    print(panel,'total, zero binary contrast, targeted, divergent, unique divergent genes',report)
def frame(panel,split,x,v):
    names=get(split+'_extended_genes').gene
    m=v[v.gene.isin(names)].copy()
    assert m.gid.nunique()==len(names)
    parts=[]
    for donor,cell,c,t in samples(panel,x):
        if panel=='lung' and ((cell=='LAE')!=(split=='LAE')):continue
        z=m.assign(donor=donor,cell=cell,C=c,T=t)
        z=z[z.groupby('gene')[['C','T']].transform('sum').min(axis=1)>=20]
        parts.append(z)
    frame=pd.concat(parts)
    assert frame.groupby('gene').donor.nunique().min()>=2
    return frame.reset_index().sort_values(['gene','donor','cell','tid']).reset_index(drop=True)
def score(split,z,fit):
    ix=z.groupby(['gene','donor','cell'],sort=False).ngroup().to_numpy()
    idx=np.r_[0,np.flatnonzero(np.diff(ix))+1]
    obs=z.iloc[idx][['gene','donor','cell']].copy()
    group=lambda a:np.bincount(ix,weights=a)
    g=obs.groupby(['gene','donor']).cell.transform('size')
    w=(1/(g*obs.groupby('gene').donor.transform('nunique')*obs.gene.nunique())).to_numpy()
    assert np.isclose(w.sum(),1)
    y=z.C.values/group(z.C)[ix]
    counts=z['T'].values+.5
    h=z.hits.to_numpy()
    flag=h>0
    multi=h>=2
    geometry=[flag,flag*z.same_stop,flag*np.log1p(z.dist.clip(lower=0)),flag*np.log1p(z.nearest),flag*(z.cds<200),flag*(z.nearest<100)]
    specs={'unchanged':[],'binary':[flag],'per_junction':[h],'curve':[h==1,h==2,h==3,(h>=4)&(h<=5),(h>=6)&(h<=9),h>=10],'two_step':[flag,multi],'geometry_without_multi':geometry,'geometry':[flag,multi]+geometry[1:]}
    stats=get('mechanism_performance').query("variant=='primary'").set_index(['split','model'])
    for name,columns in specs.items():
        a=np.array(columns,dtype=float).T if columns else np.zeros((len(z),0))
        def evaluate(beta,loss=True):
            f=counts*np.exp(np.einsum('ij,j->i',a,beta))
            prob=f/group(f)[ix]
            if not loss:return group(np.abs(y-prob))/2
            return -np.sum(w[ix]*y*np.log(prob)),np.einsum('ij,i->j',a,w[ix]*(prob-y))
        if split=='train':
            if columns:
                res=minimize(evaluate,np.zeros(a.shape[1]),method='BFGS',jac=True,options={'gtol':1e-7})
                assert max(abs(res.jac))<1e-5
                fit[name]=res.x
            else:fit[name]=np.array([])
        ref=stats.loc[split+'_extended',name]
        tv=evaluate(fit[name],False)
        assert np.isclose(np.sum(w*tv),ref.mean_tv,atol=2e-7,rtol=0),(split,name,np.sum(w*tv),ref.mean_tv)
        assert (len(obs),z.tid.nunique(),z.gene.nunique())==(ref.samples,ref.paths,ref.genes)
        per=obs.assign(tv=tv).groupby(['gene','donor']).tv.mean().groupby('gene').mean()
        reported=get(split+'_extended_genes').set_index('gene')['tv_'+name].reindex(per.index)
        assert np.allclose(per,reported,rtol=0,atol=2e-6),(split,name,abs(per-reported).max())
    print(split,'verified seven models in',z.gene.nunique(),'genes')
def main():
    v=get('verified_paths').set_index('tid')
    lookup=get('Boehm_S3_DPH5').set_index('transcript_id')
    forms=get('locus_forms').query("panel=='hct' and gene=='DPH5'").set_index('form')
    pair=lookup.loc[forms.loc[['c','d'],'tid']]
    assert pair.DTE_cluster.tolist()==['expressed','up 1:early']
    assert pair.NMD_tx_status.tolist()==['NMD','NMD']
    assert pair.ORFquant_ORF_id_tr.nunique()==1 and pair.ORFquant_ORF_id_tr.iloc[0]=='NMDRHT00006444_162_563'
    fit={};sets={}
    for panel in ['lung','hct']:
        t=v[v.panel==panel]
        x=get(panel+'_screen_counts').set_index('tid')
        population(panel,x,t)
        for split in (['train','LAE'] if panel=='lung' else ['hct_new']):
            f=frame(panel,split,x,t)
            sets[split]=set(f.gid)
            score(split,f,fit)
    assert not sets['train']&(sets['LAE']|sets['hct_new'])
    assert len(sets['LAE']|sets['hct_new'])==4514
    assert np.isclose(-fit['two_step'][1]/np.log(2),1.904,atol=.001)
    print('Verified all held-out gene errors and the two-step prediction.')
if __name__=='__main__':main()
