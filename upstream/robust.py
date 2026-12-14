from estimate import *
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
def gene(q):
 cols=[c for c in ['direction','adj_direction','weak','adj_weak','aligned0','aligned1','abs0','abs1','null_weak','null_direction','depth_index'] if c in q]
 return q.groupby('gene')[cols].median()
def annotated(src):
 q=load(src+'_results.tsv.gz')
 q=q[q.eligible&q.distant&~q.heldout].copy()
 m=load(src+'_models.tsv.gz');v=load(src+'_verification.tsv.gz').set_index('model').reindex(m.index)
 ix=q[list('abcd')].values
 q['verified']=v.verified.eq(True).values[ix].all(1)
 q['mane_match']=((m.risk.values==v.mane_risk.values)&(m.risk.values>=0))[ix].all(1)
 q['endpoint']=(q.tss_span<=100)&(q.end_span<=100)
 q['depth_index']=np.log2(q.total)
 q['abs0']=(q.weak+0)
 ob=load(src+'_observations.tsv.gz');ob=ob[ob.quartet.isin(q.quartet)].copy()
 ob['abs0']=abs(ob.L0);ob['abs1']=abs(ob.L1)
 q=q.drop(columns='abs0').join(ob.groupby(['quartet','donor'])[['abs0','abs1']].mean().groupby('quartet').mean(),on='quartet')
 if src=='lung':q['null_direction']=np.sign(q.K)*q.null_delta
 return q,ob,m
def run():
 rng=np.random.default_rng(108)
 results=[];summ=[];donors=[]
 def describe(panel,tag,q,oriented=True):
    s=gene(q)
    if not len(s):return
    for v in s.columns:
        if v=='depth_index' or (not oriented and ('direction' in v or 'aligned' in v)):continue
        ar=s[v].values
        boot=np.median(rng.choice(ar,(3000,len(ar))),axis=1)
        results.append([panel,tag,len(q),len(s),v,(ar>0).sum(),np.median(ar),*np.quantile(boot,[.025,.975])])
 def alt(label,q,obs,offset=.5):
    u=obs[obs.quartet.isin(q.quartet)].copy()
    if not len(u):return
    c,t=[u[[k+n for k in 'abcd']].values for n in '01']
    l0=ratio(c,offset);l1=ratio(t,offset)
    u['direction']=np.sign(u.K)*(l1-l0);u['weak']=abs(l0)-abs(l1)
    if 'adjusted' in u:u['adj_direction']=u.adjusted*np.sign(u.K)
    for k in ['direction','weak']:
        aa=u.groupby(['quartet','donor'])[k].mean().groupby('quartet').agg(['mean','size'])
        z=q[q.quartet.isin(aa[aa['size']>=(3 if panel=='lung'else 2)].index)]
        vals=z.quartet.map(aa['mean']).groupby(z.gene).median()
        if len(vals):summ.append([panel,label,k,len(z),len(vals),(vals>0).sum(),vals.median()])
 for panel in ['lung','hct']:
    q,obs,m=annotated(panel)
    v=q[q.status=='directional'].copy()
    save(v,panel+'_directional.tsv')
    save(gene(v).reset_index(),panel+'_genes.tsv')
    for key,sub in [('primary',v),('same_endpoints',v[v.endpoint]),('verified',v[v.verified]),('MANE',v[v.mane_match]),('verified_ends',v[v.verified&v.endpoint]),('strict',v[v.verified&v.endpoint&v.filtered&v.mane_match]),('source_filter',v[v.filtered]),('one_per_gene',v.sort_values(['min_form','quartet'],ascending=[False,True]).drop_duplicates('gene')),('two_cassettes',v[v.type=='EE']),('gap3',v[v.gap>=3]),('three_at_risk',v[v.n_risk==3]),('two_at_risk',v[v.n_risk==2]),('one_at_risk',v[v.n_risk==1])]:
        describe(panel,key,sub)
    for key in ['protected','balanced','all_far','different_start']:
        c=q[(q.status==key)&~q.gene.isin(v.gene)].copy()
        describe(panel,key,c,False)
        if key in ['protected','balanced'] and len(c):
            # One set per gene, no shared genes. Select on depth only.
            def pick(g):return g.sort_values(['min_form','quartet'],ascending=[False,True]).drop_duplicates('gene').reset_index(drop=True)
            a,b=pick(v),pick(c)
            def features(x):
                return np.stack([np.log2(x.min_form),np.log2(x.total),np.log2(x.gap),np.log2(x.tss_span+5)*.25,np.log2(x.end_span+5)*.25],axis=1)
            cost=cdist(features(a),features(b),'cityblock')+2*(a.type.values[:,None]!=b.type.values[None,:])
            i,j=linear_sum_assignment(cost)
            p0=pd.DataFrame({'gene':a.gene.values[i],'control':b.gene.values[j],'case_id':a.quartet.values[i],'control_id':b.quartet.values[j],'cost':cost[i,j]})
            for k in ['weak','adj_weak','total','min_form','gap']:
                if k in a:p0[k]=a[k].values[i];p0[k+'_control']=b[k].values[j]
            save(p0,panel+'_vs_'+key+'.tsv')
    alt('offset_0.25',v,obs,.25);alt('offset_1',v,obs,1)
    alt('min_margin_10',v,obs[obs.margin>=10])
    alt('no_zeros',v,obs[(obs[[c+k for c in 'abcd' for k in '01']]>0).all(axis=1)],0)
    alt('depth_100',v,obs[obs.depth>=100])
    if panel=='lung':alt('conditional_informative',v,obs[obs.support>=5])
    obs=obs[obs.quartet.isin(v.quartet)].copy()
    obs['direction']=np.sign(obs.K)*obs.delta
    cols=['direction','weak']
    if panel=='lung':
        obs['adj_direction']=np.sign(obs.K)*obs.adjusted
        cols+=['adj_direction','adj_weak']
    for k in ['donor','cell']:
        for name,f in obs.groupby(k):
            av=f.groupby(['gene','quartet'])[cols].mean().groupby('gene').median()
            for col in cols:donors.append([panel,k,name,col,len(av),(av[col]>0).sum(),av[col].median()])
    save(obs,panel+'_tested_samples.tsv')
    print(panel,len(v),len(gene(v)),flush=True)
 a=pd.DataFrame(results,columns='panel selection sets genes metric positive median lower upper'.split())
 save(a,'summaries.tsv');save(pd.DataFrame(summ,columns='panel selection metric sets genes positive median'.split()),'sensitivity.tsv')
 save(pd.DataFrame(donors,columns='panel unit name metric genes positive median'.split()),'by_donor.tsv')
 print(a.query('selection=="primary" or (metric=="adj_weak" and panel=="lung")').round(3).to_string(index=False))
if __name__=='__main__':run()
