from chains import *
from scipy.stats import hypergeom
from scipy.special import softmax
def control():
 l=load('lung_directional.tsv');a=load('hct_directional.tsv')
 keys=['gene','gid','chrom','strand','upstream','downstream','K']
 panels={}
 for src,q in [('lung',l),('hct',a)]:
    m=load(src+'_models.tsv.gz');ix=q[list('abcd')].values
    q['chains']=['|'.join(t)for t in m.chain.values[ix]]
    q['models']=['|'.join(t)for t in m.tid.values[ix]]
    q['signature']=[''.join(map(str,t))for t in m.risk.values[ix]]
    for i,k in enumerate('abcd'):
        q['start_'+k]=m.start.values[ix[:,i]]
        q['end_'+k]=m.end.values[ix[:,i]]
    panels[src]=q
 pair=l.merge(a,on=keys,suffixes=['_lung','_hct'])
 pair['same_chain']=pair.chains_lung==pair.chains_hct
 pair['same_signature']=pair.signature_lung==pair.signature_hct
 pair['max_end_delta']=pd.concat([abs(pair[f'{u}_{k}_lung']-pair[f'{u}_{k}_hct'])for u in ['start','end'] for k in 'abcd'],axis=1).max(axis=1)
 save(pair,'shared_events.tsv')
 print(pair[['gene','same_chain','same_signature','max_end_delta','weak_lung','adj_weak','weak_hct']].round(2).to_string(index=False))
 # Reference recomputation from unnormalised assignments and sample manifest
 md=pd.read_csv(d/'pheno_4ct.csv')
 mat=pd.read_csv(d/'nmd_isocall_counts_4ct.csv',index_col=0)
 x=load('lung_tested_samples.tsv')
 from math import log2
 verify=[];ret=[]
 for r in x.itertuples():
    c=[r.a0,r.b0,r.c0,r.d0];t=[r.a1,r.b1,r.c1,r.d1]
    def lod(v):
        a,b,c,d=np.array(v)+.5
        return np.log2(a*d/(b*c))
    assert abs(lod(c)-r.L0)<1e-6 and abs(lod(t)-r.L1)<1e-6
    # Independent hypergeometric product at every possible control a given pooled a.
    lox=max(0,c[0]-c[3],c[0]-t[1],c[0]-t[2])
    hix=min(c[0]+c[1],c[0]+c[2],c[0]+t[0],c[0]+t[3])
    v=np.arange(lox,hix+1);u=c[0]+t[0]-v
    def weights(v,a):return hypergeom.logpmf(v,sum(a),a[0]+a[2],a[0]+a[1])
    prob=softmax(weights(v,c)+weights(u,t))
    def odds(a,v):
        return np.log2(((v+.5)*(v-a[0]+a[3]+.5))/((a[0]+a[1]-v+.5)*(a[0]+a[2]-v+.5)))
    wc,wt=odds(c,v),odds(t,u)
    assert np.isclose(prob@(abs(wc)-abs(wt)),r.null_weak,atol=1e-6)
    assert np.isclose(prob@(wt-wc),r.null_delta,atol=1e-6)
    assert len(v)==r.support
    verify.append([r.quartet,r.donor,r.cell,r.support])
 print('conditional checks',len(verify))
 assert l.models.str.contains(',').sum()==0
 for z in l.itertuples():
    ids=z.models.split('|')
    u=mat.loc[ids]
    for (cell,donor),samples in md.groupby(['cell_type','donor']):
        g=samples.set_index('treatment').sample_name
        c=u[g.DMSO].values;t=u[g.Smg1i].values
        def ok(v):
            a,b,c,d=v;return sum(v)>=20 and min(a+b,c+d,a+c,b+d)>=2
        eligible=ok(c)and ok(t)
        ret.append([z.gene,z.quartet,cell,donor,eligible,*c,*t,lod(c),lod(t),abs(lod(c))-abs(lod(t)),np.sign(z.K)*(lod(t)-lod(c))])
 raw=pd.DataFrame(ret,columns='gene quartet cell donor included a0 b0 c0 d0 a1 b1 c1 d1 L0 L1 weak direction'.split())
 assert np.allclose(raw[raw.included].sort_values(['quartet','cell','donor'])[['L0','L1']].values,x.sort_values(['quartet','cell','donor'])[['L0','L1']].values,atol=1e-6)
 save(raw,'all_primary_samples.tsv.gz')
 print('all 13 including zeros',raw.groupby(['gene','quartet','donor'])[['weak','direction']].mean().groupby(['gene','quartet']).mean().groupby('gene').median().agg(['median',lambda v:(v>0).sum()]))
 for key in ['KHDC4','SH2D3A']:
    v=raw[raw.gene==key];print(key,v.groupby('included').weak.agg(['size','min','max']))
 for k in ['protected','balanced']:
    z=load('lung_vs_'+k+'.tsv')
    print(k,z[['weak','weak_control','adj_weak','adj_weak_control','total','total_control','min_form','min_form_control']].median().round(3).to_dict(),(z.adj_weak>z.adj_weak_control).sum(),np.median(z.adj_weak-z.adj_weak_control))
if __name__=='__main__':control()
