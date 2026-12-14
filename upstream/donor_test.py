from chains import *
def main():
 t=load('lung_tested_samples.tsv');q=load('lung_directional.tsv').set_index('quartet')
 s=t.groupby(['quartet','donor'])[['adj_direction','adj_weak','direction','weak']].mean().reset_index()
 donors=sorted(s.donor.unique());assert len(donors)==7
 assert np.allclose(q.adj_weak,s.groupby('quartet').adj_weak.mean().reindex(q.index),atol=1e-6)
 perms=np.array(list(it.product([-1,1],repeat=7)))
 rows=[];dist=pd.DataFrame(perms,columns=donors)
 for m in ['adj_direction','adj_weak','direction','weak']:
    x=s.pivot(index='quartet',columns='donor',values=m).reindex(index=q.index,columns=donors)
    z=pd.DataFrame(x.fillna(0).values@perms.T/x.notna().sum(1).values[:,None],index=q.index)
    for name,f in [('all',q.n>=3),('all7',q.n==7),('verified',q.verified),('source_filter',q.filtered),('mane',q.mane_match),('gap3',q.gap>=3),('cassette',q.type=='EE')]:
        v=z[f].groupby(q.gene).median()
        if len(v)==0:continue
        obs=v.median().values
        assert np.isclose(obs[-1],q[f].groupby('gene')[m].median().median(),atol=1e-6)
        dist[m+'_'+name]=obs
        rows.append([m,name,len(v),len(z[f]),obs[-1],(np.abs(obs)>=np.abs(obs[-1])-1e-9).mean(),np.quantile(obs,[.975])[0]])
 save(dist,'donor_permutations.tsv')
 r=pd.DataFrame(rows,columns='metric subset genes sets observed two_sided upper_null'.split())
 save(r,'donor_tests.tsv')
 print(r[r.metric.str.startswith('adj_')].round(5).to_string(index=False))
if __name__=='__main__':main()
