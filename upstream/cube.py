from system_inputs import *
def detect(src):
 q=load(src+'_sets.tsv.gz')
 # A cube has a common origin, three completed faces and an opposing vertex.
 edge=defaultdict(dict);by=defaultdict(dict)
 for x in q.itertuples():
    a,b,c,e=x.a,x.b,x.c,x.d
    u,v=x.upstream,x.downstream
    for s,k,t in [(a,u,c),(a,v,b),(b,u,e),(c,v,e)]:
        assert edge[s].get(k,t)==t
        edge[s][k]=t
    by[a][u,v]=(e,x.gap)
 outrows=[]
 for a,v in by.items():
    for (i,j),(cij,g1)in v.items():
        for (f,k),(cjk,g2) in v.items():
            if j!=f or (i,k)not in v:continue
            cik=v[i,k][0]
            ia,ja,ka=[edge[a][u]for u in (i,j,k)]
            last=edge[cij].get(k)
            if last is None or edge[cik].get(j)!=last or edge[cjk].get(i)!=last:continue
            ids=[a,ka,ja,cjk,ia,cik,cij,last]
            if len(set(ids))!=8:continue
            outrows.append([i,j,k,g1,g2,*ids])
 t=pd.DataFrame(outrows,columns='ev1 ev2 ev3 gap1 gap2 a b c d e f g h'.split())
 m=load(src+'_models.tsv.gz');x=load(src+'_counts.tsv.gz').iloc[:,1:].to_numpy()
 ids=t[list('abcdefgh')].values.astype(int)
 t['gene']=m.gene.values[ids[:,0]];t['risk_known']=(m.risk.values[ids]>=0).all(1)
 t['same_start']=np.ptp(m.atg.values[ids],axis=1)==0
 t['span5']=np.ptp(m.start.values[ids],axis=1)
 t['span3']=np.ptp(m.end.values[ids],axis=1)
 t['min_form']=x.sum(1)[ids].min(1)
 t['nrisk']=m.risk.values[ids].sum(1)
 t['all_pass']=m.filtered.values[ids].all(1)
 t['distant']=(t.gap1>0)&(t.gap2>0)
 t['contrast']=m.risk.values[ids]@np.array([1,-1,-1,1,-1,1,1,-1])
 t['pattern']=[''.join(map(str,v))for v in m.risk.values[ids]]
 print(src,len(t),t.gene.nunique())
 print(t[t.risk_known&t.same_start].groupby(['distant','nrisk']).gene.agg(['size','nunique']))
 write(t,src+'_eight_paths.tsv.gz')
if __name__=='__main__':
 for panel in ['hct','lung']:detect(panel)
