from system_inputs import *
def annotate(panel):
 v=read(panel+'_stop_pairs.tsv.gz')
 v=v[v.groupby(['tid1','tid2']).donor.transform('nunique')>=2].copy()
 ids=set(v.tid1)|set(v.tid2)
 links={tid:chain(ex)for _,tid,ex in models(d/'nmd_isocall_4ct.gtf.gz' if panel=='lung' else p/'atlas.gtf.gz') if tid in ids}
 def classify(x,y):
    if set(x)<set(y):return 'nested'
    for k in range(len(y)-1):
        if y[:k]+((y[k][0],y[k+1][1]),)+y[k+2:]==x:return 'cassette'
    return 'other'
 v['kind']=[classify(links[a],links[b])for a,b in zip(v.tid1,v.tid2)]
 v['key']=[str((links[a],links[b]))for a,b in zip(v.tid1,v.tid2)]
 v['panel']=panel
 return v
if __name__=='__main__':
 v=pd.concat([annotate(s)for s in ('lung','hct')])
 rows=[]
 for scope in ['all','same_last_prefix','tight']:
    for (s,k),u in v[v[scope]].groupby(['panel','kind']):
        g=u.groupby(['gene','tid1','tid2','donor']).log2.mean().groupby(['gene','tid1','tid2']).mean().groupby('gene').median()
        rows.append([scope,s,k,len(g),(g>0).sum(),g.median()])
 r=pd.DataFrame(rows,columns='scope panel structure genes positive log2'.split());print(r.round(3));write(r,'structure.tsv')
 groups=['gene','stop','key','kind','dist1','dist2','nearest2']
 a=v.groupby(groups+['panel','tid1','tid2','donor'])[['log2','delta']].mean().groupby(groups+['panel','tid1','tid2']).mean().reset_index()
 a=a.merge(a,on=groups,suffixes=['_lung','_hct']).query('panel_lung=="lung" and panel_hct=="hct"')
 print(a[['gene','kind','dist1','dist2','nearest2','log2_lung','log2_hct']].round(3).to_string(index=False))
 write(a,'same_chain.tsv')
 b=v.merge(a[groups].drop_duplicates(),on=groups)
 write(b,'same_chain_counts.tsv')

