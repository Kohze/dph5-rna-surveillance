from system_inputs import *
def run():
 rows=[]
 for s in ['lung','hct']:
    a=load(s+'_vs_balanced.tsv')
    x=pd.read_pickle(stage/(s+'_panel.pkl')).set_index('tid')
    q=load(s+'_results.tsv.gz').set_index('quartet').loc[a.control_id]
    m=load(s+'_models.tsv.gz').set_index('model')
    ids=m.tid.loc[q[list('abcd')].values.ravel()]
    scores=x.hits.reindex(ids).values.reshape(-1,4)
    a['valid']=np.isfinite(scores).all(axis=1)
    a['affected']=a.valid & (((scores>=2)@np.array([1,-1,-1,1]))!=0)
    write(a,s+'_control_recheck.tsv')
    for key,v in [('original',a),('remove_affected',a[~a.affected]),('verified_unaffected',a[a.valid&~a.affected])]:
        for metric in (['weak','adj_weak'] if s=='lung' else ['weak']):
            delta=v[metric]-v[metric+'_control']
            rows.append([s,key,metric,len(v),len(a[a.affected]),(delta>0).sum(),delta.median(),delta.mean()])
 s=pd.DataFrame(rows,columns='panel set metric pairs flagged higher median mean'.split())
 write(s,'control_recheck.tsv');print(s.round(3).to_string(index=False))
if __name__=='__main__':run()

