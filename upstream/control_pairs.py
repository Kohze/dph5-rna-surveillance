from system_inputs import *
def matched(panel):
 t=pd.read_pickle(stage/(panel+'_panel.pkl'))
 t=t[~t.pilot&t.hits.isin([1,2])].copy()
 t=t[t.groupby(['gid','gene','stop']).hits.transform('nunique')==2]
 stops=t.set_index('tid').stop.to_dict()
 extra=[]
 for key,tid,ex in models(d/'nmd_isocall_4ct.gtf.gz' if panel=='lung' else p/'atlas.gtf.gz'):
    if tid not in stops:continue
    links=chain(ex)
    extra.append((tid,links[-1],tuple(pair for pair in links if pair[0]<stops[tid])))
 t=t.merge(pd.DataFrame(extra,columns=['tid','last','prefix']),on='tid',validate='one_to_one')
 v=t[t.hits==1].merge(t[t.hits==2],on=['gene','gid','stop'],suffixes=['1','2'])
 v['same_last']=v.last1==v.last2
 v['same_prefix']=v.prefix1==v.prefix2
 v['same_ends']=((v.start1-v.start2).abs()<=50)&((v.end1-v.end2).abs()<=50)
 v['nearer_last']=v.dist2<=v.dist1
 v['nearer_first']=v.nearest2<=v.nearest1
 v['similar_last']=(v.dist2/v.dist1).between(.9,1.1)
 v['similar_first']=(v.nearest2/v.nearest1).between(.9,1.1)
 v['shorter_utr']=v.utr2<=v.utr1
 v['same_last_prefix']=v.same_last&v.same_prefix
 v['tight']=v.same_last_prefix&v.same_ends
 v['matched_length']=v.nearer_last&v.shorter_utr
 v['conservative']=v.shorter_utr&v.nearer_last&~v.nearer_first
 v['mane']=v.same_stop1
 v['nonmane']=~v.mane
 v['all']=True
 cases='all same_last same_prefix same_last_prefix tight nearer_last nearer_first similar_last similar_first shorter_utr matched_length conservative mane nonmane'.split()
 cols='gene gid tid1 tid2 stop dist1 dist2 nearest1 nearest2 utr1 utr2'.split()+cases
 allrows=[]
 for cell,donor,_,_ in cohort(panel):
    c='C_'+cell+'_'+donor;u='T_'+cell+'_'+donor
    b=v[cols].copy()
    b['cell']=cell;b['donor']=donor
    b['a']=v[c+'1'];b['b']=v[c+'2'];b['c']=v[u+'1'];b['d']=v[u+'2']
    b['margin']=np.minimum(b.a+b.c,b.b+b.d)
    b=b[(b.margin>=5)&(np.minimum(b.a+b.b,b.c+b.d)>=10)].copy()
    b['log2']=np.log2((b.d+.5)*(b.a+.5)/((b.b+.5)*(b.c+.5)))
    b['delta']=100*(b.d/(b.c+b.d)-b.b/(b.a+b.b))
    allrows.append(b)
 v=pd.concat(allrows)
 write(v,panel+'_stop_pairs.tsv.gz')
 rows=[];genes=[]
 for cutoff in [5,20]:
    for k in cases:
        b=v[v[k]&(v.margin>=cutoff)]
        g=b.groupby(['gene','tid1','tid2','donor'])[['log2','delta']].mean().groupby(['gene','tid1','tid2']).agg({'log2':['mean','size'],'delta':'mean'})
        g.columns=['log2','n','delta']
        g=g[g.n>=2].groupby('gene').median()
        if len(g):
            rows.append([panel,k,cutoff,len(g),(g.log2>0).sum(),g.log2.median(),g.delta.median()])
            g['panel']=panel;g['stratum']=k;g['margin']=cutoff;genes.append(g.reset_index())
 write(pd.concat(genes),panel+'_stop_genes.tsv')
 return pd.DataFrame(rows,columns='panel stratum cutoff genes positive log2 median_pp'.split())
if __name__=='__main__':
 v=pd.concat([matched(k) for k in ('lung','hct')])
 write(v,'stop_pair_summary.tsv')
 print(v[v.cutoff==5].round(3).to_string(index=False))

