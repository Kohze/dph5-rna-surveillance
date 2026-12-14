from direct import *
import numpy as np,pandas as pd
def results():
 records=[];rows=[]
 for run,label in samples.items():
    folder=cache/run
    for start in range(1,1000001,250000):
        stop=start+249999
        log=json.loads((folder/f'count_{start}_{stop}.json').read_text())
        assert log['start']==start and log['end']==stop
        m=json.loads((folder/'header.json').read_text())
        rows.append(dict(**log,etag=m['etag'],url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'))
        records.extend(list(csv.reader((folder/f'hits_{start}_{stop}.csv').open())))
 pd.DataFrame(rows).to_csv(data/'run_prefixes.tsv',sep='\t',index=False)
 v=pd.DataFrame(records,columns='run sample spot length anchor form strand full gaps'.split())
 assert not v.duplicated(['run','spot','anchor']).any()
 v.to_csv(data/'read_calls.tsv',index=False,sep='\t')
 obs=[]
 for (run,label),anchor,mode in itertools.product(samples.items(),['8','10','14'],['local','complete']):
    w=v[(v.run==run)&(v.anchor==anchor)]
    if mode=='complete':w=w[w.full=='True']
    counts=w.form.value_counts().reindex(list('abcd'),fill_value=0)
    obs.append([run,label,*label.split('_'),int(anchor),mode,*counts])
 counts=pd.DataFrame(obs,columns='run label panel condition library anchor mode a b c d'.split())
 counts.to_csv(data/'read_counts.tsv',index=False,sep='\t')
 print(counts[(counts.anchor==10)&(counts['mode']=='local')].to_string(index=False))
 z=counts.groupby(['panel','anchor','mode','condition'])[list('abcd')].sum()
 z['L']=np.log2(z+.5).values@np.array([1,-1,-1,1])
 z['late']=z.b/(z.a+z.b);z['early']=z.d/(z.c+z.d)
 z.to_csv(data/'read_pools.tsv',sep='\t',float_format='%.10g')
 print(z.round(3).to_string())
if __name__=='__main__':results()
