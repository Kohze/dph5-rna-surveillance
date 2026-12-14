from effect import *
from response_model import raw
def run():
 gene='DPH5';r=read('shared_balanced.tsv').query('gene=="DPH5"').iloc[0]
 chains=[tuple(tuple(map(int,u.split(':')))for u in part.split(','))for part in r.chains.split(';')]
 keys=[set(chain[3:])for chain in chains];meta=[];obs=[]
 for panel,file in [('lung',d/'nmd_isocall_4ct.gtf.gz'),('hct',p/'atlas.gtf.gz')]:
    rows=[]
    for line in igzip.IGzipFile(file):
        if b'\texon\t' not in line or b'gene_name "DPH5"' not in line:continue
        sq,_,_,i,j,_,strand,_,desc=line.split(b'\t',8)
        tid=desc.split(b'transcript_id "')[1].split(b'"')[0].decode()
        assert sq==b'chr1'and strand==b'-'
        rows.append((tid,-int(j),-int(i)))
    models=defaultdict(list)
    for tid,i,j in rows:models[tid].append((i,j))
    q=raw(panel);x=pd.read_pickle(stage/(panel+'_panel.pkl')).set_index('tid')
    ix=[]
    for tid,ex in models.items():
        edges=chain(sorted(ex));es=set(edges)
        hit=[k for k,t in enumerate(keys)if t<=es]
        k=hit[0] if len(hit)==1 else -1
        exact=k>=0 and edges==chains[k]
        ok=tid in x.index
        stop=x.loc[tid,'stop']if ok else np.nan
        count=q.loc[tid].sum() if tid in q.index else np.nan
        ix.append([panel,tid,','.join(f'{a}:{b}'for a,b in edges),'abcd'[k]if k>=0 else '-',exact,ok,stop,count])
    g=pd.DataFrame(ix,columns='panel tid junctions form exact verified stop total'.split());meta.append(g)
    print(g.groupby(['form','verified']).total.agg(['size','sum']),len(g))
    for group,z in [('local',g),('verified',g[g.verified]),('matched',g[g.exact])]:
        z=z[z.form!='-']
        for cell,donor,cn,tn in cohort(panel):
            for time,cols in enumerate((cn,tn)):
                v=q.loc[z.tid,cols].sum(axis=1).groupby(z.set_index('tid').form).sum()
                obs.append([panel,donor,cell,'pooled',time,group,*v.reindex(C).values])
 v=pd.DataFrame(obs,columns='panel donor cell lib time group a b c d'.split())
 put(pd.concat(meta),'annotated_paths.tsv');put(v,'expanded_counts.tsv')
 ref=read('locus_counts.tsv').query('gene=="DPH5" and lib=="pooled"')
 by=['panel','donor','cell','time']
 assert np.allclose(v[v.group=='matched'].set_index(by).sort_index()[C],ref.set_index(by).sort_index()[C])
 res=[]
 for (group,panel),u in v.groupby(['group','panel']):
    df=table(u,'expanded_'+group+'_'+panel)
    row=pooled(df)
    res.append([group,panel,len(row),*(row[k].mean()for k in ['L_0.5','early_base','early_inhib','late_base','late_inhib','p_diff']),row['L_0.5'].min()])
 s=pd.DataFrame(res,columns='selection panel n shift early_base early_inhib late_base late_inhib change_difference min_donor'.split())
 print(s.round(4).to_string(index=False));put(s,'expanded_summary.tsv')
if __name__=='__main__':run()
