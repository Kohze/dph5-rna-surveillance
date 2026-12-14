"""Independent count reconstruction, sensitivity to path definition, and symmetric decomposition."""
from pathlib import Path
import numpy as np,pandas as pd,itertools
root=Path(__file__).resolve().parent/'data'
def get(k):return pd.read_table(root/(k+'.tsv'))
def write(a,k):a.to_csv(root/(k+'.tsv'),sep='\t',index=False,float_format='%.11g')
def run():
 x=get('source_locus').merge(get('annotated_paths'),on=['panel','tid'],validate='many_to_one')
 ix=['panel','donor','cell','time']
 assert x.groupby(['panel','tid']).apply(lambda r:r['count'].sum()==r.total.iloc[0]).all()
 def flag(s):
    es=set(str(s).split(','))
    p=['-101013710:-101001587','-101013710:-101001544']
    z=['-100995110:-100990631','-100995110:-100992740']
    first=[i for i in range(2) if p[i] in es]
    second=[i for i in range(2) if z[i] in es]
    t=second[0] if len(second)==1 else -1
    if len(first)!=1 or t<0:return '-', '-',t
    f='abcd'[first[0]*2+t]
    ok='-101001467:-100995149' in es and (t==0 or '-100992637:-100990631' in es)
    return f,f if ok else '-',t
 x[['two','chain','entry']]=x.junctions.map(flag).tolist()
 assert x.chain.eq(x.form).all()
 # The single-junction readout uses all annotated paths with either diagnostic junction from the common donor.
 m=x[x.entry>=0].groupby(ix+['entry'])['count'].sum().unstack()
 entry=(m[1]/m.sum(axis=1)).rename('psi')
 write(m.rename(columns={0:'skip',1:'include'}).assign(psi=entry).reset_index(),'entry_counts')
 source=get('expanded_counts')
 tables=[];sizes=[]
 for group,mask in [('matched',x.exact),('verified',x.verified & x.chain.ne('-')),('local',x.chain.ne('-')),('two_sites',x.two.ne('-'))]:
    y=x[mask]
    t=y.groupby(ix+['two'])['count'].sum().unstack().reindex(columns=list('abcd'))
    if group!='two_sites':assert t.eq(source[source.group==group].set_index(ix)[list('abcd')].sort_index()).all().all()
    for panel,p in y.groupby('panel'):
        sizes.append([group,panel,p.tid.nunique(),int(p['count'].sum())])
    w=t.assign(short=(t.c+t.d)/t.sum(axis=1),long_psi=t.b/(t.a+t.b),short_psi=t.d/(t.c+t.d),psi=(t.b+t.d)/t.sum(axis=1),entry=entry)
    r=w.xs(0,level=3);s=w.xs(1,level=3)
    v=s-r;u=(r+s)/2
    v['contrast']=v.short_psi-v.long_psi
    v['long_term']=v.long_psi*(1-u.short)
    v['short_term']=v.short_psi*u.short
    v['mix_term']=v.short*(u.short_psi-u.long_psi)
    v['dL']=np.log2((s[list('abcd')]+.5)/(r[list('abcd')]+.5))@np.array([1,-1,-1,1])
    assert np.allclose(v.psi,v.long_term+v.short_term+v.mix_term)
    tables.append(pd.concat([r.add_suffix('_0'),s.add_suffix('_1'),v.drop(columns=list('abcd'))],axis=1).reset_index().assign(selection=group))
 z=pd.concat(tables)
 write(z,'mixture_by_cell')
 core=z.query("selection=='matched' and panel=='lung'")
 depth=np.minimum(core.c_0+core.d_0,core.c_1+core.d_1)
 grid=[]
 for cutoff in [0,10,20,30,50]:
    keep=core[depth>=cutoff]
    per=keep.groupby('donor').contrast.mean()
    grid.append([cutoff,len(keep),len(per),per.mean(),keep.contrast.min()])
 write(pd.DataFrame(grid,columns='minimum_count comparisons donors contrast min_cell'.split()),'coverage_check')
 g=z.groupby(['selection','panel','donor']).mean(numeric_only=True).reset_index()
 write(g,'mixture_by_donor')
 sizes=pd.DataFrame(sizes,columns=['selection','panel','models','assignments'])
 write(sizes,'mixture_sizes')
 results=[]
 for name,t in g[g.panel=='lung'].groupby('selection'):
    t=t.set_index('donor')
    for metric in ['psi','short','entry','long_psi','short_psi','contrast','long_term','short_term','mix_term','dL']:
        v=t[metric]
        groups=[v.loc[ls] for ls in [['001V','027U','029T'],['010R','017Q','047N','066Q']]]
        a,b=[np.array(list(itertools.product(y,repeat=len(y)))).sum(axis=1) for y in groups]
        lo,hi=np.quantile(np.add.outer(a,b)/7,[.025,.975])
        results.append([name,metric,v.mean(),lo,hi,v.min(),v.max(),sum(v>0)])
 out=pd.DataFrame(results,columns='selection metric mean lo hi minimum maximum positive'.split())
 write(out,'mixture_summary')
 subset=x[(x.panel=='lung') & (x.chain!='-')]
 exclusions=[]
 for tid,r in subset.groupby('tid'):
    remain=subset[subset.tid!=tid].groupby(['donor','cell','time','chain'])['count'].sum().unstack()
    effect=remain.d/(remain.c+remain.d)-remain.b/(remain.a+remain.b)
    est=(effect.xs(1,level=2)-effect.xs(0,level=2)).groupby(level=0).mean().mean()
    exclusions.append([tid,r.chain.iloc[0],r.verified.iloc[0],*r.groupby('time')['count'].sum(),est,est-out.query("selection=='local' and metric=='contrast'")['mean'].iloc[0]])
 loo=pd.DataFrame(exclusions,columns='excluded form verified baseline treated contrast difference'.split())
 write(loo.sort_values('difference',key=abs,ascending=False),'leave_one_path')
 print(sizes.to_string(index=False))
 print(out[(out.selection=='matched')|out.metric.isin(['psi','contrast','dL'])].round(5).to_string(index=False))
 print(g[g.selection=='matched'].groupby('panel')[['entry_0','entry_1','short_0','short_1','psi_0','psi_1']].mean())
 print(g[g.selection=='matched'][['donor','psi','entry','short_term','mix_term','long_term']].round(5))
if __name__=='__main__':run()
