from pathlib import Path
import numpy as np,pandas as pd,hashlib
from scipy.special import gammaln, logsumexp
from scipy.optimize import brentq
import itertools,re
root=Path(__file__).resolve().parent
data=root/'data'
def get(k):return pd.read_table(data/(k+'.tsv'))
def mass(c,t):
 s=np.array([1,-1,-1,1])
 lo=-min(c[1],c[2],t[0],t[3]);hi=min(c[0],c[3],t[1],t[2])
 k=np.arange(lo,hi+1,dtype=float);f=k[:,None]*s
 b=-(gammaln(c-f+1)+gammaln(t+f+1)).sum(1)
 def prob(x):
    logs=b+k*x*np.log(2)
    return np.exp(logs-logsumexp(logs))
 p=prob(0)
 return [lo,hi,p[k<=0].sum(),p[k>=0].sum(),min(1,2*min(p[k<=0].sum(),p[k>=0].sum())),brentq(lambda x:prob(x)[k>=0].sum()-.025,-70,70)if lo<0 else -np.inf,brentq(lambda x:prob(x)[k<=0].sum()-.025,-70,70)if hi>0 else np.inf]
def audit():
 z=get('locus_counts').query('gene=="DPH5" and eligible and lib=="pooled"').copy()
 s=np.array([1,-1,-1,1])
 z['L']=np.log2(z[list('abcd')]+.5).values@s
 assert np.allclose(z.L,z.logOR)
 assert np.allclose(z.exon_ab,z.b/(z.a+z.b))
 assert np.allclose(z.exon_cd,z.d/(z.c+z.d))
 assert (z[list('abcd')]>0).all().all() and len(z)==30
 lung=z[z.panel=='lung'].groupby(['donor','time'])[['exon_ab','exon_cd','L']].mean()
 v=lung.xs(1,level=1)-lung.xs(0,level=1)
 assert len(v)==7 and v.L.min()>2.61 and round(v.L.mean(),4)==3.9965
 assert np.allclose(lung.groupby(level=1).mean().values,[[.7911,.1610,-4.5635],[.8157,.7619,-.567]],atol=.0001)
 assert np.isclose((v.exon_cd-v.exon_ab).mean(),.5764,atol=.0001)
 assert (v.exon_cd-v.exon_ab).min()>.42
 print('lung',v.mean().to_dict())
 t=get('lung_balanced_genes')
 assert len(t)==24 and sum(t.aligned>0)==20 and sum(t.gain>0)==13
 assert len(get('donor_null'))==128 and (get('donor_null').absmax>=t.aligned.max()-1e-8).sum()==2
 x=get('read_calls')
 assert not x.duplicated(['run','spot','anchor']).any()
 reads=x[x.anchor==10]
 assert len(reads)==754 and reads.run.nunique()==10
 y=get('remap');assert len(y)==754 and (y.form==y.pair).all() and (y.form==y.local).sum()==702
 assert y[y.local.isna()].observed_introns.str.startswith('100990629:').sum()==48
 assert y[y.local.isna()].observed_introns.str.startswith('100990651:').sum()==4
 assert get('run_prefixes').eval('end-start+1').sum()==10_000_000
 assert get('hela_files').read_count.sum()==10_215_264
 z=get('phasing_plot')
 w=get('read_chain_check')
 x=x.merge(w,on=['run','spot','anchor','form'],validate='one_to_one')
 h=get('hela_phased')
 t=[]
 for v in z.itertuples():
    if v.panel=='HeLa':
        r=h[h.scope==('two_sites'if v.scope=='local'else'all')]
        r=r[r.condition.isin(['Scr_1','Scr_2','UPF1_KD'])]
        g=r.groupby([r.condition=='UPF1_KD','form']).size()
    else:
        r=x[(x.anchor==10)&x['sample'].str.startswith(v.panel+'_')]
        if v.scope!='local':r=r[r.all_junctions]
        g=r.groupby([r['sample'].str.split('_').str[1],'form']).size()
    a=g.unstack().reindex(columns=list('abcd')).fillna(0).to_numpy().astype(int)
    assert np.array_equal(a,[[v.a0,v.b0,v.c0,v.d0],[v.a1,v.b1,v.c1,v.d1]])
    assert np.isclose(np.diff(np.log2(a+.5)@s)[0],v.shift)
    t.append([v.panel,v.scope,v.shift,*mass(*a)])
 b=pd.DataFrame(t,columns='panel scope smoothed_change k_min k_max lower_tail upper_tail central_two_tail low high'.split())
 print(b.round(4).to_string(index=False))
 b.to_csv(data/'read_conditional.tsv',index=False,sep='\t',float_format='%.10g')
 a=get('translation_check')
 assert a.groupby('form').coding_sha256.nunique().max()==1
 assert a[a.form.isin(['c','d'])].coding_sha256.nunique()==1
 assert len(get('reference_audit'))==46
 assert len(set(re.findall(r'\\bibitem\{(.*?)\}',(root/'references.tex').read_text(encoding='utf8'))))==46

 # Reconstruct the intervals and check both renderings of the main result.
 v=lung.xs(1,level=1)-lung.xs(0,level=1)
 g=v.exon_cd-v.exon_ab
 groups=[g.loc[ids].to_numpy() for ids in [['001V','027U','029T'],['010R','017Q','047N','066Q']]]
 parts=[np.array(list(itertools.product(x,repeat=len(x)))).sum(axis=1) for x in groups]
 means=np.add.outer(*parts).ravel()/7
 assert len(means)==6912
 ci=np.quantile(means,[.025,.975])
 assert np.allclose(ci,get('donor_summary').set_index('metric').loc['p_diff',['lower','upper']].to_numpy(float))
 article=(root/'article.tex').read_text(encoding='utf8')
 assert article.count('%.1f--%.1f'%tuple(100*ci))==2
 assert article.count('%.1f'% (100*g.mean()))>=2
 # Match all ten individual library rows in the printed supplement.
 supplement=(root/'readtable.tex').read_text(encoding='utf8')
 raw=get('read_calls').query("anchor==10")
 for run,sub in raw.groupby("run"):
    counts=sub.form.value_counts().reindex(list("abcd"),fill_value=0).values
    row=next(l for l in supplement.splitlines() if run in l).split("&")
    assert np.array_equal(counts,list(map(int,row[3:7])))
    assert np.isclose(float(row[7].split('$')[1]),np.log2(counts+.5)@s,atol=.005)
 print('Verified both donor intervals and all ten supplementary rows.')


 # Independent reconstruction from the source matrices, for each library.
 src=get('source_locus').merge(get('annotated_paths'),on=['panel','tid'],validate='many_to_one')
 assert not src.duplicated(['panel','sample','tid']).any()
 assert len(src)==79*26+7*8 and src['count'].ge(0).all()
 keys=['panel','donor','cell','time']
 cols=list('abcd')
 t=src[src.exact].groupby(keys+['form'])['count'].sum().unstack()[cols]
 loc=get('locus_counts').query("gene=='DPH5'")
 assert t.eq(loc[loc.lib=='pooled'].set_index(keys)[cols].sort_index()).all().all()
 h=src[src.exact & src.panel.eq('hct')].copy()
 h['lib']=h['sample'].str[-1]
 ix=keys+['lib']
 per=h.groupby(ix+['form'])['count'].sum().unstack()[cols]
 assert per.eq(loc[(loc.lib!='pooled') & (loc.panel=='hct')].set_index(ix)[cols].sort_index()).all().all()
 tab=(np.log2(per+.5)@np.array([1,-1,-1,1])).unstack('time')
 bounds=(tab[1]-tab[0]).agg(['min','max'])
 assert list(bounds.round(2))==[2.76,3.8] and '$+2.76$ to $+3.80$' in article
 # Overall inclusion and changes in background-specific proportions.
 lung4=t.loc['lung']
 a=lung4.xs(0,level='time');b=lung4.xs(1,level='time')
 def psi(u):return (u.b+u.d)/u.sum(axis=1)
 def du(u):return u.d/(u.c+u.d)-u.b/(u.a+u.b)
 matched=get('mixture_by_cell').query("selection=='matched' and panel=='lung'").set_index(['donor','cell']).sort_index()
 assert np.allclose(psi(b)-psi(a),matched.psi)
 assert np.allclose(du(b)-du(a),matched.contrast)
 assert np.allclose(matched.psi,matched.mix_term+matched.short_term+matched.long_term)
 q=matched.groupby(level=0).mean(numeric_only=True)
 assert sum(q.psi<0)==3 and (q.mix_term<0).all()
 assert np.allclose(100*q[['psi','short_term','long_term','mix_term']].mean(),[4.9,11.6,1.9,-8.6],atol=.05)
 ok=(a.c+a.d>=20)&(b.c+b.d>=20)
 coverage=(du(b)-du(a))[ok].groupby(level=0).mean()
 assert ok.sum()==8 and len(coverage)==6 and round(100*coverage.mean(),1)==56.3
 sizes=get('mixture_sizes').query("panel=='lung'").set_index('selection')
 assert sizes.loc[['matched','verified','local','two_sites'],'models'].tolist()==[4,16,36,39]
 lungpaths=src[(src.panel=='lung') & (src.form!='-')]
 assert lungpaths[lungpaths.verified].tid.nunique()==16
 ex=get('leave_one_path')
 assert len(ex)==36 and (ex.contrast>0).all()
 assert ex.excluded.str.split('.').str[-1].tolist()[:3]==['novel2','novel4','novel7']
 assert (ex.contrast*100).round(1).tolist()[:3]==[3.0,13.9,44.5]
 assert (ex.loc[2,['baseline','treated']].values==[174,170]).all()
 assert '-101025683:-101021765' in lungpaths[lungpaths.tid==ex.excluded.iloc[2]].junctions.iloc[0]
 for row in get('locus_forms').query("gene=='DPH5' and form in ['c','d']").itertuples():
    last_exon=-100990631
    assert row.utr==row.dist+row.end-last_exon+1
 # Additional libraries and references.
 for run,sub in get('hela_phased').query("scope=='two_sites'").groupby('run'):
    f=sub.form.value_counts().reindex(cols,fill_value=0).to_numpy()
    r=next(l for l in article.splitlines() if ' & '+run+' &' in l).split('&')
    assert list(map(int,r[2:6]))==list(f) and r[6].strip().rstrip('\\')==f'{f[3]}/{f[2]+f[3]}'
 bib=re.findall(r'\\bibitem\{(.*?)\}',(root/'references.tex').read_text(encoding='utf8'))
 expanded=article.replace(r'\input{direct_results.tex}',(root/'direct_results.tex').read_text(encoding='utf-8-sig'))
 keys=[k for m in re.findall(r'\\cite\{(.*?)\}',expanded) for k in m.split(',')]
 assert list(dict.fromkeys(keys))==bib==get('reference_audit').key.tolist()
 print('Verified the source tables, coverage checks, exclusion results, six HeLa rows and citation order.')

 print('Key counts verified.')
if __name__=='__main__':audit()


