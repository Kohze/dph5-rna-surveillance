from system_inputs import *
from scipy.optimize import minimize
def paths():
 t=read('verified_paths.tsv.gz')
 prior=excluded | set(load('hct_genes.tsv').gene) | set(load('lung_genes.tsv').gene)
 for src in ['lung','hct']:
    z=read(src+'_eight_paths.tsv.gz')
    prior.update(z[z.same_start&z.risk_known&(z.contrast!=0)].gene)
 t['prior']=t.gene.isin(prior)
 t['pilot']=t.gene.isin(excluded)
 t['auto']=pd.to_numeric(t.chrom.str[3:],errors='coerce')
 t['hct_seen']=t.gene.isin(t[t.panel=='hct'].gene)
 return t
def raw(panel):
 if panel=='lung':return pd.read_csv(d/'nmd_isocall_counts_4ct.csv',index_col=0)
 return pd.read_csv(p/'atlaslong.csv.gz',usecols=range(9),index_col=0)
def prepare():
 t=paths()
 for panel in ['lung','hct']:
    x=raw(panel);b=t[t.panel==panel].copy()
    assert b.tid.isin(x.index).all()
    for cell,donor,cn,tn in cohort(panel):
        b['C_'+cell+'_'+donor]=x[cn].sum(axis=1).reindex(b.tid).values
        b['T_'+cell+'_'+donor]=x[tn].sum(axis=1).reindex(b.tid).values
    b.to_pickle(stage/(panel+'_panel.pkl'))
def panel_rows(panel,split,depth=20,expr=False):
 t=pd.read_pickle(stage/(panel+'_panel.pkl'))
 t=t[~t.pilot].copy()
 if split=='train':t=t[(t.auto%2==1)&~t.prior&~t.hct_seen]
 if split=='LAE':t=t[(t.auto%2==0)&~t.prior]
 if split=='previous':t=t[t.prior]
 if split=='hct_new':t=t[~t.prior]
 if expr:t=t[t.expressed]
 # Do not combine duplicate symbols or mixed genomic loci.
 t=t[t.groupby('gene').gid.transform('nunique')==1]
 t=t[t.groupby('gene').risk.transform('nunique')==2]
 cols='gene chrom tid risk hits dist nearest same_stop leader cds utr nexon codon'.split()
 rows=[]
 for cell,donor,cn,tn in cohort(panel):
    if panel=='lung' and ((split=='train')==(cell=='LAE')):continue
    u=t[cols].copy()
    u['C']=t['C_'+cell+'_'+donor]
    u['T']=t['T_'+cell+'_'+donor]
    u=u[u.groupby('gene')[['C','T']].transform('sum').min(axis=1)>=depth]
    u['cell']=cell;u['donor']=donor
    rows.append(u)
 w=pd.concat(rows,ignore_index=True)
 w=w[w.groupby('gene').donor.transform('nunique')>=2]
 return w.sort_values(['gene','donor','cell','tid']).reset_index(drop=True)
def features(t,offset):
 h=t.hits.to_numpy();r=t.risk.to_numpy()
 f=pd.DataFrame({'risk':r,'hits':h,'extra':h-r,'one':1.*(h==1),'two':1.*(h==2),'three':1.*(h==3),'four5':1.*((h>=4)&(h<=5)),'six9':1.*((h>=6)&(h<=9)),'ten':1.*(h>=10),'logUTR':np.log1p(t.utr),'logCDS':np.log1p(t.cds),'log5':np.log1p(t.leader),'logExons':np.log1p(t.nexon),'logT':np.log(t['T']+offset),'same':1.*t.same_stop,'near':r*np.log1p(t.nearest),'last':r*np.log1p(t.dist.clip(lower=0)),'ua':1.*(t.codon=='TAA'),'ug':1.*(t.codon=='TGA')})
 return f
models={'unchanged':[],'binary':['risk'],'per_junction':['hits'],'first_plus_extra':['risk','extra'],'curve':['one','two','three','four5','six9','ten'],'abundance':['logT'],'architecture':['logUTR','logCDS','log5','logExons','logT'],'combined':['logUTR','logCDS','log5','logExons','logT','risk','extra','same','near','last','ua','ug']}
class Distribution:
 def __init__(self,w,offset=.5):
    self.w=w;self.offset=offset;self.f=features(w,offset)
    self.ix=w.groupby(['gene','donor','cell'],sort=False).ngroup().to_numpy()
    self.samples=w.drop_duplicates(['gene','donor','cell'])[['gene','donor','cell','chrom']].reset_index(drop=True)
    s=self.samples
    self.weight=(1/(s.groupby(['gene','donor']).cell.transform('size')*s.groupby('gene').donor.transform('nunique')*s.gene.nunique())).to_numpy()
    assert np.isclose(self.weight.sum(),1)
    self.c=w.C.to_numpy();self.t=w['T'].to_numpy()
    self.obs=self.c/self.sum(self.c)[self.ix];self.base=np.log(self.t+offset)
 def sum(self,y):return np.bincount(self.ix,weights=y)
 def loss(self,beta,des,score=False):
    a=self.base+np.einsum('ij,j->i',des,beta)
    first=np.r_[0,np.flatnonzero(np.diff(self.ix))+1]
    a-=np.maximum.reduceat(a,first)[self.ix]
    logp=a-np.log(self.sum(np.exp(a)))[self.ix]
    loss=self.sum(-logp*self.obs)
    if score:return loss,.5*self.sum(np.abs(self.obs-np.exp(logp))),np.exp(logp)
    return np.sum(loss*self.weight),np.einsum('ij,i->j',des,(np.exp(logp)-self.obs)*self.weight[self.ix])
 def fit(self):
    fits={}
    for name,cols in models.items():
        a=self.f[cols].values
        if not cols:fits[name]=np.array([]);continue
        r=minimize(self.loss,np.zeros(len(cols)),args=(a,),jac=True,method='BFGS',options={'gtol':1.e-7})
        assert r.success or np.abs(r.jac).max()<1.e-5,(name,r.message)
        fits[name]=r.x
    return fits
 def evaluate(self,fits,tag,saveit=False):
    v=self.samples.copy();v['num_paths']=self.sum(np.ones(len(self.ix)));v['control_total']=self.sum(self.c);v['inhibited_total']=self.sum(self.t)
    v['observed_risk_share']=self.sum(self.obs*self.w.risk)
    for name,cols in models.items():
        ll,tv,prob=self.loss(fits[name],self.f[cols].values,True)
        v['loss_'+name]=ll;v['tv_'+name]=tv;v['risk_'+name]=self.sum(prob*self.w.risk)
        assert np.allclose(self.sum(prob),1.)
    if saveit:write(v,tag+'_evaluations.tsv.gz')
    g=v.drop(columns=['chrom','cell']).groupby(['gene','donor']).mean().groupby('gene').mean()
    if saveit:write(g.reset_index(),tag+'_genes.tsv.gz')
    rows=[]
    for name in models:
        gain=g.loss_unchanged-g['loss_'+name]
        rows.append([tag,name,len(g),len(v),len(self.w.tid.unique()),gain.mean(),gain.median(),np.mean(gain>1e-10),g['tv_'+name].mean(),abs(g['risk_'+name]-g.observed_risk_share).mean()])
    return pd.DataFrame(rows,columns='split model genes samples paths mean_gain median_gain fraction_better mean_tv risk_mae'.split())
def run():
 prepare();rr=[];coef=[];test=[]
 for variant,off,depth,expr in [('primary',.5,20,False),('low_offset',.05,20,False),('deep',.5,100,False),('expressed',.5,20,True)]:
    train=Distribution(panel_rows('lung','train',depth,expr),off)
    fits=train.fit();tg=set(train.samples.gene)
    for key in fits:
        for var,c in zip(models[key],fits[key]):coef.append([variant,key,var,c,np.exp(c)])
    for tag in ['train','LAE','hct_new','previous']:
        panel='lung'if tag in ['train','LAE','previous']else'hct'
        obs=train if tag=='train'else Distribution(panel_rows(panel,tag,depth,expr),off)
        if tag!='train':assert tg.isdisjoint(set(obs.samples.gene))
        ans=obs.evaluate(fits,tag,variant=='primary');ans['variant']=variant;rr.append(ans)
        if variant=='primary':print(ans.round(4).to_string(index=False),flush=True)
    write(pd.DataFrame(coef,columns='variant model variable beta weight'.split()),'coefficients.tsv')
    write(pd.concat(rr),'performance.tsv')
if __name__=='__main__':run()
