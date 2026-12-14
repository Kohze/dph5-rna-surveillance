from response_model import *
def splitmodel(obj):
 f=obj.f
 f['multi']=1.*(f.hits>=2)
 f['far']=np.log1p(obj.w.dist.clip(lower=0))*obj.w.risk
 f['UTR3']=obj.w.risk*obj.w.same_stop
 f['pre50']=obj.w.risk*(obj.w.nearest<100)
 f['early']=obj.w.risk*(obj.w.cds<200)
 f['second_plus']=np.maximum(f.hits-2,0)
 f['first_mane']=obj.w.risk*obj.w.same_stop
 f['multi_mane']=f.multi*obj.w.same_stop
 f['first_non']=obj.w.risk*(~obj.w.same_stop)
 f['multi_non']=f.multi*(~obj.w.same_stop)
 f['bp']=np.minimum(4,np.log1p(np.clip(obj.w.dist,0,None)/100))
 models.update({'two_step':['risk','multi'],'decay_distance':['risk','bp'],'stop_identity':['risk','UTR3'],'stop_interaction':['first_mane','first_non','multi_mane','multi_non'],'two_slope':['risk','multi','second_plus'],'geometry':['risk','multi','UTR3','far','near','early','pre50'],'geometry_without_multi':['risk','UTR3','far','near','early','pre50']})
 return obj
def fits_from_file():
 co=read('mechanism_coefficients.tsv');co=co[co.variant=='primary']
 return {m:co[co.model==m].set_index('variable').beta.reindex(cols).values for m,cols in models.items()}
def run():
 rr=[];coef=[];extra=[]
 for variant,off,depth in [('primary',.5,20),('low_offset',.05,20),('deep',.5,100)]:
    train=splitmodel(Distribution(panel_rows('lung','train',depth),off))
    fit=train.fit()
    for key in fit:
        for var,c in zip(models[key],fit[key]):coef.append([variant,key,var,c,np.exp(c)])
    for tag in ['train','LAE','hct_new']:
        panel='lung'if tag!='hct_new'else'hct'
        obs=train if tag=='train'else splitmodel(Distribution(panel_rows(panel,tag,depth),off))
        ans=obs.evaluate(fit,tag+'_extended',variant=='primary');ans['variant']=variant;rr.append(ans)
        if variant!='primary':continue
        for direction in ['forward','reverse']:
            u=obs.w.copy()
            if direction=='reverse':u[['C','T']]=u[['T','C']].values
            obj=splitmodel(Distribution(u,off))
            for key in ['unchanged','binary','per_junction','curve','two_step','geometry']:
                ll,tv,prob=obj.loss(fit[key]*(1 if direction=='forward'else -1),obj.f[models[key]].values,True)
                f=obj.samples.copy();f['tv']=tv;f['loss']=ll
                for cell,b in f.groupby('cell'):
                    extra.append([tag,cell,direction,key,len(b),b.tv.mean(),b.loss.mean()])
 write(pd.DataFrame(coef,columns='variant model variable beta weight'.split()),'mechanism_coefficients.tsv')
 write(pd.concat(rr),'mechanism_performance.tsv')
 write(pd.DataFrame(extra,columns='tag cell direction model samples mean_tv loss'.split()),'reverse_transfer.tsv')
if __name__=='__main__':run()
