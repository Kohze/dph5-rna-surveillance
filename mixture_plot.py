from plots import *
def mixture():
 f=fig(7.5,5.48)
 header(f,.01,.964,'a','Inclusion change by donor')
 header(f,.56,.964,'b','Contributions to the mean')
 dat=get('mixture_by_donor').query("panel=='lung' and selection=='matched'").set_index('donor').loc[['001V','027U','029T','010R','017Q','047N','066Q']]
 a=f.add_axes([.094,.532,.411,.337])
 grid(a,'x');a.axvline(0,color=ink,lw=.8);a.axhline(2.5,color=grey,lw=.75)
 for i,r in enumerate(dat.itertuples()):
    a.plot([r.psi*100,r.short_psi*100],[i,i],color='#AFBEC5',lw=1.2)
    a.scatter(r.short_psi*100,i,marker='D',color=gold,s=24,zorder=3)
    a.scatter(r.psi*100,i,color=blue,s=26,zorder=4)
 a.set(xlim=(-6,73),ylim=(6.55,-.55),xticks=[0,20,40,60],yticks=np.arange(7),yticklabels=dat.index)
 txt(f,.102,.902,'●  All four forms',8.4,blue,'bold')
 txt(f,.297,.902,'◆  Early stop',8.4,gold,'bold')
 a.set_xlabel('Change in inclusion (percentage points)',fontsize=8.2)
 a=f.add_axes([.63,.532,.345,.337])
 grid(a);a.axhline(0,color=ink,lw=.7)
 starts=0
 for i,(k,color) in enumerate(zip(['short_term','long_term','mix_term','psi'],[gold,teal,mut,blue])):
    if i==3:starts=0
    v=dat[k].mean()*100
    a.bar(i,v,bottom=starts,width=.69,color=color)
    starts+=v
    if i<3:a.plot([i+.345,i+.655],[starts]*2,ls='--',color=mut,lw=.8)
    a.text(i,starts+.55 if v>=0 else starts+v*-.5,f'{v:+.1f}'.replace('-','−'),ha='center',va='bottom' if v>=0 else 'center',color=color if v>=0 else 'white',weight='bold',size=8.2)
 a.set(ylim=(0,16.3),xticks=range(4),xticklabels=['Early\nstop','Later\nstop','Mix','Net'],yticks=[0,5,10,15])
 a.tick_params(axis='x',labelsize=8)
 a.set_ylabel('Percentage points',fontsize=8.3)
 header(f,.01,.368,'c','Difference between inclusion changes across transcript definitions')
 a=f.add_axes([.361,.088,.465,.215]);grid(a,'x')
 x=get('mixture_summary').query("metric=='contrast'").set_index('selection')
 n=get('mixture_sizes').query("panel=='lung'").set_index('selection')
 for i,(sel,label) in enumerate(zip(['matched','verified','local','two_sites'],['Shared intron chains','Coding checks passed','Local junction chain','Two variable sites'])):
    t=x.loc[sel]*100
    a.text(-.731,i,label,transform=a.get_yaxis_transform(),va='center',fontsize=8.45)
    a.text(-.055,i,str(n.loc[sel,'models']),transform=a.get_yaxis_transform(),ha='right',va='center',weight='bold',color=ink2)
    a.plot([t.lo,t.hi],[i,i],color=blue,lw=2.15)
    a.scatter(t['mean'],i,color=ink,s=33,zorder=3,ec='white',lw=.6)
    a.text(1.026,i,f"{t['mean']:.1f}  ({t.lo:.1f}–{t.hi:.1f})",transform=a.get_yaxis_transform(),va='center',fontsize=8.1)
 a.set(xlim=(0,70),xticks=[0,10,20,30,40,50,60,70],yticks=[],ylim=(3.45,-.5))
 a.set_xlabel('Difference in changes (percentage points)',fontsize=8.3)
 txt(f,.021,.325,'Selection',8,mut,'bold');txt(f,.337,.325,'Models',8,mut,'bold',ha='right');txt(f,.838,.325,'Mean (95% CI)',7.8,mut,'bold')
 save(f,'mixture')
if __name__=='__main__':mixture()
