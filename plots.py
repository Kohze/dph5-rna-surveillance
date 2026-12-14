from pathlib import Path
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,PathPatch,FancyArrowPatch
from matplotlib.path import Path as Curve
from matplotlib.ticker import NullLocator
root=Path(__file__).resolve().parent
figs=root/'figures';figs.mkdir(exist_ok=True)
def get(k):return pd.read_table(root/'data'/(k+'.tsv'))
ink='#122F42';ink2='#284E64';mut='#516676';blue='#285493';teal='#007567';gold='#AD4929';gold2='#EBA975';cream='#FDF2E9';ice='#E7F4F2';grey='#D2DDE2';lgrey='#ECF0F2';paper='#FFFFFF'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.7,'text.color':ink,'axes.labelcolor':ink,'xtick.color':mut,'ytick.color':mut,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':grey,'axes.linewidth':.65,'ytick.major.size':0,'xtick.major.size':0,'xtick.major.pad':4,'ytick.major.pad':4,'lines.solid_capstyle':'round'})
def fig(w,h):
 return plt.figure(figsize=(w,h),facecolor='white')
def save(f,name):
 if name in ['paths','screen','mixture']:
    y={'paths':.486,'screen':.562,'mixture':.405}[name]
    f.add_artist(mpl.lines.Line2D([.01,.985],[y,y],transform=f.transFigure,lw=.62,c=grey))
 f.savefig(figs/(name+'.pdf'),metadata={'Creator':'Matplotlib','CreationDate':None})
 f.savefig(figs/(name+'.svg'))
 f.savefig(figs/(name+'.png'),dpi=600)
 plt.close(f)
def txt(f,x,y,s,size=9,col=ink,weight='normal',**kw):
 f.text(x,y,s,fontsize=size,color=col,weight=weight,ha=kw.pop('ha','left'),va=kw.pop('va','center'),**kw)
def header(f,x,y,key,name):
 txt(f,x,y,key,12,ink,'bold');txt(f,x+.041,y,name,9.5,ink,'bold')
def grid(a,k='y'):
 a.set_axisbelow(True);a.grid(axis=k,lw=.6,c=lgrey)
def structure():
 f=fig(7.5,6.35)
 header(f,.01,.969,'a','The upstream acceptor determines where translation is predicted to end')
 a=f.add_axes([.008,.505,.982,.422]);a.set_xlim(0,100);a.set_ylim(-.3,4.9);a.axis('off')
 a.text(3,4.52,'RNA',size=8,ha='center',color=mut)
 for x,label in [(24,'Alternative acceptor'),(46,'40 nt'),(62,'104-nt cassette'),(81,'Last exon')]:
    a.text(x,4.52,label,size=8,ha='center',color=mut)
 a.text(95,4.52,'Count',size=8,ha='center',color=mut)
 a.axvline(90.5,ymin=.10,ymax=.95,color=grey,lw=.8)
 def exon(x1,x2,color,ec,fill=True):
    a.add_patch(Rectangle((x1,y-.14),x2-x1,.28,fc=color,ec=ec,lw=.8,zorder=3))
 def link(x,z):
    a.plot([x,(x+z)/2,z],[y,y+.35,y],c=mut,lw=.8)
 for i,(tag,stop,hit) in enumerate(zip('abcd',[80,82,30,30],[0,0,1,2])):
    y=3.82-i*.94-(.12 if i>1 else 0)
    early=i>=2;incl=i%2==1;col=gold if early else teal
    a.text(3,y,tag,ha='center',va='center',weight='bold',size=9.6,color=col)
    a.text(95,y,str(hit),size=10,ha='center',va='center',color=col,weight='bold')
    exon(6,11,ink2,ink2)
    link(11,25 if early else 19)
    if early:
        exon(25,stop,ink2,ink2);exon(stop,36,'white',ink2)
    else:
        exon(19,25,teal,teal);exon(25,36,ink2,ink2)
    link(36,43);exon(43,49,'white'if early else ink2,ink2)
    if incl:
        link(49,56);exon(56,68,cream if early else teal,gold if early else teal);link(68,75)
    else:link(49,75)
    if not early:exon(75,stop,ink2,ink2)
    exon(75 if early else stop,88,'white',ink2)
    a.plot([stop,stop],[y-.24,y+.24],color=gold,lw=2.2,zorder=5)
    for x,num in ([(36,42),(49,82)]+([(68,186)]if incl else [])if early else []):
        a.text(x,y-.22,'+'+str(num),size=7.6,va='top',ha='center',color=gold if num>=56 else mut,weight='bold' if num>=56 else 'normal')
 a.plot([19,19],[2.65,4.23],ls=':',lw=.8,color=teal);a.plot([25,25],[.5,2.38],ls=':',lw=.8,color=gold)
 a.text(21.9,2.45,'43 nt',size=7.4,ha='center',va='center',color=teal)
 a.plot([5,90],[2.335,2.335],lw=.5,color=grey,zorder=-2)
 for x,fc,ec,label in [(6,ink2,ink2,'Predicted coding RNA'),(39,'white',ink2,'After stop'),(76,teal,teal,'Variable segment')]:
    a.add_patch(Rectangle((x,-.21),3,.23,fc=fc,ec=ec,lw=.8))
    a.text(x+4,-.085,label,size=7.7,va='center')
 a.plot([59,59],[-.26,.07],c=gold,lw=2);a.text(61,-.085,'Stop codon',size=7.7,va='center')
 header(f,.01,.446,'b','Cassette inclusion in primary lung')
 header(f,.544,.446,'c','Shift in splice association')
 z=get('DPH5_effects');v=z[z.panel=='lung'].groupby('donor').mean(numeric_only=True)
 ax=f.add_axes([.087,.11,.375,.265]);grid(ax)
 for j,(k,col)in enumerate([('late',teal),('early',gold)]):
    x=np.arange(2)*.75+j*1.6
    m=v[[k+'_base',k+'_inhib']].values*100
    for i,coords in enumerate(m):
        ax.plot(x,coords,color=col,alpha=.45,lw=.8)
        ax.scatter(x,coords,s=14,facecolor='white',edgecolor=col,linewidth=.7,zorder=4)
    ax.plot(x,m.mean(0),color=col,lw=2.1,marker='D',ms=4,zorder=6)
    for h,(xx,yy) in enumerate(zip(x,m.mean(0))):
        ax.text(xx+(-.118 if not h else .118),yy,f'{yy:.1f}',va='center',ha='right'if not h else 'left',fontsize=8,color=col,weight='bold')
    ax.text(x.mean(),106,'Later stop'if j==0 else'Early stop',ha='center',weight='bold',color=col,size=8.4)
 ax.set(ylim=(0,100),xlim=(-.48,2.83),yticks=[0,25,50,75,100],ylabel='Exon inclusion (%)')
 ax.set_xticks([0,.75,1.6,2.35],['Veh.','SMG1i']*2,fontsize=8)
 ax=f.add_axes([.692,.11,.284,.28]);grid(ax,'x')
 labs=['001V','027U','029T','010R','017Q','047N','066Q']+['PacBio','ONT_dRNA'];allv=get('donor_differences').query('gene=="DPH5"').set_index('donor').loc[labs]
 ax.axvspan(-.15,5.25,ymin=0,ymax=.232,color='#F0F5F7',zorder=-2);ax.axvline(0,color=ink,lw=.75);pred=-get('mechanism_coefficients').query("variant=='primary' and model=='two_step' and variable=='multi'").beta.iloc[0]/np.log(2)
 ax.axvline(pred,ls=(0,(3,3)),color=gold,lw=1)
 ax.axhline(2.5,lw=.6,c=grey,zorder=-1)
 ax.text(pred,1.035,f'Model  +{pred:.2f}',va='bottom',ha='center',color=gold,weight='bold',size=7.8,transform=ax.get_xaxis_transform())
 for i,(_,r)in enumerate(allv.iterrows()):
    col=ink if i>=7 else blue
    ax.plot([0,r.logOR],[i,i],color=col,lw=1.1)
    ax.scatter(r.logOR,i,s=20,color=col,marker='D'if i>=7 else'o',zorder=4)
 ax.set_yticks(range(9),labels=labs[:7]+['PacBio','Direct RNA'],fontsize=8)
 ax.set(xlim=(-.15,5.25),ylim=(8.65,-.65),xticks=range(6))
 txt(f,.276,.025,'Paired donors and their mean',8,mut,ha='center')
 txt(f,.827,.025,'Change in log₂ odds ratio',8,mut,ha='center')
 save(f,'paths')
if __name__=='__main__':structure()

def screen():
 f=fig(7.5,6.45)
 header(f,.01,.965,'a','Fitted abundance weights')
 header(f,.514,.965,'b','Prediction error in new genes')
 a=f.add_axes([.087,.655,.36,.225]);grid(a)
 co=get('mechanism_coefficients');co=co[co.variant=='primary']
 w=np.r_[1,co[co.model=='curve'].weight.values];x=np.arange(7)
 a.axhline(.24173,color=mut,lw=1,ls=(0,(3,3)));a.plot(x,w,'o-',color=teal,lw=1.6,ms=5);a.set_yscale('log')
 a.set_yticks([.1,.2,.4,1],['0.1','0.2','0.4','1.0']);a.yaxis.set_minor_locator(NullLocator())
 a.set_xticks(x,['0','1','2','3','4–5','6–9','10+'],fontsize=8)
 a.set(xlim=(-.48,6.46),ylim=(.059,1.52))
 a.set_xlabel('Junctions ≥56 nt after stop',fontsize=8.5,labelpad=5)
 for j,y in enumerate(w):a.text(j+(.34 if j==1 else .21 if j==2 else 0),y*1.17,f'{y:.2f}',ha='center',color=teal,fontsize=7.6,weight='bold')
 a.text(6.34,.27,'Binary weight 0.24',color=mut,size=7.7,ha='right')
 a=f.add_axes([.716,.655,.261,.225]);grid(a,'x')
 m=['unchanged','per_junction','binary','curve','geometry_without_multi','geometry']
 labels=['Unchanged','Per junction','Binary','Count curve','Geometry','Geometry + step']
 df=get('mechanism_performance').query('variant=="primary"')
 for j,(nm,col,mark)in enumerate([('LAE_extended',teal,'o'),('hct_new_extended',gold,'D')]):
    pts=df[df.split==nm].set_index('model').loc[m].mean_tv*100
    a.scatter(pts,np.arange(6)+(j-.5)*.27,marker=mark,color=col,s=19,zorder=4)
    for i,val in enumerate(pts):
        a.text(val+(.99 if j==0 and i else -.99),i+(j-.5)*.30,f'{val:.2f}',va='center',ha='left'if j==0 and i else 'right',color=col,fontsize=7.6)
 a.set_yticks(range(6),labels,fontsize=7.8);a.set(xlim=(3.25,26),ylim=(5.5,-.5),xticks=[5,10,15,20,25])
 a.set_xlabel('Total variation (%)',fontsize=8.5,labelpad=5)
 txt(f,.70,.915,'●  Lung',8,teal,'bold');txt(f,.825,.915,'◆  HCT116',8,gold,'bold')
 header(f,.01,.518,'c','All 24 genes with a predicted shift despite zero binary contrast')
 q=get('lung_balanced_genes').sort_values('aligned',ascending=False).reset_index(drop=True)
 ax=f.add_axes([.116,.138,.76,.304]);grid(ax)
 ax.axhline(0,color=ink,lw=.85)
 pred=-co.query("model=='two_step' and variable=='multi'").beta.iloc[0]/np.log(2)
 vals=pd.read_table(root/'data'/'lung_balanced.tsv.gz').query("pattern=='new'").expected.abs()/np.log(2)
 assert len(vals)==29 and np.allclose(vals,pred)
 ax.axhline(pred,ls=(0,(3,3)),color=gold,lw=.95,zorder=1)
 ax.text(23.3,pred+.14,f'Two-step prediction  +{pred:.2f}',color=gold,size=7.9,weight='bold',ha='right',va='bottom')
 for gene in ['DPH5','VCPKMT']:
    k=q.index[q.gene==gene][0]
    ax.axvspan(k-.45,k+.45,color=ice,zorder=-3)
 for j,r in q.iterrows():
    color=teal if r.gain>0 else mut
    ax.plot([j,j],[0,r.aligned],color=color,lw=1.35)
    ax.scatter(j,r.aligned,s=25,ec=color,fc=color if r.gain>0 else 'white',zorder=4)
 ax.set_xticks(range(len(q)),q.gene,rotation=55,ha='right',rotation_mode='anchor',fontsize=8)
 ax.set(xlim=(-.7,23.7),ylim=(-2.2,4.2),yticks=[-2,-1,0,1,2,3,4],ylabel='Aligned change in log₂ odds ratio')
 ax.yaxis.label.set_size(8.4)
 for t in ax.get_xticklabels():
    if t.get_text()in ['DPH5','VCPKMT']:t.set_weight('bold');t.set_color(ink)
 txt(f,.317,.469,'●   Better conditional fit',8,teal,'bold')
 txt(f,.641,.469,'○   Worse conditional fit',8,mut,'bold')
 txt(f,.962,.377,'Predicted',7.4,mut,ha='right');txt(f,.962,.355,'direction',7.4,mut,ha='right')
 txt(f,.966,.188,'Opposite',7.4,mut,ha='right')
 save(f,'screen')
def allcells():
 f=fig(7.5,6.5)
 header(f,.005,.968,'a','Inclusion in each matched comparison')
 header(f,.62,.968,'b','Four-form counts')
 z=get('locus_counts').query('gene=="DPH5" and eligible and lib=="pooled"')
 rows=z[z.time==0].reset_index(drop=True).copy();rows['order']=rows.cell.map(dict(AT2=0,FB=1,MV=2,LAE=3,PacBio=4,ONT_dRNA=5));rows=rows.sort_values(['order','donor'])
 t=z[z.time==1].set_index(['cell','donor']).loc[list(zip(rows.cell,rows.donor))].reset_index()
 y=np.arange(15)+rows.order.values*.53;labels=['AT2','FB','MV','LAE','PacBio','Direct RNA']
 y[-2:]+=.5
 for j,(key,label,col)in enumerate([('exon_ab','Later stop',teal),('exon_cd','Early stop',gold)]):
    a=f.add_axes([.178+.212*j,.126,.184,.749])
    grid(a,'x')
    for k in range(6):
        w=y[rows.order.values==k]
        if k%2==0:a.axhspan(w.min()-.47,w.max()+.47,color='#F3F6F7',zorder=-3)
        if j==0:
            a.text(-.92,w.mean(),labels[k],va='center',transform=a.get_yaxis_transform(),size=7.7,weight='bold')
    x0=rows[key].values*100;x1=t[key].values*100
    for i in range(len(rows)):
        a.plot([x0[i],x1[i]],[y[i]-.10,y[i]+.10],color=col,lw=1.3)
    a.scatter(x0,y-.10,facecolor='white',s=24,ec=col,lw=1,zorder=4)
    a.scatter(x1,y+.10,facecolor=col,s=17,marker='D',ec=col,lw=.65,zorder=5)
    a.set(xlim=(-4,104),ylim=(y[-1]+.65,-.65),xticks=[0,50,100],xlabel='Inclusion (%)')
    if not j:a.set_yticks(y,list(rows.donor.iloc[:-2])+['',''],fontsize=7.9)
    else:a.set_yticks([])
    a.set_title(label,color=col,fontsize=8.6,weight='bold',pad=8)
 a=f.add_axes([.612,.126,.38,.749]);a.axis('off');a.set(xlim=(-.55,7.55),ylim=(y[-1]+.65,-.65))
 for i,q in enumerate(y):
    a.axhspan(q-.47,q+.47,color='#F0F5F6'if rows.order.values[i]%2==0 else 'white')
    for k,ct in enumerate([*rows.iloc[i][list('abcd')],*t.iloc[i][list('abcd')]]):
        a.text(k,q,str(int(ct)),va='center',ha='center',size=7.8,color=ink if k%4<2 else gold,weight='bold'if k%4==3 else 'normal')
 for i in range(8):
    a.text((i+.55)/8.10,1.02,'abcd'[i%4],transform=a.transAxes,ha='center',fontsize=8,weight='bold',color=mut)
 a.axvline(3.5,color=grey,lw=.8)
 txt(f,.706,.929,'Baseline',8.4,ink,'bold',ha='center')
 txt(f,.898,.929,'Inhibition',8.4,ink,'bold',ha='center')
 txt(f,.28,.022,'○   Baseline',8.3,ink,'bold');txt(f,.49,.022,'◆   Inhibition',8.3,ink,'bold')
 save(f,'allcells')
if __name__=='__main__':screen();allcells()


def rawfig():
 f=fig(7.5,4.52)
 header(f,.01,.95,'a','Cassette inclusion on individual reads')
 header(f,.59,.95,'b','Association change')
 v=get('all_phasing');h=get('hela_phased')
 r=[]
 for panel in ['HCT','H838','HeLa']:
    for scope in ['local','all_junctions']:
        if panel=='HeLa':
            x=h[h.scope==('two_sites'if scope=='local'else'all')].copy()
            x=x[x.condition.isin(['Scr_1','Scr_2','UPF1_KD'])]
            x=x.groupby([x.condition=='UPF1_KD','form']).size().unstack().reindex(columns=list('abcd')).fillna(0)
        else:
            x=v[(v.panel==panel)&(v.anchor==10)&(v.scope==scope)].sort_values('condition')
        a,b,c,d=x[list('abcd')].values.T
        L=np.log2((a+.5)*(d+.5)/((b+.5)*(c+.5)))
        r.append((panel,scope,b/(a+b),d/(c+d),L[1]-L[0],(a,b,c,d)))
 out=[]
 for p,s,l,e,shift,cts in r:
    out.append([p,s,*l,*e,shift,*cts[0],*cts[1],*cts[2],*cts[3]])
 pd.DataFrame(out,columns='panel scope late0 late1 early0 early1 shift a0 a1 b0 b1 c0 c1 d0 d1'.split()).to_csv(root/'data'/'phasing_plot.tsv',index=False,sep='\t',float_format='%.10g')
 for j,(k,label,col) in enumerate([(2,'Longer exon',teal),(3,'Shorter exon',gold)]):
    ax=f.add_axes([.174+.209*j,.202,.163,.587]);grid(ax,'x')
    for i,row in enumerate(r):
        if i%2:continue
        y=i/2;x0,x1=row[k]*100
        if not j:ax.text(-.99,y,['HCT116','NCI-H838','HeLa'][i//2],va='center',transform=ax.get_yaxis_transform(),fontsize=8.7,weight='bold')
        ax.plot([x0,x1],[y-.09,y+.09],lw=1.6,color=col)
        ax.scatter(x0,y-.09,facecolor='white',s=30,ec=col,lw=1.3,zorder=3)
        ax.scatter(x1,y+.09,facecolor=col,s=22,marker='D',ec=col,zorder=4)
        counts=row[-1];a,b=counts[:2] if j==0 else counts[2:]
        for ii,(xa,dv)in enumerate([(x0,-.25),(x1,.28)]):
            ax.text(np.clip(xa,14,86),y+dv,f'{int(b[ii])}/{int(a[ii]+b[ii])}',ha='center',va='center',fontsize=8,color=ink)
    ax.set(xlim=(-6,106),ylim=(2.49,-.49),yticks=[],xticks=[0,50,100],xlabel='Inclusion (%)')
    ax.set_title(label,fontsize=8.6,color=col,pad=8,weight='bold')
 a=f.add_axes([.635,.202,.335,.587]);grid(a,'x')
 from audit_article import mass
 a.axvline(0,color=ink,lw=.8)
 for i,row in enumerate(r):
    y=i//2+(-.125 if not i%2 else .125);x=row[4];col=blue if i%2==0 else mut
    low,high=mass(*np.asarray(row[-1],dtype=int).T)[-2:]
    a.plot([max(-5,low),min(high,7)],[y,y],color=col,lw=1.45)
    if not np.isfinite(low):a.plot(-5,y,marker='<',color=col,ms=5)
    if not np.isfinite(high):a.plot(7,y,marker='>',color=col,ms=5)
    a.scatter(x,y,marker='o' if i%2==0 else 's',facecolor=col if i%2==0 else 'white',ec=col,s=24,zorder=3)
    a.text(x,y+(.157 if i%2 else -.157),f'{x:+.2f}'.replace('-','\u2212'),va='center',ha='center',fontsize=7.8,color=col,bbox=dict(facecolor='white',edgecolor='none',pad=.3))
 a.set(ylim=(2.49,-.49),yticks=[],xlim=(-5.7,7.63),xticks=[-4,-2,0,2,4,6],xlabel='Change in log₂ odds ratio')
 a.set_title('95% conditional intervals',fontsize=8.6,color=ink,pad=8,weight='bold')
 txt(f,.15,.035,'○  Baseline',8.4,ink,'bold');txt(f,.346,.035,'◆  Perturbed',8.4,ink,'bold')
 txt(f,.604,.035,'●  Two sites',8.4,blue,'bold');txt(f,.793,.035,'□  All junctions',8.4,mut,'bold')
 save(f,'reads')
if __name__=='__main__':rawfig()
