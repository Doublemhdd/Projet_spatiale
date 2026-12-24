from base import R,D,O,S, np,pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
OUT=R/'figures'
vert='#007465'
bleu='#15374D'
jaune='#AF471A'
r='#3E5D6B'
def num(v,k=2):return f'{v:.{k}f}'.replace('.',',').replace('-','−')
def base():
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.right':False,'text.color':bleu,'axes.labelcolor':r,'xtick.color':r,'ytick.color':r,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':bleu})
def finish(f,fn):
    f.savefig(OUT/(fn+'.png'),dpi=224,facecolor='white')
    plt.close(f)
def cartes():
    f=np.load(S/'satellite/Settat_MODIS.npz')
    grid=np.load(S/'satellite/position_settat.npz')
    i,j=grid['row'],grid['col']
    ii,jj=i-i.min(),j-j.min()
    x=f['brut'].astype(float)
    x[x==-3000]=np.nan
    z=(x[21]-np.nanmean(x[:20],axis=0))/np.nanstd(x[:20],axis=0,ddof=1)
    z[(np.isfinite(x[:20]).sum(axis=0)<15)|(np.nanstd(x[:20],axis=0,ddof=1)*.0001<=1.e-8)]=np.nan
    fig,axs=plt.subplots(1,4,figsize=(9.1,2.82))
    fig.subplots_adjust(left=.008,right=.992,top=.81,bottom=.228,wspace=.07)
    palette=['#FFFFFF','#C7D1D7','#00776A','#C1541F']
    audit=pd.read_csv(O/'audit_settat.csv').query("annee==2022").sort_values('jour')
    for k,(ax,dt) in enumerate(zip(axs,['6 mars','22 mars','7 avril','23 avril'])):
        array=np.zeros((ii.max()+1,jj.max()+1),dtype=int)
        array[ii,jj]=np.where(np.isfinite(z[k]),2+(z[k]<-1).astype(int),1)
        ax.imshow(array,interpolation='nearest',cmap=ListedColormap(palette),vmin=0,vmax=3)
        ax.axis('off')
        ratio=100*np.average(z[k][np.isfinite(z[k])]<-1,weights=f['w'][np.isfinite(z[k])])
        assert abs(ratio-100*audit.iloc[k].stress_local)<1e-5
        ax.set_title(dt+'   '+num(ratio,1)+' %',fontsize=11.4,pad=6)
    fig.legend(handles=[Patch(facecolor=cl,label=lb) for cl,lb in [(palette[3],'En stress'),(palette[2],'Au-dessus du seuil ou égal'),(palette[1],'Donnée indisponible')]],loc='lower center',ncol=3,frameon=False,handlelength=1.1,bbox_to_anchor=(.5,.008))
    finish(fig,'01_settat')
def forest():
    a=pd.read_csv(O/'estimations.csv')
    comp=[('A','secheresse','Hiver · territoire'),('B','D_DJF_agri','Hiver · cultures'),('C','D_DJF_agri','Hiver · avec automne'),('C','D_SON_agri','Automne · avec hiver'),('C_6mois','D_6m_agri','Septembre à février')]
    fig,axs=plt.subplots(1,2,figsize=(9.1,2.92),sharey=True)
    fig.subplots_adjust(left=.252,right=.974,bottom=.16,top=.834,wspace=.12)
    for ax,loc,nom in zip(axs,['direct','voisins'],['Territoire touché','Cumul chez les voisins directs']):
        ax.set_ylim(-.54,4.54)
        ax.set_xlim(-.036,.022)
        ticks=[-.03,-.02,-.01,0,.01,.02]
        ax.set_xticks(ticks,labels=[num(x) if x else '0' for x in ticks],fontsize=9.5)
        ax.grid(axis='x',color='#E1E9EA',lw=.8)
        ax.axvline(0,color='#698391',lw=1.15)
        ax.set_yticks(range(4,-1,-1),[v[2] for v in comp])
        ax.set_title(nom,fontsize=11.5,pad=10)
        for k,(tag,v,_) in enumerate(comp):
            z=a[(a.bloc==1)&(a.modele==tag)&(a.terme==loc)&(a.variable==v)].iloc[0]
            col=vert if loc=='direct' else jaune
            ax.plot([z.bas95,z.haut95],[4-k]*2,color=col,lw=2.35,solid_capstyle='round')
            ax.scatter(z.estimation,4-k,marker='o',s=49,c=col,edgecolors='white',zorder=3)
    finish(fig,'02_impacts')
def validation():
    df=pd.read_csv(O/'validation_HCP.csv')
    a=df[df.campagne_ecartee!='ensemble'].pivot(index='campagne_ecartee',columns='variables',values='MAE_q_ha')
    fig,ax=plt.subplots(figsize=(9.1,2.9))
    fig.subplots_adjust(left=.06,right=.985,bottom=.147,top=.81)
    for y in range(0,11,2):
        ax.axhline(y,lw=.85,c='#DAE5E7',zorder=-1)
    for dx,v,lab,col in [(-.19,'moyenne_locale','Moyenne locale des autres campagnes','#9EB6C1'),(.19,'pic','Moyenne locale ajustée par le pic de NDVI',vert)]:
        ax.bar(np.arange(8)+dx,a[v],width=.365,color=col,label=lab)
    ax.set_xticks(range(8),a.index)
    ax.set_ylim(0,10)
    ax.legend(ncol=2,loc='lower center',frameon=False,bbox_to_anchor=(.5,1),fontsize=10.1)
    finish(fig,'03_validation')
def produire():
    base()
    cartes()
    forest()
    validation()
if __name__=='__main__':produire()
