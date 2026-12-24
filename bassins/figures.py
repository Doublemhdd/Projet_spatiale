"""Graphiques scientifiques produits à partir des matrices et des tableaux de résultats."""
import json
from base import S,R,O,D,read,np,pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon,Patch
from matplotlib.ticker import FuncFormatter
from matplotlib import patheffects as pe
F=R/'figures'
ink='#15384F';green='#00736B';brown='#AB4D1A';dark='#37586B';pale='#E5EBED'
def num(q,d=3):return (f'{q:.{d}f}').replace('.',',').replace('-','−')
def style():
    F.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.right':False,'text.color':ink,'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':ink})
def finir(fig,name):
    fig.savefig(F/(name+'.png'),dpi=240,facecolor='white')
    plt.close(fig)
def carte(nom='Settat',afficher=False):
    style()
    features=json.loads((S/'territoires_67.geojson').read_text(encoding='utf-8'))['features']
    a=pd.read_csv(D/'profil_territoires.csv')
    ii=a[a.province==nom].iloc[0].id_prov
    noms={f['properties']['id_prov']:f['properties']['province'] for f in features}
    base=nom=='Settat'
    extent=[]
    for f in features:
        if f['properties']['id_prov']!=ii:continue
        gh=f['geometry']
        parts=gh['coordinates'] if gh['type']=='MultiPolygon' else [gh['coordinates']]
        extent=np.concatenate([np.array(part[0]) for part in parts])
    x,y=(extent.min(0)+extent.max(0))/2
    dx=max(2.6,np.ptp(extent,0).max()*1.4)
    limits=(-9.28,-5.11,31.24,34.05) if base else (x-dx,x+dx,y-.73*dx,y+.73*dx)
    labels={'Settat':(-7.46,32.78),'Azilal':(-6.61,31.88),'Béni Mellal':(-6.02,32.39),'Khénifra':(-5.79,32.99),'El Jadida':(-8.47,32.99),'Rehamna':(-7.92,32.08),'Khouribga':(-6.58,32.88)}
    fig,axes=plt.subplots(1,2,figsize=(9.1,4.46))
    fig.subplots_adjust(left=.002,right=.998,top=.893,bottom=.117,wspace=.045)
    for ax,k,title in zip(axes,['Q','H'],['Frontière ou sommet','Exutoire partagé']):
        row=pd.read_csv(D/('W_'+k+'.csv'),index_col=0).loc[ii]
        for f in features:
            code=f['properties']['id_prov']
            geo=f['geometry']
            parts=geo['coordinates'] if geo['type']=='MultiPolygon' else [geo['coordinates']]
            value=row[code]
            col=ink if code==ii else (pale if value==0 else '#A8DCD1' if value<.05 else '#439C89' if value<.10 else green)
            for part in parts:
                ax.add_patch(Polygon(np.asarray(part[0]),closed=True,facecolor=col,edgecolor='white',lw=.67))
                for hole in part[1:]:ax.add_patch(Polygon(np.asarray(hole),closed=True,facecolor='white',edgecolor='white',lw=.3))
            name=noms[code]
            if base and name in labels:
                tc='white' if col in [green,ink] else ink
                halo=[pe.withStroke(linewidth=1.4,foreground=col)]
                ax.text(*labels[name],name,fontsize=8.45,ha='center',va='center',color=tc,weight='bold' if name==nom else 'normal',path_effects=halo)
        ax.set_xlim(*limits[:2]);ax.set_ylim(*limits[2:])
        ax.set_aspect(1/np.cos(y*np.pi/180))
        ax.set_title(f'{title}   ·   {(row>0).sum()} voisins',fontsize=11.55,pad=8)
        ax.axis('off')
    fig.legend(handles=[Patch(color=c,label=l) for c,l in [(ink,nom),(pale,'Poids nul'),('#A8DCD1','Moins de 5 %'),('#439C89','5 à moins de 10 %'),(green,'10 % ou plus')]],loc='lower center',ncol=5,frameon=False,columnspacing=1.5,handlelength=1.12,fontsize=9.7)
    if afficher:return fig
    finir(fig,'01_Settat')
def graphique():
    style()
    a=pd.read_csv(O/'estimations.csv')
    a=a[(a.bloc==1)&(a.modele=='C_6mois')&(a.variable=='D_6m_agri')]
    matr=['Q','H','S','L','G']
    fig,axes=plt.subplots(1,2,figsize=(9.1,3.02),sharey=True)
    fig.subplots_adjust(left=.255,right=.983,top=.815,bottom=.155,wspace=.15)
    for ax,key,ttl,col in zip(axes,['direct','sur_H'],['Local','Mêmes voisins de bassin (H)'],[green,brown]):
        ax.set_ylim(-.55,4.55)
        ax.set_xlim(-.043,.023)
        ax.set_xticks([-.04,-.02,0,.02],['−0,04','−0,02','0','0,02'],fontsize=10)
        ax.set_yticks([4,3,2,1,0],['Contiguïté Q','Exutoires H','Sous-bassins S','Côtes incluses L','Niveau 6 G'])
        ax.grid(axis='x',color=pale,lw=.8)
        ax.axvline(0,color='#587485',lw=1.15)
        ax.set_title(ttl,fontsize=11.5,pad=10)
        for j,k in enumerate(matr):
            v=a[(a.reseau==k)&(a.terme==key)].iloc[0]
            assert v.bas95>-.043 and v.haut95<.023
            ax.plot([v.bas95,v.haut95],[4-j]*2,color=col,lw=2.2,solid_capstyle='round')
            ax.scatter(v.estimation,4-j,marker='o',s=47,c=col,edgecolors='white',zorder=3)
    finir(fig,'02_Impacts')
def produire():
    carte()
    graphique()
if __name__=='__main__':produire()
