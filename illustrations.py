"""Figures du rapport générées depuis les mesures et estimations archivées."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon, Patch
from matplotlib.ticker import FuncFormatter

R=Path(__file__).resolve().parent
A=R/'analyse'
B=R/'bassins'
F=R/'rapport'/'Images'
INK='#12384A'
GREEN='#007654'
MINT='#ACE1C9'
CLAY='#B45124'
DARK='#415F6A'
LIGHT='#DDE7E6'
PALE='#EDF4F1'
def num(z,k=2):return (f'{z:.{k}f}').replace('.',',').replace('-','−')
def out(fig,name):
    F.mkdir(parents=True,exist_ok=True)
    fig.savefig(F/(name+'.pdf'),dpi=320,facecolor='white',metadata={'CreationDate':None,'ModDate':None})
    for folder, dpi in [(F/'PNG',320), (R/'medias',200)]:
        folder.mkdir(parents=True,exist_ok=True)
        fig.savefig(folder/(name+'.png'),dpi=dpi,facecolor='white')
    plt.close(fig)
def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.spines.left':False,'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.right':False,'text.color':INK,'axes.labelcolor':DARK,'xtick.color':DARK,'ytick.color':DARK,'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold','axes.titlecolor':INK,'pdf.fonttype':42,'axes.axisbelow':True,'axes.unicode_minus':True})
def settat():
    src=A/'sources'/'satellite'
    f=np.load(src/'Settat_MODIS.npz')
    g=np.load(src/'position_settat.npz')
    r,c=g['row'].astype(int),g['col'].astype(int)
    r-=r.min()
    c-=c.min()
    ndvi=f['brut']*1.e-4
    ndvi[f['brut']==-3000]=np.nan
    info=pd.read_csv(A/'resultats'/'audit_settat.csv')
    panel=pd.read_csv(A/'donnees'/'panel_SDM_67.csv').query("province=='Settat'").set_index('annee')
    fig=plt.figure(figsize=(7.05,2.26))
    grad=LinearSegmentedColormap.from_list('verdure',['#C78343','#E7B967','#F3E7B3','#8BC683','#299455','#005939'])
    grad.set_bad('#D9E1E1')
    ax=fig.add_axes([.607,.173,.367,.634])
    for j,(yr,col) in enumerate([(2021,GREEN),(2022,CLAY)]):
        pos=panel.loc[yr]
        peak=[65,81,97,113].index(int(pos.jour_pic))
        values=ndvi[yr-2001,peak]
        valid=np.isfinite(values)
        assert abs(np.average(values[valid],weights=f['w'][valid])-pos.ndvi_pic_ma)<.0002
        image=np.full((r.max()+1,c.max()+1),np.nan)
        image[r,c]=values
        mu=np.zeros_like(image)
        mu[r,c]=1
        rgba=grad(np.clip((image-.1)/.8,0,1))
        rgba[:,:,3]=mu
        mx=fig.add_axes([.006+.257*j,.216,.249,.636])
        mx.imshow(rgba,interpolation='nearest')
        mx.set_axis_off()
        fig.text(.1305+.257*j,.92,f'{yr}  ·  {int(round(pos.pluie_6m_agri_mm))} mm',ha='center',color=col,weight='bold',fontsize=9.4)
        vals=info.loc[info.annee.eq(yr)].sort_values('jour').ndvi
        ax.plot(range(4),vals,marker='o',ms=5.4,mec='white',mew=.8,color=col,lw=1.8)
        ax.annotate(num(pos.ndvi_pic_ma,3),(peak,pos.ndvi_pic_ma),xytext=((15,5) if j==0 else (6,7)),textcoords='offset points',ha='center',color=col,weight='bold',size=8.3)
    fig.text(.79,.92,'NDVI agricole de Settat',ha='center',weight='bold',size=9.2)
    ax.set_xlim(-.15,3.13)
    ax.set_ylim(.18,.815)
    ax.set_yticks([.2,.4,.6,.8],['0,2','0,4','0,6','0,8'])
    ax.set_xticks([0,1,2,3],['6 mars','22 mars','7 avr.','23 avr.'],fontsize=7.6)
    ax.grid(axis='y',color=LIGHT,lw=.7)
    for yr,co,xx in [('2021',GREEN,.701),('2022',CLAY,.870)]:
        fig.text(xx,.015,'● '+yr,ha='center',color=co,fontsize=8.2,weight='bold')
    scale=fig.add_axes([.066,.129,.395,.039])
    scale.imshow(np.linspace(0,1,128)[None,:],extent=(.1,.9,0,1),cmap=grad,aspect='auto')
    scale.set_yticks([])
    scale.set_xticks([.1,.3,.5,.7,.9],['0,1','0,3','0,5','0,7','0,9'],fontsize=7.8)
    out(fig,'01_settat')
def reseaux():
    fs=json.loads((B/'sources'/'territoires_67.geojson').read_text(encoding='utf8'))['features']
    sel=next(f['properties']['id_prov'] for f in fs if f['properties']['province']=='Settat')
    fig=plt.figure(figsize=(7.05,2.66))
    for n,(m,label) in enumerate([('Q','Contiguïté'),('H','Exutoire commun')]):
        ax=fig.add_axes([.498*n+.005,.148,.490,.735])
        w=pd.read_csv(B/'donnees'/('W_'+m+'.csv'),index_col=0).loc[sel]
        for f in fs:
            a=f['properties']['id_prov']
            wt=w[a]
            col=INK if a==sel else ('#E6ECEE' if wt==0 else ('#B1E1CF' if wt<.05 else ('#55AD92' if wt<.1 else GREEN)))
            geo=f['geometry']
            for part in (geo['coordinates'] if geo['type']=='MultiPolygon' else [geo['coordinates']]):
                ax.add_patch(Polygon(np.array(part[0]),closed=True,facecolor=col,edgecolor='white',lw=.42))
        ax.set_xlim(-9.27,-5.32)
        ax.set_ylim(31.61,33.68)
        ax.set_aspect(1/np.cos(np.deg2rad(32.8)))
        ax.set_axis_off()
        for nom,x,y,clr in [('Settat',-7.48,32.82,'white'),('Azilal',-6.59,31.82,'white' if n else INK),('Béni Mellal',-5.98,32.40,'white' if n else INK),('El Jadida',-8.5,32.99,INK if n else 'white')]:
            ax.text(x,y,nom,ha='center',va='center',color=clr,size=7.3,weight='bold' if nom=='Settat' else 'normal')
        fig.text(.249+.499*n,.925,label+'  ·  '+str((w>0).sum())+' voisins',ha='center',weight='bold',fontsize=9)
    fig.legend(handles=[Patch(color=co,label=t) for co,t in [(INK,'Settat'),('#E6ECEE','Poids nul'),('#B1E1CF','Moins de 5 %'),('#55AD92','5 à moins de 10 %'),(GREEN,'10 % ou plus')]],loc='lower center',bbox_to_anchor=(.5,-.015),ncol=5,frameon=False,columnspacing=1.4,handlelength=1.05,fontsize=7.9)
    out(fig,'02_reseaux')
def effets():
    t=pd.read_csv(A/'resultats'/'estimations.csv')
    fig=plt.figure(figsize=(7.05,1.91))
    for j,(term,title,col) in enumerate([('direct','Territoire touché',GREEN),('voisins','Voisins contigus, cumul',CLAY)]):
        ax=fig.add_axes([.223+.391*j,.168,.355,.663])
        for k,(lab,v) in enumerate([('C','D_DJF_agri'),('C','D_SON_agri'),('C_6mois','D_6m_agri')]):
            row=t[(t.terme==term)&(t.modele==lab)&(t.bloc==1)&(t.variable==v)].iloc[0]
            assert row.bas95>=-.032 and row.haut95<=.019
            ax.plot([row.bas95,row.haut95],[2-k]*2,lw=2.0,color=col,solid_capstyle='round')
            ax.scatter(row.estimation,2-k,color=col,s=37,edgecolors='white',lw=1,zorder=4)
        ax.set_xlim(-.032,.019)
        ax.set_ylim(-.56,2.55)
        ax.set_xticks([-.03,-.02,-.01,0,.01],['−0,03','−0,02','−0,01','0','0,01'],fontsize=7.7)
        ax.set_yticks([2,1,0],(['Hiver','Automne','Cumul sur six mois'] if j==0 else ['','','']),fontsize=8.1)
        ax.grid(axis='x',lw=.65,color=LIGHT)
        ax.axvline(0,lw=1.1,color=INK,zorder=1)
        ax.axhline(.5,lw=.65,color=LIGHT,ls='--')
        ax.set_title(title,pad=6,size=9.3)
    out(fig,'03_impacts')
def rendements():
    d=pd.read_csv(A/'donnees'/'appariement_HCP.csv')
    f=pd.get_dummies(d[['id_prov','annee']].astype(str),dtype=float).to_numpy()
    z=d[['ndvi_pic_ma','rendement_qx_ha']].to_numpy()
    x,y=(z-f@np.linalg.lstsq(f,z,rcond=None)[0]).T
    assert len(x)==498 and abs(np.corrcoef(x,y)[0,1]-.46364885)<1.e-6
    fig=plt.figure(figsize=(7.05,2.19))
    ax=fig.add_axes([.078,.241,.350,.599])
    ax.scatter(x,y,s=9,c=GREEN,alpha=.42,lw=0)
    ran=np.array([x.min(),x.max()])
    ax.plot(ran,ran*(x@y)/(x@x),color=INK,lw=1.45)
    ax.axhline(0,color=LIGHT,lw=.7,zorder=0)
    ax.axvline(0,color=LIGHT,lw=.7,zorder=0)
    ax.set_xticks([-.2,-.1,0,.1,.2],['−0,2','−0,1','0','0,1','0,2'],fontsize=7.6)
    ax.set_ylabel('Écart de rendement (q/ha)',fontsize=7.6,labelpad=3)
    ax.set_xlabel('Écart de NDVI',fontsize=8,labelpad=3)
    ax.set_yticks([-20,-10,0,10,20])
    ax.text(.03,.875,'r = 0,464',transform=ax.transAxes,fontsize=8.2,color=INK,weight='bold')
    fig.text(.243,.924,'Écarts après effets fixes',ha='center',size=9.2,weight='bold')
    m=pd.read_csv(A/'resultats'/'validation_HCP.csv').query("campagne_ecartee=='ensemble'").set_index('variables')
    ax=fig.add_axes([.653,.135,.333,.705])
    lab=['Moyenne locale','Climat','Stress','Pic de NDVI']
    a=m.loc[['moyenne_locale','climat','stress','pic'],'MAE_q_ha'].to_numpy()
    for i,u in enumerate(a):
        c=GREEN if i==3 else '#87A6AA'
        ax.barh(3-i,u,height=.53,color=c)
        ax.text(u+.12,3-i,num(u),va='center',ha='left',size=8.2,weight='bold',color=GREEN if i==3 else INK)
    ax.set_yticks([3,2,1,0],lab,fontsize=8.1)
    ax.set_xlim(0,7.25)
    ax.set_xticks([])
    fig.text(.75,.924,'Erreur absolue moyenne (q/ha)',ha='center',size=9.0,weight='bold')
    out(fig,'04_validation')
if __name__=='__main__':
    style()
    settat()
    reseaux()
    effets()
    rendements()
