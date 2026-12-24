"""Reconstitution des variables depuis les exports annuels et séries mensuelles."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import calendar, hashlib

R=Path(__file__).resolve().parent
S=R/'sources'
D=R/'donnees'
O=R/'resultats'
KEY=['id_prov','annee']
J=[65,81,97,113]
def read(f,**kw):
    return pd.read_csv(S/f,float_precision='round_trip',**kw)
def save(df,f,folder=O):
    folder.mkdir(exist_ok=True)
    df.to_csv(folder/f,index=False,float_format='%.13g',encoding='utf-8',lineterminator='\n')

def verifier():
    for l in read('empreintes.csv').itertuples():
        if hashlib.sha256((S/l.fichier).read_bytes()).hexdigest()!=l.sha256:
            raise ValueError('Entrée modifiée '+l.fichier)

def vegetation(p):
    g=pd.concat([read(f'gee/GEE_Maroc75_{y}.csv') for y in range(2001,2026)],ignore_index=True)
    assert g.shape==(1875,34) and not g.duplicated(KEY).any() and g.groupby('annee').id_prov.nunique().eq(75).all()
    assert g.groupby('id_prov').nb_pixels.nunique().eq(1).all()
    assert g.groupby('annee').nb_pixels.sum().eq(1098549).all()
    assert ((g.nb_pixels>=100)&g.ndvi_pic_ma.notna()).eq(g.panel67==1).all()
    sub=g[g.panel67==1]
    h=p[KEY].merge(sub,on=KEY,validate='1:1',how='left')
    assert h.province.equals(p.province)
    assert h.nb_pixels.iloc[:67].sum()==1098527
    def tab(n): return h[[f'{n}_j{j}' for j in J]].to_numpy()
    x,z,c,v=[tab(t) for t in ['ndvi','stress','couverture','couverture_ref']]
    assert np.array_equal(np.isfinite(x),c>=.5)
    assert np.array_equal(np.isfinite(z),(c>=.5)&(v>=.5))
    assert np.all((np.isfinite(z).sum(1)>=2)&(np.isfinite(x).sum(1)>=2))
    assert np.allclose(np.nanmax(x,axis=1),p.ndvi_pic_ma,rtol=0,atol=2e-14)
    assert np.array_equal(np.array(J)[np.nanargmax(x,axis=1)],h.jour_pic)
    assert np.allclose(np.nanmean(z,axis=1),h.part_stress_moy_ma,rtol=0,atol=1e-12)
    assert np.array_equal(np.isfinite(z).sum(1),h.n_stress)
    a=p[KEY].loc[p.index.repeat(4)].reset_index(drop=True)
    a['jour']=np.tile(J,len(p))
    for k,t in zip(['ndvi','stress_fraction','couverture','couverture_ref'],[x,z,c,v]):
        a[k]=t.ravel()
    save(a,'dates_GEE.csv',D)
    p['ndvi_moyen']=np.nanmean(x,axis=1)
    p['stress_pct']=100*np.nanmean(z,axis=1)
    p['stress_pond_pct']=100*np.nansum(z*v,axis=1)/(v*np.isfinite(z)).sum(1)
    p['stress_pic_pct']=100*h.part_stress
    p['stress_fort_pic_pct']=100*h.part_stress_15
    for col in ['nb_pixels','pixels_pic','pixels_ref','jour_pic','n_ma','n_stress','dispersion_ndvi','couverture_pic','couverture_ref']:
        p[col]=h[col]
    p['couv_moyenne_ref']=np.nanmean(v,axis=1)
    local=read('satellite/modis_16j.csv')
    ll=local[local.jour.isin(J)&local.id_prov.isin(p.id_prov)]
    assert len(ll)==6700
    ok=ll.merge(a,on=KEY+['jour'],validate='1:1',suffixes=('_local','_GEE'))
    control=ok[ok.ndvi_GEE.notna()&(ok.couverture_local>=.5)].copy()
    control['ecart_ndvi_abs']=abs(control.ndvi_GEE-control.ndvi_local)
    bilan=pd.DataFrame([('pixels_75_GEE',g.nb_pixels.sum()/25),('pixels_67_GEE',h.nb_pixels.sum()/25),
         ('couples_potentiels_75_GEE',g.nb_pixels.sum()*4),('couples_potentiels_67_GEE',h.nb_pixels.sum()*4),
         ('pixels_valides_au_pic_67_GEE',h.pixels_pic.sum()),('pixels_avec_ref_au_pic_67_GEE',h.pixels_ref.sum()),
         ('dates_prevues_67',x.size),('dates_valides_ndvi_67',np.isfinite(x).sum()),('dates_valides_stress_67',np.isfinite(z).sum()),
         ('couples_QA_valides_67_chaine_locale',ll.pixels_valides.sum()),('dates_comparables',len(control)),
         ('ecart_mediane_abs_NDVI',control.ecart_ndvi_abs.median()),('ecart_max_abs_NDVI',control.ecart_ndvi_abs.max())],
         columns=['mesure','valeur'])
    save(bilan,'volumes.csv')
    return h,a

def climat(p):
    # Fenêtres terminées avant le premier composite du printemps observé.
    k=['id_prov','annee','mois']
    rain=read('meteo/chirps_mensuel.csv')
    temp=read('meteo/era5_mensuel.csv')
    assert len(rain)==40500 and len(temp)==32400
    q=rain.merge(temp,on=k,validate='1:1')
    q=q[q.id_prov.isin(p.id_prov)].copy()
    assert q[['part_surface_valide','part_cult_valide']].min().min()>.99
    assert all(t.n_heures==calendar.monthrange(t.annee,t.mois)[1]*24 for t in q.itertuples())
    q['fin']=q.annee+(q.mois>=9).astype(int)
    pars=[]
    for tag,mois,cult in [('DJF',[12,1,2],False),('DJF_agri',[12,1,2],True),
                          ('SON_agri',[9,10,11],True),('6m_agri',[9,10,11,12,1,2],True)]:
        pluie='pluie_cult_mm' if cult else 'pluie_mm'
        tc='t2m_cult_c' if cult else 't2m_c'
        u=q[q.mois.isin(mois)&q.fin.between(1991,2025)].copy()
        u['degres_heures']=u[tc]*u.n_heures
        gr=u.groupby(['id_prov','fin'])
        assert gr.size().eq(len(mois)).all()
        a=gr[[pluie,'n_heures','degres_heures']].sum().reset_index()
        a['temp']=a.degres_heures/a.n_heures
        assert len(a)==35*67
        frames=[]
        for code,r in a.groupby('id_prov'):
            r=r.copy()
            ref=r[r.fin<=2020]
            pos=ref[pluie][ref[pluie]>0]
            assert len(ref)==30 and len(pos)>9 and r[pluie].min()>=0
            shape,_,scale=stats.gamma.fit(pos,floc=0)
            zero=1-len(pos)/30
            cdf=zero+(1-zero)*stats.gamma.cdf(r[pluie],shape,scale=scale)
            r['D_'+tag]=-stats.norm.ppf(cdf.clip(1e-8,1-1e-8))
            r['T_'+tag]=r.temp-ref.temp.mean()
            r['pluie_'+tag+'_mm']=r[pluie]
            pars.append([code,tag,shape,scale,zero,ref.temp.mean()])
            frames.append(r)
        xx=pd.concat(frames).rename(columns={'fin':'annee'})
        cols=['D_'+tag,'T_'+tag,'pluie_'+tag+'_mm']
        p[cols]=p[KEY].merge(xx[KEY+cols],on=KEY,how='left',validate='1:1')[cols]
    save(pd.DataFrame(pars,columns=['id_prov','fenetre','forme','echelle','freq_zero','normale_temperature']),'normales_1991_2020.csv',D)
    assert np.allclose(p.secheresse,p.D_DJF,atol=2e-8,rtol=0) and np.allclose(p.anom_t_djf,p.T_DJF,atol=2e-8,rtol=0)
    # Garder les colonnes historiques à leur précision originale.
    p.drop(columns=['D_DJF','T_DJF'],inplace=True)

def settat(a):
    # Deux traitements MODIS de même famille, avec des masques légèrement différents.
    f=np.load(S/'satellite'/'Settat_MODIS.npz')
    brut=f['brut']
    w=f['w'].astype(float)
    assert brut.shape==(25,4,101986) and w.min()>=.5 and w.max()<=1
    obs=np.where(brut==-3000,np.nan,brut*.0001)
    # Accumulation des statistiques par jour du calendrier sur la référence 2001–2020.
    nt=np.isfinite(obs[:20]).sum(0)
    sm=np.nansum(obs[:20],axis=0)
    sq=np.nansum(obs[:20]**2,axis=0)
    rows=[]
    for t,x in enumerate(obs):
        ok=np.isfinite(x)
        exc=np.nan_to_num(x)*(t<20)
        n=nt-ok*(t<20)
        s=sm-exc
        mu=s/np.maximum(1,n)
        sd=np.sqrt(np.maximum(0,(sq-exc**2-s*mu)/np.maximum(1,n-1)))
        valide=ok&(n>=15)&(sd>1e-8)
        for m,day in enumerate(J):
            wt=w*valide[m]
            cv=wt.sum()/w.sum()
            stress=(wt*(x[m]<mu[m]-sd[m])).sum()/wt.sum() if cv>=.5 else np.nan
            cov=(ok[m]*w).sum()/w.sum()
            nd=np.average(x[m,ok[m]],weights=w[ok[m]]) if cov>=.5 else np.nan
            rows.append([2001+t,day,ok[m].sum(),valide[m].sum(),cv,nd,stress])
    c=pd.DataFrame(rows,columns=['annee','jour','pixels_valides','pixels_ref','couverture_ref_locale','ndvi_local','stress_local'])
    c=c.merge(a[a.id_prov=='MA06461'],on=['annee','jour'],validate='1:1')
    c['ecart_stress_pp']=100*(c.stress_local-c.stress_fraction)
    c['ecart_ndvi']=c.ndvi_local-c.ndvi
    assert len(c)==100 and c.pixels_valides.sum()==9956367
    save(c,'audit_settat.csv')
    print('Settat',c[['pixels_valides','pixels_ref']].sum().to_dict(),c[['ecart_stress_pp','ecart_ndvi']].abs().agg(['count','median','max']).to_string())

def preparer():
    verifier()
    p=read('panel_67.csv').sort_values(['annee','id_num']).reset_index(drop=True)
    w=read('W_67.csv',index_col=0)
    assert w.index.equals(w.columns) and list(p.id_prov)==list(w.index)*25
    assert len(p)==1675 and not p.duplicated(KEY).any()
    h,a=vegetation(p)
    settat(a)
    climat(p)
    m=read('satellite/masque.csv').set_index('id_prov')
    p['km2_masque_local']=p.id_prov.map(m.km2_masque)
    assert not p.isna().any().any() and p.stress_pct.between(0,100).all()
    save(p,'panel_SDM_67.csv',D)
    print('Panel',p.shape)
    return p,w

if __name__=='__main__':
    preparer()
