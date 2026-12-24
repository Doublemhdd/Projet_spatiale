"""Proximité hydrographique sur les 67 territoires, à partir des croisements géographiques."""
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from base import read,save,D,O,S
def norm(b):
    v=b.sum(1)[:,None]
    return np.divide(b,v,where=v>0,out=np.zeros_like(b))
def table(w,ids,nom):
    q=pd.DataFrame(w,columns=ids)
    q.insert(0,'id_prov',ids)
    save(q,nom+'.csv',D)
def init():
    p=read('panel_SDM_67.csv')
    q=read('W_67.csv',index_col=0)
    ids=q.index
    assert q.index.equals(q.columns) and list(p.id_prov)==list(ids)*25 and not p.duplicated(['id_prov','annee']).any()
    assert np.array_equal(p.annee,np.repeat(np.arange(2001,2026),67))
    return p,ids,q.to_numpy()
def parts(t,ids,col,strict):
    a=t[t.sous_bassin>0]
    if strict:a=a[a.cotier_groupe==0]
    return a.pivot_table(index='id_prov',columns=col,values='part_province',aggfunc='sum',fill_value=0).reindex(index=ids,fill_value=0)
def construire():
    p,ids,q=init()
    num=p.iloc[:67].set_index('id_prov').province
    v=read('surfaces_N8.csv')
    u=read('surfaces_N6.csv')
    for t in [u,v]:
        assert set(t.id_prov)==set(ids) and t.pixels.sum()==1098580 and (t.sous_bassin>0).all()
        assert np.allclose(t.groupby('id_prov').part_province.sum(),1)
        assert np.array_equal(t.groupby('id_prov').pixels.sum().reindex(ids),read('masque.csv').set_index('id_prov').loc[ids].nb_pixels)
    w={'Q':q}
    h=parts(v,ids,'exutoire',True)
    s=parts(v,ids,'sous_bassin',True)
    l=parts(v,ids,'exutoire',False)
    g=parts(u,ids,'exutoire',False)
    a6=parts(u,ids,'exutoire',True).values
    a6=a6@a6.T
    np.fill_diagonal(a6,0)
    assert (a6.sum(1)==0).sum()==12
    src={'H':h,'S':s,'L':l,'G':g}
    raw={}
    for k,a in src.items():
        r=a.values@a.values.T
        np.fill_diagonal(r,0)
        raw[k]=r
        w[k]=norm(r)
    # Chemins stricts au fil de l’eau, hors sous-bassins identiques.
    z=read('connexions_N8.csv')
    conn=np.zeros((s.shape[1],s.shape[1]))
    dest=s.columns.get_indexer(z.aval)
    orig=s.columns.get_indexer(z.amont)
    assert (dest>=0).all() and (orig>=0).all()
    conn[dest,orig]=1
    assert (conn*conn.T).sum()==0
    r=s.values@conn@s.values.T
    np.fill_diagonal(r,0)
    assert not ((r>0)&(w['H']==0)).any()
    raw['U']=r
    raw['V']=r.T
    w['U']=norm(r)
    w['V']=norm(r.T)
    ids67=pd.DataFrame({'id_prov':ids,'province':num.values,
          'pixels_locaux':v.groupby('id_prov').pixels.sum().loc[ids].values,
          'km2_agri':v.groupby('id_prov').km2_agri.sum().loc[ids].values,
          'part_hors_groupes_cotiers':h.sum(1).values,
          'nb_exutoires_H':(h>0).sum(1).values,'exutoire_principal':h.idxmax(axis=1).values,
          'part_du_principal':h.max(1).values})
    rows=[]
    for k,b in w.items():
        mask=b>0
        v0=b.sum(1)>0
        assert (b>=0).all() and (b.diagonal()==0).all() and np.allclose(b[v0].sum(1),1)
        if k not in ['U','V']:
            assert v0.all() and np.array_equal(mask,mask.T)
        liaisons=mask.sum(1)
        ids67['n_'+k]=liaisons
        ids67['wmax_'+k]=b.max(1)
        rows.append(dict(matrice=k,arcs=int(mask.sum()),paires_non_orientees=int((mask|mask.T).sum()//2),
             recepteurs=int(v0.sum()),emetteurs=int((b.sum(0)>0).sum()),
             nb_composantes=connected_components(b,directed=False)[0],
             degre_min=liaisons.min(),degre_moyen=liaisons.mean(),degre_max=liaisons.max(),
             voisins_effectifs_moyens=(1/np.square(b[v0]).sum(1)).mean(),
             poids_sur_Q=b[q>0].sum()/v0.sum(),
             arcs_hors_Q=((q==0)&mask).sum()))
        table(b,ids,'W_'+k)
    save(pd.DataFrame(rows),'diagnostic_reseaux.csv')
    save(ids67,'profil_territoires.csv',D)
    save(h.reset_index(),'parts_exutoires_H.csv',D)
    a,b=np.where(np.logical_or.reduce([k>0 for k in w.values()]))
    e=pd.DataFrame(dict(id_recepteur=ids[a],recepteur=num.values[a],id_origine=ids[b],origine=num.values[b]))
    for k,B in w.items():e['w_'+k]=B[a,b]
    for k,B in raw.items():e['score_'+k]=B[a,b]
    e['exutoires_communs']=((h.values>0).astype(int)@(h.values>0).T.astype(int))[a,b]
    save(e,'liens.csv',D)
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    return p,w,raw
if __name__=='__main__':construire()
