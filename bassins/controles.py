"""Vérification par une autre absorption des effets fixes et par chocs unitaires."""
from sdm import np,pd,read,save,O,D,stats,data,minimize_scalar
from base import S
from reseaux import init
from pathlib import Path
import hashlib
def verifier_sources():
    for r in read('empreintes.csv').itertuples():
        if hashlib.sha256((S/r.fichier).read_bytes()).hexdigest()!=r.sha256:
            raise ValueError('Fichier modifié '+r.fichier)
def verifier():
    verifier_sources()
    p,ids,_=init()
    w={}
    for mat in 'QHSLGUV':
        z=pd.read_csv(D/('W_'+mat+'.csv'),index_col=0)
        assert list(z.index)==list(z.columns)==list(ids)
        b=z.to_numpy()
        assert (b>=0).all() and (np.diag(b)==0).all()
        assert np.max(abs(b.sum(1)-(b.sum(1)>0)))<1.e-10
        w[mat]=b
    # Vérification indépendante du produit des parts par paires.
    a=read('surfaces_N8.csv')
    h=a[a.cotier_groupe==0].groupby(['id_prov','exutoire']).part_province.sum().reset_index()
    q=h.merge(h,on='exutoire',suffixes=('_i','_j'))
    q['score']=q.part_province_i*q.part_province_j
    G=q.pivot_table(index='id_prov_i',columns='id_prov_j',values='score',aggfunc='sum',fill_value=0).loc[ids,ids].values.copy()
    np.fill_diagonal(G,0)
    np.testing.assert_allclose(G/G.sum(1)[:,None],w['H'],atol=1.e-11)
    assert np.array_equal(w['U']>0,w['V'].T>0)
    assert ((w['U']>0)&(w['H']==0)).sum()==0
    N,T=67,25
    F=np.column_stack([np.tile(np.eye(N),(T,1)),np.repeat(np.eye(T)[:,1:],N,axis=0)])
    Q=np.linalg.qr(F,mode='reduced')[0]
    def proj(v):return v-Q@(Q.T@v)
    coef=pd.read_csv(O/'estimations.csv')
    diag=pd.read_csv(O/'diagnostics_SDM.csv')
    anciens=read('estimations.csv')
    err=[]
    for diagrow in diag.itertuples():
        var,k=diagrow.modele,diagrow.reseau
        y,x,noms,_=data(p,var)
        W=w[k[0]]
        Z=[x.reshape(T*N,-1),np.vstack([W@v for v in x])]
        terms=['beta','theta']
        if k=='QH':
            terms=['beta','theta_Q','theta_H']
            Z+=[np.vstack([w['H']@v for v in x])]
        if k=='QUV':
            terms=['beta','theta_Q','theta_amont','theta_aval']
            for j in ['U','V']:Z+=[np.vstack([w[j]@(v-v.mean(0)) for v in x])]
        X=proj(np.column_stack(Z))
        Y=proj(y.ravel())
        WY=proj(np.concatenate([W@u for u in y]))
        n=(N-1)*(T-1)
        def target(r,detail=False):
            b=np.linalg.lstsq(X,Y-r*WY,rcond=None)[0]
            e=Y-r*WY-X@b
            ll=(T-1)*(np.linalg.slogdet(np.eye(N)-r*W)[1]-np.log(1-r))-n/2*(np.log(2*np.pi*(e@e)/n)+1)
            return (b,ll) if detail else -ll
        rho=minimize_scalar(target,method='bounded',bounds=(-.995,.995),options={'xatol':1.e-10}).x
        beta,ll=target(rho,True)
        u=coef[(coef.modele==var)&(coef.reseau==k)&(coef.bloc==1)].set_index(['variable','terme'])
        bref=np.array([u.at[(v,t),'estimation'] for t in terms for v in noms])
        ec=abs(beta-bref).max()
        assert ec<2.e-6 and abs(ll-diagrow.log_vraisemblance)<1e-6 and abs(rho-diagrow.rho)<3.e-7
        assert np.abs(np.linalg.inv(X.T@X)).max()<1e8
        maxi=0.
        if len(k)==1:
            m=len(noms)
            for j,varx in enumerate(noms):
                def pred(v):
                    return np.linalg.solve(np.eye(N)-rho*W,beta[j]*v+beta[j+m]*W@v)
                x0=x[0,:,j]
                ref=pred(x0)
                delta=np.column_stack([pred(x0+unit)-ref for unit in np.eye(N)])
                values=[np.trace(delta),delta[W>0].sum(),delta[w['Q']>0].sum(),delta[w['H']>0].sum(),delta.sum()]
                targ=[u.at[(varx,s),'estimation'] for s in ['direct','voisins','sur_Q','sur_H','total']]
                maxi=max(maxi,np.max(np.abs(np.array(values)/N-targ)))
            assert maxi<1.e-5
        if k=='Q':
            old=anciens[(anciens.modele==var)&(anciens.bloc==1)].set_index(['variable','terme'])
            np.testing.assert_allclose(old.estimation,u.loc[old.index].estimation,rtol=2.e-6,atol=2.e-6)
        err.append([var,k,ec,abs(rho-diagrow.rho),abs(ll-diagrow.log_vraisemblance),maxi if len(k)==1 else np.nan])
    assert len(err)==18 and len(pd.read_csv(O/'tests_H3.csv'))==9
    print('Contrôles réussis sur les 18 estimations. Écart maximal des impacts',max(z[-1] for z in err if np.isfinite(z[-1])))
if __name__=='__main__':verifier()
