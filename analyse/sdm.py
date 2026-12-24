"""SDM statique à deux effets fixes. Données ordonnées par campagne puis territoire."""
import os
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:
    os.environ[name]='1'
import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import minimize_scalar
from scipy import stats
from base import D, read, O, save

PIC='ndvi_pic_ma'
STRESS='stress_pct'
H=['D_DJF_agri','T_DJF_agri']
HA=H+['D_SON_agri','T_SON_agri']
SIX=['D_6m_agri','T_6m_agri']
EXPERIENCES={
    'A':(PIC,['secheresse','anom_t_djf'],'reine'),
    'B':(PIC,H,'reine'),
    'C':(PIC,HA,'reine'),
    'D':(STRESS,HA,'reine'),
    'C_moyenne':('ndvi_moyen',HA,'reine'),
    'D_pondere':('stress_pond_pct',HA,'reine'),
    'C_6mois':(PIC,SIX,'reine'),
    'D_6mois':(STRESS,SIX,'reine'),
    'C_tour':(PIC,HA,'tour'),
    'D_tour':(STRESS,HA,'tour'),
    'C_deux':(PIC,HA,'deux'),
    'D_deux':(STRESS,HA,'deux')
}
def load():
    p=pd.read_csv(D/'panel_SDM_67.csv',float_precision='round_trip').sort_values(['annee','id_num'])
    wt=read('W_67.csv',index_col=0)
    ids=wt.index
    assert ids.equals(wt.columns) and list(p.id_prov)==list(ids)*25
    q=wt.to_numpy()
    a=(q>0).astype(int)
    b=((a+a@a)>0).astype(float)
    np.fill_diagonal(b,0)
    r=read('W_rook_67.csv',index_col=0).loc[ids,ids].to_numpy()
    ww={'reine':q,'tour':r/r.sum(1)[:,None],'deux':b/b.sum(1)[:,None]}
    for k,w in ww.items():
        assert np.all(w>=0) and np.allclose(w.sum(1),1) and np.allclose(w.diagonal(),0)
        assert np.array_equal(w>0,w.T>0)
        df=pd.DataFrame(w,columns=ids)
        df.insert(0,'id_prov',ids)
        save(df,'W_'+k+'.csv',D)
    return p,ww

def within(a):
    return a-a.mean(0,keepdims=True)-a.mean(1,keepdims=True)+a.mean((0,1),keepdims=True)
def lag(x,w):
    if x.ndim==2:return x@w.T
    return np.matmul(w,x)
def data(p,experience):
    out,noms,mat=EXPERIENCES[experience]
    a=p[out].to_numpy().reshape(25,67)
    x=p[noms].to_numpy().reshape(25,67,len(noms))
    return a,x,noms,mat
def holm(p):
    i=np.argsort(p)
    q=np.zeros(len(p))
    q[i]=np.minimum(1,np.maximum.accumulate(np.array(p)[i]*(len(p)-np.arange(len(p)))))
    return q
def matriciel(beta,theta,rho,w):
    I=np.eye(len(w))
    return np.linalg.solve(I-rho*w,beta*I+theta*w)
def mode(y,x,w,noms,diagnostic=False):
    t,n,m=x.shape
    assert y.shape==(t,n) and w.shape==(n,n) and np.allclose(w.sum(1),1)
    # Projeter les effets de campagne et de province par deux bases de contrastes.
    A,B=helmert(t),helmert(n)
    P=B@w@B.T
    Z=np.concatenate([x,lag(x,w)],axis=2)
    X=np.column_stack([(A@z@B.T).ravel() for z in np.moveaxis(Z,2,0)])
    V=A@y@B.T
    v=V.ravel()
    q=(V@P.T).ravel()
    N=len(v)
    eig=np.linalg.eigvals(P)
    assert np.max(abs(eig.imag))<1e-7
    eig=eig.real
    M=np.column_stack([v,q])
    c,_,rank,_=np.linalg.lstsq(X,M,rcond=None)
    assert rank==2*m
    R=M-X@c
    h=R.T@R
    def det(r):return (t-1)*np.log1p(-r*eig).sum()
    def obj(r):
        ss=h[0,0]-2*r*h[0,1]+r*r*h[1,1]
        return N/2*np.log(ss/N)-det(r)
    def opt(f):
        grid=np.linspace(-.995,.995,41)
        i=int(np.argmin([f(g) for g in grid]))
        step=minimize_scalar(f,bounds=(grid[max(i-1,0)],grid[min(i+1,40)]),method='bounded',options={'xatol':1e-10})
        assert step.success and abs(step.x)<.994
        return float(step.x)
    rho=opt(obj)
    b=c[:,0]-rho*c[:,1]
    I=np.eye(n)
    U=np.linalg.solve(I-rho*w,I)
    UW=U@w
    out={'rho':rho}
    for j,var in enumerate(noms):
        beta,theta=b[j],b[m+j]
        S=beta*U+theta*UW
        local=np.trace(S)/n
        total=S.sum()/n
        assert np.isclose(total,(beta+theta)/(1-rho),rtol=1e-8,atol=1e-9)
        voisins=S[w>0].sum()/n
        effets={'beta':beta,'theta':theta,'direct':local,'voisins':voisins,'indirect':total-local,
                'au_dela':total-local-voisins,'total':total,'facteur':theta+rho*beta}
        out.update({var+'|'+k:v for k,v in effets.items()})
    if not diagnostic:return pd.Series(out)
    # Sous les restrictions de facteur commun, y et les X locaux sont filtrés ensemble.
    def rest(r):
        X0=X[:,:m]-r*X[:,m:]
        v0=v-r*q
        rr=v0-X0@np.linalg.lstsq(X0,v0,rcond=None)[0]
        return N/2*np.log(rr@rr/N)-det(r)
    lr=2*(rest(opt(rest))-obj(rho))
    u=within(y-rho*lag(y,w)-Z@b)
    mi=np.mean(np.sum(u*lag(u,w),axis=1)/np.sum(u**2,axis=1))
    fitted=y-u@U.T
    corr=np.corrcoef(within(Z).reshape(-1,m*2).T)
    logl=-obj(rho)-N/2*(np.log(2*np.pi)+1)
    diag={'rho':rho,'n_contrastes':N,'log_vraisemblance':logl,'AIC':-2*logl+2*(2*m+2),
          'corr_D_WD':corr[0,m],'VIF_D':np.linalg.inv(corr)[0,0],'I_innovation_moyen':mi,
          'corr_innovation_t_1':np.corrcoef(u[1:].ravel(),u[:-1].ravel())[0,1],
          'LR_facteur_commun':lr,'p_LR':stats.chi2.sf(lr,m),
          'min_ajuste':np.min(fitted),'max_ajuste':np.max(fitted),
          'hors_bornes_pct':np.sum((fitted<0)|(fitted>100)) if y.max()>1 else np.nan}
    return pd.Series(out),diag

def jk(y,x,w,noms,full,taille=1):
    t=len(y)
    assert t%taille==0
    k=t//taille
    rep=[]
    for j in range(k):
        ok=(np.arange(t)//taille)!=j
        rep.append(mode(y[ok],x[ok],w,noms))
    df=pd.DataFrame(rep)
    diff=df-df.mean()
    var=(k-1)/k*(diff.T@diff)
    se=np.sqrt(np.diag(var))
    p=2*stats.t.sf(abs(full/se),k-1)
    d=stats.t.ppf(.975,k-1)*se
    t=full.rename('estimation').to_frame()
    t['se']=se
    t['bas95']=full-d
    t['haut95']=full+d
    t['p']=p
    t['minimum_retraits']=df.min()
    t['maximum_retraits']=df.max()
    t['variable']=[s.split('|')[0] if '|' in s else 'spatial' for s in t.index]
    t['terme']=[s.split('|')[-1] for s in t.index]
    t['bloc']=taille
    terms=[v+'|facteur' for v in noms]
    b=full[terms].to_numpy()
    u=var.loc[terms,terms]
    m=len(terms)
    # Une approximation de Wald est réservée aux 25 groupes annuels.
    p_wald=stats.f.sf((b@np.linalg.solve(u,b))/m,m,k-1) if taille==1 else np.nan
    return t.reset_index(drop=True),df,p_wald

def perturbations(p,nom,y,x,w,noms,pars):
    h=[]
    for i,base in p.iloc[:len(w)].reset_index(drop=True).iterrows():
        mask=np.arange(len(w))!=i
        W=w[mask][:,mask].copy()
        z=W.sum(1)
        item={'modele':nom,'retire':base.province,'isolats':(z==0).sum()}
        if z.min()>0:
            b=mode(y[:,mask],x[:,mask,:],W/z[:,None],noms)
            for term in ['direct','voisins','indirect','total']:
                item[term]=b[noms[0]+'|'+term]
        h.append(item)
    return h
def toutes():
    p,mat=load()
    impact,diagnostics,loo,province,cartes=[],[],[],[],[]
    for label in EXPERIENCES:
        y,x,noms,m=data(p,label)
        w=mat[m]
        pars,diag=mode(y,x,w,noms,True)
        diag.update(modele=label,nb_liens=int((w>0).sum()//2),reponse=EXPERIENCES[label][0],matrice=m)
        for length in ([1,5] if label in ('A','B','C','D') else [1]):
            ts,rep,pf=jk(y,x,w,noms,pars,length)
            ts.insert(0,'modele',label)
            impact.append(ts)
            if length==1:
                diag['p_F_facteur_approx']=pf
                rep.insert(0,'annee_retiree',np.arange(2001,2026))
                rep.insert(0,'modele',label)
                loo.append(rep)
        diagnostics.append(diag)
        if label in ('A','C','D'):
            province+=perturbations(p,label,y,x,w,noms,pars)
            d=noms[0]
            S=matriciel(pars[d+'|beta'],pars[d+'|theta'],pars.rho,w)
            for j,ident in enumerate(p.id_prov.iloc[:67]):
                cartes.append(dict(modele=label,id_origine=ident,province=p.province.iloc[j],
                   direct=S[j,j],voisins=S[w[:,j]>0,j].sum(),indirect=S[:,j].sum()-S[j,j],total=S[:,j].sum()))
    g=pd.concat(impact,ignore_index=True)
    g['p_holm_6']=np.nan
    k=(g.bloc==1)&g.modele.isin(['A','C','D'])&g.variable.isin(['secheresse','D_DJF_agri'])&g.terme.isin(['direct','voisins'])
    assert k.sum()==6
    g.loc[k,'p_holm_6']=holm(g.loc[k,'p'].to_numpy())
    save(g,'estimations.csv')
    save(pd.DataFrame(diagnostics),'diagnostics.csv')
    save(pd.concat(loo,ignore_index=True),'retraits_annees.csv')
    save(pd.DataFrame(province),'retraits_provinces.csv')
    save(pd.DataFrame(cartes),'impacts_par_origine.csv')
    s=g[(g.bloc==1)&g.variable.isin(['D_DJF_agri','secheresse','D_6m_agri'])&g.terme.isin(['direct','voisins','indirect','total'])]
    save(s,'impacts_secheresse.csv')
    print(s[s.modele.isin(['A','B','C','D'])][['modele','terme','estimation','bas95','haut95','p','p_holm_6']].round(5).to_string(index=False))
    return g
if __name__=='__main__':toutes()
