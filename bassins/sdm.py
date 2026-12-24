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
    'C':(PIC,HA,'reine'),
    'D':(STRESS,HA,'reine'),
    'C_6mois':(PIC,SIX,'reine')
}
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
