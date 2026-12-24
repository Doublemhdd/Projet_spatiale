"""Tests d'intégrité et contre-calculs pour les tableaux de l'étude."""
from sdm import np,pd,load,data,mode,O,D,EXPERIENCES
from base import verifier
from scipy.optimize import minimize_scalar

def tester():
    verifier()
    p,ww=load()
    t,n=25,67
    a=pd.read_csv(O/'estimations.csv')
    diag=pd.read_csv(O/'diagnostics.csv').set_index('modele')
    F=np.column_stack([np.tile(np.eye(n),(t,1)),np.repeat(np.eye(t)[:,1:],n,axis=0)])
    Q=np.linalg.qr(F, mode='reduced')[0]
    def proj(M):
        return M-Q@(Q.T@M)
    for tag in EXPERIENCES:
        y,x,noms,k=data(p,tag)
        w=ww[k]
        def stack(v): return np.concatenate([w@q for q in v],axis=0)
        Y=proj(y.ravel())
        WY=proj(stack(y))
        X=proj(np.column_stack([x.reshape(t*n,-1),stack(x)]))
        nt=(t-1)*(n-1)
        def likelihood(r,final=False):
            b=np.linalg.lstsq(X,Y-r*WY,rcond=None)[0]
            e=Y-r*WY-X@b
            ll=(t-1)*(np.linalg.slogdet(np.eye(n)-r*w)[1]-np.log(1-r))-nt/2*(np.log(2*np.pi*(e@e)/nt)+1)
            return (b,ll) if final else -ll
        rho=minimize_scalar(likelihood,bounds=(-.995,.995),method='bounded',options={'xatol':1e-10}).x
        b,ll=likelihood(rho,True)
        sub=a[(a.modele==tag)&(a.bloc==1)].set_index(['variable','terme'])
        np.testing.assert_allclose([rho,ll],[diag.loc[tag,'rho'],diag.loc[tag,'log_vraisemblance']],rtol=0,atol=5e-7)
        np.testing.assert_allclose(b,[sub.at[(v,m),'estimation'] for m in ['beta','theta'] for v in noms],atol=1e-6,rtol=1e-6)
        for z,var in enumerate(noms):
            # Perturbations d'une unité, une origine à la fois.
            v=x[0,:,z]
            def pred(v):
                return np.linalg.solve(np.eye(n)-rho*w,b[z]*v+b[z+len(noms)]*(w@v))
            ref=pred(v)
            delta=np.column_stack([pred(v+e)-ref for e in np.eye(n)])
            vals=[np.mean(np.diag(delta)),delta[w>0].sum()/n,(delta.sum()-np.trace(delta))/n,delta.sum()/n]
            np.testing.assert_allclose(vals,[sub.at[(var,key),'estimation'] for key in ['direct','voisins','indirect','total']],atol=3e-6,rtol=1e-6)
        if tag=='A':
            np.testing.assert_allclose([sub.at[('secheresse',key),'estimation'] for key in ['direct','voisins','total']],[-.008370698,-.00847594,-.025818758],atol=5e-7)
        print('Vérifié',tag)
    assert len(pd.read_csv(D/'appariement_HCP.csv'))==498
    assert len(pd.read_csv(O/'multiplicite.csv'))==40
    assert a.p_holm_6.notna().sum()==6
    print('Contrôles terminés.')
if __name__=='__main__':tester()
