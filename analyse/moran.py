"""Mesure globale avant et après retrait des effets fixes."""
from sdm import np,pd,save,holm,within,PIC

def lag(a,w):return a @ w.T

def moran(a,w):
    z=a-a.mean(-1,keepdims=True)
    return (w.shape[0]/w.sum())*(z*lag(z,w)).sum(-1)/(z*z).sum(-1)

def permutations(a,w,nperm=9999,graine=20261223):
    # Une même permutation des étiquettes territoriales sur les 25 années.
    # Chaque trajectoire reste intacte. Alternative positive annoncée dans H1.
    T,N=a.shape
    rng=np.random.default_rng(graine)
    reel=moran(a,w)
    simul=np.empty((nperm,T))
    for start in range(0,nperm,160):
        n=min(nperm-start,160)
        order=np.array([rng.permutation(N) for _ in range(n)])
        vals=a[:,order].transpose(1,0,2)
        simul[start:start+n]=moran(vals,w)
    p=(1+(simul>=reel).sum(0))/(nperm+1)
    q=(1+(simul.mean(1)>=reel.mean()).sum())/(nperm+1)
    return reel,p,holm(p),q

def calculer(p,w):
    a=p[PIC].to_numpy().reshape(25,67)
    tab=pd.DataFrame({'annee':range(2001,2026)})
    for nom,y in [('niveau',a),('ecart',within(a))]:
        v,ps,ph,q=permutations(y,w)
        tab['I_'+nom]=v
        tab['p_'+nom]=ps
        tab['p_Holm_'+nom]=ph
        tab['p_sur_la_moyenne_'+nom]=q
        print(nom, v.mean(), q)
    save(tab,'Moran_annuel.csv')
