"""SDM à une matrice et contrôles de climat sur plusieurs réseaux."""
from sdm import np,pd,mode,data,stats,save,D,O,read,lag,within,helmert,holm,minimize_scalar
from reseaux import construire
from scipy.sparse.csgraph import connected_components

def sdms(y,x,noms,w,mat,full=False):
    W=w[mat]
    if full:
        b,d=mode(y,x,W,noms,True)
    else:b=mode(y,x,W,noms)
    I=np.eye(len(W))
    F=np.linalg.solve(I-b['rho']*W,I)
    # Les mêmes destinataires sont examinés dans tous les modèles.
    dest={'sur_Q':w['Q']>0,'sur_H':w['H']>0,
          'sur_H_sans_Q':(w['H']>0)&(w['Q']==0),'sur_Q_et_H':(w['H']>0)&(w['Q']>0)}
    for var in noms:
        M=F@(b[var+'|beta']*I+b[var+'|theta']*W)
        for lab,z in dest.items():b[var+'|'+lab]=M[z].sum()/len(W)
        np.testing.assert_allclose(b[var+'|sur_H'],b[var+'|sur_H_sans_Q']+b[var+'|sur_Q_et_H'],atol=2e-11)
    if not full:return b
    h=np.array([b[j+'|beta'] for j in noms])
    hh=np.array([b[j+'|theta'] for j in noms])
    u=within(y-b.rho*lag(y,W)-x@h-lag(x,W)@hh)
    for k in ['Q','H','S']:
        d['Moran_residus_'+k]=np.mean(np.sum(u*lag(u,w[k]),axis=1)/(u*u).sum(1))
    d['BIC']=-2*d['log_vraisemblance']+(2*len(noms)+2)*np.log(d['n_contrastes'])
    return b,d

def addition(y,x,noms,w,typ,full=False):
    """SDM géographique enrichi. Paramètres des expositions additionnelles, sans les confondre avec des impacts."""
    T,n,m=x.shape
    A,B=helmert(T),helmert(n)
    Q=w['Q']
    P=B@Q@B.T
    eig=np.linalg.eigvals(P).real
    V=A@y@B.T
    Y=V.ravel()
    WY=(V@P.T).ravel()
    reg=[x,lag(x,Q)]
    tags=['beta','theta_Q']
    if typ=='QH':
        reg+=[lag(x,w['H'])]
        tags+=['theta_H']
    else:
        # Des lignes nulles désignent l'absence de liaison orientée. Retirer le climat
        # moyen national avant application de U et V évite de leur imputer un niveau national.
        xc=x-x.mean(axis=1,keepdims=True)
        reg.extend([lag(xc,w['U']),lag(xc,w['V'])])
        tags+=['theta_amont','theta_aval']
    Z=np.concatenate(reg,axis=2)
    X=np.column_stack([(A@z@B.T).ravel() for z in np.moveaxis(Z,2,0)])
    vals=np.column_stack([Y,WY])
    c,_,rk,_=np.linalg.lstsq(X,vals,rcond=None)
    assert rk==X.shape[1]
    residual=vals-X@c
    G=residual.T@residual
    def f(r):
        return len(Y)/2*np.log((G[0,0]-2*r*G[0,1]+r*r*G[1,1])/len(Y))-(T-1)*np.log1p(-r*eig).sum()
    grid=np.linspace(-.995,.995,51)
    i=np.argmin([f(z) for z in grid])
    opt=minimize_scalar(f,bounds=(grid[max(0,i-1)],grid[min(50,i+1)]),method='bounded',options={'xatol':1e-10})
    assert opt.success and abs(opt.x)<.994
    r=opt.x
    coef=c[:,0]-r*c[:,1]
    b={'rho':r}
    for j,t in enumerate(tags):
        for k,name in enumerate(noms):b[name+'|'+t]=coef[j*m+k]
    if typ=='QUV':
        for name in noms:b[name+'|amont_moins_aval']=b[name+'|theta_amont']-b[name+'|theta_aval']
    if not full:return pd.Series(b)
    ll=-f(r)-len(Y)/2*(np.log(2*np.pi)+1)
    K=X.shape[1]+2
    u=within(y-r*lag(y,Q)-Z@coef)
    diag=dict(rho=r,log_vraisemblance=ll,AIC=-2*ll+2*K,BIC=-2*ll+K*np.log(len(Y)),n_contrastes=len(Y))
    for k in ['Q','H','S']:
        diag['Moran_residus_'+k]=np.mean(np.sum(u*lag(u,w[k]),axis=1)/(u*u).sum(1))
    return pd.Series(b),diag

def estim(y,x,noms,w,mat,modele):
    fn=addition if mat in ('QH','QUV') else sdms
    b,diag=fn(y,x,noms,w,mat,True)
    diag.update(modele=modele,reseau=mat)
    tables=[]
    compare=[]
    for bloc in (1,5):
        k=len(y)//bloc
        rep=[]
        for z in range(k):
            ok=(np.arange(len(y))//bloc)!=z
            rep.append(fn(y[ok],x[ok],noms,w,mat))
        draws=pd.DataFrame(rep)
        assert draws.notna().all().all()
        se=np.sqrt((k-1)/k*((draws-draws.mean())**2).sum())
        dv=se*stats.t.ppf(.975,k-1)
        out=pd.DataFrame(dict(estimation=b,erreur_type=se,bas95=b-dv,haut95=b+dv,
                              p=2*stats.t.sf(np.abs(b/se.where(se>1e-13)),k-1),
                              min_retrait=draws.min(),max_retrait=draws.max()))
        out['variable']=[s.split('|')[0] if '|' in s else 'spatial' for s in out.index]
        out['terme']=[s.split('|')[-1] for s in out.index]
        out.insert(0,'modele',modele)
        out.insert(1,'reseau',mat)
        out.insert(2,'bloc',bloc)
        tables.append(out.reset_index(drop=True))
        if mat in ['Q','H']:
            for j in noms:
                if j.startswith('T_') or j=='anom_t_djf':continue
                for r in ['sur_Q','sur_H','indirect']:
                    compare.append([modele,j,r,mat,bloc,b[j+'|'+r],*draws[j+'|'+r].to_list()])
    return pd.concat(tables),diag,compare

def cibles(out):
    tests=[]
    for cat,mat,t in [('Impact_bassin','H','sur_H'),('Climat_H_ajoute','QH','theta_H'),('Sens_amont_aval','QUV','amont_moins_aval')]:
        temp=[]
        for label,var in [('C','D_DJF_agri'),('C','D_SON_agri'),('C_6mois','D_6m_agri')]:
            r=out[(out.modele==label)&(out.reseau==mat)&(out.variable==var)&(out.terme==t)].sort_values('bloc')
            assert len(r)==2
            u,v=r.iloc[0],r.iloc[1]
            temp.append(dict(test=cat,modele=label,variable=var,terme=t,estimation=u.estimation,bas95=u.bas95,haut95=u.haut95,
                             p=u.p,p_bloc5=v.p,bas95_bloc5=v.bas95,haut95_bloc5=v.haut95))
        a=pd.DataFrame(temp)
        a['p_holm3']=holm(a.p.values)
        tests.append(a)
    tab=pd.concat(tests,ignore_index=True)
    tab['p_holm9']=holm(tab.p.values)
    return tab

def differences(c):
    # Contraste apparié entre H et Q sur un même groupe de destinataires.
    a={}
    for label,var,terme,mat,bloc,v,*vec in c:
        k=(label,var,terme,bloc)
        a.setdefault(k,{})[mat]=(v,np.array(vec))
    rows=[]
    for (label,var,term,bloc),d in a.items():
        val=d['H'][0]-d['Q'][0]
        s=d['H'][1]-d['Q'][1]
        n=len(s)
        se=np.sqrt((n-1)/n*((s-s.mean())**2).sum())
        dv=stats.t.ppf(.975,n-1)*se
        rows.append([label,var,term,bloc,val,se,val-dv,val+dv,2*stats.t.sf(abs(val/se),n-1)])
    save(pd.DataFrame(rows,columns=['modele','variable','destinataires','bloc','H_moins_Q','se','bas95','haut95','p']),'contrastes_H_Q.csv')

def main():
    p,w,_=construire()
    allcoef,diagnostics,compar=[],[],[]
    for label in ['C','C_6mois','A','D']:
        y,x,noms,_=data(p,label)
        for mat in (['Q','H','S','L','G','QH','QUV'] if label in ['C','C_6mois'] else ['Q','H']):
            r,d,e=estim(y,x,noms,w,mat,label)
            allcoef.append(r)
            diagnostics.append(d)
            compar.extend(e)
            print('Estimé',label,mat,flush=True)
    a=pd.concat(allcoef,ignore_index=True)
    save(a,'estimations.csv')
    save(pd.DataFrame(diagnostics),'diagnostics_SDM.csv')
    t=cibles(a)
    save(t,'tests_H3.csv')
    differences(compar)
    s=a[(a.bloc==1)&a.terme.isin(['direct','voisins','indirect','total','sur_Q','sur_H','sur_H_sans_Q'])&a.variable.isin(['D_DJF_agri','D_SON_agri','D_6m_agri','secheresse'])]
    save(s,'impacts_secheresse.csv')
    print(t.round(5).to_string(index=False))
if __name__=='__main__':main()
