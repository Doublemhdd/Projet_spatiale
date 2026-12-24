"""Contrôles complémentaires après le premier passage. Analyse exploratoire."""
from sdm import (np, pd, stats, O, D, load, data, mode, jk, perturbations, save, holm, HA, SIX, PIC, STRESS, within)

def comparer(p,ww,g):
    # Une correction élargie, limitée aux chocs pluviométriques et aux deux cibles H2-H3.
    groupe=g[(g.bloc==1)&g.variable.isin(['secheresse','D_DJF_agri','D_SON_agri','D_6m_agri'])&g.terme.isin(['direct','voisins'])].copy()
    assert len(groupe)==40
    groupe['p_holm_40']=holm(groupe.p.to_numpy())
    save(groupe,'multiplicite.csv')
    print(groupe.nsmallest(5,'p')[['modele','variable','terme','p','p_holm_40']].to_string(index=False))
    # Changement de saison, de réseau et de contrôle thermique.
    rows=[]
    for tag,yvar in [('NDVI',PIC),('stress',STRESS)]:
        y=p[yvar].to_numpy().reshape((25,67))
        for nam,vars_,net in [('6m',SIX,'reine'),('6m_tour',SIX,'tour'),('6m_deux',SIX,'deux'),
                                ('6m_T_separees',['D_6m_agri','T_DJF_agri','T_SON_agri'],'reine')]:
            w=ww[net]
            x=p[vars_].to_numpy().reshape((25,67,len(vars_)))
            b=mode(y,x,w,vars_)
            if nam=='6m':
                save(pd.DataFrame(perturbations(p,tag,y,x,w,vars_,b)),'retraits_provinces_6m_'+tag+'.csv')
            for taille in (1,5):
                a,_,_=jk(y,x,w,vars_,b,taille)
                a=a[a.variable.eq(vars_[0])&a.terme.isin(['direct','voisins','total','indirect'])].copy()
                a.insert(0,'variante',nam)
                a.insert(0,'reponse',tag)
                rows.append(a)
    save(pd.concat(rows),'sensibilite_6mois.csv')
    dl=[]
    # Part régularisée puis logit. Les effets restent sur l'échelle du logit.
    for reg in [.1,.5]:
        y,x,noms,mat=data(p,'D')
        yt=np.log((y+reg)/(100-y+reg))
        w=ww[mat]
        b=mode(yt,x,w,noms)
        for taille in [1,5]:
            a,_,_=jk(yt,x,w,noms,b,taille)
            a['lissage_pp']=reg
            dl.append(a)
    save(pd.concat(dl),'stress_logit.csv')
    # Comparer explicitement deux coefficients corrélés par le même jackknife.
    diff=[]
    for tag in ['C','D']:
        y,x,noms,mat=data(p,tag)
        b=mode(y,x,ww[mat],noms)
        for taille in [1,5]:
            a,reps,_=jk(y,x,ww[mat],noms,b,taille)
            n=len(reps)
            for term in ['direct','voisins','total']:
                d='D_SON_agri|'+term
                z='D_DJF_agri|'+term
                val=b[d]-b[z]
                r=reps[d]-reps[z]
                se=np.sqrt((n-1)/n*((r-r.mean())**2).sum())
                dv=stats.t.ppf(.975,n-1)*se
                diff.append([tag,taille,term,val,val-dv,val+dv,2*stats.t.sf(abs(val/se),n-1)])
    save(pd.DataFrame(diff,columns=['modele','bloc','terme','automne_moins_hiver','bas95','haut95','p']),'contraste_saisons.csv')
    # Diagnostic de prédictions de rendement contraintes à être non négatives.
    pred=pd.read_csv(O/'validation_HCP_par_ligne.csv')
    cv=pred.iloc[:,3:].clip(lower=0).sub(pred.rendement_qx_ha,axis=0).abs().mean().rename('MAE_apres_plancher_zero').reset_index()
    save(cv,'validation_HCP_plancher.csv')
if __name__=='__main__':
    p,ww=load()
    comparer(p,ww,pd.read_csv(O/'estimations.csv'))
