"""Concordance avec les rendements HCP, sur les mêmes couples disponibles."""
from sdm import np,pd,stats,save,read,D,O,HA,PIC,STRESS
def residualiser(frame,variables):
    F=pd.get_dummies(frame[['id_prov','annee']].astype(str),drop_first=False,dtype=float).to_numpy()
    a=frame[variables].to_numpy()
    return a-F@np.linalg.lstsq(F,a,rcond=None)[0]
def hcp(p):
    raw=read('hcp/provinces_2017_2024.csv')
    d=raw[raw.comparable==1].copy()
    assert len(d)==498 and d.id_prov.nunique()==67 and d.a_revoir.sum()==0
    assert np.allclose(d.rendement_qx_ha,d.production_milliers_qx/d.superficie_milliers_ha,atol=1e-6)
    y='rendement_qx_ha'
    reg=[PIC,'ndvi_moyen',STRESS]
    cols=['id_prov','annee']
    q=d[cols+[y,'edition','ligne']].merge(p[cols+['province']+reg+HA],on=cols,validate='1:1')
    assert len(q)==498 and q.groupby('id_prov').annee.nunique().min()>=2
    save(q,'appariement_HCP.csv',D)
    nat=read('hcp/national_2001_2024.csv')[['annee',y]]
    moy=pd.DataFrame([{'annee':an,**{k:np.average(r[k],weights=r.km2_masque_local) for k in reg}} for an,r in p.groupby('annee')])
    nat=nat.merge(moy,on='annee',validate='1:1')
    assert len(nat)==24
    save(nat,'comparaison_nationale.csv')
    a=residualiser(q,[y]+reg)
    b=residualiser(q.assign(annee=0),[y]+reg)
    corr=[]
    for j,col in enumerate(reg,1):
        corr.append(dict(indicateur=col,n=len(q),corr_brute=q[y].corr(q[col]),
              corr_intra=np.corrcoef(b[:,0],b[:,j])[0,1],corr_deux_effets=np.corrcoef(a[:,0],a[:,j])[0,1],
              corr_nationale=nat[col].corr(nat[y]),corr_rangs=stats.spearmanr(q[y],q[col]).statistic))
    save(pd.DataFrame(corr),'concordance_HCP.csv')
    # Réserver tour à tour une campagne entière. La moyenne locale provient du seul entraînement.
    cv={'moyenne_locale':[],'climat':HA,'pic':[PIC],'stress':[STRESS],'pic_stress':[PIC,STRESS],'climat_pic_stress':HA+[PIC,STRESS]}
    res=q[cols+[y]].copy()
    for an in sorted(q.annee.unique()):
        train=q[q.annee!=an]
        test=q[q.annee==an]
        means=train.groupby('id_prov')[[y]+reg+HA].mean()
        bases=means.loc[test.id_prov]
        for nom,vars_ in cv.items():
            pred=bases[y].to_numpy().copy()
            if vars_:
                u=train[vars_+[y]]-train.groupby('id_prov')[vars_+[y]].transform('mean')
                fit=np.linalg.lstsq(u[vars_].to_numpy(),u[y].to_numpy(),rcond=None)[0]
                pred+=(test[vars_].to_numpy()-bases[vars_].to_numpy())@fit
            res.loc[test.index,nom]=pred
    assert res.notna().all().all()
    save(res,'validation_HCP_par_ligne.csv')
    err=[]
    for an,data in [('ensemble',res)]+list(res.groupby('annee')):
        ref=abs(data.moyenne_locale-data[y]).mean()
        for model in cv:
            e=data[model]-data[y]
            err.append([an,model,len(e),abs(e).mean(),np.sqrt(np.mean(e**2)),100*(1-abs(e).mean()/ref),(data[model]<0).sum()])
    df=pd.DataFrame(err,columns=['campagne_ecartee','variables','n','MAE_q_ha','RMSE_q_ha','gain_MAE_pct','negatifs'])
    save(df,'validation_HCP.csv')
    print(pd.DataFrame(corr).round(4).to_string(index=False))
    print(df.iloc[:6].round(4).to_string(index=False))
if __name__=='__main__':hcp(pd.read_csv(D/'panel_SDM_67.csv',float_precision='round_trip'))
