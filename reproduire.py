"""Réestimation hors ligne du panel puis des modèles hydrographiques."""
import os
import sys
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parent

def run(script):
    print('\n---',script,'---',flush=True)
    p=ROOT/script
    subprocess.run([sys.executable, '-B', p.name],cwd=p.parent,check=True)

def aligner():
    import pandas as pd
    from pandas.testing import assert_frame_equal
    a=ROOT/'analyse'
    b=ROOT/'bassins'
    for src,ref in [('donnees/panel_SDM_67.csv','panel_SDM_67.csv'),
                    ('resultats/estimations.csv','estimations.csv'),
                    ('resultats/diagnostics.csv','diagnostics.csv'),
                    ('sources/selection_75.csv','selection_75.csv'),
                    ('sources/W_67.csv','W_67.csv')]:
        left=pd.read_csv(a/src)
        right=pd.read_csv(b/'sources'/ref)
        if ref=='panel_SDM_67.csv':
            assert left.shape==(1675,34) and not left.isna().any().any()
            assert_frame_equal(left,right,check_exact=False,check_dtype=False,rtol=1e-8,atol=1e-8)
        elif ref in ('estimations.csv','diagnostics.csv'):
            # Vérifie le résultat central à pleine précision et identifie les mêmes variantes.
            assert list(left.columns)==list(right.columns) and left.shape==right.shape
            if ref=='estimations.csv':
                k=['modele','variable','terme','bloc']
                assert_frame_equal(left[k],right[k])
                # Les p, VIF et tests secondaires sont plus sensibles aux bibliothèques d'algèbre.
                assert_frame_equal(left[['estimation']],right[['estimation']],check_exact=False,rtol=5e-5,atol=5e-6)
            else:
                assert_frame_equal(left[['modele','rho']],right[['modele','rho']],check_exact=False,rtol=5e-5,atol=5e-6)
        else:assert_frame_equal(left,right,check_exact=False,rtol=1e-11,atol=1e-11)
    print('Panel, codes, réseau de référence et résultats communs vérifiés.',flush=True)

def verifier():
    import pandas as pd
    import numpy as np
    a=ROOT/'analyse'/'resultats'
    b=ROOT/'bassins'/'resultats'
    m=pd.read_csv(a/'Moran_annuel.csv')
    assert len(m)==25 and np.isclose(m.I_niveau.mean(),.763515,atol=.00001)
    assert np.isclose(m.I_ecart.mean(),.544814,atol=.00001)
    g=pd.read_csv(a/'estimations.csv').set_index(['modele','variable','terme','bloc'])
    assert np.isclose(g.loc[('C_6mois','D_6m_agri','direct',1),'estimation'],-.01874054,atol=.000005)
    h=pd.read_csv(b/'tests_H3.csv')
    assert np.isclose(h.query("test=='Impact_bassin' and modele=='C_6mois'").estimation.item(),-.006967,atol=.000005)
    t=pd.read_csv(a/'validation_HCP.csv').query("campagne_ecartee=='ensemble' and variables=='pic'")
    assert t.n.item()==498 and np.isclose(t.MAE_q_ha.item(),4.22325,atol=.0001)
    for nom in ['01_settat','02_reseaux','03_impacts','04_validation']:
        assert (ROOT/'rapport'/'Images'/(nom+'.pdf')).is_file()
        assert (ROOT/'rapport'/'Images'/'PNG'/(nom+'.png')).is_file()
        assert (ROOT/'medias'/(nom+'.png')).is_file()
    print('\nContrôles des chiffres du rapport réussis. Les quatre figures sont dans rapport/Images.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Conserver les assertions de Python pour les contrôles.')
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        os.environ[key]='1'
    run('analyse/lancer.py')
    aligner()
    run('bassins/lancer.py')
    run('illustrations.py')
    verifier()
