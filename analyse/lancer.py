"""Lancer avec python lancer.py après décompression dans un dossier modifiable."""
import sdm
import base
import validation
import audit
import figures
import controles
import moran
if __name__=='__main__':
    base.preparer()
    g=sdm.toutes()
    panel,w=sdm.load()
    moran.calculer(panel,w['reine'])
    validation.hcp(panel)
    audit.comparer(panel,w,g)
    figures.produire()
    controles.tester()
    print('Tableaux, données et figures reproduits.')
