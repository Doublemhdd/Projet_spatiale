"""Recrée les matrices et les résultats de l’étude à partir des tableaux du croisement spatial."""
import comparaisons
import controles
import figures

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Exécuter sans désactiver les assertions de Python.')
    controles.verifier_sources()
    comparaisons.main()
    controles.verifier()
    figures.produire()
    print('Les tableaux et figures ont été régénérés et les contrôles ont réussi.')
