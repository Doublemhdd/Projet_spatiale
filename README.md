# Projet_spatiale

Une sécheresse locale affecte-t-elle les cultures des provinces voisines ? Nous étudions cette question dans 67 provinces et préfectures du Maroc de 2001 à 2025, à partir de données satellitaires traitées dans Google Earth Engine et d’un modèle de Durbin spatial (SDM).

## Chocs de sécheresse et diffusion spatiale de l’activité agricole au Maroc

**INSEA · Économétrie spatiale · Groupe 7 · 2001–2025**

[Rapport en quatre pages](rapport/etude.pdf) · [Carnet principal](analyse/Analyse_SDM.ipynb) · [Carnet hydrographique](bassins/Explorer_SDM.ipynb) · [Panel](analyse/donnees/panel_SDM_67.csv) · [Matrice de contiguïté](analyse/donnees/W_reine.csv) · [Matrice hydrographique](bassins/donnees/W_H.csv)

Pour distinguer une possible transmission du choc d’une exposition commune au manque de pluie, nous comparons deux définitions du voisinage, la contiguïté administrative et le partage d’un bassin versant.

Nous croisons les mesures de végétation agricole issues de MODIS avec les précipitations CHIRPS et les températures ERA5. Le panel couvre 25 campagnes agricoles. Le modèle inclut des effets fixes de territoire et de campagne.

Un déficit de pluie de septembre à février est associé à un pic de végétation plus faible dans le territoire touché. Malgré la forte ressemblance des trajectoires agricoles voisines, les estimations ne permettent pas d’établir que le choc se transmet d’un territoire à l’autre.

![À Settat, la pluie de septembre à février passe de 263 à 116 mm entre les récoltes de 2021 et de 2022. Le pic de NDVI passe de 0,708 à 0,477.](medias/01_settat.png)

*Settat. Les cartes donnent le NDVI au pic agricole de chaque campagne. Les courbes montrent les quatre composites de printemps. Calculs à partir de MODIS, de WorldCover et de CHIRPS.*

## Résultats

| Question | Résultat | Interprétation |
|---|---|---|
| H1. Les territoires proches évoluent-ils ensemble ? | Moran moyen de 0,764 en niveau et 0,545 après retrait des effets fixes. Pour les moyennes, p = 0,0001 sur 9 999 permutations. | Les trajectoires des cultures présentent une forte proximité spatiale. |
| H2. Une province touchée subit-elle une baisse du pic de NDVI ? | Impact direct du déficit hivernal de −0,0066 (p = 0,354). Pour le cumul de septembre à février, −0,0187 [−0,0293 à −0,0082]. | Le déficit cumulé présente l’association locale la plus nette. L’inférence par blocs de cinq ans donne p = 0,052 pour le cumul avec la contiguïté reine. |
| H3. Le choc atteint-il les voisins ? | Sur six mois, le cumul sur les voisins contigus dans Q vaut −0,0119 (p = 0,120). Sur les voisins de bassin dans H, il vaut −0,0070 (p = 0,552). | La diffusion reste incertaine. L’absence de significativité laisse ouverte la possibilité d’une transmission. |

Les valeurs indiquent des points de NDVI pour une baisse d’une unité du SPI. Elles n’autorisent aucune conversion directe en pertes de revenu ou en tonnes de récolte. Le [tableau complet des impacts](analyse/resultats/estimations.csv) sépare les coefficients structurels, la réponse directe, la réponse des voisins et la somme sur les 66 autres territoires.

![Intervalles de confiance des impacts locaux et cumulés pour les voisins](medias/03_impacts.png)

## Comment lire les deux réseaux

La matrice Q retient les territoires qui partagent une frontière ou un sommet. La matrice H combine les parts agricoles qui se drainent vers un même exutoire. Les poids de leurs lignes somment à un, avec une diagonale nulle. La ligne i décrit les territoires qui entrent dans l’exposition de i. Un choc en j se lit dans la colonne j de la matrice des impacts du SDM.

![Settat a sept voisins contigus et dix-neuf territoires reliés par un exutoire commun.](medias/02_reseaux.png)

*Extrait centré sur Settat. Le décompte inclut les liens hors champ. Sur 465 paires hydrographiques, 314 sont non contiguës. Fond geoBoundaries, © contributeurs OpenStreetMap. HydroBASINS, © WWF.*

La comparaison à destinations identiques et l’orientation amont-aval sont documentées dans [le protocole hydrographique](bassins/PROTOCOLE.md) et [les tests de H3](bassins/resultats/tests_H3.csv). Les unités de drainage ne mesurent ni les transferts d’irrigation, ni les échanges agricoles.

## Du pixel au territoire

- **Sélection.** 75 provinces et préfectures au départ. Six sans pixel admissible et deux sous le seuil de 100 pixels. Le panel équilibré comprend 67 territoires sur 25 campagnes, soit 1 675 lignes. Voir [la sélection détaillée](analyse/sources/selection_75.csv).
- **Traitement satellitaire.** Le masque fixe retient les pixels MODIS dont au moins la moitié est cultivée. Les 67 territoires représentent 109 852 700 couples pixel-date potentiels. Aux seules dates des pics, Google Earth Engine comptabilise 26 815 570 mesures de pixels valides. Ces mesures alimentent les agrégats. Elles ne constituent pas des observations économétriques indépendantes.
- **Hydrographie.** Le traitement géographique local rattache 1 098 580 pixels agricoles à 415 sous-bassins. La grille locale diffère de 53 pixels du masque GEE des territoires retenus. Voir [les contrôles de cohérence](bassins/README.md).
- **Climat.** Les précipitations CHIRPS et les températures ERA5 sont pondérées par les surfaces agricoles. Le SPI est ajusté sur la référence 1991–2020. Pour le printemps 2022, les fenêtres saisonnières couvrent septembre à novembre 2021 puis décembre 2021 à février 2022.
- **Validation.** Sur 498 couples territoire-campagne du HCP entre 2017 et 2024, le pic de NDVI réduit de 27,7 % l’erreur absolue moyenne par rapport à la moyenne locale des autres années. Cet exercice est rétrospectif. Les rendements ne sont pas utilisés pour estimer le SDM.

![Validation du NDVI et erreur en quintaux par hectare](medias/04_validation.png)

## Reproduire les calculs

Les résultats sont consultables sans installation. Pour les recalculer, utiliser Python 3.12 dans le répertoire racine du projet. Les quatre dépendances numériques sont listées dans [requirements.txt](requirements.txt).

```bash
python -m pip install -r requirements.txt
python reproduire.py
```

Cette commande exécute successivement les deux études en gardant leurs modules séparés. Elle compare les clés, les matrices et les estimations communes, reconstruit les quatre figures du rapport et teste les principaux chiffres. Les CSV et graphiques de même nom sont régénérés. Les PDF de synthèse et les sorties archivées des carnets correspondent à la version livrée. Pour régénérer seulement les quatre figures à partir des résultats inclus, lancer `python illustrations.py`. Les PDF se trouvent dans [rapport/Images](rapport/Images), les PNG haute résolution dans [rapport/Images/PNG](rapport/Images/PNG) et les aperçus dans [medias](medias). Pour actualiser le rapport après modification, compiler deux fois [main.tex](rapport/main.tex) avec pdfLaTeX dans le dossier `rapport`, puis copier le résultat `main.pdf` sous le nom `etude.pdf`. Les valeurs de la rédaction et du tableau sont à vérifier si les données changent.

Les deux dossiers comportent des spécifications communes. Les 12 calculs de l’étude de base et les 18 comparaisons hydrographiques ne représentent donc pas 30 preuves indépendantes. La procédure contrôle l’égalité du panel régénéré avec la copie d’entrée archivée du volet hydrographique avant d’estimer ce second volet.

| Dossier | Contenu et guide |
|---|---|
| [analyse](analyse/README.md) | 25 exports GEE, entrées climatiques mensuelles, agrégats MODIS, contrôle de Settat, données HCP, carnet, SDM, permutations de Moran, contrôles de sensibilité et validation. |
| [bassins](bassins/README.md) | Contours, rasters agricoles, tableaux de croisement, matrices Q, H, S, L, G, U et V, estimations et vérifications. |
| [rapport](rapport) | Étude collective en quatre pages, sources LaTeX et figures. La page de titre présente les cinq auteurs. Voir le [guide de compilation](rapport/LIRE_MOI.md). |
| [medias](medias) | Aperçus des figures pour le README. |

**Périmètre de réplication.** Les estimations repartent des exports GEE, des séries climatiques agrégées et des croisements hydrographiques inclus. Les images nationales brutes ne sont pas redistribuées. Pour refaire la collecte, voir le [script GEE](analyse/sources/gee/reproduire.js) et le [fond administratif compressé](analyse/sources/gee/Provinces_Maroc_75.zip). Remplacer le chemin d’actif par celui de son projet. Le [croisement SIG facultatif](bassins/croisement.py) utilise le ZIP HydroBASINS Afrique v1.c en téléchargement séparé. Les scripts des données de base et de l’extension précisent les contrôles et les limites.

## Équipe

SIDIABDOULLAH Lalla · YAHYA Mohamed Yahya · DIAKITE Salimata · ADJOH Komlan Matthania · SIDI Mohamed

## Références

- [Şengül Abedı (2026)](https://doi.org/10.3389/fsufs.2026.1787061). SDM à effets fixes, contiguïté reine et décomposition des impacts.
- [Baylis, Paulson et Piras (2011)](https://doi.org/10.1017/S1074070800004326). Analyse spatiale de panels agricoles.
- [Boumahdi et González Pandiella (2026)](https://doi.org/10.1787/f2a165e7-en). Mesure satellitaire de la sécheresse à une échelle infrarégionale.
- [Lehner et Grill (2013)](https://doi.org/10.1002/hyp.9740). Hydrographie et chemins de drainage.

**Crédits des données.** NASA MODIS MOD13Q1.061, ESA WorldCover 2020, CHIRPS v3, ERA5 via Open-Meteo et [annuaires du HCP](https://www.hcp.ma/downloads/Annuaires-statistiques-du-Maroc-Format-Excel_t22392.html). Voir les [sources et conditions de réutilisation](analyse/README.md#6-sources-et-crédits-des-données) et la [mention HydroSHEDS](bassins/ATTRIBUTION_HydroSHEDS.txt). Données géographiques dérivées de [© contributeurs OpenStreetMap](https://www.openstreetmap.org/copyright) via geoBoundaries, sous [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/).
