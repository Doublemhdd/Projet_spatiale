# Sécheresse au Maroc et proximité hydrographique

Cette extension conserve le panel de 67 territoires observés entre 2001 et 2025, les deux effets fixes et le modèle de Durbin spatial (SDM) du projet initial. Elle évalue la troisième hypothèse du projet. Un choc dans une province est-il associé à des variations du pic de végétation chez les autres provinces de son bassin ?

## Résultat à retenir

Avec H, la baisse d’une unité du SPI de septembre à février est associée à −0,0243 point de NDVI dans le territoire touché. On estime à −0,0070 la somme des variations chez ses voisins de bassin, avec un intervalle à 95 % de −0,0308 à +0,0169. Le signe des retombées reste incertain. Avec les mêmes destinations, la différence entre les estimations H et Q vaut +0,0094 (p = 0,192). Le modèle saisonnier Q reste la référence. Les tests hydrologiques sont exploratoires.

## Utilisation

Lire `Maroc_SDM_Bassins.pdf` puis ouvrir `Explorer_SDM.ipynb` dans Jupyter ou VS Code pour examiner les voisins d’une province, reconstruire H, réestimer deux modèles et calculer les impacts. Tous les tableaux sont déjà disponibles. Pour reproduire les 18 estimations et les figures, décompresser l’archive et exécuter ces deux commandes dans le dossier qui contient ce guide.

```bash
python -m pip install -r requirements.txt
python lancer.py
```

Cette commande vérifie les empreintes des sources, écrit les CSV dans `donnees` et `resultats`, contrôle les estimations et produit les deux graphiques dans `figures`. Le rapport et les sorties enregistrées du carnet restent ceux de cette version. Les estimations fonctionnent hors ligne après installation des dépendances. Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 et Matplotlib 3.10.8 ont servi aux tests. Les écarts d’arrondi peuvent varier selon les bibliothèques numériques.

## Où trouver les fichiers utiles

| Fichier | Contenu |
|---|---|
| `sources/panel_SDM_67.csv` | 1 675 observations ordonnées par année puis par `id_num`. Clé unique `id_prov`, `annee`. |
| `sources/selection_75.csv` | 75 territoires étudiés à la collecte. Six territoires n’avaient aucun pixel admissible et deux en avaient moins de 100. |
| `donnees/W_Q.csv` et `donnees/W_H.csv` | Matrices 67 × 67. La première colonne contient les identifiants. Utiliser `pd.read_csv(fichier, index_col=0)`. |
| `donnees/liens.csv` | Pour chaque paire reliée par au moins un réseau, noms, codes, scores bruts et poids normalisés. Les autres paires ont des poids nuls. |
| `donnees/profil_territoires.csv` | Effectif agricole, couverture conservée après le filtre côtier, exutoire dominant et nombre de voisins. |
| `donnees/parts_exutoires_H.csv` | Parts des cultures de chaque territoire par exutoire retenu. |
| `resultats/tests_H3.csv` | Trois tests d’impact sur H et six tests de coefficients supplémentaires. |
| `resultats/estimations.csv` | Tous les coefficients, impacts, retraits, intervalles et valeurs p pour chaque réseau. |
| `resultats/impacts_secheresse.csv` | Sélection lisible des principaux impacts de sécheresse avec retraits annuels. |
| `resultats/contrastes_H_Q.csv` | Écarts appariés H moins Q pour les mêmes territoires destinataires. |
| `resultats/diagnostics_SDM.csv` et `resultats/diagnostic_reseaux.csv` | Qualité d’ajustement, autocorrélation résiduelle et propriétés des réseaux. |

Les CSV sont encodés en UTF-8 avec séparateur virgule et point décimal. Les noms des lignes et colonnes sont les codes des territoires. Ne jamais retrier un axe seul. La ligne i décrit la province réceptrice. La colonne j est l’origine du choc. Pour le profil d’exposition de Settat, lire sa ligne. Pour simuler un choc survenu à Settat, lire sa colonne dans la matrice des impacts du modèle.

## 1. Traitement des mesures satellitaires

Le calcul repart du panel final de l’étude précédente. Les exports MODIS de Google Earth Engine (GEE) comptabilisent 26 815 570 observations de pixels aux dates de pic des 67 territoires. On peut retrouver ce chiffre par la somme de `pixels_pic`. La fenêtre de chaque printemps comporte quatre composites commençant aux jours 65, 81, 97 et 113. La moyenne territoriale est pondérée par la fraction cultivée des pixels de bonne qualité. Il faut au moins 50 % de couverture agricole pour une date et deux dates valides pour une campagne. `ndvi_pic_ma` retient le maximum des moyennes admissibles.

Le nouveau calcul géographique exploite localement trois rasters de fractions cultivées sur grille MODIS, issus de la classe 40 de WorldCover 2020. Le centre du pixel détermine son appartenance territoriale. Le seuil de fraction cultivée est de 50 %. Les 1 098 580 pixels admissibles représentent environ 50 148 km² de cultures pondérées. Ce décompte correspond exactement au masque local par territoire. Il diffère de 53 pixels du total de 1 098 527 de GEE, issu d’un calcul de grille distinct. Les fractions du GeoTIFF sont tronquées au millième. L’écart maximal de surface par rapport aux fractions locales précises est inférieur à 0,079 %.

Le masque est fixe et rétrospectif. Il ne suit pas les changements d’assolement ou d’irrigation. L’effectif statistique reste de 1 675 observations. La présente archive reprend les mesures du panel sans relancer les exports distants. Elle inclut les rasters du masque, les contours et les croisements utiles à cette extension. Le projet initial conserve l’extraction du NDVI et les séries de climat mensuel.

## 2. Construire les réseaux

HydroBASINS Afrique v1.c décrit des unités de drainage naturel. Elles diffèrent des périmètres des agences de bassin et des transferts d’eau gérés. Le choix des réseaux et les trois familles de tests figurent dans `PROTOCOLE.md`. Ce protocole interne a été établi après examen des résultats initiaux et des géométries, avant l’estimation hydrographique.

Chaque pixel retenu a été rattaché une seule fois à chacun des niveaux 8 et 6. Au niveau 8, 415 sous-bassins sont présents. Pour H, on écarte les 33 unités regroupant de petits drainages côtiers (`COAST = 1`), soit 6,78 % de la surface calculée. Les 382 autres sous-bassins rejoignent 49 exutoires `NEXT_SINK`, y compris des dépressions intérieures. Les 67 territoires restent reliés. Le filtre est localement important. Pour M’diq-Fnideq, environ 10 % de la surface agricole subsiste. Toutes les lignes de H ont néanmoins le même poids total. La variante L réintroduit les regroupements.

Pour un territoire i et un exutoire b, p(i,b) désigne la surface agricole drainée vers b divisée par la surface agricole totale admissible de i, avant filtre côtier. Pour deux territoires distincts i et j, le score est la somme sur b de p(i,b) × p(j,b). Après annulation de la diagonale, on divise chaque ligne par sa somme. Les scores bruts sont symétriques. Les poids normalisés ne le sont généralement plus. Un lien de très faible poids compte dans le nombre de paires. Les 314 paires sans frontière commune dans H reçoivent ensemble 40,9 % du poids du réseau.

| Code | Définition | Utilisation |
|---|---|---|
| Q | Contiguïté reine, frontière ou sommet, 163 paires | Référence géographique |
| H | Exutoire commun au niveau 8, hors regroupements côtiers, 465 paires | Test principal de H3 par bassin |
| S | Sous-bassin commun au niveau 8, même filtre, 201 paires | Proximité fine |
| L | Exutoire au niveau 8, regroupements inclus, 469 paires | Sensibilité au filtre |
| G | Exutoire au niveau 6, regroupements inclus, 551 paires | Sensibilité au découpage. Le filtre strict isolerait 12 territoires à ce niveau. |
| U, V | Exposition aux sous-bassins d’amont et d’aval, hors regroupements côtiers | Contrastes climatiques dans QUV |

U utilise les chemins `NEXT_DOWN` entre sous-bassins distincts pour lesquels les deux extrémités sont agricoles et non regroupées. Le code s’arrête à l’exutoire, aux dépressions endoréiques ou au changement de système de drainage. Les 1 773 relations orientées entre sous-bassins produisent 439 relations entre provinces hors diagonale. V renverse les scores bruts, puis renormalise. Les 9 lignes sans origine amont et 10 sans origine aval demeurent nulles. Une paire de provinces peut être reliée dans les deux sens si leurs terres occupent plusieurs sous-bassins.

## 3. Reproduire le croisement géographique facultatif

Les quatre CSV `surfaces_N*.csv` et `connexions_N*.csv` dans `sources` suffisent au calcul courant. Pour les reproduire depuis la géométrie brute, télécharger le [ZIP standard HydroBASINS Afrique v1.c](https://data.hydrosheds.org/file/hydrobasins/standard/hybas_af_lev01-12_v1c.zip) et le placer à côté du script. Cette archive externe de 549 Mo ne fait pas partie du kit. Le script vérifie son empreinte avant lecture. Utiliser Python 3.11 ou plus récent.

```bash
python -m pip install -r requirements_sig.txt
python croisement.py hybas_af_lev01-12_v1c.zip
```

Les tables recalculées sont écrites dans `donnees/recalcul_SIG`. Comparer ces tables à celles de `sources` sans écraser les entrées de référence. Versions SIG testées, pyshp 3.2.0, rasterio 1.5.2, shapely 2.2.0 et pyproj 3.8.0. Le calcul et sa répétition ont attribué tous les pixels sans chevauchement. Les quatre tableaux étaient identiques.

## 4. Estimation et lecture économique

Dans chaque campagne, le SDM s’écrit y = ρWy + Xβ + WXθ + α + τ1 + ε. Les effets fixes de territoire et de campagne sont éliminés par des contrastes orthonormaux de Helmert. La vraisemblance gaussienne concentrée porte sur 1 584 contrastes. Le calcul de Wy et des variables WX tient compte de la matrice normalisée. L’ordre est le même pour toutes les années.

- C utilise le pic de NDVI, le déficit de pluie et l’anomalie de température sur les terres cultivées pour septembre à novembre de l’année précédente et pour décembre à février. D = −SPI est croissant avec la sécheresse. Les cumuls CHIRPS positifs sont ajustés par une loi gamma sur 1991–2020 en tenant compte de la proportion de zéros. Les températures ERA5 sont exprimées en anomalies par rapport à cette période. Le climat est mesuré sur ses grilles sources, avec pondération par la surface agricole.
- C_6mois estime séparément le SPI du cumul de septembre à février et la moyenne saisonnière des anomalies thermiques. Il a sa propre référence climatique. Additionner les deux SPI saisonniers donnerait une autre variable.
- A reprend le climat hivernal initial de l’ensemble de la province. D change la variable expliquée pour la part moyenne de surface en stress de végétation, en points de pourcentage. Cette part repose sur un NDVI standardisé par pixel et date inférieur à −1, par rapport à 2001–2020 hors année courante dans la référence. La régression linéaire de D peut produire des ajustements hors de [0, 100]. Elle reste complémentaire.
- QH conserve Q pour Wy et QX et ajoute HX. QUV conserve la même base et ajoute U et V appliquées au climat après retrait de sa moyenne transversale pour chaque campagne. Ces deux variantes fournissent des tests de coefficients. Une différence amont moins aval n’est pas l’effet total d’un choc.

Pour un déficit D, la matrice des impacts est M = (I − ρW)⁻¹ (β_D I + θ_D W). Elle tient compte des rétroactions. Chaque résultat est la moyenne des réponses à 67 chocs unitaires appliqués tour à tour aux origines. L’interprétation tient fixe le climat des autres territoires, un scénario qui peut être rare lorsque les pluies sont fortement corrélées.

| Terme | Calcul |
|---|---|
| direct | Moyenne de la diagonale de M |
| indirect | Somme hors diagonale divisée par 67, toutes destinations |
| total | Direct + indirect |
| voisins | Somme pour les paires reliées dans la matrice utilisée par le modèle, divisée par 67 |
| sur_H, sur_Q | Même calcul, avec des destinations communes à tous les modèles de la comparaison |
| sur_H_sans_Q | Somme pour les liens hydrographiques hors contiguïté, divisée par 67 |
| sur_Q_et_H | Somme pour les liens simultanément administratifs et hydrographiques, divisée par 67 |

Avec H et le déficit sur six mois, le cumul chez les voisins H vaut −0,00697. Le sous-ensemble qui partage aussi une frontière ou un sommet représente −0,00362 et les autres destinations de H −0,00335. L’indirect sur les 66 autres territoires atteint −0,00825. Additionner à nouveau ces groupes à l’indirect compterait plusieurs fois les mêmes réponses.

## 5. Inférence et vérifications

Le jackknife retire à tour de rôle une campagne nationale (`bloc = 1`) ou un groupe de cinq campagnes consécutives (`bloc = 5`). Avec g groupes, l’estimateur de variance vaut (g−1)/g fois la somme des écarts au carré des réplications à leur moyenne. Les intervalles utilisent les quantiles de Student avec g−1 degrés de liberté. Les blocs de cinq ans donnent seulement cinq réplications. L’incertitude est approximative, surtout en cas de persistance climatique. Les contrastes H moins Q utilisent des retraits appariés.

Dans `tests_H3.csv`, la première famille porte sur les impacts cumulés vers les voisins de bassin dans H. Les deux suivantes portent sur les coefficients de HX et sur le contraste amont moins aval. Les colonnes `p_holm3` et `p_holm9` appliquent la correction de Holm sur les p annuelles de chaque famille de trois et des neuf tests ensemble. Cette correction ne couvre pas toutes les analyses de sensibilité. Comparer les AIC et BIC sur le même échantillon et la même variable expliquée. Les valeurs de Moran des innovations sont descriptives.

`controles.py` vérifie les axes, les sommes de lignes, les diagonales, les scores par rapprochement des exutoires et la cohérence du panel. Une autre estimation utilise les indicatrices de territoire et d’année, avec un calcul du déterminant en dimension 67. Elle contrôle les 18 modèles. Pour les SDM à un réseau, 67 perturbations unitaires pour chaque variable reproduisent les impacts. Les estimations de Q sont rapprochées des résultats de l’étude antérieure.

Une valeur de ρ élevée peut aussi refléter des facteurs de milieu communs. Dans C avec Q, le test de restriction de facteur commun (p = 0,707) laisse ouverte l’interprétation par des erreurs spatialement corrélées. La proximité de drainage ne mesure ni les débits, ni les transferts d’eau, ni les flux agricoles. Les conclusions concernent les 67 territoires sélectionnés et la végétation des cultures observées.

## 6. Sources hydrographiques

- [HydroBASINS Afrique v1.c](https://www.hydrosheds.org/products/hydrobasins) et [documentation technique](https://data.hydrosheds.org/file/technical-documentation/HydroBASINS_TechDoc_v1c.pdf), en particulier les pages 7 et 8.
- [Lehner et Grill, 2013](https://doi.org/10.1002/hyp.9740). Les scores fondés sur les fractions agricoles et l’application au Maroc sont des calculs propres au projet.
- HydroSHEDS © WWF 2006–2022. Voir `ATTRIBUTION_HydroSHEDS.txt` pour les mentions de provenance et [la documentation officielle](https://data.hydrosheds.org/file/technical-documentation/HydroSHEDS_TechDoc_v1_4.pdf) pour les conditions de réutilisation.

## 7. Repères bibliographiques

- [Şengül Abedı, 2026](https://doi.org/10.3389/fsufs.2026.1787061), sections 2.2.3 à 2.2.5. SDM, contiguïté reine et décomposition des impacts. Les variables et la fenêtre climatique ont été adaptées au Maroc.
- [Baylis, Paulson et Piras, 2011](https://doi.org/10.1017/S1074070800004326). Panel agricole, choix de la structure spatiale et comparaison aux erreurs spatiales.
- [Boumahdi et González Pandiella, OCDE, 2026](https://doi.org/10.1787/f2a165e7-en). Apport des indicateurs satellitaires infrarégionaux. L’étude mexicaine construit un NDDI distinct de notre part de surface en stress.
- [INRA Maroc, Agrometeorological Cereal Yield Forecasting in Morocco](https://www.inra.org.ma/sites/default/files/publications/ouvrages/prediction1113en.pdf), cycle des céréales et profils de NDVI, notamment les figures 39 et 42.
- [Lee et Yu, 2010](https://doi.org/10.1016/j.regsciurbeco.2009.09.002), [restrictions de facteur commun et impacts, PySAL](https://pysal.org/spreg/notebooks/13_ML_estimation_spatial_lag.html), [inférence par groupes, MacKinnon, Nielsen et Webb](https://doi.org/10.1002/jae.2969). L’adaptation du jackknife aux campagnes et aux impacts non linéaires reste exploratoire.
- [Annuaires statistiques du Maroc](https://www.hcp.ma/downloads/Annuaires-statistiques-du-Maroc-Format-Excel_t22392.html), chapitre Agriculture. Les calculs et les appariements avec les cartes sont ceux de l’étude.

## 8. Sources et crédits des données

Les observations de végétation viennent des exports du projet à partir de [NASA MOD13Q1.061](https://doi.org/10.5067/MODIS/MOD13Q1.061) et [ESA WorldCover 2020](https://doi.org/10.5281/zenodo.5571936). © ESA WorldCover project 2020. Contains modified Copernicus Sentinel data (2020) processed by ESA WorldCover consortium. Le panel local de référence utilise [CHIRPS v3, Climate Hazards Center](https://www.chc.ucsb.edu/data/chirps3) et [ERA5](https://doi.org/10.24381/cds.adbb2d47) via [Open-Meteo](https://github.com/open-meteo/open-data). Generated using Copernicus Climate Change Service information [2026]. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

Fond geoBoundaries MAR-ADM2-96644757 (2017), OpenStreetMap et Wambacher, [© contributeurs OpenStreetMap](https://www.openstreetmap.org/copyright). Données géographiques dérivées sous [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). Codes et noms rapprochés du [RGPH 2024 du HCP](https://www.hcp.ma/file/242341/).
