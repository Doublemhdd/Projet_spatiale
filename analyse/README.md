# Sécheresse agricole au Maroc • SDM, 2001–2025

Les estimations portent sur 67 provinces et préfectures pendant 25 campagnes, avec 1 675 lignes complètes. Les 75 territoires sont conservés dans les 25 exports. L’objectif est d’évaluer séparément la réponse de la végétation dans le territoire touché et dans les autres territoires. Le SDM à effets fixes de territoire et de campagne constitue la famille de modèles retenue. Les comparaisons de restrictions sont des diagnostics.

## Démarrer

Lire la note PDF puis ouvrir `Analyse_SDM.ipynb` depuis ce dossier dans Jupyter ou VS Code. Pour lancer l’analyse complète, décompresser l’archive et exécuter dans le dossier contenant ce guide les deux commandes suivantes.

```bash
python -m pip install -r requirements.txt
python lancer.py
```

Le carnet est facultatif et les tableaux sont déjà calculés. Aucun accès à Google n’est nécessaire une fois les quatre paquets disponibles. Versions utilisées lors des tests sous Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 et Matplotlib 3.10.8. La commande régénère les sorties numériques et les graphiques de même nom. La note PDF et les sorties enregistrées du carnet restent celles de la livraison. Exécuter le carnet depuis sa première cellule pour actualiser son affichage.

- `donnees/panel_SDM_67.csv` contient les huit colonnes de départ, les indicateurs satellitaires et les séries climatiques recalculées. Les CSV utilisent la virgule comme séparateur et le point décimal. La clé est le couple `id_prov` et `annee`. Conserver les codes en texte.
- `donnees/W_reine.csv` est la matrice principale. Lire sa première colonne comme index. Après tri par `annee` et `id_num`, les identifiants des 67 lignes de chaque année doivent suivre l’ordre des codes des deux axes. Les fichiers `W_tour.csv` et `W_deux.csv` sont des variantes.
- `PROTOCOLE.md` fixe les questions de la seconde étude, après connaissance des résultats initiaux. La démarche est exploratoire. Le contrôle par logit, les comparaisons de saison, le contrôle de multiplicité élargi et les sensibilités supplémentaires sur six mois sont des vérifications ajoutées après lecture des estimations.
- `resultats/impacts_secheresse.csv` permet de comparer le choc hivernal ou le cumul de six mois. Les effets de l’automne, de la température, les coefficients structurels et les blocs de cinq ans sont dans `resultats/estimations.csv`. Lire les valeurs de `bloc` égales à 1 pour l’inférence par retrait d’une campagne.

## 1. Ce qu’on doit mettre dans la régression

| Code | Variable expliquée | X locaux et X voisins |
|---|---|---|
| A | `ndvi_pic_ma` | `secheresse`, `anom_t_djf` historiques sur la province entière |
| B | `ndvi_pic_ma` | `D_DJF_agri`, `T_DJF_agri` |
| C, extension recommandée | `ndvi_pic_ma` | `D_DJF_agri`, `T_DJF_agri`, `D_SON_agri`, `T_SON_agri` |
| D, complément satellite | `stress_pct` | Les quatre mêmes variables que C |
| C_6mois et D_6mois | Pic ou stress | `D_6m_agri`, `T_6m_agri` |

Les 34 colonnes servent à plusieurs calculs. Inclure uniquement les X du modèle choisi, plus WX, Wy et les deux effets fixes. Les pluies, les SPI de fenêtres chevauchantes et les transformations du NDVI ne doivent pas entrer ensemble par défaut. A garde les mesures initiales et permet d’identifier l’apport de chaque changement. Le carnet expose le modèle C. Pour isoler le cumul, choisir `C_6mois`.

Dans chaque campagne, le modèle s’écrit y = ρWy + Xβ + WXθ + α + τ1 + ε. La matrice W a une diagonale nulle et chaque ligne somme à un. Les X des voisins sont calculés avant élimination des effets fixes. La contiguïté reine inclut les sommets et comporte 163 paires. La contiguïté tour exige une frontière commune et donne 161 paires. L’extension à une ou deux liaisons distinctes donne 462 paires. Les réponses de premier rang sont définies selon la matrice utilisée dans chaque expérience.

Les deux autres variantes de mesure sont `C_moyenne`, avec moyenne des NDVI des dates valides, et `D_pondere`, avec moyenne des parts pondérée par la couverture de leur référence. Les suffixes `_tour` et `_deux` changent le réseau pour C et D. La simulation n’ajoute aucune observation.

### Dictionnaire des variables

| Groupe | Champs et unité |
|---|---|
| Territoire et temps | `id_prov`, `id_num`, `province`, `region`, `annee` de fin de campagne. Le printemps 2022 suit septembre–novembre 2021 puis décembre 2021–février 2022. |
| Végétation | `ndvi_pic_ma` et `ndvi_moyen` sont le maximum et la moyenne des moyennes territoriales admissibles. `dispersion_ndvi` est l’écart-type pondéré entre pixels au pic. Les unités sont des points de NDVI. |
| Stress | `stress_pct` est la moyenne simple des parts en stress. `stress_pond_pct` pondère les dates par la couverture historique valide. `stress_pic_pct` et `stress_fort_pic_pct` se limitent au pic. Seuils z < −1 et, pour le stress fort, z < −1,5. Ces quatre champs vont de 0 à 100. |
| Qualité | `nb_pixels` est le nombre du masque GEE. `pixels_pic` et `pixels_ref` sont les nombres valides au pic pour le NDVI et le stress. `jour_pic` donne le jour de début du composite. `n_ma` et `n_stress` dénombrent les dates admissibles. `couverture_pic` et `couverture_ref` sont les fractions pondérées au pic. `couv_moyenne_ref` inclut les quatre couvertures, même sous le seuil. |
| Climat | Le préfixe D indique −SPI, positif quand l’hiver ou l’automne est sec. T est l’écart à la normale en °C. Les champs `pluie_*_mm` sont les cumuls en mm. Les suffixes DJF, SON et 6m représentent décembre–février, septembre–novembre et septembre–février. Le suffixe `agri` désigne les poids du masque agricole local. `secheresse` et `anom_t_djf` utilisent le territoire entier. |
| Aire | `km2_masque_local` est la surface cultivée représentée par le masque local strict. Sert à la comparaison nationale. Les observations du SDM sont équipondérées. |

## 2. De l’image au panel

Le calcul national repose sur les 25 exports préexistants. Il n’y a pas eu de nouvelle exécution distante. Le script du projet et les polygones sont conservés dans `sources/gee/` pour reproduire l’extraction si besoin. Pour une reproduction distante, importer le shapefile fourni, adapter ASSET à son chemin, garder la correction de géométrie et le plafond de pixels, choisir ETAPE 2 pour 2022 et ETAPE 3 par lots pour les autres années. Ne pas mélanger la ligne pilote et les exports nationaux. Les nouveaux exports doivent rester séparés si l’on veut conserver les contrôles d’intégrité de cette version.

- WorldCover 2020, classe 40, définit la fraction cultivée de chaque pixel de la grille MODIS. Le seuil de fraction agricole vaut 50 %. Les valeurs du produit MOD13Q1.061 sont multipliées par 0,0001 après contrôle de la plage brute [−2 000, 10 000] et de la qualité SummaryQA = 0.
- Les quatre composites de 16 jours commencent aux jours 65, 81, 97 et 113. Le dernier peut se terminer en mai. Le centre du pixel fixe son territoire, la fraction cultivée son poids. Une date doit couvrir au moins la moitié du poids agricole. La mesure annuelle exige au moins deux dates.
- Chaque pixel est comparé au même créneau du calendrier sur 2001–2020, en retirant l’année évaluée lorsqu’elle appartient à la référence. Un minimum de 15 valeurs et un écart-type d’échantillon supérieur à 10⁻⁸ sont exigés. La part en stress est calculée sur les pixels éligibles à la date, avant agrégation temporelle. Une même parcelle peut être observée à plusieurs dates. La moyenne des parts est distincte de la fraction de parcelles ayant subi au moins un épisode. Ce score de végétation peut aussi réagir au calendrier agricole, à l’irrigation ou à la chaleur.
- Les six territoires sans pixels admissibles et les deux territoires de moins de 100 pixels sont documentés dans `sources/selection_75.csv`. Le panel effectivement étudié est limité à 10 régions. Le masque fixe ne suit pas les modifications de surfaces cultivées.
- Les 109 854 900 couples pixel-date indiquent un volume potentiel avant qualité sur 75 territoires. Sur les 67 retenus, 26 815 570 mesures valides alimentent les seules dates de pic d’après GEE. Les compteurs de l’autre chaîne, agrégée localement avant cette étape, indiquent 105 804 616 mesures valides toutes dates confondues. Ne pas additionner les deux traitements, qui couvrent les mêmes images. Les séries nationales de pixels individuels ne sont pas incluses.
- L’archive locale de Settat permet en revanche de recalculer 10 198 600 positions pixel-date avant filtrage. `Settat_MODIS.npz` contient les poids et le NDVI brut après filtrage de qualité, avec −3000 pour les absences. Les coordonnées de grille figurent dans `position_settat.npz`. Les 11 pixels d’écart de masque avec GEE proviennent de deux opérations de rééchantillonnage distinctes. Le contrôle de cohérence porte sur les 99 dates admissibles des deux chaînes. Il n’est pas indépendant du produit MODIS.

### Climat et temporalité

Les séries mensuelles CHIRPS v3 (1981–2025) et ERA5 (1990–2025) sont reprises de la première archive de préparation. Les données sur les cultures utilisent la part cultivée imputée à chaque maille par le masque local strict à 250 m. La pluie est observée sur une grille à 0,05° et la température à 0,25°. La pondération améliore la correspondance géographique sans augmenter la résolution physique. Deux provinces peuvent partager des mailles climatiques.

Pour chaque fenêtre et territoire, les cumuls strictement positifs des 30 campagnes 1991–2020 déterminent une loi gamma ajustée par maximum de vraisemblance. La probabilité de cumul nul q est intégrée via q + (1 − q) F(x). La probabilité est bornée entre 10⁻⁸ et 1 − 10⁻⁸, puis transformée en quantile normal de signe opposé. Les écarts thermiques retranchent la moyenne de référence des températures saisonnières, elles-mêmes pondérées par le nombre d’heures des mois. Le cumul sur six mois a sa propre normale. Il ne s’obtient pas en additionnant deux SPI.

## 3. Inférence et diagnostics

Le calcul utilise des contrastes orthonormaux de Helmert entre territoires et entre campagnes. W1 = 1 permet de retirer l’effet annuel commun et d’utiliser P = BWB′ sur les contrastes spatiaux. La vraisemblance concentrée gaussienne porte sur 1 584 contrastes et comprend 24 log|I − ρP|. Le paramètre ρ est optimisé entre −0,995 et 0,995. Les vérifications de `controles.py` emploient des indicatrices explicites et un autre calcul du déterminant pour les douze variantes. Les impacts sont également contrôlés par perturbation de chaque origine.

Pour le régresseur k, la matrice S = (I − ρW)⁻¹(βₖI + θₖW) donne les réponses aux chocs. Une colonne indique les réponses à un choc d’origine donnée. `direct` est la diagonale moyenne. `voisins` est le cumul moyen sur les voisins directs. `au_dela` est le reste de l’indirect. `indirect` inclut déjà les voisins. `total` vaut (βₖ + θₖ)/(1 − ρ). Ces quantités sont des points d’indice ou des variations de part cumulées, sans conversion automatique en tonnes ou en revenu.

`diagnostics.csv` contient l’indice de Moran résiduel moyen, la corrélation temporelle des innovations, la corrélation locale et voisine, les ajustements extrêmes et les restrictions de facteur commun θ + ρβ = 0. Cette restriction ramène le SDM à une structure d’erreurs spatiales. Le rapport de vraisemblance impose des hypothèses gaussiennes fortes. Les tests de Wald par retrait annuel sont approximatifs. Le modèle C laisse la restriction plausible. Un ρ positif ne permet donc pas de conclure à une transmission. L’AIC ne se compare qu’à variable expliquée et échantillon identiques.

Le jackknife réestime tout le SDM en retirant chaque campagne ou chacun des cinq blocs chronologiques de cinq ans. Pour m retraits et des estimations vⱼ, la variance vaut (m−1)/m × Σ(vⱼ − moyenne des vⱼ)². Les intervalles et les valeurs p bilatérales utilisent une référence de Student à m−1 degrés de liberté. Les intervalles sont ponctuels. Une dépendance entre années ou une hétéroscédasticité importante peut fragiliser les résultats. La précision ne tient pas compte de toute l’incertitude du calibrage des indices. Le retrait d’un territoire renormalise les poids et change le réseau. Il mesure l’influence et ne constitue pas un intervalle de confiance.

Le fichier `multiplicite.csv` distingue les six tests hivernaux des impacts directs et sur voisins de A, C et D, puis les 40 tests des deux types d’impact pour les déficits des douze spécifications. L’ajustement de Holm porte séparément sur les deux familles. Les tests de température, les impacts totaux et les diagnostics après estimation ne font pas partie de ces familles. Aucun de ces contrôles ne transforme l’exercice en étude confirmatoire.

Le modèle linéaire de la part en stress peut franchir les bornes. `stress_logit.csv` utilise log[(p + a)/(100 − p + a)] avec p en pourcentage et a égal à 0,1 ou 0,5 point. Ses coefficients sont en unités de logit. `contraste_saisons.csv` vérifie la différence automne moins hiver en tenant compte de la covariance des estimations. `sensibilite_6mois.csv` fait varier le voisinage et le contrôle thermique. Les effets fixes région × campagne ne sont pas estimés ici car la moyenne spatiale du voisinage traverse les limites régionales. Une simple substitution de ces effets au centrage national dans ce calcul de vraisemblance ne serait pas justifiée.

## 4. Pertinence économique

Les annuaires du HCP donnent des superficies et des productions céréalières locales. Le fichier `sources/hcp/provenance.csv` indique l’édition, l’URL, l’onglet, les colonnes et l’empreinte de chaque archive nationale. Pour éviter les anciens découpages, l’analyse locale porte sur 2017–2024. Sur 531 lignes locales, 499 comportent un rendement numérique dans les 67 territoires. Le filtre de contrôle antérieur exclut une valeur incohérente de Skhirate-Témara en 2017 (environ 1 491 q/ha). Cette ligne est conservée dans la source. Les 498 autres observations sont rapprochées du NDVI de GEE par code et année. Le contour exact des unités des annuaires peut différer des géométries de travail.

La validation calcule les corrélations simples et celles qui restent après projection sur les indicatrices de territoire et d’année, adaptée à un échantillon incomplet. La comparaison nationale repose sur 24 totaux publiés et des moyennes locales pondérées par la surface du masque agricole. Le test rétrospectif local écarte ensuite les rendements d’une campagne à tour de rôle. Chaque modèle est ajusté sur les autres années disponibles avec un intercept par territoire et des pentes communes. Les erreurs sont réunies sur les 498 lignes. La mesure de stress réemploie l’historique satellitaire, y compris des années postérieures à certaines campagnes écartées. On ne simule pas une prévision en temps réel. Les rendements ne servent pas à estimer le SDM.

La prochaine vérification économique demanderait une matrice de liens hydrologiques construite indépendamment des résultats. Pour une transmission commerciale, des flux ou des prix agricoles seraient nécessaires. Le voisinage administratif et le seul NDVI ne suffisent pas à établir ces mécanismes.

## 5. Repères bibliographiques

- [Şengül Abedı, 2026](https://doi.org/10.3389/fsufs.2026.1787061), sections 2.2.3 à 2.2.5. SDM, contiguïté reine et décomposition des impacts. Les variables et la fenêtre climatique ont été adaptées au Maroc.
- [Baylis, Paulson et Piras, 2011](https://doi.org/10.1017/S1074070800004326). Panel agricole, choix de la structure spatiale et comparaison aux erreurs spatiales.
- [Boumahdi et González Pandiella, OCDE, 2026](https://doi.org/10.1787/f2a165e7-en). Apport des indicateurs satellitaires infrarégionaux. L’étude mexicaine construit un NDDI distinct de notre part de surface en stress.
- [INRA Maroc, Agrometeorological Cereal Yield Forecasting in Morocco](https://www.inra.org.ma/sites/default/files/publications/ouvrages/prediction1113en.pdf), cycle des céréales et profils de NDVI, notamment les figures 39 et 42.
- [Lee et Yu, 2010](https://doi.org/10.1016/j.regsciurbeco.2009.09.002), [restrictions de facteur commun et impacts, PySAL](https://pysal.org/spreg/notebooks/13_ML_estimation_spatial_lag.html), [inférence par groupes, MacKinnon, Nielsen et Webb](https://doi.org/10.1002/jae.2969). L’adaptation du jackknife aux campagnes et aux impacts non linéaires reste exploratoire.
- [Annuaires statistiques du Maroc](https://www.hcp.ma/downloads/Annuaires-statistiques-du-Maroc-Format-Excel_t22392.html), chapitre Agriculture. Les calculs et les appariements avec les cartes sont ceux de l’étude.

## 6. Sources et crédits des données

Les observations de végétation viennent des exports du projet à partir de [NASA MOD13Q1.061](https://doi.org/10.5067/MODIS/MOD13Q1.061) et [ESA WorldCover 2020](https://doi.org/10.5281/zenodo.5571936). © ESA WorldCover project 2020. Contains modified Copernicus Sentinel data (2020) processed by ESA WorldCover consortium. Le panel local de référence utilise [CHIRPS v3, Climate Hazards Center](https://www.chc.ucsb.edu/data/chirps3) et [ERA5](https://doi.org/10.24381/cds.adbb2d47) via [Open-Meteo](https://github.com/open-meteo/open-data). Generated using Copernicus Climate Change Service information [2026]. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

Fond geoBoundaries MAR-ADM2-96644757 (2017), OpenStreetMap et Wambacher, [© contributeurs OpenStreetMap](https://www.openstreetmap.org/copyright). Données géographiques dérivées sous [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). Codes et noms rapprochés du [RGPH 2024 du HCP](https://www.hcp.ma/file/242341/).
