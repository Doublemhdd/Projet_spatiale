# Plan d’analyse de la deuxième étape

Ce plan de travail a été fixé après les résultats de la première étude et avant l’estimation des extensions de ce dossier. Il s’agit d’une analyse exploratoire, sans préenregistrement externe. Les mêmes sorties seront conservées pour les variantes favorables ou défavorables aux hypothèses.

## Estimations suivies

- A. Reproduire le SDM du projet. Pic de NDVI GEE, sécheresse hivernale et température hivernale du territoire, W reine, effets fixes de territoire et de campagne.
- B. Conserver le pic et rapprocher le climat des cultures. Pluie et température pondérées par le masque agricole, sur décembre–février. Cette étape isole le changement de support spatial.
- C. Extension agronomique privilégiée. Partir de B et tenir compte séparément des conditions des trois mois précédents, septembre–novembre, avec les mêmes variables et leurs moyennes voisines. Cela permet de distinguer installation des cultures et hiver.
- D. Modèle complémentaire. Garder les régresseurs de C et remplacer le pic par la part moyenne des surfaces observées en stress de végétation aux dates valides de mars et avril. Une part plus élevée signale un état défavorable. Aucun indicateur calculé à partir de la végétation de la campagne ne sert de variable climatique explicative.

## Décisions de lecture

La hausse de sécheresse étudiée vaut une unité de −SPI. Le SDM est maintenu dans tous les cas. Le choc principal est celui de l’hiver. H2 vise la moyenne des impacts locaux et H3 la réponse cumulée des voisins contigus par choc d’origine. Présenter également l’ensemble des retombées hors origine et le total. Calculer les intervalles bilatéraux par suppression d’une campagne et la sensibilité par blocs. Les six tests d’intérêt pour A, C et D (H2 et H3) forment une famille avec correction de Holm. Les autres résultats ont une vocation descriptive. Comparer les restrictions de facteur commun pour éviter de confondre dépendance résiduelle et transmission.

## Vérifications

Conserver les 67 territoires sur 25 campagnes. Essayer une moyenne de NDVI, une pondération des dates par couverture pour le stress, une fenêtre cumulative de six mois, une matrice à deux liens et le voisinage par frontière commune. Vérifier la stabilité en supprimant une campagne, le poids d’un territoire et les effets fixes plus fins si la structure de W le permet. Rapprocher les indicateurs des rendements du HCP sur le sous-échantillon disponible, sans les utiliser pour choisir un modèle sur la seule base de sa significativité.
