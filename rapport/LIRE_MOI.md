# Étude d’économétrie spatiale · INSEA · Groupe 7

Le rapport de quatre pages est disponible dans [etude.pdf](etude.pdf). Le lien vers [le dépôt du projet](https://github.com/Doublemhdd/Projet_spatiale) figure en page 4.

## Compilation

Dans Overleaf, importer le ZIP du rapport, définir main.tex comme document principal et choisir pdfLaTeX. En local, depuis le dossier de main.tex, compiler deux fois avec une distribution TeX Live complète.

    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    pdflatex -interaction=nonstopmode -halt-on-error main.tex

Après modification, copier main.pdf sous le nom etude.pdf pour actualiser la version consultable dans le dépôt.

## Organisation

- main.tex contient le titre, le nom de l’enseignant et la date de remise.
- auteurs.tex conserve l’ordre des cinq signatures.
- depot.tex contient l’adresse GitHub.
- insea.cls et mise_en_page.tex définissent la présentation du rapport.
- Les quatre fichiers de Chapters correspondent aux quatre pages. Les références sont intégrées à la dernière page.
- Images contient les deux logos et les quatre figures PDF. Les versions PNG haute résolution se trouvent dans Images/PNG.

Les scripts et les données nécessaires à la reproduction des estimations sont distincts des sources LaTeX. La compilation du rapport ne requiert ni Python ni connexion à Google Earth Engine.
