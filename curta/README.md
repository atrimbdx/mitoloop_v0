# Curta : inventaire et archivage du travail MITODARK / mitoloop_v0

Deux scripts, à lancer dans cet ordre, depuis n'importe quel dossier de Curta.

1. `inventaire_curta.sh` : inventaire en **lecture seule** des dossiers
   MITODARK / mitoloop (ou de ceux donnés en argument). Écrit
   `inventaire_<date>/resume.txt` (tailles, types, gros fichiers, dépôts git,
   liens symboliques) et `cles.tsv` (fichiers de résultats : lignes, gènes,
   promoteurs, termes), qui permettent de retrouver quels fichiers donnent les
   chiffres du texte ANR (2 193 boucles à 907 promoteurs, 3 135 éléments rE2G,
   208 / 1 057 boucles du muscle avec un élément).
2. `archiver_curta.py` : garde (1) la version derrière le texte ANR, copiée en
   lecture seule avec le code (git bundle, tag `anr-aapg2027`) et le PDF, et
   (2) la version en développement, avec ses listes finales copiées ; archive
   tout le reste (un tar.gz par racine). Simulation par défaut ; `--appliquer`
   crée la référence et les archives ; `--supprimer` retire les originaux,
   seulement après relecture de l'archive. Les cibles des liens symboliques
   utilisés (par exemple `~/reannot_git/data`) sont gardées ; `~/reannot` et
   `~/reannot_git` ne sont jamais touchés. Liste à garder : `garder.exemple.tsv`.

## Inventaire complet du home et du scratch

`inventaire_complet.sh` : inventaire en **lecture seule** de tout le home et de
tout le scratch (arbre des dossiers, gros fichiers, dépôts git et poids de ce
qu'ils ignorent, environnements conda et venv, liens symboliques, volume du
scratch menacé par la purge à 90 jours, scripts hors dépôts). À lancer en job ;
`MASQUER` remplace par une empreinte les noms de fichiers des chemins qui
contiennent des identifiants d'échantillons. Sortie : un tar.gz de quelques Mo,
base du plan de rangement (références, environnements et scripts sur le home ;
données produites et fichiers lourds sur le scratch).

## Architecture et rangement (décembre 2026)

`ARCHITECTURE_CURTA.md` décrit l'organisation du home et du scratch pour tous les projets
(à partager avec toute conversation qui travaille sur Curta). `chemins.sh` (copie identique dans
reannot/curta/) donne les chemins aux scripts ; `plan_rangement.tsv` et `ranger.py` appliquent le
rangement ; `reinstaller_conda.sh` recrée les environnements au nouvel emplacement.
