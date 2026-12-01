# Architecture de Curta (home et scratch)

Référence commune à tous les projets et à toutes les conversations Claude qui travaillent sur Curta.
Utilisateur `atrimouille` ; home `/gpfs/home/atrimouille` (noté `$H`, quota 128 Go) ; scratch
`/scratch/atrimouille` (noté `$S`, sans quota, **purge des fichiers non modifiés depuis 90 jours**).
Établie d'après l'inventaire complet du 1er décembre 2026 (`curta/inventaire_complet.sh`).

## Principe

| où | quoi |
|---|---|
| **home** | code (dépôts git), environnements, références légères, clés, archives légères |
| **scratch** | données téléchargées, résultats, références lourdes, environnements secondaires, archives |

Un même projet porte le même nom des deux côtés : `$H/projets/<projet>` pour le code,
`$S/<projet>` pour les données et les résultats.

## Arborescence

```
$H/
  projets/
    mitoloop/        dépôt atrimbdx/mitoloop_v0 (régulation des gènes mito : Hi-C, rE2G, préprint)
    reannot/         dépôt atrimbdx/reannot, branche main (annotation des variants, campagne AG2)
    albinisme/       annotations du projet ; chic_bdx/ = dépôt atrimbdx/chic_bdx (pipeline CHi-C)
    3DGenome/        pipeline 3DGenome (jobs sv3d_*) ; data et out sont des liens vers $S/3DGenome
  envs/
    miniforge3/      conda : mitodark, mitodark-r, chic, chic_tools, qc
    venv-ag2/        AlphaGenome (Python 3.12)
    exports/         exports des environnements (listes explicites, yml, pip, R)
  outils/            Arima-CHiC, chicdiff (outils tiers)
  references/        GRCh38.fa (+ .fai), gencode.gtf.gz, Human.MitoCarta3.0.xls, GO (obo, gaf)
  archives/          mitoloop_archives (référence ANR AAPG 2027, lecture seule), MitoLoop_final.pdf
  cles/              alphagenome_key.txt (droits 700 sur le dossier ; jamais affichée)

$S/
  mitoloop/
    mitodark/        Hi-C (.hic), rE2G, boucles, export : l'ancien MITODARK (référence ANR comprise)
    lignees/         GM12878, IMR-90 (version ultérieure)
    eqtl_finemap/    credible sets SuSiE de GTEx v8 (eQTL Catalogue)
    enhancers_exoniques/  Mouren et al. 2026 (Zenodo, CC-BY 4.0)
  reannot/
    data/ transfer/ envs/ mamba/ src/   installation d'origine du pipeline (inchangée)
    resultats/ag2_v2/                    résultats bruts de la campagne AG2 (multi, lecture, ism…)
    nc_effecteur/                        chemin1_donnees, chemin1_paquet, chemin3_donnees,
                                         nc_sources, nc_bed, rfam
  albinisme/         fastq, zips, résultats, simpol (l'ancien chic_albinisme)
  3DGenome/          data et out du pipeline 3DGenome
  references/
    conservation/    phyloP 241 mammifères, 100 vertébrés, 30 primates (UCSC)
    hg38_chic/       hg38, index bowtie2, digestion Arima
  envs/              polymere, ncrna (conda)
  archives/          home_archives (mitoshow…), AGmt, PRODIAG, reannot_ncrna, divers
  archive_chic_albinisme.z*   en cours de transfert ailleurs, puis supprimé (hors rangement)
```

Liens gardés à l'intérieur des projets, pour que les chemins relatifs des scripts marchent :
`$H/projets/reannot/results/ag2_v2` → `$S/reannot/resultats/ag2_v2` ; `mitoloop/data/re2g` →
`$S/mitoloop/mitodark/data/re2g` ; `mitoloop/data/{GRCh38.fa,gencode.gtf.gz}` → `$H/references/` ;
`mitoloop/data/promoters_exp/cactus241way.phyloP.bw` → `$S/references/conservation/` ;
`reannot/data/{cactus241way.phyloP.bw,gnomad.v4.1.constraint_metrics.tsv,gismo,GTEx_v8_finemapping_DAPG.txt.gz}`
→ fichiers de `mitoloop/data`.

## Chemins dans les scripts

Tous les chemins passent par `curta/chemins.sh` (copie identique dans les deux dépôts), sourcé par
les scripts SLURM (`source curta/chemins.sh` depuis la racine du dépôt) :

| variable | chemin |
|---|---|
| `MITOLOOP`, `REANNOT`, `ALBINISME`, `GENOME3D` | `$H/projets/<projet>` (3DGenome : chemins relatifs à son dépôt, environnements par `slurm/env.sh`) |
| `MINIFORGE`, `VENV_AG2` | `$H/envs/miniforge3`, `$H/envs/venv-ag2` |
| `CLE_AG2` | `$H/cles/alphagenome_key.txt` |
| `GENOME_FA`, `GTF` | `$H/references/GRCh38.fa`, `$H/references/gencode.gtf.gz` |
| `SCR_MITOLOOP`, `SCR_MITODARK` | `$S/mitoloop`, `$S/mitoloop/mitodark` |
| `SCR_REANNOT`, `SCR_NC`, `AG2_RESULTATS` | `$S/reannot`, `$S/reannot/nc_effecteur`, `$S/reannot/resultats` |
| `SCR_ALBINISME`, `SCR_REFS`, `SCR_ENVS` | `$S/albinisme`, `$S/references`, `$S/envs` |

Chaque variable prend le nouvel emplacement s'il existe, sinon l'ancien : les scripts marchent
pendant toute la transition. Un nouveau script ne doit contenir aucun chemin en dur : il lit ces
variables (ou une option).

## Règles

1. **Code** : uniquement dans les dépôts git de `$H/projets/` (ou de `$H/outils/`). Aucun script
   isolé à la racine du home ou du scratch.
2. **Résultats** : petits et finaux (tableaux de synthèse, figures) dans le dépôt (`results/`, ignoré
   par git) ; volumineux ou intermédiaires dans `$S/<projet>/`, avec un lien depuis le dépôt si un
   script attend un chemin relatif.
3. **Purge du scratch** : rien d'irremplaçable sur le scratch. Pour chaque donnée qui y vit, une
   commande de téléchargement ou de recréation est écrite dans le dépôt du projet. À la fin d'une
   campagne, ses sorties finales sont copiées dans le dépôt (home). Ne pas « toucher » les fichiers
   pour échapper à la purge.
4. **Environnements** : jamais déplacés (chemins écrits en dur) ; on les exporte et on les recrée
   (`curta/reinstaller_conda.sh`). Les exports sont gardés dans `$H/envs/exports/`.
5. **Quota du home** : il compte les blocs, pas la taille des fichiers. Les petits fichiers coûtent
   cher (environnements conda, caches) : vider `~/.cache/pip` et lancer `conda clean --all` après
   les installations.
6. **Données de patients** : aucune sur Curta en dehors des dossiers prévus par les projets, et
   jamais envoyées à un service externe (API AlphaGenome : séquence de référence seulement).
7. **Commandes données à l'utilisateur** : une par ligne, sans continuation `\`, avec des chemins
   absolus et un `cd` absolu en tête (des noms existent à la fois sur le home et le scratch).

## Rangement (décembre 2026)

`curta/plan_rangement.tsv` liste chaque opération, appliquée par `curta/ranger.py` (simulation par
défaut, `--appliquer` pour exécuter ; journal `$H/.rangement_journal.tsv`) :

- **étape 1**, tout de suite : `reannot_git/results/ag2_v2` vers le scratch (quota du home), quand
  aucun job AG2 ne tourne ;
- **étape 2**, après la fin de la campagne AG2 : projets renommés et déplacés, références,
  archives ; liens de compatibilité laissés aux anciens emplacements, liens internes réécrits ;
  environnements recréés (`reinstaller_conda.sh exporter`, `installer`, `verifier`, `venv`) ;
- **étape 3**, une semaine plus tard, après vérification : anciens environnements supprimés,
  `chic_albinisme` devient `projets/albinisme` (clone de chic_bdx), liens de compatibilité retirés.

Projet 3DGenome : ne rien déplacer de ce qu'il utilise pendant qu'un job `sv3d_*` tourne ou attend ;
après un rangement, `bash slurm/check_envs.sh` (dans son dépôt) vérifie qu'il retrouve tout. Il cherche
ses références, environnements et clé d'abord aux nouveaux emplacements, puis aux anciens, et
`convention_ag2.tsv` d'abord dans `$S/reannot/resultats/ag2_v2/`.

Décisions : AGmt (terminé) et PRODIAG archivés sur le scratch, leurs venv supprimés ;
`reannot_ncrna` (branche terminée et poussée) archivé ; mitoshow (en suspens) reste dans
`$S/archives/home_archives/mitoshow`, son code est sur GitHub.
