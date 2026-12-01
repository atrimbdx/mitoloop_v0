# chemins.sh - chemins de tous les projets sur Curta, en un seul endroit (à sourcer :
#               source <dépôt>/curta/chemins.sh). Copie identique dans mitoloop_v0/curta/ et
#               reannot/curta/ : modifier les deux ensemble. Architecture : ARCHITECTURE_CURTA.md.
#
# Chaque variable garde une valeur déjà exportée ; sinon elle prend le premier chemin qui existe,
# celui de l'architecture rangée d'abord, puis l'ancien : les scripts marchent avant et après le
# rangement (curta/ranger.py).
#
# Home (/gpfs/home/$USER) : code, environnements, références légères, clés.
#   projets/{mitoloop,reannot,albinisme}  envs/{miniforge3,venv-ag2}  outils/  references/  archives/  cles/
# Scratch (/scratch/$USER) : données, résultats, références lourdes (purge à 90 jours).
#   mitoloop/  reannot/  albinisme/  references/  envs/  archives/

_premier() { for _d in "$@"; do [ -e "$_d" ] && { printf '%s\n' "$_d"; return; }; done; printf '%s\n' "$1"; }
_U=${USER:-$(id -un)}
_H=/gpfs/home/$_U
[ -d "$_H" ] || _H=$HOME

export SCR=${SCR:-/scratch/$_U}
export PROJETS=${PROJETS:-$_H/projets}
export MITOLOOP=${MITOLOOP:-$(_premier "$_H/projets/mitoloop" "$_H/mitoloop_v0")}
export REANNOT=${REANNOT:-$(_premier "$_H/projets/reannot" "$_H/reannot_git")}
export ALBINISME=${ALBINISME:-$(_premier "$_H/projets/albinisme" "$_H/chic_albinisme")}
export GENOME3D=${GENOME3D:-$(_premier "$_H/projets/3DGenome" "$_H/3DGenome")}
export REFS=${REFS:-$_H/references}
export ENVS=${ENVS:-$_H/envs}
export MINIFORGE=${MINIFORGE:-$(_premier "$_H/envs/miniforge3" "$_H/chic_albinisme/opt/miniforge3")}
export VENV_AG2=${VENV_AG2:-$(_premier "$_H/envs/venv-ag2" "$_H/venv-ag2")}
export CLE_AG2=${CLE_AG2:-$(_premier "$_H/cles/alphagenome_key.txt" "$_H/alphagenome_key.txt")}

# références légères (home) ; les anciens emplacements dans mitoloop/data restent des liens
export GENOME_FA=${GENOME_FA:-$(_premier "$_H/references/GRCh38.fa" "$MITOLOOP/data/GRCh38.fa")}
export GTF=${GTF:-$(_premier "$_H/references/gencode.gtf.gz" "$MITOLOOP/data/gencode.gtf.gz")}

# scratch
export SCR_MITOLOOP=${SCR_MITOLOOP:-$SCR/mitoloop}
export SCR_MITODARK=${SCR_MITODARK:-$(_premier "$SCR/mitoloop/mitodark" "$SCR/MITODARK")}
export SCR_REANNOT=${SCR_REANNOT:-$SCR/reannot}
export SCR_NC=${SCR_NC:-$(_premier "$SCR/reannot/nc_effecteur" "$SCR")}
export SCR_ALBINISME=${SCR_ALBINISME:-$(_premier "$SCR/albinisme" "$SCR/chic_albinisme")}
export SCR_REFS=${SCR_REFS:-$SCR/references}
export SCR_ENVS=${SCR_ENVS:-$SCR/envs}
export AG2_RESULTATS=${AG2_RESULTATS:-$(_premier "$SCR/reannot/resultats" "$REANNOT/results")}
unset _d _U _H
