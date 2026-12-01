#!/usr/bin/env bash
# reinstaller_conda.sh - réinstalle les environnements hors de chic_albinisme (architecture :
#   ARCHITECTURE_CURTA.md). Un environnement conda ou venv ne se déplace pas (chemins écrits en dur
#   dedans) : on l'exporte, on le recrée à l'identique au nouvel emplacement, on vérifie, et
#   l'ancien n'est supprimé qu'ensuite (étape 3 de plan_rangement.tsv).
#
#   bash curta/reinstaller_conda.sh exporter     exports de chaque environnement de l'ancienne
#                                                 installation (liste explicite exacte, yml, pip,
#                                                 paquets R hors conda) dans $H/envs/exports
#   bash curta/reinstaller_conda.sh installer    Miniforge dans $H/envs/miniforge3, puis chaque
#                                                 environnement recréé depuis sa liste explicite
#                                                 (mêmes paquets, mêmes versions, sans résolution),
#                                                 puis sa partie pip ; nœud de connexion (internet)
#   bash curta/reinstaller_conda.sh verifier     compare paquets et versions, ancien / nouveau, et
#                                                 importe les paquets clés
#   bash curta/reinstaller_conda.sh venv         recrée venv-ag2 dans $H/envs/venv-ag2 depuis son
#                                                 pip freeze, même Python, et vérifie alphagenome
# Variables : ANCIEN (défaut $H/chic_albinisme/opt/miniforge3), NOUVEAU ($H/envs/miniforge3),
#   ENVS_A_GARDER (défaut : tous ; ex. "mitodark mitodark-r chic chic_tools qc").
# Après « installer » : $NOUVEAU/bin/conda init bash, puis retirer de ~/.bashrc le bloc qui vise
#   l'ancien chemin (le script le signale) ; « conda activate mitodark » vise alors le nouveau.
set -euo pipefail
ETAPE=${1:?exporter, installer, verifier ou venv}
U=${USER:-$(id -un)}
H=/gpfs/home/$U
ANCIEN=${ANCIEN:-$H/chic_albinisme/opt/miniforge3}
NOUVEAU=${NOUVEAU:-$H/envs/miniforge3}
EXP=$H/envs/exports
mkdir -p "$EXP"
envs_de() { "$1/bin/conda" env list | awk 'NF && $1 !~ /^#/ {print $NF}' | grep -v "^$1\$" || true; }

case "$ETAPE" in
exporter)
    for P in $(envs_de "$ANCIEN"); do
        N=$(basename "$P")
        [ -n "${ENVS_A_GARDER:-}" ] && ! grep -qw "$N" <<< "$ENVS_A_GARDER" && { echo "  $N : non gardé"; continue; }
        "$ANCIEN/bin/conda" list -p "$P" --explicit > "$EXP/$N.explicite.txt"
        "$ANCIEN/bin/conda" env export -p "$P" --no-builds > "$EXP/$N.yml"
        "$ANCIEN/bin/conda" list -p "$P" | awk '!/^#/ {print $1"\t"$2"\t"$NF}' > "$EXP/$N.paquets.tsv"
        [ -x "$P/bin/pip" ] && "$P/bin/pip" list --format=freeze 2>/dev/null > "$EXP/$N.pip.txt" || true
        if [ -x "$P/bin/Rscript" ]; then        # paquets R installés hors conda (ex. peakC depuis GitHub)
            "$P/bin/Rscript" -e 'ip <- installed.packages(fields = "RemoteUrl"); write.table(ip[, c("Package", "Version", "RemoteUrl")], sep = "\t", quote = FALSE, row.names = FALSE)' > "$EXP/$N.R.tsv" 2>/dev/null || true
        fi
        echo "  $N : $(grep -c '^http' "$EXP/$N.explicite.txt") paquets conda exportés"
    done
    echo "exports → $EXP" ;;
installer)
    [ -e "$NOUVEAU" ] && { echo "$NOUVEAU existe déjà : rien fait"; exit 1; }
    curl -fsSL -o "$EXP/Miniforge3.sh" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash "$EXP/Miniforge3.sh" -b -p "$NOUVEAU"
    for F in "$EXP"/*.explicite.txt; do
        N=$(basename "$F" .explicite.txt)
        echo "== $N"
        "$NOUVEAU/bin/conda" create -y -p "$NOUVEAU/envs/$N" --file "$F"
        # partie pip du yml (paquets installés par pip dans l'environnement conda)
        awk '/^  - pip:/{p=1; next} p && /^    - /{sub(/^    - /, ""); print} p && !/^    - /{p=0}' "$EXP/$N.yml" > "$EXP/$N.pip_yml.txt"
        [ -s "$EXP/$N.pip_yml.txt" ] && "$NOUVEAU/envs/$N/bin/pip" install -r "$EXP/$N.pip_yml.txt"
    done
    echo "installé : $NOUVEAU ; puis : $NOUVEAU/bin/conda init bash"
    grep -n "$ANCIEN" "$H/.bashrc" "$H/.condarc" 2>/dev/null | sed 's/^/  à retirer : /' || true ;;
verifier)
    ok=1
    for F in "$EXP"/*.paquets.tsv; do
        N=$(basename "$F" .paquets.tsv)
        [ -d "$NOUVEAU/envs/$N" ] || { echo "  $N : absent de $NOUVEAU"; ok=0; continue; }
        "$NOUVEAU/bin/conda" list -p "$NOUVEAU/envs/$N" | awk '!/^#/ {print $1"\t"$2"\t"$NF}' > "$EXP/$N.paquets_nouveau.tsv"
        d=$(diff <(cut -f1,2 "$F" | sort) <(cut -f1,2 "$EXP/$N.paquets_nouveau.tsv" | sort) | grep -c '^[<>]' || true)
        echo "  $N : $d différences de paquet ou de version"
        [ "$d" = 0 ] || ok=0
        if [ -x "$NOUVEAU/envs/$N/bin/python" ]; then
            for M in numpy pandas scipy matplotlib cooler hicstraw pysam pyBigWig; do
                if cut -f1 "$F" | grep -qix "$M\|py-$M\|$(echo $M | tr A-Z a-z)"; then
                    "$NOUVEAU/envs/$N/bin/python" -c "import $M" 2>/dev/null || { echo "    import $M : ÉCHEC"; ok=0; }
                fi
            done
        fi
        if [ -s "$EXP/$N.R.tsv" ] && [ -x "$NOUVEAU/envs/$N/bin/Rscript" ]; then
            manq=$(comm -23 <(cut -f1 "$EXP/$N.R.tsv" | sort) <("$NOUVEAU/envs/$N/bin/Rscript" -e 'cat(rownames(installed.packages()), sep="\n")' 2>/dev/null | sort))
            [ -z "$manq" ] || { echo "    paquets R à réinstaller à la main : $(echo $manq)"; ok=0; }
        fi
    done
    [ "$ok" = 1 ] && echo "vérification : identique" || echo "vérification : différences ci-dessus" ;;
venv)
    V_ANC=${V_ANC:-$H/venv-ag2}
    V_NEW=${V_NEW:-$H/envs/venv-ag2}
    [ -e "$V_NEW" ] && { echo "$V_NEW existe déjà"; exit 1; }
    PY=$(readlink -f "$V_ANC/bin/python3")
    "$V_ANC/bin/pip" freeze > "$EXP/venv-ag2.pip.txt"
    "$PY" -m venv "$V_NEW"
    "$V_NEW/bin/pip" install -q --upgrade pip
    "$V_NEW/bin/pip" install -r "$EXP/venv-ag2.pip.txt"
    "$V_NEW/bin/python" -c "import alphagenome, pysam, pandas; print('venv-ag2 : alphagenome', alphagenome.__version__)"
    diff <(sort "$EXP/venv-ag2.pip.txt") <("$V_NEW/bin/pip" freeze | sort) && echo "venv-ag2 : mêmes paquets" ;;
*)
    echo "étape inconnue : $ETAPE"; exit 2 ;;
esac
