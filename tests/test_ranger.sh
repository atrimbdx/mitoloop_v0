#!/usr/bin/env bash
# test_ranger.sh - curta/ranger.py sur un home et un scratch synthétiques (si possible sur deux
# systèmes de fichiers, /dev/shm et le dossier temporaire) : simulation sans effet, déplacement avec
# lien, copie vérifiée entre systèmes de fichiers, archivage refusé d'un dépôt non poussé, liens
# réparés puis retirés. Prints "PASS test_ranger".
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
R="$HERE/../curta/ranger.py"
T=$(mktemp -d); B=$(mktemp -d -p /dev/shm 2>/dev/null || mktemp -d); trap 'rm -rf "$T" "$B"' EXIT
fail() { echo "FAIL test_ranger: $*" >&2; exit 1; }
export RANGER_H="$T/home" RANGER_S="$B/scratch"
mkdir -p "$RANGER_H/proj/data" "$RANGER_H/res/big" "$RANGER_S/DATA/x" "$RANGER_H/sale"
echo a > "$RANGER_H/proj/data/f.txt"; head -c 5000 /dev/urandom > "$RANGER_H/res/big/b.bin"
echo d > "$RANGER_S/DATA/x/d.txt"; ln -s "$RANGER_S/DATA/x" "$RANGER_H/proj/data/lien"
( cd "$RANGER_H/sale" && git init -q && echo 1 > a && git add a && git -c user.name=x -c user.email=x@x commit -qm i && echo 2 > a )
cat > plan.tsv <<'P'
etape	action	source	destination	note
1	creer	.	$H/projets	.
1	deplacer	$H/proj	$H/projets/proj	.
1	deplacer_lie	$H/res	$S/resultats/res	entre systèmes de fichiers
1	deplacer	$S/DATA	$S/donnees/DATA	.
1	archiver	$H/sale	$S/archives/sale	dépôt modifié : refus attendu
1	reparer_liens	.	.	.
2	retirer_liens	.	.	.
P
cd "$T"
python3 "$R" --plan "$OLDPWD/plan.tsv" --etape 1 > sim.log 2>&1 || true
[ -d "$RANGER_H/proj" ] && [ ! -e "$RANGER_H/projets" ] || { cat sim.log; fail "la simulation a modifié quelque chose"; }
python3 "$R" --plan "$OLDPWD/plan.tsv" --etape 1 --appliquer --forcer > app.log 2>&1 && fail "erreur attendue (dépôt sale)"
grep -q "ERREUR : dépôt git non propre" app.log || { cat app.log; fail "archivage d'un dépôt modifié"; }
[ -L "$RANGER_H/proj" ] && [ "$(cat "$RANGER_H/proj/data/f.txt")" = a ] || fail "déplacement avec lien"
[ -L "$RANGER_H/res" ] && cmp -s "$RANGER_S/resultats/res/big/b.bin" "$RANGER_H/res/big/b.bin" || fail "copie entre systèmes de fichiers"
[ "$(readlink "$RANGER_H/projets/proj/data/lien")" = "$RANGER_S/donnees/DATA/x" ] || { cat app.log; fail "lien non réparé"; }
[ -d "$RANGER_H/sale" ] && [ ! -L "$RANGER_H/sale" ] || fail "dépôt sale déplacé"
python3 "$R" --plan "$OLDPWD/plan.tsv" --etape 1 --forcer > re.log 2>&1 || true
grep -q "déjà fait" re.log || { cat re.log; fail "relance non idempotente"; }
python3 "$R" --plan "$OLDPWD/plan.tsv" --etape 2 --appliquer --forcer > ret.log 2>&1 || { cat ret.log; fail retirer; }
[ ! -e "$RANGER_H/proj" ] && [ -L "$RANGER_H/res" ] && [ -f "$RANGER_H/projets/proj/data/f.txt" ] || fail "liens de compatibilité (retirés) et permanents (gardés)"
echo "PASS test_ranger"
