#!/usr/bin/env bash
# inventaire_complet.sh - inventaire en LECTURE SEULE de tout le home et de tout le scratch de
#                         l'utilisateur sur Curta, pour préparer leur rangement :
#                         références, environnements et scripts sur le home ; données produites
#                         et fichiers lourds sur le scratch. Rien n'est modifié, déplacé ni
#                         supprimé.
#
# Sorties : <dossier de sortie>/inventaire_complet_<date>.tar.gz, à envoyer (quelques Mo) :
#   resume.txt         quota, taille de chaque racine et de ses sous-dossiers, extensions
#   arbre.tsv          dossiers de >= SEUIL_DOSSIER_MO Mo jusqu'à la profondeur 5 : taille (Mo),
#                      fichiers, dernière modification, dernier accès
#   gros_fichiers.tsv  fichiers de >= SEUIL_FICHIER_MO Mo : taille, modification, accès
#   depots_git.tsv     dépôts git : chemin, origine, branche, commit, fichiers modifiés,
#                      non suivis, taille des fichiers ignorés par git (résultats, données)
#   envs.tsv           environnements conda et venv : chemin, Python, taille, paquets clés
#   liens.tsv          liens symboliques : lien -> cible (et cible absente)
#   scratch_purge.tsv  sur le scratch, volume par racine non modifié depuis 60 et 80 jours
#                      (purge du scratch à 90 jours, sur la date de modification)
#   scripts.tar.gz     le contenu des scripts hors dépôts git et hors environnements (.sh,
#                      .py, .R, .sbatch, .slurm, .smk, .nf, .yml, .yaml, .json < 1 Mo,
#                      Makefile, README*), et la crontab
#
# Noms masqués : MASQUER (regex de chemins, défaut vide) ; sous un chemin qui correspond, le
# nom des FICHIERS est remplacé par une empreinte (extension gardée) dans toutes les listes,
# et leurs scripts ne sont pas copiés. À utiliser pour un dossier dont les noms de fichiers
# portent des identifiants d'échantillons ou de personnes.
#
# Usage (job, le scratch est gros) :
#   sbatch --partition=ubx2 --time=06:00:00 --mem=8G --wrap "bash /gpfs/home/$USER/mitoloop_v0/curta/inventaire_complet.sh"
#   variables : RACINES (défaut : /gpfs/home/$USER /scratch/$USER), SORTIE (défaut : le home),
#   MASQUER, SEUIL_DOSSIER_MO (50), SEUIL_FICHIER_MO (100)

set -uo pipefail
U=${USER:-$(id -un)}
RACINES=${RACINES:-"/gpfs/home/$U /scratch/$U"}
SORTIE=${SORTIE:-/gpfs/home/$U}
D="$SORTIE/inventaire_complet_$(date +%Y%m%d_%H%M)"
mkdir -p "$D"
export D RACINES MASQUER="${MASQUER:-}" SD="${SEUIL_DOSSIER_MO:-50}" SF="${SEUIL_FICHIER_MO:-100}"
echo "== $(date -Is) inventaire de $RACINES → $D"

# tous les fichiers et liens, une seule passe par racine (pas de lien suivi)
for r in $RACINES; do
    [ -d "$r" ] || continue
    find "$r" -path "$D" -prune -o \( -type f -o -type l \) \
        -printf '%y\t%p\t%s\t%T@\t%A@\t%l\n' 2>/dev/null
done | gzip > "$D/.tous.tsv.gz"
echo "   $(zcat "$D/.tous.tsv.gz" | wc -l) entrées lues"

{ echo "== quota"; mmlsquota -u "$U" --block-size auto 2>/dev/null || quota -s 2>/dev/null || echo "(quota non lisible)"
  echo; echo "== crontab"; crontab -l 2>/dev/null || echo "(aucune)"; } > "$D/quota_cron.txt"

python3 - <<'PY'
import collections, gzip, hashlib, os, re, subprocess, tarfile, time
D, racines = os.environ["D"], os.environ["RACINES"].split()
masq = re.compile(os.environ["MASQUER"]) if os.environ.get("MASQUER") else None
SD, SF = float(os.environ["SD"]) * 2 ** 20, float(os.environ["SF"]) * 2 ** 20
now = time.time()
jour = lambda t: time.strftime("%Y-%m-%d", time.localtime(t))
mo = lambda n: "%.1f" % (n / 2 ** 20)


def montrer(p):
    if masq and masq.search(p):
        b, ext = os.path.splitext(os.path.basename(p))
        return os.path.join(os.path.dirname(p), "f_" + hashlib.sha1(b.encode()).hexdigest()[:10] + ext)
    return p


fichiers, liens = [], []
for ln in gzip.open(D + "/.tous.tsv.gz", "rt", errors="replace"):
    f = ln.rstrip("\n").split("\t")
    if len(f) < 6:
        continue
    if f[0] == "l":
        liens.append((f[1], f[5]))
    else:
        fichiers.append((f[1], int(f[2]), float(f[3]), float(f[4])))
taille = {p: s for p, s, *_ in fichiers}
racine_de = lambda p: next((r for r in racines if p == r or p.startswith(r.rstrip("/") + "/")), "?")

# dépôts git et environnements (à repérer avant les agrégats)
gits = sorted({p[:p.index("/.git/") + 5] for p, *_ in fichiers if "/.git/" in p and p.endswith("/.git/HEAD")})
envs = sorted({os.path.dirname(os.path.dirname(p)) for p, *_ in fichiers if p.endswith("/conda-meta/history")}
              | {os.path.dirname(p) for p, *_ in fichiers if p.endswith("/pyvenv.cfg")})
pkgs = sorted({p[:p.index("/pkgs/") + 5] for p, *_ in fichiers if "/miniforge3/pkgs/" in p or "/miniconda3/pkgs/" in p
               or "/anaconda3/pkgs/" in p})
exclus_scripts = tuple(e.rstrip("/") + "/" for e in envs + pkgs) + ("/.cache/", "/.git/", "/site-packages/", "/node_modules/")

# arbre : taille, nombre, dernière modification et accès par dossier, jusqu'à la profondeur 5
agg = collections.defaultdict(lambda: [0, 0, 0.0, 0.0])
for p, s, m, a in fichiers:
    r = racine_de(p)
    parts = p[len(r):].strip("/").split("/")[:-1]
    for k in range(0, min(len(parts), 5) + 1):
        dd = r if k == 0 else r + "/" + "/".join(parts[:k])
        x = agg[dd]
        x[0] += s; x[1] += 1; x[2] = max(x[2], m); x[3] = max(x[3], a)
with open(D + "/arbre.tsv", "w") as fo:
    fo.write("dossier\tmo\tfichiers\tmodif_max\tacces_max\tgenre\n")
    for dd, (s, n, m, a) in sorted(agg.items()):
        if s >= SD:
            g = "env" if any(dd == e or dd.startswith(e + "/") for e in envs) else \
                ("git" if any(dd == x[:-5] or dd.startswith(x[:-5] + "/") for x in gits) else ".")
            fo.write("%s\t%s\t%d\t%s\t%s\t%s\n" % (dd, mo(s), n, jour(m), jour(a), g))
with open(D + "/gros_fichiers.tsv", "w") as fo:
    fo.write("fichier\tmo\tmodif\tacces\n")
    for p, s, m, a in sorted(fichiers, key=lambda x: -x[1]):
        if s < SF:
            break
        fo.write("%s\t%s\t%s\t%s\n" % (montrer(p), mo(s), jour(m), jour(a)))
with open(D + "/liens.tsv", "w") as fo:
    fo.write("lien\tcible\tcible_existe\n")
    for l, c in liens:
        cib = c if c.startswith("/") else os.path.normpath(os.path.join(os.path.dirname(l), c))
        fo.write("%s\t%s\t%s\n" % (montrer(l), c, "oui" if os.path.exists(cib) else "non"))

# dépôts git : état, et poids de ce que git ignore (résultats, données)
def git(rep, *args):
    try:
        return subprocess.run(["git", "-C", rep] + list(args), stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL, universal_newlines=True, timeout=600).stdout.strip()
    except Exception:
        return ""
with open(D + "/depots_git.tsv", "w") as fo:
    fo.write("depot\torigine\tbranche\tcommit\tdate_commit\tmodifies\tnon_suivis\tignores_mo\ttaille_mo\n")
    for g in gits:
        rep = g[:-5]
        st = git(rep, "status", "--porcelain", "--ignored")
        mod = sum(1 for l in st.splitlines() if l[:2].strip() and not l.startswith(("??", "!!")))
        nsv = sum(1 for l in st.splitlines() if l.startswith("??"))
        ign = 0
        for l in st.splitlines():
            if l.startswith("!!"):
                q = os.path.join(rep, l[3:].strip().strip('"')).rstrip("/")
                if q in agg:
                    ign += agg[q][0]
                elif q in taille:
                    ign += taille[q]
                else:
                    ign += sum(s for p, s, *_ in fichiers if p.startswith(q + "/"))
        tot = agg.get(rep, [0])[0]
        fo.write("%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\n" % (
            rep, git(rep, "remote", "get-url", "origin"), git(rep, "rev-parse", "--abbrev-ref", "HEAD"),
            git(rep, "rev-parse", "--short", "HEAD"), git(rep, "log", "-1", "--format=%cs"), mod, nsv, mo(ign), mo(tot)))

# environnements
with open(D + "/envs.tsv", "w") as fo:
    fo.write("environnement\ttype\tpython\tmo\tpaquets_cles\n")
    for e in envs:
        typ = "venv" if os.path.exists(e + "/pyvenv.cfg") else "conda"
        py = ""
        for c in ("/bin/python3", "/bin/python"):
            if os.path.exists(e + c):
                try:
                    py = subprocess.run([e + c, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        universal_newlines=True, timeout=60).stdout.strip()
                except Exception:
                    py = "?"
                break
        cles = sorted({x.split("-")[0].lower() for x in (os.path.basename(os.path.dirname(q)) for q, *_ in fichiers
                       if q.startswith(e + "/") and q.endswith(".dist-info/METADATA"))}
                      & {"alphagenome", "pysam", "hicstraw", "cooler", "openmm", "pybigwig", "pandas", "matplotlib",
                         "numpy", "scipy", "snakemake", "torch", "tensorflow", "jax", "cyvcf2", "pyliftover"})
        fo.write("%s\t%s\t%s\t%s\t%s\n" % (e, typ, py, mo(agg.get(e, [0])[0]), ",".join(cles)))
    for k in pkgs:
        fo.write("%s\tcache_conda\t.\t%s\t.\n" % (k, mo(agg.get(k, [0])[0])))

# scratch : volume non modifié depuis 60 et 80 jours (purge à 90 jours)
with open(D + "/scratch_purge.tsv", "w") as fo:
    fo.write("dossier\tmo_total\tmo_plus_60j\tmo_plus_80j\n")
    for r in racines:
        if "/scratch/" not in r:
            continue
        acc = collections.defaultdict(lambda: [0, 0, 0])
        for p, s, m, a in fichiers:
            if not p.startswith(r + "/"):
                continue
            top = r + "/" + p[len(r) + 1:].split("/")[0]
            x = acc[top]
            x[0] += s
            if now - m > 60 * 86400:
                x[1] += s
            if now - m > 80 * 86400:
                x[2] += s
        for top, (t, a60, a80) in sorted(acc.items(), key=lambda kv: -kv[1][0]):
            fo.write("%s\t%s\t%s\t%s\n" % (top, mo(t), mo(a60), mo(a80)))

# résumé : racines, sous-dossiers de niveau 1 et 2, extensions
ext = collections.defaultdict(lambda: [0, 0])
for p, s, *_ in fichiers:
    b = os.path.basename(p)
    e = ".".join(b.split(".")[-2:]) if b.endswith((".gz", ".bz2", ".zst")) and b.count(".") >= 2 else \
        (b.rsplit(".", 1)[-1] if "." in b else "(sans)")
    ext[(racine_de(p), e.lower()[:20])][0] += s
    ext[(racine_de(p), e.lower()[:20])][1] += 1
with open(D + "/resume.txt", "w") as fo:
    fo.write(open(D + "/quota_cron.txt").read() + "\n")
    for r in racines:
        fo.write("== %s : %s Go, %d fichiers\n" % (r, "%.1f" % (agg.get(r, [0])[0] / 2 ** 30), agg.get(r, [0, 0])[1]))
        enf = [(dd, v) for dd, v in agg.items() if os.path.dirname(dd) == r]
        for dd, v in sorted(enf, key=lambda kv: -kv[1][0])[:40]:
            fo.write("  %8.1f Go  %7d fichiers  modif %s  %s\n" % (v[0] / 2 ** 30, v[1], jour(v[2]), dd))
            sous = [(d2, w) for d2, w in agg.items() if os.path.dirname(d2) == dd]
            for d2, w in sorted(sous, key=lambda kv: -kv[1][0])[:8]:
                if w[0] >= SD:
                    fo.write("      %8.1f Go  %s\n" % (w[0] / 2 ** 30, d2))
        ex = [(e, v) for (rr, e), v in sorted(ext.items(), key=lambda kv: -kv[1][0]) if rr == r][:25]
        fo.write("  extensions (Go, fichiers) : " + ", ".join(
            "%s %.1f/%d" % (e, v[0] / 2 ** 30, v[1]) for e, v in ex) + "\n\n")
    fo.write("dépôts git : %d ; environnements : %d ; liens : %d (cible absente : %d)\n" % (
        len(gits), len(envs), len(liens), sum(1 for l in open(D + "/liens.tsv") if l.rstrip().endswith("\tnon"))))

# scripts hors dépôts et hors environnements
EXT = (".sh", ".py", ".r", ".sbatch", ".slurm", ".smk", ".nf", ".yml", ".yaml", ".json", ".cfg", ".ini", ".toml")
git_reps = tuple(g[:-5].rstrip("/") + "/" for g in gits)
n = 0
with tarfile.open(D + "/scripts.tar.gz", "w:gz") as tf:
    for p, s, *_ in fichiers:
        b = os.path.basename(p)
        if s > 2 ** 20 or not (b.lower().endswith(EXT) or b in ("Makefile", "Snakefile") or b.startswith("README")):
            continue
        if any(x in p for x in exclus_scripts) or p.startswith(git_reps) or (masq and masq.search(p)):
            continue
        if "/inventaire_complet_" in p:
            continue
        try:
            tf.add(p, arcname=p.lstrip("/"))
            n += 1
        except OSError:
            pass
print("   %d scripts copiés ; %d dépôts git, %d environnements" % (n, len(gits), len(envs)))
PY

rm -f "$D/.tous.tsv.gz"
tar -czf "$D.tar.gz" -C "$(dirname "$D")" "$(basename "$D")"
echo "== $(date -Is) fin → $D.tar.gz ($(du -h "$D.tar.gz" | cut -f1))"
