#!/usr/bin/env python3
"""
ranger.py - range le home et le scratch de Curta selon plan_rangement.tsv (architecture :
ARCHITECTURE_CURTA.md). Simulation par défaut : affiche ce qui serait fait, avec les tailles.

  python3 curta/ranger.py --etape 1                 # simulation
  python3 curta/ranger.py --etape 1 --appliquer     # exécution
  python3 curta/ranger.py --etape 3 --appliquer --supprimer

Actions du plan (dans l'ordre des lignes de l'étape) :
  creer          crée le dossier
  deplacer       déplace et laisse un lien de compatibilité à l'ancien emplacement (les scripts et
                 les jobs déjà soumis continuent de marcher), retiré à l'étape 3 (retirer_liens) ; même système de fichiers : renommage ; sinon
                 rsync, vérification fichier par fichier (chemin et taille), puis suppression de
                 la source
  deplacer_lie   comme deplacer, mais le lien est permanent (un script attend ce chemin, par ex.
                 results/ag2_v2 ou data/GRCh38.fa dans un dépôt) : jamais retiré
  archiver       comme deplacer, sans lien ; un dépôt git n'est archivé que s'il n'a ni fichier
                 suivi modifié ni commit non poussé
  copier         copie un fichier absent de la destination
  lien           crée (ou remplace) le lien destination -> source ; jamais à la place d'un fichier
  supprimer      supprime, seulement avec --supprimer
  reparer_liens  réécrit les liens du home et du scratch qui visent un chemin déplacé (journal)
  retirer_liens  retire les liens de compatibilité laissés par deplacer (journal)
  manuel         affiche l'instruction (réinstallation des environnements, clone)
Journal : $H/.rangement_journal.tsv (date, action, source, destination, lien). Une ligne déjà
faite (source absente ou devenue un lien vers la destination) est sautée : on peut relancer.
Refus si un job de l'utilisateur tourne (squeue), sauf --forcer. Python 3.6, bibliothèque standard.
"""

import argparse
import os
import shutil
import stat
import subprocess
import sys
import time

U = os.environ.get("USER") or subprocess.check_output(["id", "-un"], universal_newlines=True).strip()
H = os.environ.get("RANGER_H") or "/gpfs/home/" + U
S = os.environ.get("RANGER_S") or "/scratch/" + U
JOURNAL = os.path.join(H, ".rangement_journal.tsv")
EXCLUS = ("/.git", "/miniforge3", "/site-packages", "/envs/", "/mamba/", "/venv", "/.cache")


def x(p):
    return p.replace("$H", H).replace("$S", S) if p and p != "." else p


def taille(p):
    if os.path.islink(p) or not os.path.exists(p):
        return 0
    if os.path.isfile(p):
        return os.path.getsize(p)
    t = 0
    for r, _ds, fs in os.walk(p):
        for f in fs:
            q = os.path.join(r, f)
            if not os.path.islink(q):
                try:
                    t += os.path.getsize(q)
                except OSError:
                    pass
    return t


def go(n):
    return "%.1f Go" % (n / 2 ** 30) if n >= 2 ** 30 else "%.0f Mo" % (n / 2 ** 20)


def liste(p):
    """{chemin relatif: taille} des fichiers (liens : leur cible en texte)"""
    if os.path.isfile(p) or os.path.islink(p):
        return {".": os.path.getsize(p) if not os.path.islink(p) else "-> " + os.readlink(p)}
    out = {}
    for r, ds, fs in os.walk(p):
        for f in fs + [d for d in ds if os.path.islink(os.path.join(r, d))]:
            q = os.path.join(r, f)
            out[os.path.relpath(q, p)] = ("-> " + os.readlink(q)) if os.path.islink(q) else os.path.getsize(q)
    return out


def meme_fs(a, b):
    b = b if os.path.exists(b) else os.path.dirname(b)
    while not os.path.exists(b):
        b = os.path.dirname(b)
    return os.stat(a, follow_symlinks=False).st_dev == os.stat(b).st_dev


def journal(action, src, dst, lien):
    with open(JOURNAL, "a") as fo:
        fo.write("%s\t%s\t%s\t%s\t%d\n" % (time.strftime("%Y-%m-%dT%H:%M:%S"), action, src, dst, lien))


def lire_journal():
    if not os.path.exists(JOURNAL):
        return []
    return [l.rstrip("\n").split("\t") for l in open(JOURNAL) if l.count("\t") >= 4]


def git_propre(rep):
    """None si propre et poussé, sinon la raison"""
    def g(*a):
        return subprocess.run(["git", "-C", rep] + list(a), stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              universal_newlines=True).stdout
    mod = [l for l in g("status", "--porcelain").splitlines() if not l.startswith("??")]
    if mod:
        return "%d fichiers suivis modifiés" % len(mod)
    br = g("rev-parse", "--abbrev-ref", "HEAD").strip()
    nonp = g("log", "--oneline", "origin/%s..HEAD" % br).strip()
    if nonp:
        return "commits non poussés sur %s" % br
    return None


def retirer(p):
    def ecrire(f, q, _e):
        os.chmod(q, os.stat(q).st_mode | stat.S_IWUSR)
        os.chmod(os.path.dirname(q), os.stat(os.path.dirname(q)).st_mode | stat.S_IWUSR)
        f(q)
    if os.path.islink(p) or os.path.isfile(p):
        os.unlink(p)
    else:
        shutil.rmtree(p, onerror=ecrire)


def deplacer(src, dst, avec_lien, a, permanent=False):
    if os.path.islink(src) and os.path.realpath(src) == os.path.realpath(dst):
        return "déjà fait"
    if not os.path.lexists(src):
        return "source absente (déjà déplacée ?)"
    if os.path.lexists(dst):
        return "ERREUR : la destination existe déjà"
    if avec_lien is False and os.path.isdir(os.path.join(src, ".git")):
        r = git_propre(src)
        if r:
            return "ERREUR : dépôt git non propre (%s)" % r
    t = taille(src)
    mode = "renommage" if meme_fs(src, dst) else "copie vérifiée puis suppression"
    if not a.appliquer:
        return "à faire (%s, %s%s)" % (go(t), mode, ", lien laissé" if avec_lien else "")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if mode == "renommage":
        os.rename(src, dst)
    else:
        if shutil.which("rsync"):
            arg = [src + "/", dst + "/"] if os.path.isdir(src) and not os.path.islink(src) else [src, dst]
            subprocess.run(["rsync", "-a"] + arg, check=True)
        elif os.path.isdir(src) and not os.path.islink(src):
            shutil.copytree(src, dst, symlinks=True)
        else:
            shutil.copy2(src, dst, follow_symlinks=False)
        la, lb = liste(src), liste(dst)
        if la != lb:
            diff = sorted(set(la.items()) ^ set(lb.items()))[:5]
            return "ERREUR : copie différente de la source, source gardée (%s)" % diff
        retirer(src)
    if avec_lien:
        os.symlink(dst, src)
    journal("deplacer" if avec_lien else "archiver", src, dst, (2 if permanent else 1) if avec_lien else 0)
    return "fait (%s, %s)" % (go(t), mode)


def reparer_liens(a):
    dep = [(l[2], l[3]) for l in lire_journal() if l[1] in ("deplacer", "archiver")]
    if not dep:
        return "aucun déplacement au journal"
    compat = {l[2] for l in lire_journal() if l[1] == "deplacer"}
    n, faits = 0, []
    for racine in (H, S):
        for r, ds, fs in os.walk(racine):
            if any(e in r + "/" for e in EXCLUS):
                ds[:] = []
                continue
            for f in fs + ds:
                q = os.path.join(r, f)
                if not os.path.islink(q) or q in compat:
                    continue
                c = os.readlink(q)
                if not c.startswith("/"):
                    continue
                for s_, d_ in dep:
                    if c == s_ or c.startswith(s_ + "/"):
                        nc = d_ + c[len(s_):]
                        faits.append((q, c, nc))
                        if a.appliquer:
                            os.unlink(q)
                            os.symlink(nc, q)
                            journal("reparer_lien", q, nc, 0)
                        n += 1
                        break
    for q, c, nc in faits[:30]:
        print("      %s : %s -> %s" % (q, c, nc))
    return ("fait" if a.appliquer else "à faire") + " : %d liens" % n


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--plan", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "plan_rangement.tsv"))
    p.add_argument("--etape", required=True)
    p.add_argument("--appliquer", action="store_true")
    p.add_argument("--supprimer", action="store_true")
    p.add_argument("--forcer", action="store_true", help="même si un job de l'utilisateur tourne")
    a = p.parse_args()
    if a.appliquer and not a.forcer:
        try:
            jobs = subprocess.run(["squeue", "-u", U, "-h", "-t", "R", "-o", "%i %j"], stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, universal_newlines=True).stdout.strip()
        except OSError:
            jobs = ""
        if jobs:
            sys.exit("jobs en cours (ils lisent peut-être un dossier à déplacer) :\n%s\nattendre, ou --forcer" % jobs)
    lignes = [l.rstrip("\n").split("\t") for l in open(a.plan) if l.strip() and not l.startswith("#")]
    lignes = [l for l in lignes[1:] if l[0] == a.etape]
    print("étape %s : %d lignes ; %s ; H=%s S=%s" % (a.etape, len(lignes), "EXÉCUTION" if a.appliquer else
                                                      "simulation (--appliquer pour exécuter)", H, S))
    erreurs = 0
    for l in lignes:
        act, src, dst, note = l[1], x(l[2]), x(l[3]), (l[4] if len(l) > 4 else "")
        if act == "creer":
            r = "existe" if os.path.isdir(dst) else ("à faire" if not a.appliquer else "fait")
            if a.appliquer and not os.path.isdir(dst):
                os.makedirs(dst)
                if dst.endswith("/cles"):
                    os.chmod(dst, 0o700)
        elif act in ("deplacer", "deplacer_lie", "archiver"):
            r = deplacer(src, dst, act != "archiver", a, permanent=act == "deplacer_lie")
        elif act == "copier":
            if os.path.exists(dst):
                r = "existe"
            elif not os.path.exists(src):
                r = "ERREUR : source absente"
            elif a.appliquer:
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                shutil.copy2(src, dst)
                journal("copier", src, dst, 0)
                r = "fait"
            else:
                r = "à faire"
        elif act == "lien":
            if os.path.lexists(dst) and not os.path.islink(dst):
                r = "ERREUR : %s est un vrai fichier" % dst
            elif os.path.islink(dst) and os.readlink(dst) == src:
                r = "existe"
            elif a.appliquer:
                if os.path.islink(dst):
                    os.unlink(dst)
                os.symlink(src, dst)
                journal("lien", src, dst, 0)
                r = "fait"
            else:
                r = "à faire" + (" (cible absente pour l'instant)" if not os.path.exists(src) else "")
        elif act == "supprimer":
            if not os.path.lexists(src):
                r = "absent"
            elif not a.supprimer:
                r = "à supprimer (%s) : --supprimer pour le faire" % go(taille(src))
            elif a.appliquer:
                t = taille(src)
                retirer(src)
                journal("supprimer", src, ".", 0)
                r = "supprimé (%s)" % go(t)
            else:
                r = "à supprimer (%s)" % go(taille(src))
        elif act == "reparer_liens":
            r = reparer_liens(a)
        elif act == "retirer_liens":
            n = 0
            for j in lire_journal():
                if j[1] == "deplacer" and j[4] == "1" and os.path.islink(j[2]):
                    n += 1
                    if a.appliquer:
                        os.unlink(j[2])
                        journal("retirer_lien", j[2], j[3], 0)
            r = ("fait" if a.appliquer else "à faire") + " : %d liens de compatibilité" % n
        elif act == "manuel":
            r = "MANUEL : " + note
        else:
            r = "ERREUR : action inconnue"
        erreurs += r.startswith("ERREUR")
        print("  %-13s %s%s\n      -> %s" % (act, src if src != "." else "", (" -> " + dst) if dst not in (".", "") else "", r))
    if erreurs:
        sys.exit("%d erreurs : rien n'a été fait pour ces lignes" % erreurs)


if __name__ == "__main__":
    main()
