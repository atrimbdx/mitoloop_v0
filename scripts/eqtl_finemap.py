#!/usr/bin/env python3
"""
eqtl_finemap.py - fine-mapped GTEx v8 eQTLs (SuSiE credible sets, eQTL Catalogue) of a few
genes, for the eQTL track of locus_figure.py (--eqtl).

The eQTL Catalogue (EBI) reprocessed GTEx v8 with SuSiE: for each tissue and gene, credible sets
of variants, each variant with its posterior inclusion probability (PIP) and its effect (beta).
The lead variant of an independent eQTL is not the causal one when it is in linkage
disequilibrium with others; the credible set and the PIP say how sure the causal variant is.

  liste    the GTEx gene-expression datasets of the catalogue (tabix/tabix_ftp_paths.tsv of
           eQTL-Catalogue-resources, which also gives the path of each credible-set file): dataset_id, sample_group, tissue_label, sample_size;
           to check the tissue of each campaign type before fetch
  fetch    one credible_sets.tsv.gz per type (--datasets type=QTD...;...) into --datadir
           (ftp_cs_path of the table, read over https from ftp.ebi.ac.uk)
  extraire the credible-set variants of --genes (symbols, matched to Ensembl ids by the GTF)
           from the fetched files: type, gene, dataset, cs_id, cs_size, variant, chrom, pos
           (1-based), pip, beta, se

  distances  reach of the fine-mapped eQTLs, project genes against the matched control genes
           of gtex_eqtl.py (gtex_matched_pairs.csv: the same controls as the lead-variant
           comparison), over the whole fetched files: for each credible set, distance to the
           gene TSS (GTF gene start on +, end on -, as gtex_eqtl.py) of its top-PIP variant and
           PIP-weighted median distance, and the share of PIP in 0-1 kb, 1-10 kb, 10-100 kb and
           100 kb-1 Mb; per type and set, the effect sizes of gtex_eqtl.py (probability of
           superiority, overlap, Cohen's d on log10(distance + 1)), next to the lead-variant
           medians of gtex_summary.csv when given

Column names are read from the header (gene_id or molecular_trait_id; variant; pip; beta; se;
cs_id; cs_size); a file without them stops with its header printed.
Needs internet for liste and fetch (login node). Python 3 standard library.

Usage (from mitoloop_v0)
  python3 scripts/eqtl_finemap.py liste
  python3 scripts/eqtl_finemap.py fetch --datasets "muscle=QTD000xxx;cardiomyocyte=QTD000yyy" --datadir data/eqtl_finemap
  python3 scripts/eqtl_finemap.py extraire --datadir data/eqtl_finemap --genes BOLA3,COX6A2,COQ9
      --gtf data/gencode.gtf.gz --out results/eqtl_finemap/eqtl_finemap.tsv
"""

import argparse
import csv
import gzip
import io
import shutil
import sys
import urllib.request
from pathlib import Path

META = ("https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/"
        "tabix/tabix_ftp_paths.tsv")       # study_id, dataset_id, ..., quant_method, ftp_cs_path
SUSIE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/{study}/{ds}/{ds}.credible_sets.tsv.gz"
csv.field_size_limit(10 ** 9)


def lire_meta(url=META):
    with urllib.request.urlopen(url, timeout=120) as r:
        return list(csv.DictReader(io.TextIOWrapper(r, encoding="utf-8"), delimiter="\t"))


def gtex_ge(meta):
    return [r for r in meta if r.get("study_label", "").upper().startswith("GTEX")
            and r.get("quant_method") == "ge"]


def cmd_liste(a):
    rows = gtex_ge(lire_meta(a.meta))
    print("dataset_id\tstudy_id\tsample_group\ttissue_label\tsample_size")
    for r in sorted(rows, key=lambda r: r.get("sample_group", "")):
        print(f"{r.get('dataset_id')}\t{r.get('study_id')}\t{r.get('sample_group')}\t"
              f"{r.get('tissue_label')}\t{r.get('sample_size')}")
    print(f"{len(rows)} jeux GTEx (expression)", file=sys.stderr)


def cmd_fetch(a):
    meta = {r["dataset_id"]: r for r in lire_meta(a.meta)}
    d = Path(a.datadir)
    d.mkdir(parents=True, exist_ok=True)
    man = []
    for x in a.datasets.split(";"):
        if "=" not in x:
            continue
        t, ds = (y.strip() for y in x.split("=", 1))
        if ds not in meta:
            sys.exit(f"{ds} absent du catalogue (voir liste)")
        url = (meta[ds].get("ftp_cs_path") or SUSIE.format(study=meta[ds]["study_id"], ds=ds)) \
            .replace("ftp://", "https://", 1)
        f = d / f"{ds}.credible_sets.tsv.gz"
        if f.is_file() and f.stat().st_size > 0:
            print(f"  {t} : {f.name} déjà là")
        else:
            print(f"  {t} : {url}", flush=True)
            tmp = f.with_suffix(".part")
            with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as fo:
                shutil.copyfileobj(r, fo, 1 << 20)
            tmp.rename(f)
        man.append((t, ds, meta[ds].get("sample_group", ""), f.name))
    with open(d / "manifeste.tsv", "w") as fo:
        fo.write("type\tdataset_id\tsample_group\tfichier\n")
        for m in man:
            fo.write("\t".join(m) + "\n")
    print(f"→ {d / 'manifeste.tsv'}")


def gene_ids(gtf, symbols):
    out = {}
    op = gzip.open if str(gtf).endswith(".gz") else open
    with op(gtf, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "gene":
                continue
            at = f[8]
            nm = at.split('gene_name "', 1)[1].split('"', 1)[0] if 'gene_name "' in at else ""
            if nm in symbols:
                out[at.split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]] = nm
    return out


def col(h, *names):
    return next((n for n in names if n in h), None)


BINS = [("0-1kb", 0, 1_000), ("1-10kb", 1_000, 10_000), ("10-100kb", 10_000, 100_000),
        ("100kb-1Mb", 100_000, 10 ** 12)]


def tss_gtf(gtf):
    """Ensembl id (sans version) -> (chrom, TSS) : début du gène sur +, fin sur - (gtex_eqtl.py)"""
    out = {}
    op = gzip.open if str(gtf).endswith(".gz") else open
    with op(gtf, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if len(f) < 9 or f[2] != "gene" or "_PAR_Y" in f[8]:
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
            out[gid] = (f[0], int(f[3]) if f[6] == "+" else int(f[4]))
    return out


def mediane_ponderee(xs, ws):
    o = sorted(zip(xs, ws))
    tot, acc = sum(ws), 0.0
    for x, w in o:
        acc += w
        if acc >= tot / 2:
            return x
    return o[-1][0]


def effets(x, y, n_bins=80):
    """P(x > y) + 0,5 P(x = y), recouvrement des histogrammes, d de Cohen (gtex_eqtl.py)"""
    import math
    if not x or not y:
        return float("nan"), float("nan"), float("nan")
    allv = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    rk, i = {}, 0
    ranks = [0.0] * len(allv)
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1][0] == allv[i][0]:
            j += 1
        for k in range(i, j + 1):
            ranks[k] = (i + j) / 2 + 1
        i = j + 1
    r1 = sum(r for r, (_v, g) in zip(ranks, allv) if g == 0)
    ps = (r1 - len(x) * (len(x) + 1) / 2) / (len(x) * len(y))
    lo, hi = min(allv)[0], max(allv)[0]
    w = (hi - lo) / n_bins or 1.0

    def hist(v):
        h = [0] * n_bins
        for t in v:
            h[min(int((t - lo) / w), n_bins - 1)] += 1
        return [c / len(v) for c in h]
    ov = sum(min(p, q) for p, q in zip(hist(x), hist(y)))
    mx, my = sum(x) / len(x), sum(y) / len(y)
    vx = sum((t - mx) ** 2 for t in x) / max(len(x) - 1, 1)
    vy = sum((t - my) ** 2 for t in y) / max(len(y) - 1, 1)
    sd = math.sqrt(((len(x) - 1) * vx + (len(y) - 1) * vy) / max(len(x) + len(y) - 2, 1))
    return ps, ov, ((mx - my) / sd if sd else float("nan"))


def cmd_distances(a):
    import math
    d = Path(a.datadir)
    man = list(csv.DictReader(open(d / "manifeste.tsv"), delimiter="\t"))
    if a.types:
        man = [m for m in man if m["type"] in a.types.split(",")]
    mito, ctrl = set(), set()
    with open(a.paires) as fh:
        for r in csv.DictReader(fh):
            mito.add(r["mito_gene"].split(".")[0])
            ctrl.add(r["control_gene"].split(".")[0])
    tss = tss_gtf(a.gtf)
    print(f"  {len(mito)} gènes du projet, {len(ctrl)} témoins appariés (gtex_matched_pairs.csv)", file=sys.stderr)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for m in man:
        cs = {}
        with gzip.open(d / m["fichier"], "rt") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            h = rd.fieldnames or []
            cg, cv, cp, cc = col(h, "gene_id", "molecular_trait_id"), col(h, "variant"), col(h, "pip"), col(h, "cs_id")
            if not (cg and cv and cp and cc):
                sys.exit(f"{m['fichier']} : colonnes inattendues : {h}")
            for r in rd:
                g = (r[cg] or "").split(".")[0]
                grp = "mito" if g in mito else ("temoin" if g in ctrl else None)
                if grp is None or g not in tss:
                    continue
                v = r[cv].split("_")
                if len(v) < 2 or ("chr" + v[0].replace("chr", "")) != tss[g][0]:
                    continue
                try:
                    pip, pos = float(r[cp]), int(v[1])
                except ValueError:
                    continue
                cs.setdefault((grp, g, r[cc]), []).append((abs(pos - tss[g][1]), pip))
        for (grp, g, cid), xs in cs.items():
            tot = sum(p for _d, p in xs) or 1.0
            top = max(xs, key=lambda x: x[1])
            parts = {n: sum(p for dd, p in xs if lo <= dd < hi) / tot for n, lo, hi in BINS}
            rows.append({"type": m["type"], "groupe": grp, "gene": g, "cs_id": cid, "variants": len(xs),
                         "pip_tete": top[1], "dist_tete": top[0],
                         "dist_mediane_pip": mediane_ponderee([x[0] for x in xs], [x[1] for x in xs]),
                         **{f"pip_{n}": parts[n] for n, _l, _h in BINS}})
        n_m = sum(1 for r in rows if r["type"] == m["type"] and r["groupe"] == "mito")
        n_c = sum(1 for r in rows if r["type"] == m["type"] and r["groupe"] == "temoin")
        print(f"  {m['type']} ({m['dataset_id']}) : {n_m} credible sets de gènes du projet, {n_c} de témoins",
              file=sys.stderr, flush=True)
    if not rows:
        sys.exit("aucun credible set des gènes appariés")
    cols = list(rows[0])
    with open(out / "distances_cs.tsv", "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in cols) + "\n")
    tete = {}
    if a.resume_tete and Path(a.resume_tete).is_file():
        for r in csv.DictReader(open(a.resume_tete)):
            if r["quantity"] == "abs_dist":
                tete = r
    rc = ["type", "mesure", "cs_mito", "cs_temoin", "mediane_mito", "mediane_temoin", "prob_superiorite",
          "recouvrement", "cohens_d"] + [f"pip_{n}_{g}" for n, _l, _h in BINS for g in ("mito", "temoin")]
    res = []
    lg = lambda v: math.log10(v + 1)  # noqa: E731
    for t in dict.fromkeys(r["type"] for r in rows):
        for mes in ("dist_tete", "dist_mediane_pip"):
            xm = [r[mes] for r in rows if r["type"] == t and r["groupe"] == "mito"]
            xc = [r[mes] for r in rows if r["type"] == t and r["groupe"] == "temoin"]
            ps, ov, cd = effets([lg(v) for v in xm], [lg(v) for v in xc])
            med = lambda v: sorted(v)[len(v) // 2] if v else float("nan")  # noqa: E731
            row = {"type": t, "mesure": mes, "cs_mito": len(xm), "cs_temoin": len(xc),
                   "mediane_mito": med(xm), "mediane_temoin": med(xc), "prob_superiorite": ps,
                   "recouvrement": ov, "cohens_d": cd}
            for n, _l, _h in BINS:
                for g in ("mito", "temoin"):
                    sel = [r[f"pip_{n}"] for r in rows if r["type"] == t and r["groupe"] == g]
                    row[f"pip_{n}_{g}"] = sum(sel) / len(sel) if sel else float("nan")
            res.append(row)
    with open(out / "distances_resume.tsv", "w") as fo:
        fo.write("\t".join(rc) + "\n")
        for r in res:
            fo.write("\t".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in rc) + "\n")
    print("type\tmesure\tCS mito/témoin\tmédiane mito/témoin (pb)\tP(sup)\trecouvr.\td\t"
          "PIP <1 kb / 1-10 / 10-100 / >100 kb (mito ; témoin)")
    for r in res:
        b = lambda g: " / ".join(f"{r[f'pip_{n}_{g}']:.2f}" for n, _l, _h in BINS)  # noqa: E731
        print(f"{r['type']}\t{r['mesure']}\t{r['cs_mito']}/{r['cs_temoin']}\t"
              f"{r['mediane_mito']:,.0f}/{r['mediane_temoin']:,.0f}\t{r['prob_superiorite']:.3f}\t"
              f"{r['recouvrement']:.3f}\t{r['cohens_d']:.3f}\t{b('mito')} ; {b('temoin')}")
    if tete:
        print(f"rappel, variant de tête des eQTL indépendants (gtex_summary.csv) : médiane "
              f"{float(tete['median_mito']):,.0f} pb (mito), {float(tete['median_control']):,.0f} pb (témoins)")
    print(f"→ {out / 'distances_cs.tsv'}, {out / 'distances_resume.tsv'}", file=sys.stderr)


def cmd_extraire(a):
    d = Path(a.datadir)
    man = list(csv.DictReader(open(d / "manifeste.tsv"), delimiter="\t"))
    symbols = {x.strip() for x in a.genes.split(",") if x.strip()}
    ids = gene_ids(a.gtf, symbols)
    manque = symbols - set(ids.values())
    if manque:
        print(f"  absents du GTF : {', '.join(sorted(manque))}", file=sys.stderr)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    cols = ["type", "gene", "dataset", "cs_id", "cs_size", "variant", "chrom", "pos", "pip", "beta", "se"]
    n = 0
    with open(out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for m in man:
            with gzip.open(d / m["fichier"], "rt") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                h = rd.fieldnames or []
                cg, cv, cp = col(h, "gene_id", "molecular_trait_id"), col(h, "variant", "variant_id"), col(h, "pip")
                if not (cg and cv and cp):
                    sys.exit(f"{m['fichier']} : colonnes inattendues : {h}")
                cb, cs_, cc, cz = col(h, "beta"), col(h, "se"), col(h, "cs_id"), col(h, "cs_size")
                k = 0
                for r in rd:
                    g = ids.get((r[cg] or "").split(".")[0])
                    if not g:
                        continue
                    v = r[cv].replace("chr", "", 1).split("_") if r[cv] else []
                    if len(v) < 2:
                        continue
                    fo.write("\t".join([m["type"], g, m["dataset_id"], r.get(cc, "") or "", r.get(cz, "") or "",
                                        r[cv], "chr" + v[0], v[1], r[cp], r.get(cb, "") or "",
                                        r.get(cs_, "") or ""]) + "\n")
                    k += 1
                print(f"  {m['type']} ({m['dataset_id']}) : {k} variants de credible sets", file=sys.stderr)
                n += k
    print(f"{n} variants → {out}", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")     # required=True : Python >= 3.7 seulement
    s = sub.add_parser("liste")
    s.add_argument("--meta", default=META)
    s = sub.add_parser("fetch")
    s.add_argument("--meta", default=META)
    s.add_argument("--datasets", required=True, help="type=dataset_id;... (voir liste)")
    s.add_argument("--datadir", required=True)
    s = sub.add_parser("extraire")
    s.add_argument("--datadir", required=True)
    s.add_argument("--genes", required=True, help="symboles séparés par des virgules")
    s.add_argument("--gtf", required=True)
    s.add_argument("--out", required=True)
    s = sub.add_parser("distances")
    s.add_argument("--datadir", required=True)
    s.add_argument("--paires", required=True, help="gtex_matched_pairs.csv de gtex_eqtl.py (mêmes témoins)")
    s.add_argument("--gtf", required=True)
    s.add_argument("--types", default="", help="types du manifeste (défaut : tous)")
    s.add_argument("--resume-tete", default="", help="gtex_summary.csv de gtex_eqtl.py (rappel des médianes)")
    s.add_argument("--out", required=True)
    a = p.parse_args()
    if not a.cmd:
        p.error("sous-commande requise : liste, fetch, extraire ou distances")
    {"liste": cmd_liste, "fetch": cmd_fetch, "extraire": cmd_extraire, "distances": cmd_distances}[a.cmd](a)


if __name__ == "__main__":
    main()
