#!/usr/bin/env bash
# test_eqtl_finemap.sh - eqtl_finemap.py extraire and distances on synthetic SuSiE credible sets
# (no network). Prints "PASS test_eqtl_finemap".
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
S="$HERE/../scripts"
W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT
fail() { echo "FAIL test_eqtl_finemap: $*" >&2; exit 1; }
cd "$W"
printf 'type\tdataset_id\tsample_group\tfichier\nmuscle\tQ1\tmuscle\tQ1.credible_sets.tsv.gz\n' > manifeste.tsv
{ printf 'molecular_trait_id\tgene_id\tcs_id\tvariant\tcs_size\tpip\tbeta\tse\n'
  printf 'ENSGM1\tENSGM1\tM1_L1\tchr1_1200_A_G\t2\t0.8\t0.3\t0.1\n'
  printf 'ENSGM1\tENSGM1\tM1_L1\tchr1_40000_A_G\t2\t0.2\t0.3\t0.1\n'
  printf 'ENSGC1\tENSGC1\tC1_L1\tchr1_10000_A_G\t1\t1.0\t0.3\t0.1\n'
  printf 'ENSGX\tENSGX\tX_L1\tchr1_10000_A_G\t1\t1.0\t0.3\t0.1\n'; } | gzip > Q1.credible_sets.tsv.gz
printf 'chr1\tx\tgene\t1000\t2000\t.\t+\t.\tgene_id "ENSGM1.1"; gene_name "M1";\n' > g.gtf
printf 'chr1\tx\tgene\t30000\t50000\t.\t-\t.\tgene_id "ENSGC1.1"; gene_name "C1";\n' >> g.gtf
printf 'mito_gene,control_gene,distance\nENSGM1.1,ENSGC1.2,0.1\n' > p.csv
python3 "$S/eqtl_finemap.py" extraire --datadir . --genes M1 --gtf g.gtf --out e.tsv 2> x.log || { cat x.log; fail extraire; }
[ "$(awk -F'\t' 'NR>1' e.tsv | wc -l)" = 2 ] && awk -F'\t' 'NR==2' e.tsv | grep -q "M1	Q1	M1_L1" || { cat e.tsv; fail "extraire content"; }
python3 "$S/eqtl_finemap.py" distances --datadir . --paires p.csv --gtf g.gtf --out o > d.out 2> d.log || { cat d.log; fail distances; }
python3 - <<'PY' || { cat d.out o/distances_cs.tsv; fail "distances content"; }
import csv
r = {x["groupe"]: x for x in csv.DictReader(open("o/distances_cs.tsv"), delimiter="\t")}
assert r["mito"]["dist_tete"] == "200" and r["mito"]["pip_0-1kb"] == "0.8" and r["mito"]["pip_10-100kb"] == "0.2"
assert r["temoin"]["dist_tete"] == "40000"          # gene on -, TSS at its end (50,000)
assert "ENSGX" not in open("o/distances_cs.tsv").read()
PY
echo "PASS test_eqtl_finemap"
