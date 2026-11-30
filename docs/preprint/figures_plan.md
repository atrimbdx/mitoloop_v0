# Figures plan for the preprint draft

Each figure is drawn from existing campaign outputs, without any new AlphaGenome call.
Paths: reannot results in `~/reannot_git/results/ag2_v2` (Curta), mitoloop_v0 loops in `results/loops_tissus`.

| Figure | Content | Script / command | Inputs | Status |
|---|---|---|---|---|
| 1 | Campaign flowchart with counts at each step | to draw by hand (SVG), or `scripts/svg_to_pptx.py` for an editable version | numbers of the draft | TODO |
| 2a | Loops per tissue, loop-length distribution | small new plot from `loops_<tissu>.tsv` (no script yet) | `results/loops_tissus/loops_*.tsv` | TODO |
| 2b | COQ9 locus: Hi-C map, arcs, rE2G elements, virtual 4C | `scripts/locus_figure.py` (call written by `scripts/choisir_locus.py`) | `.hic` of the tissue, `loops_<tissu>.tsv`, `re2g_elements.tsv` | TODO |
| 2c | Anchor rule (±5 kb, ±15 kb, start-end) | schematic | `ag2_balayage.py comparer_cibles` output | TODO |
| 3a | 10-bp deletion profiles along MANE promoters | `mcia/ag2_profils.py --type <t> --top 20` | `bilan_genes.tsv`, `balayage_<t>.tsv`, `sites_ism.tsv`, `sites_exclus.tsv` | done for muscle/heart? [TODO check] |
| 3b | Critical positions vs TSS | from `ism_<t>.tsv` (histogram; no script yet) | `ism_*.tsv` | TODO |
| 3c | Mutagenesis maps | `mcia/ag2_profils.py --ism --sans-elements` | `ism_*.tsv`, `bilan_genes.tsv` | TODO for 4 types |
| 4 | Motif enrichment | `mcia/contrainte_motifs.py` sites + enrichment table [TODO: script] | `sites.tsv`, `ism_*.tsv` | TODO |
| 5a | Predicted effect vs gnomAD O/E | `mcia/ag2_profils.py --gnomad` | `ism_gnomad_resume.tsv` | rerun on 4 types |
| 5b | Homozygotes vs Hardy-Weinberg | from `ism_gnomad_homozygotes.tsv` | | TODO |
| 6 | Integrated plates (COX6A2, BOLA3, COQ9) | `scripts/planches_panelapp.py --tissu <t>`; zooms `mcia/ag2_figure_locus.py --gene` | `.hic`, loops, elements, `ag2_v2` | TODO |
| 7a | Literature funnel: 47 classes considered → verdicts (19 retained with a published mitochondrial link, of which 4 information only; 18 explicit hypotheses; 10 not retained) → 63 published links by evidence type (33 human cells, 30 animal, 0 human genetics) | small new funnel or stacked-bar plot (no script yet) | `docs/preprint/table_S11_classes_considered.tsv` (columns `verdict`, `layer_status`); `docs/preprint/table_1_retained_mito_links.tsv` (column `evidence_type`) | TODO |
| 7b | Computed layer and paths, drawn apart from the literature (snoDB, miRTarBase Functional MTI, GENCODE cis neighbours, pseudogene parents, MT-RNR2 origin, mt-tRNA origin, U12 cascade to 19 genes), with counts of the 25–30/11 run: 130/132 controls, 2,893 elements with a direct target (266 piRNA clusters, 13 MTRNR2L), 45 by cascade, 31,310/33,104 target rows joined, 612 effect regions (335 seeds, 277 guide regions), 123,987 sORFs, 11 micropeptides placed | schematic by hand (SVG) | cluster reports of the run (reannot up to 2e4ebb9): `elements_nc.rapport.tsv`, `chemin1.rapport.tsv`, `chemin1_cibles.tsv`, `regions_effet.bed`, path 3 report (Curta, `results/nc_effecteur`) | TODO |
| 7c | Pre-filter levels: elements and bp without overlap, cumulated (10,352 bp effect regions → 239,936 bp up to priority classes → 5,051,915 bp with piRNA clusters and cis-neighbour lncRNAs; Table 2) | small new bar plot (no script yet) | `prefiltre_mito.resume.tsv` from `mcia/elements_nc.py prefiltre` (run of 25–30/11) | TODO (numbers available) |
| S1 | Muscle vs heart allele effects | new scatter from `ism_*.tsv` | | TODO |
| S2 | Active elements by distance; contact loss vs RNA | from `elements_actifs.tsv`, `lecture_multi_<t>.tsv`, `bilan_genes.tsv` | | TODO |
| S3 | Calibration | from `calibration.tsv` | | TODO |

Style: blue = decrease of RNA in all AG2 panels (as in `ag2_profils.py`); coding-exon and splice windows hatched; kidney contact maps flagged "imputed".

Figure 7 (non-coding effector axis) uses no AlphaGenome output: panel a is drawn from the literature tables of `docs/preprint/` (Table 1, Table S11), panels b and c from the reannot non-coding effector run of 25–30 November 2026 (`mcia/run_paquet.sh nc_effecteur`, results on Curta under `REANNOT_BASE`). Literature links (panel a) and computed links (panel b) are never drawn in the same panel.

- **Supplementary Fig. S4** (enhancer threshold sensitivity): reannot `mcia/seuil_re2g.py --elements results/paquet/re2g_tous/re2g_elements.tsv --genes ~/mitoloop_v0/genes.txt --out results/seuil_re2g/seuil_re2g` → `seuil_re2g.png/.svg`, `seuil_re2g.tsv`, `seuil_re2g_fractions.tsv`. Status: done (25 Nov 2026), figure on Curta.
