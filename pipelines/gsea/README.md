# GSEA pipeline (2026-11-19)

Regenerates PROT_GSEA / KLEB_GSEA / OTHERDE_GSEA and GO_SETS_PROP / GO_SETS_META in index.html.

1. Dump app constants to JSON (dump/*.json: DATA, ABUND_TS, PROT_STAT, KLEB_DE, KLEB_RPKM, KLEB_DE_TIMEPOINTS, OTHER_DE, GENE_COG).
2. `build_inputs.py` - ranked lists identical to the app's pwRankList() (ranks.json, 142 lists) + COG sets (cog.json).
3. Download go-basic.obo (purl.obolibrary.org/obo/go/go-basic.obo; used release 2026-07-26) and UniProt GO for
   proteome UP000008080 (rest.uniprot.org/uniprotkb/stream?query=proteome:UP000008080&fields=accession,gene_oln,go_id&format=tsv).
4. `build_go_uniprot.py` - propagate annotations up is_a + part_of, drop roots.
5. `dedupe.py` - merge GO sets with identical gene membership (keep most specific term).
6. `run_fgsea.R ranks.json <sets.json> 5 <out.json>` - fgsea 1.32.2 multilevel, eps=0, seed 42, min 5 / max 500;
   fgseaSimple (1e5 perm) fallback where multilevel returns NA; BH recomputed.
7. `patch_app.py in.html out.html` - writes compact tables + GO sets + JS/methodology/changelog edits.
Validation: rerunning step 6 on the old (unpropagated) GO sets reproduced the previous app tables (same 59 sets,
max |dNES| 0.04 at proteome/fc/T240).

## 2026-11-27: per-gene GO field refreshed (`refresh_go.py`)

The `go` field stored on each gene in `DATA` was an older UniProt release than the GO gene sets built by
steps 3-5. Only 173 of ~2200 annotated genes had an identical term list; 234 genes carried terms UniProt
has since removed (Bd3285 among them, which is why a published lytic transglycosylase showed a
glycosyl-hydrolase term it no longer has) and 364 genes showed none although UniProt now annotates them.

`refresh_go.py index.html` rewrites that field from `go_direct_uniprot.json`, i.e. the same download
that feeds the gene sets. Gene objects round-trip through json byte-identically (checked for all 3645),
so only the objects whose `go` changes are rewritten and the script asserts that no other field moved.

Nothing else had to be recomputed: a fresh download on 2026-11-27 reproduced all 706 sets of
`GO_SETS_PROP` with identical membership, and `go-basic.obo` is still release 2026-07-26, so the
precomputed fgsea tables are current. The hydrolase case study in the manuscript is likewise unchanged
(529 / 251 / 95 re-derived from the refreshed file), because it reads the gene sets and the EC numbers,
never the per-gene `go` field.
