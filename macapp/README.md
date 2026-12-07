# PEAR-TREE Review (native macOS app)

Swift replacement for the Flask app in `insertion_review/`. One document (`<P>.peartree`, a single SQLite file) =
one tree: the somatic loci of one pipeline run with their reads, hs1 context, genome-wide placements, insert
reconstructions, verdicts and re-classification. Reviewing a document needs no run folder, references or Python.
Contract and memory model: [SPEC.md](SPEC.md).

```bash
bash /Users/jeremy/Documents/PEAR_TREE-macapp/macapp/scripts/build_app.sh
```
```bash
open "/Users/jeremy/Documents/PEAR_TREE-macapp/macapp/build/PEAR-TREE Review.app"
```

- **File ▸ Import Run Folder… (⌘I)**: pick a results folder (e.g. `~/Documents/hsc_results/PD49227`) and where to
  save the document. Import needs the hs1 references in `~/Documents/insertion_review_refs` and Homebrew
  `samtools`, `tabix`, `minimap2` (paths in Settings). The run folder is only read; verdicts in
  `.review/<P>.reviews.sqlite` are copied into the document once. From then on the Flask app and the document are
  independent.
- **Tree**: found as `<run>/<P>.tree`, `patients/*/<P>/<P>.tree`, else any `*.tree` whose tips are > 50 % colonies
  of the run; File ▸ Choose Tree File… (⇧⌘T) attaches another one.
- **Re-classification**: `PTRules` is a port of the `Insertion` rules of `tools/annotate_v2.py` at main `9edde22`,
  plus the SVA rule of pipeline branch `sva-rte-tprt-only` (`fe5414e`: the RTE verdict promotes to class SVA only at
  `tprt_call` TPRT; gold fixtures pinned to `9edde22` will disagree on those loci until regenerated)
  (byte-identical conclusions on 36k replayed cases, `macapp/scripts/dump_rules_gold.py`). It runs on the evidence
  stored in the document: the pipeline's junction sequences / map columns / RTE record plus what the import
  acquired (Smith-Waterman element fits standing in for Dfam hits, minimap2 placements standing in for bowtie2
  maps). The pipeline class is never overwritten; differences are flagged. When annotate_v2 changes, re-port the
  changed rules, bump `rulesVersion`, and documents re-classify from their stored evidence (⇧⌘R).
- Keys: j/k ←/→ prev/next · 1/2/3 TP/FP/unsure · 0 clear · n note · t tree · r reconstruct · s tier · ? help.

CLI (also inside the bundle, `Contents/MacOS/ptreview`): `import <runDir> <out.peartree> [--no-genome-map]
[--tree FILE]`, `info`, `dump locus|reconstruct|tree|loci|evidence <doc> [id]`, `reclassify <doc> [--force]`,
`attach-tree`, `export-reviews`.

Tests: `swift test -c release -Xswiftc -enable-testing --scratch-path .build-test` (parity tests need the local
`macapp/.fixtures/`, made by `scripts/dump_gold*.py`; they skip without it). `scripts/parity.sh --genome-map`
re-imports both fixture runs and diffs every locus, reconstruction, list, tree and reviews.tsv against the Python.

Not ported: the cross-patient `/somatic` queue (per document: filter "pending second sign-off"), `tools/rte`
(its columns are imported, not recomputed), Dfam/nhmmscan and bowtie2 (approximated as above).
