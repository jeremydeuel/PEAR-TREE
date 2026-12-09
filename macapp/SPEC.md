# PEAR-TREE Review — native macOS app (contract; read this first)

Native Swift replacement for the Flask app in `insertion_review/` (its contract: `insertion_review/SPEC.md`,
`insertion_review/README.md` — read both; the Python stays in this worktree as the reference implementation).

Decisions taken by Jeremy (2026-11-30):
- **1 document = 1 tree** (one patient run). The document is a self-contained single file `<P>.peartree`
  (a SQLite database) created by *importing* a pipeline results folder (e.g. `~/Documents/hsc_results/PD49227`).
  After import the run folder, reference genomes and external tools are **not** needed to review.
- **Somatic only**: a document holds the loci of `<P>.somatic.xlsx` (as the Flask cache does since fcd91dd).
- **Genome-wide placement is precomputed at import** (minimap2 as a batch subprocess); no index in the app's RAM.
- **Automatic re-classification**: a native Swift port of the decision rules of `tools/annotate_v2.py`
  (pinned: main `9edde22`, read it with `git -C /Users/jeremy/Documents/PEAR_TREE show 9edde22:tools/annotate_v2.py`)
  runs over the evidence stored in the document. No Python at run time.
- v1 scope: locus review page, locus list, tree view, insert reconstruction, second sign-off (per document).

## Ground rules for workers

- Work ONLY in `/Users/jeremy/Documents/PEAR_TREE-macapp` (branch `review-macos`). Never edit the other checkouts
  (`PEAR_TREE`, `PEAR_TREE-review`, …) or anything under `~/Documents/hsc_results` (live review databases!).
  Test data = the COPIES in `macapp/.fixtures/runs/` (PD57332 GRCh38, 10 somatic loci; PD42191 GRCh37, 155).
- You own only your module's directories (`Sources/<Module>`, `Tests/<Module>Tests`). `PTBase` and `Package.swift`
  are the lead's: if you need a change there, say so in your report instead of editing (adding a *dependency you
  were told you have* is fine). Do not edit another worker's module; report interface problems.
- Build/test only your module, with your own scratch path, so parallel workers do not collide:
  `cd /Users/jeremy/Documents/PEAR_TREE-macapp/macapp && swift build --target <Module> --scratch-path .build-<Module>`
  and `swift test --scratch-path .build-<Module> --filter <Module>Tests` (if another module fails to compile under
  `swift test`, re-run later or test via `swift build --target <Module>Tests`; do not fix their code).
- Swift 6.4 toolchain, tools-version 5.10 (Swift 5 language mode), macOS 14+, **no third-party packages**.
  System modules only: Foundation, SQLite3, zlib, Compression, Accelerate, AppKit/SwiftUI (app only).
- Do not commit; the lead commits. No pushes ever.
- Python reference venv (read-only use, e.g. to produce expected values):
  `/Users/jeremy/Documents/PEAR_TREE-review/venv/bin/python` with `sys.path` at `/Users/jeremy/Documents/PEAR_TREE-review`.
  NEVER point it at `~/Documents/hsc_results`; use `macapp/.fixtures/runs`. `IR_GENOME_MAP=0` unless you need mates.
- Gold outputs of the Python app for both fixture runs: `macapp/.fixtures/gold/<P>/` —
  `meta.json`, `loci.json`, `tree.json`, `reviews.tsv`, `locus/<id with : -> _>.json` (the LOCUS JSON, with
  genome-wide placements), `reconstruct/<id>.json`. Made by `macapp/scripts/dump_gold.py`. Parity with these files
  is the acceptance test of every port. Tests that need `.fixtures` must `XCTSkip` when it is absent.
- Report at the end: what exists, the public API (signatures), what is NOT done or deviates from the Python,
  test results (numbers), measured speed/memory where relevant. Be factual; unverified = say so.

## Memory model (a hard requirement, design for it)

- A document's steady state is small: loci *summaries* (≤ a few thousand small structs) in RAM; everything heavy
  (reads, alignments, windows, reconstruction) is a zlib-compressed JSON blob per locus in SQLite, decoded on demand
  and kept in a per-document LRU (cost-limited, default 8 loci, dropped on memory-pressure and on close).
- One SQLite connection per document: `journal_mode=DELETE` (single file, no -wal), `cache_size=-8000` (8 MB),
  `mmap_size=0`. Closing the document closes the connection and frees every cache. Verdict writes are immediate
  transactions (the document is never "dirty"; no whole-file rewrite on save).
- Import streams: pipeline files are scanned line by line (`PTBase.LineReader`, constant memory) and filtered to the
  somatic loci while scanning — never materialise `reads.fa.gz` (1.4 GB), `joint.tsv` (450 MB) or a whole BAM.
  Reference genome = memory-mapped `.2bit` (`Data(contentsOf:options:.alwaysMapped)`); rmsk/transcripts via `tabix`
  subprocess queries; BAM via `samtools view` subprocess; minimap2 as ONE batch subprocess per import (its ~9 GB live
  in the child and are returned on exit). Imports are serialised app-wide (never two indexes at once). Work per locus
  inside `autoreleasepool`, write each locus to the document as it finishes, keep nothing per-locus afterwards.
- UI: draw tracks/reads with `Canvas`/Core Graphics (one drawing pass), never one view per base or per read.

## Modules (`macapp/Sources/<Module>`)

| module | port of | contents |
|---|---|---|
| `PTBase` (lead) | — | `Seq.revcomp`, `LineReader` (gz/plain lines), `Blob.compress/decompress`, `Subprocess.run/stream/locate`, `JSONValue`, `PTError` |
| `PTModels` | SPEC "LOCUS JSON", reconstruct/tree JSON | `Codable` value types that decode the gold JSON exactly: `LocusDetail`, `Reconstruction`, `TreeView`, `LocusSummary`, `Review`, `AnnotationOverride`, … (snake_case keys via `CodingKeys`; unknown/loose dicts as `[String: JSONValue]`) + review logic (`rteFamily`, `secondRequired`, `finalVerdict`) |
| `PTStore` | `data.py` reviews part, `crossrun.py` | the `.peartree` document: schema, open/create, summaries, blobs, reviews (verdict, second sign-off, annotation override with stale check), reclassification columns, TSV export, import of an old `.review/<P>.reviews.sqlite` |
| `PTTree` | `tree.py`, `static/treeview.js` layout maths | Newick parser, tip sets, MRCA placement of carrier sets, monophyly flag, TP53 clades, `TreeView` builder from a store |
| `PTImport` | `data.py` (cache build) | streaming readers of a run folder → `RawLocus` (= `Dataset.get()` dict): combined.txt.gz, annotated.csv.gz, evidence, reads.fa.gz, joint.tsv, genotypes, somatic.xlsx (unzip + XMLParser), insertionsonly.bam / `<P>.bam` hits, splice.tsv |
| `PTGenome` | `genome.py`, `gmap.py` | `TwoBit` (mmap), `ChainLift` (hg38/hg19 → hs1, incl. the − strand and nudge logic), `Tabix` rmsk/transcripts queries, `GenomeMapper` (minimap2 batch placement with gmap.py's unique/multi/partial classification, clusters), `RefConfig` (paths) |
| `PTAlign` | `align.py`, `rte.py` | Smith-Waterman local/glocal both strands, `mapToWindow`, `RteLibrary.bestFit` |
| `PTRules` | `tools/annotate_v2.py` `Insertion` rules + `element_class` + `tools/rte/locus_class.py` | `RuleEvidence` (Codable) → `Classification`; pure, no I/O |
| `PTReconstruct` | `reconstruct.py` | insert reconstruction → `PTModels.Reconstruction` |
| `PTLocus` | `locus.py` + orchestration | `LocusBuilder` (RawLocus + refs → `LocusDetail`), `RuleEvidenceBuilder`, `ImportPipeline` (run folder → document, progress, cancel), `Reclassifier` (document-wide) |
| `ptreview` | `__main__.py` | CLI: `import <runDir> <out.peartree>`, `dump locus|reconstruct|tree|loci <doc> [id]` (JSON, for parity diffs), `reclassify <doc>`, `info <doc>` |
| `PearTreeReview` | `static/*` | AppKit `NSDocument` + SwiftUI views |

## Document schema (`.peartree`, SQLite; `PRAGMA user_version` = schema version, `application_id` = 0x50545231 "PTR1")

```sql
meta(key TEXT PRIMARY KEY, value TEXT)   -- patient, assembly, created, source_dir, source_stamp(json), app_version,
                                         -- tree_newick, tree_file, tp53_json, n_colonies, genome_map_state, annotation_classes(json)
loci(id TEXT PRIMARY KEY, ord INTEGER,   -- ord = somatic xlsx order
     contig TEXT, start INTEGER, "end" INTEGER, gap INTEGER, kind TEXT, token TEXT,
     class TEXT, conclusion TEXT, element TEXT, tprt_call TEXT, tprt_score REAL,      -- pipeline values, never modified
     joint_best TEXT, n_carriers INTEGER, carriers_json TEXT,
     tier TEXT, tier_note TEXT, somatic_json TEXT,                                    -- full xlsx row
     re_class TEXT, re_conclusion TEXT, re_notes TEXT, re_rules TEXT, re_updated TEXT) -- reclassification (PTRules)
blobs(locus TEXT, kind TEXT, data BLOB, PRIMARY KEY(locus, kind))   -- kind: detail | reconstruct | evidence ; zlib JSON
reviews(locus TEXT PRIMARY KEY, verdict, note, updated, ann_class, ann_note, ann_updated, verdict2, note2, updated2)
       -- identical columns/semantics to the Python reviews.sqlite (insertion_review/SPEC.md); importable/exportable
```
`detail` = `LocusDetail` JSON without the per-request fields (`prev_id next_id index total review
annotation_override timings`; those come from `loci`/`reviews` at display time). `evidence` = `PTRules.RuleEvidence`.

## Re-classification (PTRules + PTLocus)

`PTRules.classify(_ e: RuleEvidence, config: RuleConfig = .default) -> Classification`
(`Classification { cls, conclusion, notes: [String], rulesVersion }`), a faithful port of
`Insertion.conclusion()` → `VariantAnnotationContainer.element_class()` → `locus_class()` (RTE record precedence).
`RuleEvidence` carries exactly what the Python `Insertion` object holds when `conclusion()` runs: title/locus,
left/right junction sequences (case = aligned/clipped), evidence clips, Dfam-style element hits per side, clip maps
per side (position, MAPQ, strand, rmsk annotations at the junction-near end, exons), local (split) maps, splice
hits, reciprocal partner, reference bases the SV rules fetch (pre-fetched windows; nil = that rule is inert, as in
the Python when the 2bit is absent), genotype-read evidence, the pipeline's RTE record columns, n_ins/n_wt/n_art.
Each evidence item records its `source` (`pipeline` = read from the run's files, `app` = acquired by this app:
SW element fits, minimap2 placements, reconstruction) so the UI can show *why* a call changed.
`PTLocus.RuleEvidenceBuilder` fills it at import; `Reclassifier` re-runs all loci of a document from the stored
`evidence` blobs (cheap) at import, when `rulesVersion` differs from `re_rules`, and on demand.
The pipeline's `class`/`conclusion` are never overwritten; the UI shows both and flags `re_class != class`.

### Retroviral LTRs and ERVs (the app's own addition, no python counterpart)

`resources/rte_library/ltr_models.fa` and `ltr_models_mouse.fa` (see that directory's README) hold the
retrovirus / ERV models: the complete **HIV-1** LTR (`LTR_HIV1`, HXB2 1–634 = U3 454 + R 96 + U5 84) and the
self-inactivating lentiviral-**vector** LTR (`LTR_LENTI_SIN`, which is only the U3 *ends* of that one), the
**HERV-K (HML-2)** LTRs, and the active insertionally polymorphic **mouse ERVs** (IAP, ETn/MusD, MMERVK10C,
MuLV: LTR + internal model each). Each entry's FASTA description carries `species=` (`human` / `mouse` /
`any` — an exogenous retrovirus or a vector belongs to no host genome) and `family=`. Two places use them, and
neither touches an L1/Alu/SVA call:

- **PTRules**: `provirusConclusion()` (ported from annotate_v2 → `PROVIRUS_LTR`; `ltrU3Intact()` separates a
  wild-type HIV-1 provirus, "U3 intact", from a SIN vector), `hervkConclusion()` (`HERV-K (HML-2) LTR …` →
  `HERVK_LTR`) and `mouseErvConclusion()` (`mouse ERV LTR …` → `ERV_LTR`). All anchor an LTR **terminus** probe
  at the junction. The HERV-K and mouse-ERV rules are additionally gated on there being no poly-A hallmark and
  on nothing else having identified the insert (`artefact` / `unknown` only), so an SVA — whose 3' SINE-R is
  HERV-K-LTR-derived — is never re-labelled. Their probes are the models' own first/last 26 bp, pinned to the
  FASTA by `PTRulesTests.LtrRuleTests`.
  Because the pinned Python has no counterpart for these two rules, the gold replay cannot require byte
  equality where one of them fires: `GoldParityTests.APP_ONLY_RULES` maps the app-only branch lines (1684
  HERV-K, 1685 mouse ERV) to their conclusion prefix and class, and `appOnlyRuleAccepted` accepts a case only
  when the app's conclusion / `elementClass` / `cls` are that rule's own AND the Python identified nothing
  (`elementClass` artefact / unknown) on its own fall-through branch (1707); every other field is still
  compared. Any other departure is a mismatch, as before. The accepted ones are printed by the replay —
  real.json: 12 cases (6 loci, each an exact LTR5_Hs terminus at a junction).
- **PTReconstruct**: the LTR overlay (`Ltr.swift`). The element choice runs first over L1/Alu/SVA as before; an
  LTR model replaces it only when it explains **more** insert bases, otherwise it annotates what the element
  leaves. Hits become `ltr` segments plus a top-level `ltr` ({name, family, len, strand, aligned, identity,
  label}) and an `ltr` event. `Reconstructor.prepare(… ltrOverlay: false)` restores python parity (the gold
  replay passes it). `ptreview ltr-scan <doc>` re-runs just this over a document's stored junction contigs, so a
  document imported before a model change can be checked without re-importing.

### Species (mouse runs)

The run's discovery assembly decides which libraries the reconstruction offers (`RteSpecies.of(assembly:)`:
`GRCh*`/`hg*`/`hs1` → human, `GRCm*`/`mm*` → mouse, anything else → human). A human run gets `consensus.fa`
(L1/Alu/SVA) and the human + `any` LTR models; a mouse run gets `mouse_consensus.fa` — the active mouse TPRT
elements `L1MdTf_I/II`, `L1MdA_I`, `L1MdGf_I` (full length, stitched from Dfam's 5end/orf2/3end), the 7SL-derived
SINEs `B1_Mus1/2` and the tRNA-derived `B2_Mm1a/1t/2` (families `L1` / `B1` / `B2`) — and the mouse + `any` LTR
models. The two species' consensi are never mixed: a mouse L1Md and a human L1HS are ~75% identical, so offering
both would let the wrong species' model win a junction. The mouse consensi are also kept out of `RteLibrary.entries`,
so the RTE (re)classification of human runs is untouched. Importing a mouse run additionally needs mouse references
(a GRCm39 2bit, a chain to the display assembly, rmsk/transcript tracks) — not yet in `RefConfig`.

## Coordinates / orientation
Exactly as `insertion_review/SPEC.md` ("Coordinates in the JSON", LEFT/RIGHT ⇔ `:L`/`:R`, hs1-site-forward display,
− strand chains). Do not re-derive: port the Python and prove it against the gold JSON.

## References and tools (import time only; `PTGenome.RefConfig`, defaults below, overridable in app Settings)
- `/Users/jeremy/Documents/insertion_review_refs/hs1.2bit`, `…/hg38ToHs1.over.chain.gz`, `~/.pyliftover/hg19ToHs1.over.chain.gz`
- `/Users/jeremy/Documents/insertion_review_refs/prepared/hs1.rmsk.bed.gz(.tbi)`, `hs1.transcripts.bed.gz(.tbi)`, `hs1.sr.mmi`
- discovery-genome 2bit (optional): `/Users/jeremy/Documents/insertion_review_refs/hg19.2bit` (GRCh37); hg38.2bit not present locally
- RTE library: `<repo>/resources/rte_library` (bundled into the .app by `scripts/build_app.sh`)
- trees: `<repo>/patients/*/<P>/<P>.tree`, also `/Users/jeremy/Documents/PEAR_TREE/patients`; TP53 clades `~/Documents/TP53_HSPC_trees/index.tsv`
- tools: `/opt/homebrew/bin/{samtools,tabix,minimap2}`, `/usr/bin/unzip` (`Subprocess.locate`)
