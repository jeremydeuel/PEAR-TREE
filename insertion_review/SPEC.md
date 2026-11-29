# Insertion review app — contract (read this first)

Local-only Flask app: one page per insertion call; one server for every patient results dir under a
root (e.g. `/Users/jeremy/Documents/hsc_results`; each run like `.../PD51635`, GRCh38). Run with the worktree venv:

```
cd /Users/jeremy/Documents/PEAR_TREE-review
venv/bin/python -m insertion_review prep-refs                  # once: tabix rmsk + transcripts
venv/bin/python -m insertion_review serve --root /Users/jeremy/Documents/hsc_results --port 5055
```

Python 3.12 venv at `/Users/jeremy/Documents/PEAR_TREE-review/venv` has: flask, pysam, pyliftover,
py2bit, edlib, mappy, numba, numpy, pandas. **No parasail** (does not build) — use numba.
Do not pip install anything else without a very good reason (say so in your report).

## Package layout (each worker owns ONLY its files)

| file | owner |
|---|---|
| `insertion_review/config.py` | given (paths) — do not change defaults without reason |
| `insertion_review/genome.py`, `tests/test_genome.py` | W2 genome |
| `insertion_review/data.py`, `tests/test_data.py` | W1 data |
| `insertion_review/align.py`, `insertion_review/rte.py`, `tests/test_align.py` | W3 align |
| `insertion_review/static/*` (index.html, app.js, style.css), `static/fixture_locus.json` | W4 frontend |
| `insertion_review/locus.py`, `server.py`, `__main__.py` | integration (W1 writes a first version; lead finalises) |

## Reference data (all on hs1 = T2T-CHM13v2.0, `chr`-prefixed contigs)

`config.py` holds the paths:
- hs1 genome: `/Users/jeremy/Documents/insertion_review_refs/hs1.2bit` (py2bit)
- chains: `/Users/jeremy/Documents/insertion_review_refs/hg38ToHs1.over.chain.gz` (GRCh38 → hs1),
  `/Users/jeremy/.pyliftover/hg19ToHs1.over.chain.gz` (GRCh37/hg19 → hs1; numeric contigs need `chr` added, `MT`→`chrM`)
- RepeatMasker: `/Users/jeremy/Documents/rates_and_mpn_trees/mpn_trees/annot_support/hs1.repeatMasker.out.gz`
  (RepeatMasker `.out`, 3 header lines, whitespace columns; strand `+`/`C`; repStart/repLeft have parens)
- genes: `/Users/jeremy/Documents/insertion_review_refs/hs1.ncbiRefSeq.gtf.gz` (UCSC GTF; transcripts with exon/CDS rows)
- RTE library: `<repo>/resources/rte_library/` — `consensus.fa` (9 class consensuses, sense, no poly-A),
  `consensus_landmarks.tsv` (1-based inclusive features), `l1_intact.fa`, `active.tsv` (181 active L1s),
  `alu_y_intact.fa`, `sva_intact.fa`, `dfam_young.fa`, `README.md` describes them.
- prepared indexes go to `/Users/jeremy/Documents/insertion_review_refs/prepared/`.

## Patient results dir (PD51635 example; all these exist)

- `<P>.combined.txt.gz` — FASTQ, `@<contig>:<start>-<end>:L|R`. lowercase = clipped (inserted) bases,
  uppercase = aligned reference flank. `:R` = `ALIGNED + clip` = UPSTREAM flank (ref ends at `end`),
  `:L` = `clip + ALIGNED` = DOWNSTREAM flank (ref starts at `start`). Allele = `ref[..end) + insert + ref[start..)`.
  gap = end − start: > 0 TSD = ref[start:end) (0-based half-open), 0 blunt, < 0 target-site deletion
  (ref[end:start) deleted). One-sided tokens: `polyA_<pos>`, `disc_<pos>`, `oneside_<pos>` in place of one coordinate
  (only one record then).
- `<P>.annotated.csv.gz` — TAB-separated despite the name; header `locus class conclusion n_ins … rte_detail joint_best joint_n_carriers joint_log10_bf_tree` (one row per locus with n_ins>0; 8,729 rows).
- `<P>.insertions.evidence.tsv.gz` — one row per (insertion_id, side LEFT|RIGHT); `clip_consensus`
  (same case convention as combined), `n_reads n_fragments n_independent n_samples n_mates polya_len_median …`.
- `<P>.insertions.reads.fa.gz` (269 MB) — `>locus|SIDE|ROLE|sample|frag|r12` + allele-forward seq.
  ROLE: CLIP (junction read), POLYA, DISC (discordant read anchored at the site), SPAN, SHORT, MATE (the
  partner of a CLIP/DISC/... read with the same (sample, frag); for DISC it lies inside the inserted element).
  A **discordant pair** = DISC row + MATE row with equal (sample, frag).
- `<P>.insertionsonly.bam` — clip-only seqs (`<P>.fq.gz`, qname `<locus>:L|R`) remapped to hs1 with
  `bowtie2 -k 1000 --local --very-fast`, then `-F 2308` ⇒ only the PRIMARY hit survives; tags AS, XS.
  This is the only genome-wide clip mapping we have: show primary hit + MAPQ + AS/XS
  ("unique" if no XS, "multi (XS==AS)" if XS==AS, "multi (XS<AS)" otherwise). No hit counts exist.
- `<P>.bam` — full combined records (flank+clip) `--end-to-end --sensitive` on hs1 (primary only).
- `<P>.genotypes.csv.gz` — `;`-separated, numeric P(carrier) per colony (header first cell empty), or call strings.
- `<P>.joint.tsv` (65 MB) — `locus locus_kind n_colonies_data best carriers n_carriers post_best …`.
- `<P>.combined.splice.tsv` optional.

## Coordinates in the JSON

All hs1 coordinates: 0-based half-open, contig `chrN`. Discovery coordinates are kept verbatim in `discovery`.
hs1 lift: lift `start` and `end` breakpoints individually; if they land on different contigs/strands or
farther apart than |gap|+50, `lift.ok=false` with a note, and the views are centred on the lifted `start`
(or `end` for one-sided loci with a token on `start`).
If the chain maps to the − strand, the hs1 view is still drawn on hs1 + strand and `lift.strand="-"` is shown;
sequences coming from the discovery genome orientation (clips, mates) must be reverse-complemented for
hs1-forward display — `locus.py` does this; workers receive/return hs1-forward data.

## Python interfaces

### genome.py (W2)
```python
class Genome:
    def __init__(self, cfg=config.DEFAULT): ...
    def fetch(self, contig, start, end) -> str            # uppercase, clipped to contig bounds
    def contig_length(self, contig) -> int
    def lift(self, contig, pos0, assembly) -> dict | None # {"contig","pos","strand"}; assembly "GRCh38"|"GRCh37"|"hs1"
    def rmsk(self, contig, start, end) -> list[dict]      # {"start","end","strand":"+"|"-","name","class","family","div","rep_start","rep_end","rep_left","id"}
    def transcripts(self, contig, start, end) -> list[dict]   # {"id","gene","strand","start","end","exons":[[s,e],..],"cds":[s,e]|None,"biotype"}
def prep_refs(cfg=config.DEFAULT, force=False) -> None   # bgzip+tabix rmsk + transcripts into cfg.prepared_dir
```
rmsk: keep ALL repeat classes (SINE, LINE, LTR, DNA, Simple_repeat, Low_complexity, Satellite, ...).
transcripts: one record per transcript_id (NM_/NR_/XM_...), gene_name from GTF attributes.

### align.py + rte.py (W3)
```python
@dataclass
class Alignment:   # hs1/ref coordinates relative to the ref string passed in, 0-based half-open
    score: int; q_start: int; q_end: int; r_start: int; r_end: int; strand: str  # strand of QUERY vs ref ("+"/"-")
    cigar: str; q_aln: str; match: str; r_aln: str   # gapped strings, match line uses '|' ' ' and '.' for mismatch
    identity: float; mismatches: int; gaps: int; qlen: int
def sw_align(query, ref, *, mode="local"|"glocal", both_strands=True, ...) -> Alignment | None
def map_to_window(query, ref, offset, *, min_identity=0.85, min_aligned=20, max_hits=5) -> list[dict]
    # all non-overlapping hits best-first; dict = Alignment fields + absolute "start","end" (offset added)
    # + "second_best_score" on the first hit
class RteLibrary:
    def __init__(self, lib_dir): ...   # consensus.fa + l1_intact (active.tsv subset flagged) + alu_y_intact + sva_intact + dfam_young
    def best_fit(self, seq, top=5) -> dict | None
    # {"library","name","subfamily","active":bool,"strand","ref_start","ref_end","ref_len","identity","score",
    #  "q_start","q_end","qcov","alignment":{"q":..,"m":..,"r":..},"landmarks":[{"name","start","end"}],
    #  "consensus": {same keys for best class consensus, consensus.fa coords + landmarks},
    #  "alternatives":[{"library","name","subfamily","identity","score","strand","qcov"}]}
```
Must be fast: map_to_window(150 bp, 20 kb) ≲ 20 ms after numba warm-up; best_fit(200 bp) ≲ 1 s.

### data.py (W1)
```python
class Dataset:
    def __init__(self, results_dir, cache_dir=None): ...  # builds/opens <results_dir>/.review/<P>.sqlite (prep on first use, with progress print)
    patient: str; assembly: str      # "GRCh38" if chr-prefixed contigs else "GRCh37"
    def list_loci(self, q=None, cls=None, call=None, min_carriers=None, reviewed=None, sort="order", offset=0, limit=100) -> (int, list[dict])
    def neighbours(self, locus_id, **same_filters) -> (prev_id, next_id)
    def get(self, locus_id) -> dict   # raw, DISCOVERY orientation:
      # {"id","contig","start","end","gap","kind":"TSD"|"DELETION"|"BLUNT"|"ONE_SIDED","one_sided_token",
      #  "annotation":{col:val}, "joint":{...}|None, "genotypes":{colony:p}|None,
      #  "records":{"L":{"insert":str,"flank":str}|None,"R":...},      # from combined.txt.gz
      #  "evidence":{"L":{row dict}|None,"R":...},                     # LEFT→L? see note below
      #  "reads":[{"side","role","sample","frag","r12","seq"}],
      #  "farm_hits":{"L":{"contig","pos","end","strand","mapq","as","xs","cigar","seq"}|None,"R":...},   # insertionsonly.bam
      #  "full_hits":{"L":{...}|None,"R":...}}                         # <P>.bam
    def get_review(self, locus_id) -> dict | None
    def set_review(self, locus_id, verdict, note) -> None   # stored in <results_dir>/.review/<P>.reviews.sqlite (separate file; never deleted by re-prep)
    # reviewer annotation override -- same reviews.sqlite, table `reviews`, columns ann_class/ann_note/ann_updated
    def get_annotation(self, locus_id) -> {"class": str, "note": str, "updated": str | None}   # '' / None = never set
    def set_annotation(self, locus_id, cls, note, expected_updated=<unchecked>) -> dict        # returns the stored state
    def annotation_classes(self) -> list[str]   # ANNOTATION_CLASSES, then this run's other annotated classes
    def export_reviews(self) -> list[dict]      # EXPORT_COLUMNS, every locus with a verdict or an annotation
```

### Reviewer annotation override (contract)
- The pipeline's annotation (`<P>.annotated.csv.gz`, somatic xlsx, `.review/<P>.sqlite` cache) is **never** modified;
  `annotation.class` in the LOCUS JSON and `class` in list rows stay the pipeline values.
- The override lives in the existing reviews file `<results_dir>/.review/<P>.reviews.sqlite`, table `reviews`
  (key `locus` = the locus id, e.g. `1:109660358-109660367`), columns `ann_class TEXT NOT NULL DEFAULT ''`,
  `ann_note TEXT NOT NULL DEFAULT ''`, `ann_updated TEXT` (UTC `YYYY-MM-DDTHH:MM:SS.mmmZ`). Older reviews files gain the
  columns in place (`ALTER TABLE`) when a Dataset opens them; their rows are untouched.
- `ann_class == ''` means no override (the note alone may still be set); `cls` and `note` both `''` = clear.
  It is independent of the verdict: `set_review` never touches `ann_*`, `set_annotation` never touches `verdict/note`.
- `cls`: any text ≤ 100 chars, whitespace collapsed to single spaces (no tabs/newlines: it goes into a TSV); the
  dropdown offers `ANNOTATION_CLASSES` (LINE1, ALU, SVA, ERV/LTR, processed_pseudogene, TPRT-related SV,
  SV (non-TPRT), tandem/small duplication, templated_insertion, microsatellite, artefact, unknown) + the run's
  other classes + free text. `note` ≤ 5000 chars.
- Atomic + multi-tab safe: each write is one SQLite `BEGIN IMMEDIATE` transaction (the rollback journal makes it
  atomic; concurrent writers serialise on the lock, 10 s busy timeout) -- the SQLite equivalent of temp+rename,
  which would be wrong for a file other connections hold open. `ann_updated` doubles as a version token: with
  `expected_updated` given and different from the stored value, `StaleAnnotation(current)` is raised and nothing
  is written (HTTP 409), so a stale tab cannot silently overwrite a newer save.
- Effective class (tree page `class`, export `class_effective`) = `ann_class` if set, else the pipeline class.
Note: evidence/reads use LEFT/RIGHT = clipped side of the read, which matches combined `:L` / `:R`
(LEFT ⇔ `:L` downstream flank, RIGHT ⇔ `:R` upstream flank). Verify this on real data and document it.

## HTTP API (server.py) — what the frontend consumes

- `GET /` → static/home.html (patient list); `GET /api/patients` → `[{"key","path","state":"idle"|"loading"|"ready"|"error","error","prepared",+meta when ready}]`;
  `POST /api/patients/<key>/open` starts loading a run (one at a time, in the background)
- **Second sign-off.** A first-review TP on a LINE / ALU / SVA call (effective class = reviewer class if set, else
  pipeline class; `data.rte_family`, same rule as `elementKey` in util.js) needs a second TP before it counts:
  `data.final_verdict(verdict, verdict2, cls)` → `"TP"` (genuine: TP + TP, or a first TP on any other class, e.g.
  PROVIRUS_LTR), `"pending"` (first TP, no second verdict), `"FP"` / `"unsure"`. Stored in the reviews table as
  `verdict2`, `note2`, `updated2` (migrated in place). Changing the first verdict withdraws the second one.
  Every `review` object the API returns is `{"verdict","note","updated","verdict2","note2","updated2","second_required","final"}`.
  `POST /api/review2/<id>` body `{"verdict":"TP"|"FP"|"unsure"|"","note":str}` → `{"ok":true,"review":{...}}`
  (400 unless the first verdict is TP on a LINE / ALU / SVA call). `GET /api/tree?verdicts=` and the tree page filter on
  the FINAL verdict (`TP`, `pending`, `unsure`, `FP`); `reviews.tsv` carries `second_required verdict2 review2_note
  review2_updated verdict_final`.
- `GET /somatic` → static/somatic.html: cross-patient SECONDARY review. `GET /api/somatic_reviews`
  → `{"rows":[{"key","patient","id","verdict","note","verdict2","note2","final","tier","tier_note","element_class",...}],
  "runs":[...],"counts":{"pending","TP","FP","unsure"}}`: only the first-review TPs on LINE / ALU / SVA calls (nothing
  else is listed), read straight from every run's `.review/` sqlite files (crossrun.py; no run is loaded). The page
  filters on `final` (default: pending) and stores its filtered order in localStorage `ir-queue`; a locus page opened as
  `#/locus/<id>?queue=somatic` walks that queue with prev/next, loading and crossing into other runs, and there the
  verdict keys 1 / 2 / 3 / 0 set the SECOND sign-off.
- Locus page layout: four numbered groups — 1 insertion site / context (400 bp + 40 kb), 2 right clip (R, 5′ junction:
  clip card + R-side discordant pairs and clip mates), 3 left clip (L, 3′ junction, same), 4 other information
  (somatic xlsx row, unexpected clips/pairs, all annotation columns).
- Genome-wide read placement (gmap.py): `prepared/hs1.sr.mmi` (minimap2 -x sr, `python -m insertion_review build-mmi`,
  8.9 GB, ~9 GB RAM, loaded in the background at server start). Every pair row carries `anchor_map` / `mate_map`
  `{"status": unique|multi|partial|unmapped, contig,start,end,strand,mapq,nm,identity,n_equal,alts,at_site,site_dist}`
  (unique = MAPQ >= 20 and no secondary with >= 95% of the primary's matching bases; at_site = within 1 kb);
  LOCUS JSON `genome_map` = `{state, error, unique_mapq, site_bp, mate_clusters, clip_mate_clusters}` (clusters = unique
  placements away from the site, within 2 kb). Loci built before the index loaded have no `*_map` keys.
- Each run is mounted at `/p/<key>/`; every route below is relative to it (the frontend only uses relative
  URLs). A run that is not loaded answers 409, and `/p/<key>/` redirects to `/#open=<key>`.
- `GET /p/<key>/` → static/index.html (single page app; route by `#/locus/<id>` and `#/list`)
- `GET /api/meta` → `{"patient","assembly","n_loci","classes":[...],"calls":[...]}`
- `GET /api/meta` also carries `"annotation_classes":[...]` (the reviewer-class dropdown)
- `GET /api/loci?q=&cls=&call=&min_carriers=&reviewed=&sort=&offset=&limit=` → `{"total", "rows":[{"id","class","conclusion","kind","gap","tprt_call","tprt_score","joint_best","n_carriers","element","review","annotation_override"}]}`
  (`annotation_override` = `{"class","note","updated"}` when a reviewer class is set, else null; `class` stays the
  pipeline class; `q` also matches the reviewer class/note; `cls` filters on the pipeline class)
- `GET /api/locus/<id>?<same filters>` → LOCUS JSON below (may take ~1-2 s; cache in memory LRU)
- `POST /api/review/<id>` body `{"verdict":"TP"|"FP"|"unsure"|"","note":str}` → `{"ok":true}`
- `POST /api/annotation/<id>` body `{"class":str,"note":str,"base_updated":str|null}` (class+note `""` = clear;
  `base_updated` = the `annotation_override.updated` the page loaded, omit to skip the check) →
  `{"ok":true,"annotation_override":{...}}`; 409 `{"ok":false,"error","current":{...}}` when another tab saved
  in between; 400 on a too-long class/note
- `GET /api/reviews.tsv` → download `<P>.reviews.tsv`: one row per locus with a verdict or reviewer annotation,
  columns `locus verdict review_note review_updated class_pipeline element_pipeline conclusion_pipeline
  tprt_call_pipeline class_reviewer annotation_note annotation_updated class_effective`
- `GET /api/tree` insertions carry `class` (effective), `class_pipeline`, `class_reviewer` (null if none)

### LOCUS JSON
```jsonc
{
 "id": "chr5:75418-75446", "patient": "PD51635", "prev_id": "...", "next_id": "...", "index": 12, "total": 8729,
 "discovery": {"assembly":"GRCh38","contig":"chr5","start":75418,"end":75446,"gap":28,"kind":"TSD","one_sided_token":null},
 "lift": {"ok":true,"contig":"chr5","start":65900,"end":65928,"strand":"+","note":""},
 "annotation": {"class":"...","conclusion":"...", "...": "every annotated.csv column"},
 "genotype": {"n_carriers": 117, "joint_best":"ROOT", "carriers":["PD51635b_lo0001", "..."], "n_colonies": 117},
 "review": {"verdict":"","note":""},
 "annotation_override": {"class":"","note":"","updated":null},   // reviewer annotation; "annotation" stays the pipeline's
 "view400": {"contig":"chr5","start":65714,"end":66114,"seq":"ACGT...(400)",
   "highlights":[{"start":65900,"end":65928,"type":"TSD"|"DELETION"|"BREAKPOINT","label":"TSD 28 bp"}],
   "rmsk":[ ...rmsk dicts... ],
   "junctions":[{"side":"R","flank_end":65928,"insert_head":"gcact..."},{"side":"L","flank_start":65900,"insert_tail":"...aaaa"}]},
 "view40k": {"contig":"chr5","start":45914,"end":85914,"site":65900,"rmsk":[...],"transcripts":[...]},
 "clips": [
  {"side":"R", "label":"5' junction (upstream flank, reads into insert)", "seq":"GCAG...", "len":180, "source":"evidence"|"combined",
   "n_reads":41, "n_fragments":41, "polya_len":0,
   "genome_hit": {"contig":"chr5","start":65892,"end":66080,"strand":"+","mapq":3,"as":-29,"xs":-90,"multi":"multi (XS<AS)","cigar":"...","source":"insertionsonly.bam"} | null,
   "window": {"contig":"chr5","start":55986,"end":75986,"centre":65986,"rmsk":[...],"transcripts":[...],
     "hits":[{"query":"R clip"|"L clip"|"mate", "side":"R","sample":null,"frag":null,
              "start":65892,"end":66080,"strand":"+","identity":0.97,"score":310,"q_start":0,"q_end":180,"qlen":180,"second_best_score":120}],
     "site_in_window": true},            // null window if genome_hit is null
   "fit": {"q":"...","m":"|||.||","r":"...","r_start":65892,"r_end":66080,"strand":"+","identity":0.97,"score":310,
           "second_best_score":120,"cigar":"..."} | null,
   "rte": { ...RteLibrary.best_fit dict... } | null
  },
  {"side":"L", "label":"3' junction (insert, then downstream flank)", "...": "..."}
 ],
 "discordant_pairs": [ {"side":"L","sample":"PD51635b_lo0003","frag":"2ec3...","anchor_seq":"...","mate_seq":"...",
                        "mate_len":151,"window_hits":[{"clip_side":"R","start":..,"end":..,"strand":"+","identity":0.99}],
                        "mate_rte":{"name":"AluYa5","strand":"+","identity":0.95}|null} ],
 "clip_mates": [ ...same shape, CLIP+MATE pairs... ],
 "timings": {"total_ms": 900}
}
```
Direction conventions shown to the user: every hit/rmsk/transcript strand is hs1 strand; clip/mate sequences are
hs1-site-forward (as they read along hs1 + at the insertion site). An RTE hit with `strand:"-"` means the inserted
element is antisense relative to hs1 + at the site. The frontend must make these directions visible (arrows / chevrons).
- `GET /api/reconstruct/<id>` (somatic loci only, else 404) → insert reconstruction (reconstruct.py; README
  "Insert reconstruction"): `{element:{name,family,len,strand,landmarks}, alternatives, contigs:{R,L,merged,how,
  conflict,polished,r_insert,l_insert}, model:{seq (allele = up flank + insert + down flank, hs1-site-forward; lower
  case = consensus-inferred), len, insert:[a,b), prov:[[s,e,"flank"|"observed"|"inferred"|"gap"]], tsd}, segments:[{type:
  flank|element|polyA|unmatched|local|genomic|gap, start,end (model), strand, element, cons_start,cons_end, observed,
  identity, aln:{q,m,r} (element sense), cons_track, cons_missing}], events:[{type,text,pos,len,cons}], reads:[{i,role,
  side,sample,frag,r12,len,seq,place:{start,end,strand,q_start,q_end,identity,ops:[[pos,"X"|"I"|"D",bases]],aln,split}}],
  pairs:[{anchor,mate,kind,status:ok|too_far|wrong_orientation|mate_off_model|anchor_off_model,span,mate_cons,
  mate_genome}], coverage, disagree, diagnostics}`; frontend route `#/reconstruct/<id>`.

