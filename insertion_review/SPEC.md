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
```
Note: evidence/reads use LEFT/RIGHT = clipped side of the read, which matches combined `:L` / `:R`
(LEFT ⇔ `:L` downstream flank, RIGHT ⇔ `:R` upstream flank). Verify this on real data and document it.

## HTTP API (server.py) — what the frontend consumes

- `GET /` → static/home.html (patient list); `GET /api/patients` → `[{"key","path","state":"idle"|"loading"|"ready"|"error","error","prepared",+meta when ready}]`;
  `POST /api/patients/<key>/open` starts loading a run (one at a time, in the background)
- Each run is mounted at `/p/<key>/`; every route below is relative to it (the frontend only uses relative
  URLs). A run that is not loaded answers 409, and `/p/<key>/` redirects to `/#open=<key>`.
- `GET /p/<key>/` → static/index.html (single page app; route by `#/locus/<id>` and `#/list`)
- `GET /api/meta` → `{"patient","assembly","n_loci","classes":[...],"calls":[...]}`
- `GET /api/loci?q=&cls=&call=&min_carriers=&reviewed=&sort=&offset=&limit=` → `{"total", "rows":[{"id","class","conclusion","kind","gap","tprt_call","tprt_score","joint_best","n_carriers","element","review"}]}`
- `GET /api/locus/<id>?<same filters>` → LOCUS JSON below (may take ~1-2 s; cache in memory LRU)
- `POST /api/review/<id>` body `{"verdict":"TP"|"FP"|"unsure"|"","note":str}` → `{"ok":true}`

### LOCUS JSON
```jsonc
{
 "id": "chr5:75418-75446", "patient": "PD51635", "prev_id": "...", "next_id": "...", "index": 12, "total": 8729,
 "discovery": {"assembly":"GRCh38","contig":"chr5","start":75418,"end":75446,"gap":28,"kind":"TSD","one_sided_token":null},
 "lift": {"ok":true,"contig":"chr5","start":65900,"end":65928,"strand":"+","note":""},
 "annotation": {"class":"...","conclusion":"...", "...": "every annotated.csv column"},
 "genotype": {"n_carriers": 117, "joint_best":"ROOT", "carriers":["PD51635b_lo0001", "..."], "n_colonies": 117},
 "review": {"verdict":"","note":""},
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
