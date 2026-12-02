# AluACA-guided chimeric reads in DKC1 chimeric eCLIP (hg38)

Runs the [VanNostrandLab/snoRNA-chimeric](https://github.com/VanNostrandLab/snoRNA-chimeric)
pipeline against the merged AluACA + snoRNA catalogue on hg38, to find chimeric reads
whose guide arm is an **AluACA**, and to say what the other arm is — rRNA, snRNA, tRNA,
or a genomic locus (which is where mRNA targets show up).

```bash
bash src/chimeric/run_all.sh          # everything: fetch, build, run, report
```

That is the whole procedure. It downloads the two runs, downloads and indexes the
references, runs the pipeline on the IP and its input control, annotates, compares
against the published output and regenerates `results/chimeric/RESULTS.md`. Each step is
skipped when its outputs are already there, so re-running is cheap, and the first run
takes roughly a day, most of it the STAR index.

`run_all.sh` takes arm names, sample accessions, or neither:

```bash
bash src/chimeric/run_all.sh arm1 arm3            # two arms of the matrix below
bash src/chimeric/run_all.sh --only report        # just regenerate RESULTS.md
bash src/chimeric/run_all.sh --species hg19 --source merged SRR30692552
```

The steps are `fastq`, `refs`, `index`, `run`, `annotate`, `compare`, `report`, selectable
with `--only a,b` or `--skip a,b`.

`report` runs only for the merged-catalogue arms. The report splits every table by
AluACA vs snoRNA guide, and the plain `snoRNA.txt.fa` catalogue holds no AluACA records,
so there would be nothing to compare against; those arms are scored by
`compare_to_published.py` instead.

There is one committed report per genome build, so the two can be read side by side:

| arm | writes |
|---|---|
| `arm0_hg38_merged` | `results/chimeric/RESULTS.md` |
| `arm3_hg19_merged` | `results/chimeric/RESULTS.hg19.md` |
| any other arm | `results/chimeric/<arm>/RESULTS.md` |

These paths are relative to `--out`, which defaults to `results/chimeric`. Writing per-arm
means running several arms never leaves one report holding whichever finished last.

**The current result is neither of these.** It is
[`results/chimeric_chr25/RESULTS.hg19.md`](../../results/chimeric_chr25/RESULTS.hg19.md):
arm3 rerun against the 25-reference hg19 index, with its output sent to a separate
`--out` so it cannot overwrite the full-index run:

```bash
bash src/chimeric/run_all.sh arm3 --out results/chimeric_chr25 \
    --genome-index ref/chimeric/hg19_chr25_star_index \
    --contiguity-index ref/chimeric/hg19_star_index
```

Why the 25-reference index is the right one is explained in
[Unplaced contigs cost 27 % of the calls](#unplaced-contigs-cost-27--of-the-calls-and-hg38-cannot-get-them-back).
The hg38 report in `results/chimeric/RESULTS.md` is kept for the record but superseded:
GRCh38's rDNA models make that build unable to reproduce the published calls.

`make_report.py` follows `--gtag` throughout — the title, the genomic column of the
crosstab, the biotype and mRNA sections and the published cross-check all name the build
being reported. On an hg19 arm the cross-check additionally drops the genome-build term
from its list of expected differences, since that arm is on the published build: what is
left is the catalogue and the masking index.

Each step is also a script you can run on its own — `fetch_fastq.sh`, `fetch_refs.sh`,
`build_indices.sh`, `run_chimeras.sh`, `annotate_chimeras.py`,
`compare_to_published.py`, `make_report.py`.

`make_report.py` recomputes every number in the report from the annotated tables --
including the figures quoted in the interpretation -- so rerun it after any change rather
than editing the report by hand.

### Configuration

Every path is settable three ways, in increasing precedence: a built-in default, an
environment variable, then a command-line flag. `config.sh` holds the contract and is
sourced by every step, so a flag works on the driver and on the individual scripts alike:

```bash
bash src/chimeric/run_all.sh      --species hg19 --cpus 8
bash src/chimeric/run_chimeras.sh --source-fasta /ref/custom.fa SRR30692552
SPECIES=hg19 bash src/chimeric/build_indices.sh          # the env form still works
```

The ones worth knowing:

| flag | default | meaning |
|---|---|---|
| `--species` | `hg38` | genome tag; also the suffix of the pipeline's genomic outputs |
| `--source` | `merged` | guide catalogue: `merged`, `plain`, or a path |
| `--arm` | derived | sets species, catalogue and index density together |
| `--sparse-d` | `1` (dense) | `--sparse` builds a half-size index for a RAM-limited machine |
| `--cpus` | `nproc` | threads |
| `--proj` `--ref` `--data` `--work` `--out` | derived from the repo | relocate any part of the layout |

`bash src/chimeric/run_all.sh --help` lists all of them, including every reference and
input path. Nothing is hardcoded to one machine: the project root is found by walking up
from `config.sh`, so a checkout runs wherever it is put.

Results always land in `results/chimeric/<arm>/<SRR>/`. The default run is
`arm0_hg38_merged`.

### Running on another machine

The arms want a dense STAR index, which needs about 32 GB to build and 29 GB to
align — more than this 31 GB workstation has. `make_bundle.sh` packs a checkout small
enough to copy (~4 MB: the code, both guide catalogues, the target RNAs, the adapters and
the RepBase consensus; the genome and the FASTQs are re-fetched at the other end):

```bash
bash src/chimeric/make_bundle.sh
scp work/chimeric/chimeric-bundle.tar.gz server:
# then, there:
mkdir phd && tar -xzf chimeric-bundle.tar.gz -C phd && cd phd
pixi install --manifest-path deps/pixi.toml
bash src/chimeric/run_all.sh arm1 arm3
```

Budget >= 64 GB RAM and ~70-150 GB of disk. The bundle's file list is derived from
`config.sh` rather than restated, so an input added to the pipeline cannot be left out
of it.

## Reproducing the published run

The published output for this sample (`data/DKC1_IP.snoRNA.hg19.chimeras.csv`) holds
45,810 genomic chimeras against our 38,149 on hg38, with 28,085 read names shared.
Three things differ at once, so they are separated with a 2x2:

|          | plain `snoRNA.txt.fa` (1,951) | merged AluACA+snoRNA (2,654; 2,701 before 30 Nov 2026) |
|----------|-------------------------------|------------------------------|
| **hg38** | arm2 — catalogue effect       | arm0 — the headline run      |
| **hg19** | arm1 — the reproduction       | arm3 — build stability       |

`compare_to_published.py` scores an arm against the publication by read name (names carry
the Illumina identifier and UMI, so they are genome-independent) and traces every
published chimera the arm missed through that arm's own kept intermediates to say which
stage dropped it:

```bash
python3 src/chimeric/compare_to_published.py \
    --outdir results/chimeric/arm0_hg38_merged/SRR30692552 \
    --uid SRR30692552 --gtag hg38 --published data/DKC1_IP.snoRNA.hg19.chimeras.csv
```

For arm0 that puts **84.7 %** of the 17,725 missing reads at the genome-mapping step —
they survive masking, get a guide hit, and pass the back-map filter, then fail to yield a
chimera. Masking and catalogue competition account for the other 15 %. That is why the
build matters enough to test.

These figures come from the dense run and are regenerated with it; the committed
`*.vs_published.txt` files are the source, so re-read them rather than this paragraph
after any rerun.

Every arm needs a dense STAR index, which does not fit in this machine's 31 GB; see
[Running on another machine](#running-on-another-machine) for the bundle that runs them
elsewhere.

## Unplaced contigs cost 27 % of the calls, and hg38 cannot get them back

The genome-step loss above has a single cause, and it is the reference, not the reads.

`probe_multimapping.py` re-maps the missed target arms against the same index with the
multimap filter opened, and reports per read how many loci it found and where:

```bash
python3 src/chimeric/probe_multimapping.py \
    --outdir results/chimeric/arm1_hg19_plain/SRR30692552 \
    --uid SRR30692552 --gtag hg19 --work work/probe_arm1 --nmax 20
```

On the hg19 arm built against the full GENCODE primary assembly (194 references), 96.4 %
of the missed reads were 2-3-locus multimappers and **99.3 % had a hit off the main
chromosomes**, against 3.1 % for the shared reads that both runs call — a 32-fold
enrichment. One contig took 24,037 of ~32,000 alignments: **`GL000220.1`**, the 161 kb
unplaced scaffold carrying a 45S rDNA unit. Under the pipeline's
`--outFilterMultimapNmax 1` every read whose target arm lands in rDNA is discarded as
multimapping, because the same repeat is represented both there and on chr21.

Removing it is deduplication, not deletion: GRCh37's real rDNA arrays sit on the
acrocentric p-arms, which GRCh37 does not model at all, so `GL000220.1` and the chr21
copy are two representations of one locus. Rebuilding the hg19 index from the 25 main
references (`chr1-22`, `chrX`, `chrY`, `chrM`) takes arm1 from 72 % to **99.3 %**
agreement with the publication and arm3 from 65.6 % to **92.4 %** — about 12,000 reads
each. The cost is the ~6.6 % of recovered reads that become unique at a locus other than
the published one.

**The same fix does nothing on hg38, for a structural reason.** GRCh38 *does* model the
acrocentric short arms, so the rDNA repeat sits on chr13/14/15/21/22 — main chromosomes,
which no index-composition change can drop. The probe on arm2 against a 25-reference hg38
index is unambiguous: of 14,147 missed reads that mapped, **0.0 % have any hit off the
main chromosomes and 100 % have one on them**, with 76.7 % at 4-10 loci (hg19 put the same
class at 2-3). Dropping scaffolds recovers 35 reads, 0.2 %. The `*.vs_published.txt`
length lines show the same thing from the other side: on hg38 the missed arms are the
*long* ones (median 56 nt, 5 % under 25 nt) while the surviving arms skew short — the
signature of sequence with many high-identity copies, not of reads that are hard to place.

Two consequences worth stating plainly:

- The published 45,810 is **hg19-specific**. Rerunning the pipeline unchanged on GRCh38
  yields ~68 % of the calls, and no index build recovers the rest. A better assembly is
  what makes these reads unmappable under `--outFilterMultimapNmax 1`; the parameter and
  the assembly are incompatible for this read class.
- The loss is concentrated in **snoRNA-guided chimeras whose target is rRNA** — the
  assay's own positive control. Recovering it moved snoRNA IP chimeras +21.7 % against
  AluACA's +4.9 %.

None of this moves the biology. Across that 12,000-read swing the enrichment ratios are
unchanged within their intervals: AluACA 0.69x -> 0.72x, snoRNA 13.77x -> 13.24x, the
Alu-to-Alu repeat class 0.49x -> 0.55x, and the exonic non-repeat class 1.43x -> 1.43x.
Input tracked IP (snoRNA input +26.6 % against IP's +21.7 %), so the normalisation
cancels — demonstrated here rather than assumed.

These are IP/input rate ratios on unflagged calls, a statistic the report no longer
uses: the input is assumed not to go through the chimeric ligation, so its chimeras are
treated as false positives rather than a background rate. They show the reference change was neutral; they are not evidence about
AluACA pairing. See the artefact flags under [Reading the output](#reading-the-output).

The hg38 probe cannot check the published-locus column, because the published coordinates
are hg19 and the probe does no liftover; that the missed reads are the same class is
inferred from read names and the length distribution, not from a coordinate match.

## Which SRA run to use

DKC1 has four runs. Only two are chimeric eCLIP, and only those two are kept here (in `data/`):

| run | GSM | reads | length | what |
|---|---|---|---|---|
| **SRR30692552** | GSM8521923 | 14.85 M | 150 | **DKC1 IP chimeric eCLIP** |
| SRR30692553 | GSM8521922 | 3.48 M | 150 | DKC1 chimeric eCLIP input |
| SRR30693619 | GSM8521973 | 19.74 M | 75 | standard DKC1 eCLIP |
| SRR30693620 | GSM8521972 | 23.44 M | 75 | standard DKC1 eCLIP |

**The NCBI SRA web search page pairs these titles with the wrong runs** — it swaps the
two groups. `efetch -db sra -rettype runinfo` has it right, and so does the direct
evidence: all 45,810 reads in `data/DKC1_IP.snoRNA.hg19.chimeras.csv` — the published
output for GSM8521923 — carry flowcell `NB552078:290:HYGLFAFXY`, which is SRR30692552's,
and their sequences run to 130 nt = 150 − 10 UMI − 10 randomer, impossible for a 75 nt run.

That published CSV is a genuine ground truth: same sample, just hg19 and the plain
1951-record `snoRNA.txt.fa` source instead of hg38 and the merged catalogue.

## The adapter file, which is not published

`sno-chimeras.py --strategy chimeric` reads
`/storage/vannostrand/software/eclip/data/se.2.round.adapters.fasta`, a hard-coded lab
path. The file is in no public repo, so it was reconstructed from the published output
and lives at `ref/chimeric/se.2.round.adapters.fasta`.

It is **24 tiles of 10-mers** sliding across `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC`
(the RiL19 / TruSeq read-through), built the way
`VanNostrandLab/clip/eclip/bin/generate_adaptertrim_fasta.ipynb` builds its InvRNA
files — `for i in range(len(seq) - word_len)`, so **the last tile is dropped** — but
with `word_len = 10` rather than that notebook's 15.

With the pipeline's own `--times 3 -e 0.1 -q 6 -O 1`, a 10 nt 5' UMI and `cutadapt
-u -10`, this reproduces **4983 / 5000 (99.66 %)** of the published trimmed sequences
byte-for-byte.

<details><summary>How it was identified, if it ever needs redoing</summary>

Every published `sequence` is an exact prefix of its raw read after removing 10 nt, and
the *minimum* removal is exactly 13 nt = 10 (`-u -10`) + 3. That 3 is the tell: the tile
set's first bases cover all of A/C/G/T, so with `-O 1` every read loses one base per
round, and `--times 3` loses three. Sweeping `--times` (1/2/3/4) × `-q` (6/15/20) gives
a sharp optimum at `times=3 q=6` (221/300 vs ≤33 elsewhere); sweeping tile length then
peaks hard at 10 (299/300 vs 221 at 15).

Plausible-looking wrong answers: the 15-mer RiL19 tiles from `YeoLab/eclip` (221/300),
the concatenated InvRNA1–8 tiles (6/300 — their leading `NN` plus
`--match-read-wildcards` matches everything), anything including the TruSeq index region
(1/300). Cutadapt version is *not* the variable — 3.2 and 5.2 score within one read of
each other, so no version pin is needed.
</details>

## Why the source catalogue keeps the snoRNAs in

`--source_rna_fasta` is `results/AluACA_snoRNA_merged_nr.fasta`: the 718-locus AluACA union
merged with the 1936 records of `snoRNA.txt.fa`. Running AluACAs alone would be a
mistake — bowtie2 scores each read against the whole catalogue at once, so keeping the
real snoRNAs in means an AluACA call is an AluACA *beating every snoRNA*, not an AluACA
being the only thing on offer.

AluACA records are exactly those whose FASTA id ends `.id3xxx` (3001–3718, numbered above
`snoRNA.txt.fa`'s highest id so the two sets cannot collide).

On a 321k-read pilot this separates cleanly: of reads with a best-scoring guide,
**5.9 % best-hit an AluACA, 94.0 % a snoRNA, and only 0.1 % are ambiguous between the
two**. Adding the AluACAs (765 of them in that pilot) costs only 3.4 % more aligned reads and takes mean
alignments per read from 7.4 to 9.4 — the Alu redundancy does not blow up `bowtie2 -a`.

## Changes to the upstream code

Verified against upstream `VanNostrandLab/snoRNA-chimeric`: 7 of the 9 helper scripts in
`scripts/` are byte-identical, and `sno-chimeras.py` differs only by the items below. The
changes predate the vendoring commit, so they are not separable in `git log` -- diff
against the upstream repository to reproduce this list.

1. **`convert_sam_to_bam` crashed on `--source_rna_bed`** — `str.replace()` was called
   with cmder keyword arguments, and it then indexed an undefined `true_bam`. Fixed, so
   the guide-locus filter is usable.
2. **`individual_chimeras` shelled out to `clipper`** for the genome tag unconditionally.
   clipper is not installed, has no hg38 model, and the authors had already commented out
   their own genomic peak-calling task; peak calling is now gated on
   `--clipper_rna_species`.
3. **Hard-coded lab paths** for the adapter FASTAs now resolve under `$CHIMERIC_REF_DIR`,
   and the emitted run-log no longer sources a cluster-only venv.
4. `logger.error` in the strategy else-branch referenced an undefined `strategy`.
5. **`--outSAMattributes All` -> `Standard`** at the genome-mapping step. That step writes
   SAM, and from STAR 2.5 `All` pulls in the BAM-only `ch` tag, which aborts the run.
   Alignment and filtering are unaffected -- only which optional tags are emitted -- and
   the downstream scripts read `XA`, `YN` and `AS` only, all of which `Standard` includes.
6. **The lab-cluster `GENOMES`/`REPEATS` dictionaries were removed.** Upstream defaulted
   `--species` to STAR indices under `/storage/vannostrand/`, so omitting
   `--genome_star_index` failed with a path from someone else's machine. Both indices are
   now required arguments; `run_chimeras.sh` always passes them, so no run changes.

None of these alter which reads align. Items 1 and 2 are upstream bugs that abort the run
rather than change its output, 3 and 6 are path portability, 4 is an undefined name in an
error branch, and 5 is SAM tags only. The pipeline logic is faithful to upstream.

Two console scripts the pipeline calls come from the lab's unpublished `iToolBox` and are
reimplemented in `scripts/`: `fastq_to_fasta` (note it takes two bare positional
arguments, *not* the FASTX-Toolkit `-i/-o` interface, so the FASTX binary cannot be
substituted) and `sno_chimeras_summary` (command-line contract only, not the original
report layout).

The pipeline runs with `--keep`, because its cleanup step deletes the per-target
`.chimeras.csv` files that are the actual result.

## References built here

| path | what |
|---|---|
| `ref/chimeric/se.2.round.adapters.fasta` | reconstructed adapter tiles (above) |
| `ref/chimeric/repbase/human_repbase.fa` | 1144 consensus sequences, RepBase `humrep.ref` + `humsub.ref` |
| `ref/chimeric/repbase_star_index` | STAR index of the above |
| `ref/chimeric/hg38_star_index` | GRCh38 primary + GENCODE v47, `sjdbOverhang 139`, dense |
| `ref/chimeric/guide_loci.hg38.bed` | 2486 guide loci (2481 in the hg19 file) from `snoDB_with_AluACA_union.tsv` |
| `ref/chimeric/rmsk.hg38.bed` | UCSC RepeatMasker, for the Alu-to-Alu flag |

The committed results are built on **dense** STAR indices (`--genomeSAsparseD 1`), which
is now the default and what every named arm specifies. A dense GRCh38 + sjdb index
needs ~29.4 GB resident (SA 24.9 + Genome 3.1 + SAindex 1.5) to align and more
than that to build, so it does not fit in this workstation's 31 GB; the arms behind the
current reports were run on a larger machine (see
[Running on another machine](#running-on-another-machine)).

Sparsity remains available as a fallback -- `--sparse` halves the suffix array to 12.5 GB,
giving ~17 GB resident -- and it is what the earlier results on this workstation used. A
sparse run is named `<species>_<source>_sparse` rather than an arm name, so it cannot be
mistaken for, or overwrite, a dense result. `--limitGenomeGenerateRAM` only chunks the SA
sort and cannot get peak usage below the finished SA, so it is not a substitute.

**What the sparse-to-dense move actually changed.** The same arm (hg38, merged catalogue)
was run both ways, so the density is the only variable. Scored against the published run
by read name:

| | sparse (D=2) | dense (D=1) |
|---|---|---|
| genomic chimeras called | 39,061 | 38,149 |
| shared with published | 25,005 | 28,085 |
| …as a share of this arm | 64.0% | **73.6%** |
| published-only (missed) | 20,805 | 17,725 |
| this-arm-only | 14,056 | **10,064** |

Dense calls slightly *fewer* chimeras (-2.3%) but agrees with the publication far better:
+3,080 shared reads, and this-arm-only calls fall by 28%. Most of what sparsity added was
not signal. The mechanism is that the genome step runs `--outFilterMultimapNmax 1`, so a
read is dropped unless it maps to exactly one locus, and a seed search that finds one more
or one fewer near-equal placement flips the read between kept and dropped -- an effect
concentrated in short arms.

**The enrichment ratios were unaffected, as predicted.** Both samples used the same index,
so the bias applied equally and cancelled in the IP-vs-input comparison:

| guide class | sparse | dense |
|---|---|---|
| AluACA | 0.68x (0.65 - 0.71) | 0.68x (0.65 - 0.71) |
| snoRNA | 12.75x | 12.99x |
| all | 2.60x | 2.61x |

These are IP/input rate ratios on unflagged calls, a statistic the report no longer
uses: the input is assumed not to go through the chimeric ligation, so its chimeras are
treated as false positives rather than a background rate. They show the reference change was neutral; they are not evidence about
AluACA pairing. See the artefact flags under [Reading the output](#reading-the-output).

So absolute counts and individual gene assignments moved by 1-2%, while every conclusion
in the report -- all of which rest on ratios -- is unchanged. Quote counts from the dense
run; treat per-gene assignments near the detection floor as provisional either way.

The repeat index is built from RepBase human consensus only. The original run used the
lab's `homo_sapiens_repbase_v2`, which is not public and probably also carried rRNA and a
few other abundant sequences, so the masking stage here is slightly less aggressive than
theirs.

## Does masking discard real AluACA signal?

A fair worry, since every AluACA is Alu-derived and so is much of RepBase. Both masking
stages were tested by taking the reads each one discarded and pushing them through the
rest of the pipeline to see how many would have become AluACA chimeras.

**Repeat masking removes almost nothing, and loses almost nothing.**

| | reads |
|---|---|
| discarded by repeat masking | 185,300 (1.57% of input) |
| …would have died at genome masking anyway | 165,672 |
| …uniquely lost to the repeat step | 19,628 |
| …yielding any putative chimeric target | 101 |
| …with an AluACA guide | **72** |

72 against the 13,759 AluACA chimeras called is **0.52%**, and that is an upper bound --
those 72 still had to survive back-mapping and the gap/length criteria.

The reason is `--alignEndsType EndToEnd`. Soft-clipping is forbidden, so the whole read
must align, and `--outFilterMismatchNmax 10` caps mismatches at 10. In the called AluACA
chimeras the non-guide arm has a median of 54 nt and **100%** exceed 10 nt, so no chimera
can be forced onto an Alu consensus within the mismatch budget. A read that is Alu along
its entire length does get masked -- which is the point, since that is a non-chimeric
AluACA read. The thresholds are also mutually consistent: an arm short enough to slip
under the 10-mismatch budget is already below the >=16 nt target minimum and could never
have become a chimera.

**Genome masking removes a great deal, and it is right to.** It discards 7,226,001 reads
(62%), among which 29,872 would have been called AluACA chimeras -- 2.2x the number
actually reported. But classifying how STAR aligned them settles what they are:

| how STAR aligned the discarded read | n | share |
|---|---|---|
| contiguous (CIGAR all M) | 29,321 | 98.2% |
| spliced across an annotated GENCODE junction | 101 | 0.3% |
| spliced across a **novel** junction | 450 | 1.5% |

98.2% align as one unbroken stretch of genome. They are single transcripts, not chimeras:
the chimeric appearance comes from the source mapper calling an Alu-like segment as an
AluACA guide and the sequence next to it as a "target". Removing them is the whole purpose
of the stage -- without it the AluACA set would be more than tripled with artefacts.

Only the 450 novel-junction reads (median gap 1,505 bp) are genuinely ambiguous: STAR
joined two blocks across a gap that is not an annotated splice site, which is what a real
*cis* interaction would also look like, since STAR permits introns up to ~590 kb by
default. That is **3.3%** of the called AluACA set, and an upper bound, since unannotated
splicing accounts for an unknown share of it.

**Combined upper bound on masking loss: ~522 reads, under 4% of the AluACA chimeras.**
The one loss mode neither test can rule out is an AluACA paired with an *exonized Alu*,
where both arms are Alu-like and the read can be spliced-aligned within the Alu consensus.
That case is unrecoverable here -- and also indistinguishable from the Alu-to-Alu artefact
that is already 37.9% of what survives.

## Reading the output

Per-target `<uid>.snoRNA.<target>.chimeras.csv` from the pipeline, pooled and annotated
by `annotate_chimeras.py` into one TSV with:

- `guide_class` — `AluACA` / `snoRNA` / `ambiguous`
- `target_class` — `rRNA` / `snRNA` / `tRNA` / `hg38`
- `gene_name`, `gene_type`, `feature` — GENCODE annotation of the genomic arm.
  **`gene_type == protein_coding` with `feature == exonic` is an AluACA–mRNA chimera.**
- `target_in_source_locus` — the genomic arm lands on a guide locus, same strand, ≥25 %
  overlap. Usually one contiguous transcript rather than a real chimera.
- `target_in_repeat` — the genomic arm lands in an annotated repeat. Every AluACA is
  Alu-derived and Alu is the largest repeat family in the genome, so **Alu-to-Alu is the
  dominant false-positive mode for this particular question** and this column is the one
  to look at before believing any AluACA target.

Artefact flags. The chimeric ligation is done on the beads after the IP, and the input
control is 2% of the sample saved before the IP (Song et al. 2025, *Genome Biology*,
[doi:10.1186/s13059-025-03508-7](https://doi.org/10.1186/s13059-025-03508-7), methods).
Neither that paper nor the GEO protocol says whether the input then goes through the
chimeric ligation. The analysis assumes it does not, and treats every chimera called in the
input as a false positive; these columns are what the input calls turned out to be. The data
fit the assumption (snoRNA-guided rRNA chimeras, the canonical pairing, are ~300x rarer per
read in the input) without proving it. If it is wrong, the input holds some real chimeras
and the report's false-positive shares are overestimates.

The input cannot measure artefactual chimeras that form after lysis. Those are documented
for chimeric eCLIP: mixing human and rat lysates before an AGO2 IP gave 8.6% of human miRNA
chimeras with rat targets against a 1.2% baseline, and diluting the beads lowered the rate
without reaching significance, so crowding on the beads was not separated from complexes
meeting new RNA after lysis (Manakov et al. 2022,
[doi:10.1101/2022.02.13.480296](https://doi.org/10.1101/2022.02.13.480296)). The report
estimates the visible part of this from chrM.
They need the genome FASTA (`--genome-fa`, `.fai` alongside), and the genome-wide check also
needs a STAR index (`--contiguity-index`), so it runs where that index fits in RAM.

**Use a different index for contiguity than for calling.** The two want opposite
properties. Placing target arms needs a *minimal* reference, because the genome step runs
`--outFilterMultimapNmax 1` and a duplicated sequence costs the read entirely — that is why
the hg19 index here is built from the 25 main references. Contiguity assigns no locus, so
extra copies only make a contiguous alignment easier to find, and running it against the
stripped index hides precisely the transcripts the stripping removed (rDNA, via
`GL000220.1`). Pass the fullest index available:

```bash
bash src/chimeric/run_all.sh arm3 --only annotate,report \
    --genome-index ref/chimeric/hg19_chr25_star_index \
    --contiguity-index ref/chimeric/hg19_star_index
```

- `guide_arm_len` — length of the guide arm in the read.
- `guide_dust` — DUST score of the guide arm: counts of each overlapping 3-mer, summed as
  c(c−1)/2 and normalised by length. Simple repeats reuse a few 3-mers and score high
  (poly(A) ≈ 11, (GA)n ≈ 4); ordinary sequence scores well below 1.
- `guide_low_complexity` — `guide_dust` ≥ 2. The arm is a simple repeat that matches too
  many sequences to say which RNA it came from. At this threshold the snoRNA control loses
  ~1.6 % of otherwise-usable calls. It catches poly(A) arms (AluACA records carry the A-rich
  Alu tail, so an mRNA 3′ end plus its poly(A) tail is called an AluACA chimera — most of
  `hsa-novel-ACA-368`) and (GA)n arms (almost all of `hsa-novel-ACA-514`).
- `target_arm_aligned` — a local alignment of the whole read to the genome around the
  reported target locus covers ≥80 % of the target arm. The two columns below are only
  filled where this is true (~92 % of genomic chimeras). The pipeline's per-arm read
  coordinates are not exact at the junction, which is why the whole read is aligned.
- `read_contiguous` — that same alignment also covers ≥80 % of the guide arm at ≥90 %
  identity: the read is one transcript, not a chimera.
- `guide_near_target` — the guide arm aligns within 2 kb of the target arm in the same
  orientation (includes `read_contiguous`). Catches spliced or edited reads; weak for
  AluACA, as an Alu lies within 2 kb of most loci by chance.
- `target_arm_short` — the target arm is shorter than `--min-target-arm` (default 25 nt).
  The pipeline accepts 16 nt, but a fragment that short is placed uniquely in a 3 Gb genome
  largely by chance, and the input's calls sit at exactly that length (median 23 nt against
  43 nt in the IP). The threshold is a judgement call, so the report prints the whole length
  series (*Sensitivity to the target-arm length threshold*) rather than only the chosen value.
- `genome_contiguity` — `contiguous` if the whole read is contiguous at *any* locus, not
  just the reported one; `too many loci` if it maps to more than 500; otherwise `no`. STAR
  (local mode) proposes every locus the read aligns to, and each is re-aligned with the same
  aligner and thresholds as `read_contiguous`, which it always includes. STAR's own
  alignment is not used for the call: it soft-clips a short guide arm with a couple of
  mismatches even where the read is contiguous. This catches multi-copy transcripts whose
  "target" was placed at the wrong copy — `hsa-novel-ACA-562`'s calls are one
  pericentromeric chr9/chr20 transcript split in two.
- `genome_loci` — how many loci STAR reported for the read.

All flags are columns, not filters, so the cost of applying any of them stays visible.
`make_report.py` leaves flagged calls out of its tables but counts them per flag, and
refuses tables without the flags. To add them to an existing table without the per-target
CSVs:

```bash
python3 src/chimeric/annotate_chimeras.py --gtag hg19 \
    --genome-index ref/chimeric/hg19_chr25_star_index \
    --annotated results/chimeric_chr25/arm3_hg19_merged/SRR30692552.annotated.tsv \
    --out       results/chimeric_chr25/arm3_hg19_merged/SRR30692552.annotated.tsv
```

## The ≤300 nt catalogue

Since 30 November 2026 `loci_extraction` drops NapRNAdb intervals of 300 nt or more by
default, so the guide set holds 718 AluACAs (was 765) and 2,654 records (was 2,701). bowtie2
gives a read to its best hit over the whole catalogue, so a record's chance of winning grows
with its length, and the eleven kb-long records (up to 6.9 kb) collected guides by area.

Evidence, from remapping DKC1 and GAR1 (`arm3`, 25-reference index) with both catalogues:

| usable IP calls whose first-listed guide was ≥300 nt | DKC1 (904) | GAR1 (1,089) |
|---|---|---|
| no longer called | 623 (69%) | 717 (66%) |
| moved to another AluACA | 186 (21%) | 282 (26%) |
| became a snoRNA call | 64 (7%) | 57 (5%) |
| ambiguous or no longer usable | 31 (3%) | 33 (3%) |

Calls on shorter records kept their guide: 1,208 of 1,209 (DKC1), 1,565 of 1,566 (GAR1). Every
usable snoRNA call survived. Against the published DKC1 calls, shared reads rose from 92.4%
to 94.1% and calls only this arm makes fell from 10,691 to 7,155. The price is the DKC1
headline: the AluACA -> genome false-positive share rises from 63.9% (53.6-75.7) to 75.5%
(62.1-91.1): its IP calls fall 30% (1,782 to 1,249) and its input calls 17% (146 to 121). Calls that fall on
another AluACA instead mostly match some other locus better than any catalogue locus.

Which results use which catalogue:

| path | catalogue |
|---|---|
| `results/chimeric_chr25/arm3_hg19_merged`, `RESULTS.hg19.md` | ≤300 nt |
| `results/chimeric_pairs/<pair>/` | ≤300 nt |
| `results/chimeric_pairs75/`, `results/chimeric_trunc75/` | ≤300 nt |
| `results/chimeric_chr25/arm0_hg38_merged`, `results/chimeric/` merged arms | 765 loci |
| `results/chimeric_chr25_unfiltered/`, `results/chimeric_pairs_unfiltered/`, `results/chimeric_crossbait_unfiltered/` | 765 loci |
| `results/chimeric_chr25_GAR1/`, `results/chimeric_chr25_FBL/` | 765 loci |

`arm1` and `arm2` use the plain catalogue and are unaffected. AluACA ids were renumbered
(`id3001`-`id3718`), so **an AluACA id names a different record in an old and a new result**:
compare by name. Figures elsewhere in this README that name 765 loci or come from `arm0` are
measurements of the old catalogue.

## All fourteen IP/input pairs

`results/chimeric_pairs/samples.tsv` lists the pairs of Song et al. 2025 (GSE277414) with
bait, complex, cell line and runs. Each is mapped the way DKC1 is, one `--out` per pair
(the DKC1 entry is a symlink to `results/chimeric_chr25`):

```bash
bash src/chimeric/run_all.sh arm3 --bait NOP58 --out results/chimeric_pairs/NOP58_HEK293T \
    --genome-index ref/chimeric/hg19_chr25_star_index \
    --contiguity-index ref/chimeric/hg19_star_index \
    --skip fastq,refs,index,compare --published "$PWD/none" SRR30692554 SRR30692555
```

`--published` names a file that does not exist because the published CSV is DKC1's; no other
bait has one here. The FASTQs are in `work/chimeric/`. With 32 CPUs a pair takes 30-60 minutes.

**The libraries are not all the same length.** FBL, NOP56 and NOP58 in HEK293T (IP and
input) are 75-nt runs; the other eleven pairs are 150-151 nt.

| | raw | trimmed | guide / target arm, median |
|---|---|---|---|
| FBL, NOP56, NOP58 HEK293T | 75 | about 48 | 20 / 27 |
| the other 11 pairs | 150-151 | 59-99 | 36-53 / 42-51 |

A 20-nt arm is rarely unique among Alus and short arms are called differently, so a chimera
rate from one group cannot be compared with one from the other. IP against input **within** a
pair is unaffected. FBL in HepG2 (151 nt) is the C/D control at the length of the H/ACA baits.

### The 75-nt test

`trunc75_analysis.py` compares DKC1 and GAR1, with their raw reads cut to the first 75
bases and remapped, against the three 75-nt C/D baits; the arms then match (20-21 / 27 nt).
IP rate in the H/ACA baits over the C/D baits (pooled, exact 95% CI, counting reads):

| calls | 150-nt against 75-nt | both 75 nt |
|---|---|---|
| AluACA `unique` | 30x (15-67) | **0.96x (0.22-3.4)**, 4 against 9 calls |
| AluACA `elsewhere` | 22.6x (19.5-26.3) | 0.46x (0.32-0.64) |
| AluACA, all | 4.4x (4.1-4.6) | 0.49x (0.43-0.55) |
| H/ACA guides, `unique` (positive control) | 20x (19-21) | 2.7x (2.5-2.9) |
| C/D guides (should favour the C/D baits) | 1.7x | 0.13x (0.12-0.13) |

So the HEK293T contrast in AluACA chimera rates came from read length. For `unique` calls
the test is undecided, since the interval covers both no enrichment and the 2.7x of the H/ACA
guides. The controls separate every library correctly. Limits: two against three libraries,
one per bait, so the intervals ignore library-to-library variation; truncation does not match
fragment size or complexity. Output: `results/chimeric_trunc75/trunc75.txt` (not committed).

```bash
python3 src/chimeric/crossbait_compute.py --samples results/chimeric_trunc75/samples_all.tsv \
    --pipeline results/chimeric_trunc75/pairs --out results/chimeric_trunc75 --only calls --force
python3 src/chimeric/trunc75_analysis.py > results/chimeric_trunc75/trunc75.txt
```

## Guide types and known targets

`build_guide_table.py` writes `results/guide_table.tsv`: the type (H/ACA, C/D, AluACA) and
known rRNA/snRNA targets of each of the 2,654 records. snoDB 2.0 is joined by **sequence**,
never by name or id, and snoRNABase positions are converted to the 45S reference with
`data/rrna_numbering.tsv`. Rerun it after any catalogue change. Checked on the ≤300 nt
catalogue: 141 distinct H/ACA 45S positions, 371 of 381 H/ACA targets on a T, and all 1,183
types recovered from archived calls agree.

## Cross-bait report

`results/chimeric_crossbait/RESULTS.hg19.md` asks where AluACA guide arms come from in all
fourteen pairs. It reads the per-pair outputs above and re-maps nothing:

```bash
python3 src/chimeric/build_guide_table.py
python3 src/chimeric/crossbait_compute.py
python3 src/chimeric/make_crossbait_report.py --previous results/chimeric_crossbait_unfiltered
```

The report was regenerated on 1 December 2026 with the ≤300 nt catalogue and the corrected
coverage. The earlier one is in `results/chimeric_crossbait_unfiltered/`: do not quote its between-bait
chimera rates, correlations or binding figures. Long-read libraries only enter the correlations; H1 is
capped at "suggestive". Section 11 holds the [H1 controls](#h1-controls).

`crossbait_compute.py` aligns every guide arm to the genome with bowtie and adds a `prov`
column (`unique`, `tied`, `elsewhere`, `truncated`, `nohit`); it builds
`ref/chimeric/hg19_chr25_bowtie_index` when missing (about an hour). Like the artefact flags
it is a column, not a filter. Stages are skipped when their output exists; `--force` reruns
them. `--previous` adds a before/after table.

Mistakes caught while building it:

- The four top AluACA guides of an early pass were 2-6.9 kb records.
- An H/ACA-over-C/D bait ratio of 9.5x was first read as a bait effect. It compared 150-nt
  with 75-nt libraries and must not be used; arms that match another Alu better showed an
  even larger ratio.
- Leaving the 75-nt libraries out moves the bait-level correlation from 0.91 to 0.80 (9 baits).
- `nonchimeric_coverage.py` counted a spliced read for every locus inside its intron (overlap with
  `reference_start..reference_end`), so reads in the C/D baits and inputs inflated the denominator.
  Fixed 30 November 2026 (aligned blocks). DKC1 and GAR1 IP over input on AluACA loci goes from
  7.6x and 7.7x to 16.2x (10.9-25.2) and 13.2x (11.5-15.3); 15.4x and 12.7x at 75 nt, against 2.1x
  (FBL), 1.2x (NOP56) and 1.1x (NOP58) there and 0.5x in FBL HepG2 (`trunc75_binding.py`). Section 5
  of any earlier cross-bait report, and every binding figure before this date, used the old counts.
- The bound-locus enrichment looked like 43% against 6% until compared with unique
  non-chimeric reads (31%), which share its mappability bias. With the corrected coverage it is 48%
  against 63%, so it is no evidence for H1 at all.

### H1 controls

H1 says a subset of AluACAs forms H/ACA RNPs. Five controls test it on non-chimeric reads, with
DKC1 and GAR1 cut to 75 nt against the 75-nt C/D baits (FBL, NOP56, NOP58):

| step | script | question | result |
|---|---|---|---|
| 1 | `trunc75_binding.py` | AluACA IP/input above every C/D bait at equal length? | pass: DKC1 15.4x, GAR1 12.7x; FBL 2.1x, NOP56 1.2x, NOP58 1.1x |
| 2 | `locus_binding_model.py`, `locus_holdout.py` | which loci? | 117 of 206 at 5% FDR; 0 in DKC1 alone, 105 in GAR1 alone; 12-139 as the overdispersion changes |
| 3 | `locus_context_control.py`, `locus_context_report.py` | above host introns and same-gene Alus, more than in the C/D baits? | fail: DKC1 2.1-6.2x, but GAR1 vs FBL 0.92 (0.72-1.30) |
| extra | `stable_rna_yardstick.py` | above stable RNAs? | H/ACA over C/D 6.1-27x; not part of the rule |
| 4 | `mature_end_test.py`, `mature_start_enrichment.py` | do reads start at annotated 5' ends, more than in C/D baits? | fail: 45% in DKC1/GAR1, 35-41% in the C/D baits |
| 5 | `box_fold_test.py` | do H box, ACA position and fold predict binding? | fail: no positive association in 219 loci |
| 3-5 | `h1_set_tests.py` | the same on step 2's 117 loci, and on an independent split (79 loci)? | fail: both |

The rule, fixed before step 1: (a) step 1 passes, (b) step 2 gives a set, (c) the set passes step 3
and at least one of steps 4 and 5; otherwise H1 is "suggestive". (c) is judged on the set, and the
independent split must agree (fixed before the set was tested). It is not met. **AluACA RNA as a
class is enriched in DKC1 and GAR1; no defined subset is shown to be bound.**

```bash
bash src/chimeric/h1_controls.sh            # rerun all steps into results/chimeric_trunc75/*.txt
python3 src/chimeric/make_crossbait_report.py --previous results/chimeric_crossbait_unfiltered
```

`h1_controls.py` parses those tables into section 11 and the verdict. Numbers are not typed into
the report, and a table whose layout changed raises an error. The figures above are copies from the
report of 1 December 2026; the report is the source.

Limits and mistakes:

- Steps 3-5 first ran on AluACA loci in general; `h1_set_tests.py` runs them on the 117-locus set. That
  set was chosen with all five libraries, so its contrasts are biased upward (DKC1's too), and it still
  fails: GAR1 vs FBL is 0.83 (0.57-1.58) against introns and 0.82 (0.46-1.81) against same-gene Alus. The
  split (GAR1 vs NOP56+NOP58 selects, DKC1 vs FBL tests) keeps the DKC1 excess over same-gene Alus, 10.9
  (3.0-38.7), but not over introns, 1.53 (0.76-5.37). Step 4 and step 5 show nothing in the split.
- DKC1 has 11 input reads in the set and 13 in the split: a failure is not evidence of no binding.
- DKC1 has 26 input reads on AluACA loci (38 uncut), and there is one library per bait.
- Step 3 fails for GAR1 because introns differ between libraries (0.21 IP/input in FBL, 1.43 in GAR1).
  That was first read as C/D IPs depleting everything else; mRNA exons (0.74 in FBL, 0.86-0.90 in
  DKC1/GAR1) show it is intron-specific.
- Step 4 is circular where the annotation is NapRNAdb's, and its 3' test is uninformative
  (H/ACA and C/D snoRNAs fail it).
- Step 5: every NapRNAdb-backed locus has the 3' ACA, so that feature cannot vary. The test
  can detect a partial r of about 0.19, so a weak association is not excluded. An early version gave
  box-less loci the best `gap` score and let the constant feature turn the q values into NaN; neither
  changed a verdict.
- Binding tables use `results/chimeric_trunc75/blocks/` (FBL HepG2 included), not `coverage/`.
