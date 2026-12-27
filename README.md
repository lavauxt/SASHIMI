# sashimi

**SASHIMI** = **SA**lmon & alevin-fry **S**ingle-cell/bulk **H**andler for **I**ndexing, **M**apping and **I**mport.
The wrappers keep their names: `salmon()` (bulk) and `alevin()` (single-cell).

Run [Salmon](https://github.com/COMBINE-lab/salmon) (bulk RNA-seq) and the
[alevin-fry](https://github.com/COMBINE-lab/alevin-fry) toolchain
(single-cell RNA-seq) from an R session in RStudio/Positron on **Windows 11**,
with the tools running inside an **Ubuntu-based WSL2** distro. The package
translates Windows paths to WSL paths, finds (or installs) the tools, checks
the environment and versions, streams live output to the R console, writes a
log file for every run, multithreads each job, and can run several samples
concurrently. It hands off to `tximport` (bulk) or `Matrix` (single-cell).

If the tools are on `PATH` already (native Linux/macOS, or R running inside
WSL), WSL is skipped and the same code runs unchanged.

## What changed in 0.2.0 (read this if you used 0.1.0)

* **Salmon 2.x is a Rust rewrite.** Its index format is new, so **indexes built
  with Salmon 1.x must be rebuilt**; `run_salmon_quant()` now detects this and
  tells you instead of failing inside Salmon. `salmon alevin` was removed:
  single-cell work goes through **piscem + alevin-fry**, which this version adds.
* New: `alevin-fry` / `piscem` support, `check_salmon()`,
  `install_salmon_tools()` / `update_salmon_tools()`, `tool_version()`,
  parallel `workers =` for batches, live streaming, richer logs,
  mapping-rate summary, gzipped FASTA for decoy indexes.
* `threads` now defaults to `NULL` = threads visible *inside WSL* (see below).

## Speed

* **Index on WSL's disk (automatic).** Under WSL, an index that sits on a Windows
  drive (`/mnt/c/...`) is copied once to `~/.cache/sashimi/index/` and loaded from
  there; the copy is refreshed only when the index changes. Disable with
  `options(sashimi.stage_index = FALSE)`. Use `stage_data()` to do the same for FASTQ
  files and keep outputs under `\\wsl.localhost\...` as well when you can.
* **`workers = "auto"`** (or `general: workers: auto`) overlaps samples: about one
  job per 6 threads. Worth it for 3+ samples; each job holds its own index in RAM.
* **Install `data.table`**: `import_alevin_fry_counts()` then reads the Matrix Market
  file several times faster than `Matrix::readMM()`. Install `readr`/`vroom` too and
  `tximport` reads `quant.sf` faster.
* `gc_bias` and `seq_bias` (both on by default) add run time to `salmon quant`; set
  them to `false` if you do not need the corrections.

## Requirements

* Windows 11 with **WSL2** and an Ubuntu distro: `wsl --install -d Ubuntu`
  (elevated terminal, then reboot).
* R packages: `processx` (strongly recommended: live progress, safe argument
  quoting, clean interrupt), `Matrix` (single-cell import), `tximport` (bulk
  import), all optional-but-useful:
  `install.packages(c("processx", "Matrix"))`.
* The tools themselves live inside WSL; `install_salmon_tools()` below
  installs them for you.

## Installation

```r
# install.packages("devtools")
devtools::install_local("path/to/salmon")   # or devtools::load_all(...) while developing
```

## First run: install and check

```r
library(sashimi)

# Creates conda env "salmon" inside WSL with salmon, alevin-fry and piscem
# (bioconda). install_miniforge = TRUE adds Miniforge if WSL has no conda yet.
install_salmon_tools(install_miniforge = TRUE)

check_salmon()   # run any time; add latest = FALSE to skip the GitHub lookup
#> salmon environment check
#>   [OK  ] WSL                  Ubuntu 24.04.1 LTS
#>   [OK  ] Linux distribution   Ubuntu/Debian-based
#>   [OK  ] WSL version          WSL2 (kernel 5.15.x-microsoft-standard-WSL2)
#>   [OK  ] Threads / memory     16 thread(s) visible, default 15 used per job; 31.2 GB RAM
#>   [OK  ] salmon               2.7.0  [/home/you/miniforge3/envs/salmon/bin/salmon] -- up to date
#>   ...

update_salmon_tools()   # later: pull newer releases (warns if the Salmon major version changed)
```

`check_salmon()` verifies WSL, that the distro is Ubuntu/Debian-based and
WSL2, the threads/RAM Linux sees, conda, and for each tool its path, version
and whether a newer GitHub release exists. `find_tool()` discovers tools on
PATH, in `~/.cargo/bin`, `~/.local/bin`, and in any conda environment (no
`conda init`/PATH setup needed). Bioconda can lag a few days behind a GitHub
release; Salmon also ships prebuilt binaries (`cargo install salmon-cli` or the
installer script on its releases page) if you need the newest build at once;
the tools are found there too.

## Run everything from one YAML config

```r
write_config_template("config.yaml")   # every option, commented, with defaults
# edit paths, then:
salmon("config.yaml")                         # bulk: reference -> index -> quant -> tximport
alevin("config.yaml")                         # single cell: splici -> piscem index -> map -> alevin-fry -> alevinQC -> import
salmon_run("config.yaml", tool = "alevin")     # same, tool picked by argument
```

One file, three parts: `general` (distro, threads, workers, auto_install, log_dir),
`salmon` (reference / quant / import) and `alevin` (reference / quant / qc /
import). Omitted options take their defaults, unknown options are rejected
(typos fail before any work starts), relative paths are resolved against the
file's folder, and a copy of the resolved config is saved next to the results as
`sashimi_config_used.yaml`. Indexes that already exist are reused, so re-running
the same config only does the missing work. The `yaml` package is installed
automatically if needed. Everything in the config is also available as plain
function arguments (see the function help).

## Mouse (GRCm39, Ensembl 110) preset

Shortest route, no file to create: `alevin("mouse")` (or `salmon("mouse")`) uses the built-in preset, with relative paths (`data/261210`, `refs/`, `results/`) resolved against your **working directory**. Use `base_dir = "C:/path/to/project"` to resolve them somewhere else.

```r
write_config_template("config.yaml", preset = "mouse")
alevin("config.yaml")          # Chromium v3 single-cell
salmon("config.yaml")          # or bulk, same file
```

The preset points `general.data_dir` at `data/261210`, downloads the matching
Ensembl release 110 GRCm39 genome and GTF into `refs/mouse/` on first use
(`genome_url`/`gtf_url`, resumable, logged, skipped when the files exist), and
sets `annotation.ensdb: EnsDb.Mmusculus.v110`. Genome, GTF and EnsDb are all
Ensembl 110, so transcript/gene IDs and chromosome names agree. The EnsDb
provides the tx2gene table for tximport (bulk) and `gene_annotation.tsv`
(`GENEID`, `GENENAME`, `GENEBIOTYPE`) next to single-cell results; the bulk run
warns if tx2gene covers < 95 % of the quantified transcripts (a release mismatch).
`load_ensdb()` uses an installed package if there is one, else AnnotationHub
(`"Ensembl 110 EnsDb for Mus musculus"`); `ensembldb`/`AnnotationHub` install
automatically. Without `annotation.ensdb` the tx2gene is built from the GTF.

## Where to keep your data (FASTQ, references, indexes)

WSL sees your Windows drives at `/mnt/c/...`, `/mnt/d/...`; salmon translates
`C:/data/fastq` for you. Three ways to organise it, from simplest to fastest:

1. **Leave the FASTQ on a Windows drive** (`C:/data/fastq`). Nothing to do;
   fine for a few samples. Reading through `/mnt/c` is slower than WSL's own disk.
2. **Point the run at a data folder.** Set `general.data_dir` in the config
   (or `data_dir =` in the batch functions). Then either leave `sample_sheet:
   null` and the sheet is generated by scanning the folder
   (`make_sample_sheet()` recognises `S1_L001_R1_001.fastq.gz`, `x_R1.fastq.gz`,
   `x_1.fastq.gz`, joins lanes with `;`, skips `_I1/_I2` index reads), or give a
   CSV that lists bare file names, resolved against `data_dir`.
3. **Stage the data on WSL's Linux disk** for big jobs, many `workers`, or
   indexes you reuse:

   ```r
   data <- stage_data("C:/data/fastq", "~/salmon_data/fastq")   # cp -ru inside WSL, logged, incremental
   #> Staged. Use this path from R: //wsl.localhost/Ubuntu/home/you/salmon_data/fastq
   ```

   and put the returned path in `general.data_dir` (and, if you like,
   `index_dir`, `out_dir`, ...). R on Windows reads `//wsl.localhost/<distro>/...`;
   the tools get the translated `/home/you/...`. Keep indexes and outputs there
   too for the best I/O; copy the results you need back to Windows (or just open
   them through the same `//wsl.localhost/` path).

Disk budget: WSL's virtual disk grows with what you store there; check
`df -h ~` inside WSL before staging large FASTQ sets, and delete staged copies
when done (`wsl -- rm -rf ~/salmon_data`).

## alevinQC reports

`alevin()` writes an [alevinQC](https://bioconductor.org/packages/alevinQC/)
HTML report per sample into `<out_dir>/qc/` (`qc: {run: false}` turns it off).
Standalone: `run_alevin_qc(quant_dir)` for one sample, `run_alevin_qc_batch(quant_dirs)`
for a batch (a failing sample warns and the rest continue). The report is rendered
by R on the Windows side from the files WSL wrote; `alevinQC` (Bioconductor) and
`rmarkdown` are installed automatically on first use, with an install log, and
knitting needs pandoc (bundled with RStudio).

## Automatic install, and references from genome + GTF

Everything is installed **automatically when missing**: any function that needs
a tool (salmon, alevin-fry, piscem, plus gffread, pyroe and bedtools for references) first
runs `install_salmon_tools()`, which installs the whole set into a conda
environment inside WSL in one step (adding Miniforge if conda is absent).
`ensure_tools()` does the same check explicitly (put it at the top of a script),
and `prepare_references()` calls it first. Control it with
`options(sashimi.auto_install = TRUE)` (default), `"ask"` (prompt when
interactive) or `FALSE` (never; error with instructions). The complete conda
output goes to a timestamped `salmon_install_<date>.log` in
`tools::R_user_dir("sashimi", "cache")/logs` (change with
`options(sashimi.log_dir = ...)`); its path is printed when the install ends.
`check_salmon()` never installs anything.

Indexing the genome and GTF is one call; finished steps are skipped on re-runs:

```r
ref <- prepare_references("C:/refs/genome.fa.gz", "C:/refs/genes.gtf",
                          out_dir = "C:/refs/hg38", read_length = 91)
# tx2gene.tsv from the GTF; gffread -> transcriptome; decoy-aware Salmon index;
# pyroe splici; piscem index
ref$salmon_index; ref$piscem_index; ref$t2g; ref$tx2gene
```

The pieces are also exported: `make_transcriptome_fasta()`,
`make_splici_reference()`, `build_decoy_aware_index()`, `build_sc_index()`.
`make_tx2gene(gtf)` (pure R, plain or `.gz` Ensembl/GENCODE GTF) builds the
`TXNAME`/`GENEID` table; `import_salmon_counts(quant_dirs, tx2gene = ref$tx2gene)`
accepts the file path directly.

## Bulk RNA-seq with Salmon

```r
idx <- build_decoy_aware_index(
  transcriptome_fa = "C:/refs/gencode.v44.transcripts.fa.gz",   # plain or .gz
  genome_fa        = "C:/refs/GRCh38.primary_assembly.genome.fa.gz",
  index_dir        = "C:/refs/salmon_index_grch38",
  extra_args       = "--gencode"                                 # GENCODE headers
)

sheet <- read_sample_sheet("C:/data/samples.csv")  # sample, fastq_1, [fastq_2]

# 4 samples at a time; the machine's threads are split between them
quant_dirs <- run_salmon_quant_batch(sheet, idx, "C:/data/salmon_quant", workers = 4)

txi <- import_salmon_counts(quant_dirs, tx2gene = my_tx2gene)
```

## Single-cell RNA-seq with piscem + alevin-fry

```r
# Reference: a splici/spliceu FASTA + t2g table, built with simpleaf, pyroe or
# roers::make_splici_txome() (R). Then:
pref <- build_sc_index("C:/refs/splici/transcriptome_splici_fl90.fa",
                       "C:/refs/piscem_splici/index")

sheet <- data.frame(
  sample  = c("s1", "s2"),
  fastq_1 = c("C:/fq/s1_L1_R1.fq.gz;C:/fq/s1_L2_R1.fq.gz", "C:/fq/s2_R1.fq.gz"),  # R1 = barcode+UMI; lanes joined with ';'
  fastq_2 = c("C:/fq/s1_L1_R2.fq.gz;C:/fq/s1_L2_R2.fq.gz", "C:/fq/s2_R2.fq.gz")   # R2 = cDNA
)

quant_dirs <- run_alevin_fry_batch(
  sheet, pref, t2g = "C:/refs/splici/transcriptome_splici_fl90_t2g_3col.tsv",
  out_dir = "C:/data/sc_quant", workers = 2,
  geometry = "chromium_v3", unfiltered_pl = "C:/refs/3M-february-2018.txt"  # or expect_cells =, force_cells =, none = knee
)

mats <- import_alevin_fry_counts(quant_dirs)   # sparse features x cells matrices, one per sample
```

Single steps are available too: `run_piscem_map_sc()`, `run_alevin_fry()`
(permit-list + collate + quant from an existing mapping), and
`run_alevin_fry_pipeline()` (one sample). Cell calling is one of
`unfiltered_pl`, `valid_bc`, `expect_cells`, `force_cells`, or automatic
knee-distance; UMI resolution via `resolution` (`"cr-like"` default).

## Multithreading

* **Within a job**: `threads = NULL` (default) uses the threads Linux sees
  (`nproc` inside WSL), minus one on machines with 4+ threads to keep RStudio
  responsive. Set `threads = N` per call or `options(sashimi.threads = N)`
  globally. WSL2 itself can be capped/raised in `%UserProfile%\.wslconfig`
  (`processors=`, `memory=`), then `wsl --shutdown`.
* **Across samples**: `workers = k` in the batch functions runs `k` samples at
  once (one process each, via `xargs -P` inside WSL). Without `threads`, each
  job gets `available %/% k` threads; setting both so that `workers x threads`
  exceeds what is available triggers a warning. A failed sample does not stop
  the others; failures are listed at the end with the tail of their logs.
* **Memory**: each concurrent Salmon job loads its own index copy (~3-4 GB for
  human); keep `workers` within your RAM. `check_salmon()` shows what WSL has.

## Logs

Every call writes a log next to its output: the tool and version, the exact
command line, all output, the exit status and elapsed time. Salmon:
`salmon_index.log`, `<sample>/salmon_quant.log`; single-cell:
`salmon_piscem_build.log`/`..._map.log`, one log per alevin-fry step (single
sample) or `<sample>/salmon_pipeline.log` (parallel). With `processx`
installed, logs are written live, so they survive an R crash. Batch runs also
print a per-sample mapping-rate table (from Salmon's `aux_info/meta_info.json`)
and warn below `warn_below` percent.

## Notes and limits

* **Path translation** handles local drive letters (`C:/...`) and WSL's own disk
  (`//wsl.localhost/<distro>/...`, `\\wsl$\...`). Other UNC shares aren't supported. Data under `/mnt/c` is slower than data on
  WSL's own ext4 disk; for very large jobs consider copying inputs into WSL.
* **Multiple distros**: `distro = "Ubuntu-24.04"` per call, or
  `options(sashimi.distro = "Ubuntu-24.04")`.
* Salmon flags that a given release doesn't list in `--help` (e.g. after CLI
  changes) are dropped with a warning instead of crashing the run.
* Interrupting R (Stop button) kills the WSL call; in parallel batches, check
  `wsl -- ps aux | grep -E "salmon|piscem|alevin-fry"` for leftovers.

## Package layout

```
R/utils.R         threads, caching helpers
R/wsl-exec.R      win_to_wsl_path(), run_wsl(), find_tool(), tool_version(), logged execution
R/parallel.R      concurrent per-sample jobs (xargs -P)
R/config.R        write_config_template(), read_config(), salmon(), alevin(), salmon_run()
R/alevin-qc.R     run_alevin_qc(), run_alevin_qc_batch()
R/references.R    prepare_references(), make_tx2gene(), make_transcriptome_fasta(), make_splici_reference()
R/setup.R         check_salmon(), install_salmon_tools(), update_salmon_tools()
R/salmon-index.R  build_salmon_index(), build_decoy_aware_index()
R/salmon-quant.R  run_salmon_quant(), run_salmon_quant_batch(), salmon_mapping_rates()
R/alevin-fry.R    build_sc_index(), run_piscem_map_sc(), run_alevin_fry*(), import_alevin_fry_counts()
R/sample-sheet.R  read_sample_sheet(), make_sample_sheet()
R/data.R          stage_data()
R/ensdb.R         load_ensdb(), ensdb_tx2gene(), ensdb_gene_table()
R/download.R      download_reference()
R/import-counts.R import_salmon_counts()
tests/testthat/   tests using fake salmon/alevin-fry/piscem executables (Linux/macOS)
```
