# Fake salmon / alevin-fry / piscem executables (bash scripts) so the whole
# native code path -- argument building, logging, flag probing, parallel jobs --
# can be tested without the real tools. Each fake appends its argv to $FAKE_LOG.

make_fake_tools <- function(dir, salmon_version = "2.7.0", salmon_help = NULL,
                             salmon_exit = 0, salmon_exit_for = "") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  salmon_help <- salmon_help %||% "  -p  --gcBias  --seqBias  --numBootstraps  --validateMappings\n  -i  -l  -o  -1  -2  -r"
  writeLines(c(
    "#!/bin/bash",
    sprintf('if [ "$1" = "--version" ]; then echo "salmon %s"; exit 0; fi', salmon_version),
    sprintf('if [ "$2" = "--help" ]; then printf "salmon help\\nline2\\n%s\\n"; exit 0; fi', gsub("\n", "\\\\n", salmon_help)),
    'echo "salmon $*" >> "${FAKE_LOG:-/dev/null}"',
    'out=""; prev=""; for a in "$@"; do if [ "$prev" = "-o" ]; then out="$a"; fi; if [ "$prev" = "-i" ] && [ "$1" = "index" ]; then idx="$a"; fi; prev="$a"; done',
    sprintf('if [ -n "%s" ] && [[ "$*" == *"%s"* ]]; then echo "boom" >&2; exit %d; fi', salmon_exit_for, salmon_exit_for, as.integer(salmon_exit)),
    'if [ "$1" = "index" ]; then mkdir -p "$idx"; echo idx > "$idx/info"; fi',
    'if [ "$1" = "quant" ]; then mkdir -p "$out/aux_info"; printf "Name\\tLength\\ntx1\\t100\\n" > "$out/quant.sf"; echo \'{"percent_mapped": 87.5}\' > "$out/aux_info/meta_info.json"; sleep 0.3; fi',
    'echo "done"; exit 0'
  ), file.path(dir, "salmon"))

  writeLines(c(
    "#!/bin/bash",
    'if [ "$1" = "--version" ]; then echo "alevin-fry 0.18.3"; exit 0; fi',
    'if [ "$2" = "--help" ]; then printf "alevin-fry help\\nl2\\n  -t, --threads <N>\\n"; exit 0; fi',
    'echo "alevin-fry $*" >> "${FAKE_LOG:-/dev/null}"',
    'if [ "$1" = "quant" ]; then',
    '  out=""; prev=""; for a in "$@"; do if [ "$prev" = "-o" ]; then out="$a"; fi; prev="$a"; done',
    '  mkdir -p "$out/alevin"; printf "%%%%MatrixMarket matrix coordinate integer general\\n2 3 3\\n1 1 5\\n2 2 7\\n2 3 1\\n" > "$out/alevin/quants_mat.mtx"',
    '  printf "AAAC\\nAAAG\\n" > "$out/alevin/quants_mat_rows.txt"; printf "g1\\ng2\\ng3\\n" > "$out/alevin/quants_mat_cols.txt"',
    'fi',
    'echo done; exit 0'
  ), file.path(dir, "alevin-fry"))

  writeLines(c(
    "#!/bin/bash",
    'if [ "$1" = "--version" ]; then echo "piscem 0.12.0"; exit 0; fi',
    'echo "piscem $*" >> "${FAKE_LOG:-/dev/null}"',
    'prev=""; for a in "$@"; do if [ "$prev" = "-o" ]; then mkdir -p "$a" 2>/dev/null; fi; prev="$a"; done',
    'echo done; exit 0'
  ), file.path(dir, "piscem"))

  writeLines(c(
    "#!/bin/bash",
    'if [ "$1" = "--version" ]; then echo "0.12.7"; exit 0; fi',
    'echo "gffread $*" >> "${FAKE_LOG:-/dev/null}"',
    'prev=""; for a in "$@"; do if [ "$prev" = "-w" ]; then echo ">tx1" > "$a"; echo ACGT >> "$a"; fi; prev="$a"; done',
    'exit 0'
  ), file.path(dir, "gffread"))
  writeLines(c(
    "#!/bin/bash",
    'if [ "$1" = "--version" ]; then echo "pyroe 0.9.3"; exit 0; fi',
    'echo "pyroe $*" >> "${FAKE_LOG:-/dev/null}"',
    'od="$5"; mkdir -p "$od"; echo ">s" > "$od/transcriptome_splici_fl86.fa"; echo ACGT >> "$od/transcriptome_splici_fl86.fa"',
    'printf "t\tg\n" > "$od/transcriptome_splici_fl86_t2g.tsv"; printf "t\tg\tS\n" > "$od/transcriptome_splici_fl86_t2g_3col.tsv"',
    'exit 0'
  ), file.path(dir, "pyroe"))
  writeLines(c("#!/bin/bash", 'if [ "$1" = "--version" ]; then echo "bedtools v2.31.1"; exit 0; fi', "exit 0"),
             file.path(dir, "bedtools"))
  Sys.chmod(file.path(dir, c("salmon", "alevin-fry", "piscem", "gffread", "pyroe", "bedtools")), "755")
  invisible(dir)
}

# Put the fakes first on PATH and reset the discovery cache; returns a cleanup
# function (call via withr::defer / on.exit).
use_fake_tools <- function(dir, env = parent.frame()) {
  old <- Sys.getenv(c("PATH", "FAKE_LOG"), unset = NA)
  log <- tempfile("fakelog")
  Sys.setenv(PATH = paste(dir, old[["PATH"]], sep = ":"), FAKE_LOG = log)
  rm(list = ls(envir = sashimi:::.cache, all.names = TRUE), envir = sashimi:::.cache)
  withr::defer({
    Sys.setenv(PATH = old[["PATH"]])
    if (is.na(old[["FAKE_LOG"]])) Sys.unsetenv("FAKE_LOG") else Sys.setenv(FAKE_LOG = old[["FAKE_LOG"]])
    rm(list = ls(envir = sashimi:::.cache, all.names = TRUE), envir = sashimi:::.cache)
  }, envir = env)
  log
}

make_fastqs <- function(dir, samples, paired = TRUE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  r1 <- file.path(dir, paste0(samples, "_R1.fastq.gz"))
  r2 <- file.path(dir, paste0(samples, "_R2.fastq.gz"))
  file.create(r1); if (paired) file.create(r2)
  data.frame(sample = samples, fastq_1 = r1, fastq_2 = if (paired) r2 else NA_character_,
             stringsAsFactors = FALSE)
}
