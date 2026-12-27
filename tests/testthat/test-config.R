skip_on_os("windows")
skip_if_not_installed("yaml")

flat_keys <- function(x, prefix = "") {
  out <- character(0)
  for (k in names(x)) {
    v <- x[[k]]
    if (is.list(v) && length(v) > 0 && !is.null(names(v))) out <- c(out, flat_keys(v, paste0(prefix, k, ".")))
    else out <- c(out, paste0(prefix, k))
  }
  out
}

test_that("the template documents exactly the options that exist", {
  tpl <- tempfile(fileext = ".yaml")
  suppressMessages(write_config_template(tpl))
  cfg <- read_config(tpl)
  user <- yaml::read_yaml(tpl)
  expect_setequal(flat_keys(user), flat_keys(sashimi:::.cfg_defaults()))
  expect_error(write_config_template(tpl), "exists")
  expect_equal(cfg$salmon$reference$k, 31)
  expect_null(cfg$general$threads)
})

test_that("the mouse preset has valid keys and matching Ensembl 110 genome/GTF/EnsDb", {
  f <- tempfile(fileext = ".yaml")
  suppressMessages(write_config_template(f, preset = "mouse"))
  expect_setequal(flat_keys(yaml::read_yaml(f)), flat_keys(sashimi:::.cfg_defaults()))
  cfg <- read_config(f)
  expect_equal(cfg$annotation$ensdb, "EnsDb.Mmusculus.v110")
  expect_match(cfg$alevin$reference$genome_url, "release-110/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz$")
  expect_match(cfg$alevin$reference$gtf_url, "release-110/gtf/mus_musculus/Mus_musculus.GRCm39.110.gtf.gz$")
  expect_equal(cfg$alevin$quant$geometry, "chromium_v3")
  expect_equal(cfg$general$workers, 2)
  expect_true(startsWith(cfg$alevin$reference$genome_fa, dirname(normalizePath(f))))
})

test_that("read_config rejects unknown options and resolves relative paths", {
  d <- tempfile(); dir.create(d)
  f <- file.path(d, "c.yaml")
  writeLines(c("salmon:", "  quant:", "    sample_sheet: samples.csv", "    out_dir: /abs/out", "    lib_typ: A"), f)
  expect_error(read_config(f), "salmon.quant.lib_typ")
  writeLines(c("salmon:", "  quant:", "    sample_sheet: samples.csv", "    out_dir: /abs/out"), f)
  cfg <- read_config(f)
  expect_equal(cfg$salmon$quant$sample_sheet, file.path(normalizePath(d), "samples.csv"))
  expect_equal(cfg$salmon$quant$out_dir, "/abs/out")
  expect_equal(cfg$salmon$quant$lib_type, "A")
  expect_true(sashimi:::.is_abs_path("C:/x") && sashimi:::.is_abs_path("C:\\x") && !sashimi:::.is_abs_path("x/y"))
})

test_that("salmon: builds reference from genome+gtf, quantifies in parallel, imports with auto tx2gene", {
  skip_if(Sys.which("xargs") == "" || Sys.which("zcat") == "")
  d <- tempfile(); make_fake_tools(file.path(d, "bin")); flog <- use_fake_tools(file.path(d, "bin"))
  dir.create(file.path(d, "w"))
  w <- file.path(d, "w")
  writeLines(">chr1\nACGTACGT", file.path(w, "genome.fa"))
  writeLines('chr1\tx\ttranscript\t1\t8\t.\t+\t.\tgene_id "g1"; transcript_id "tx1";', file.path(w, "genes.gtf"))
  sheet <- make_fastqs(file.path(w, "fq"), c("a", "b", "c"))
  utils::write.csv(sheet, file.path(w, "samples.csv"), row.names = FALSE)
  writeLines(c("general:", "  workers: 2", "  threads: null",
               "salmon:", "  reference:", "    genome_fa: genome.fa", "    gtf: genes.gtf", "    index_dir: idx",
               "  quant:", "    sample_sheet: samples.csv", "    out_dir: out", "    num_bootstraps: 5",
               "  import:", "    run: false"), file.path(w, "c.yaml"))
  withr::local_options(sashimi.threads = 4)
  res <- suppressMessages(salmon_run(file.path(w, "c.yaml"), tool = "salmon"))
  calls <- readLines(flog)
  expect_equal(vapply(strsplit(calls, " "), `[`, "", 1)[1:2], c("gffread", "salmon"))
  expect_true(any(grepl("salmon index .* -d ", calls)))
  expect_equal(names(res$quant_dirs), c("a", "b", "c"))
  expect_true(all(grepl("-p 2", grep("^salmon quant", calls, value = TRUE))))
  expect_true(all(grepl("--numBootstraps 5", grep("^salmon quant", calls, value = TRUE))))
  expect_true(file.exists(file.path(w, "out", "sashimi_config_used.yaml")))
  # options restored after the run
  expect_equal(getOption("sashimi.threads"), 4)
  # import with auto tx2gene (tximport mocked)
  seen <- NULL
  testthat::local_mocked_bindings(
    import_salmon_counts = function(quant_dirs, tx2gene = NULL, type = "salmon", ...) { seen <<- list(t = tx2gene, dots = list(...)); "txi" },
    .package = "sashimi")
  writeLines(c("salmon:", "  reference:", "    genome_fa: genome.fa", "    gtf: genes.gtf", "    index_dir: idx",
               "  quant:", "    sample_sheet: samples.csv", "    out_dir: out2",
               "  import:", "    run: true", "    tximport_args: {countsFromAbundance: scaledTPM}"), file.path(w, "c2.yaml"))
  r2 <- suppressMessages(salmon(file.path(w, "c2.yaml")))
  expect_equal(r2$txi, "txi")
  expect_equal(read_tx2gene(seen$t)$GENEID, "g1")
  expect_equal(seen$dots$countsFromAbundance, "scaledTPM")
  expect_true(file.exists(file.path(w, "out2", "txi.rds")))
  # second run: index exists -> skipped
  n <- length(grep("^salmon index", calls))
  suppressMessages(salmon(file.path(w, "c.yaml")))
  expect_equal(length(grep("^salmon index", readLines(flog))), n)
})

test_that("alevin: builds splici + index, maps, quantifies, QC per sample, imports", {
  skip_if(Sys.which("xargs") == "" || Sys.which("zcat") == "")
  skip_if_not_installed("Matrix")
  d <- tempfile(); make_fake_tools(file.path(d, "bin")); flog <- use_fake_tools(file.path(d, "bin"))
  w <- file.path(d, "w"); dir.create(w)
  writeLines(">chr1\nACGTACGT", file.path(w, "genome.fa"))
  writeLines('chr1\tx\ttranscript\t1\t8\t.\t+\t.\tgene_id "g1"; transcript_id "tx1";', file.path(w, "genes.gtf"))
  writeLines("AAAC", file.path(w, "wl.txt"))
  sheet <- make_fastqs(file.path(w, "fq"), c("s1", "s2"))
  utils::write.csv(sheet, file.path(w, "sc.csv"), row.names = FALSE)
  writeLines(c("general:", "  workers: 2",
               "alevin:", "  reference:", "    genome_fa: genome.fa", "    gtf: genes.gtf", "    index_prefix: ref/piscem/index",
               "  quant:", "    sample_sheet: sc.csv", "    out_dir: sc", "    unfiltered_pl: wl.txt", "    resolution: parsimony",
               "  qc:", "    run: true", "  import:", "    run: true"), file.path(w, "c.yaml"))
  qc_calls <- list()
  testthat::local_mocked_bindings(
    .ensure_r_pkg = function(...) invisible(TRUE),
    .call_alevinqc = function(...) { a <- list(...); qc_calls[[length(qc_calls) + 1]] <<- a
      writeLines("<html/>", file.path(a$outputDir, a$outputFile)); invisible(NULL) },
    .package = "sashimi")
  withr::local_options(sashimi.threads = 4)
  res <- suppressMessages(alevin(file.path(w, "c.yaml")))
  calls <- readLines(flog)
  tools <- vapply(strsplit(calls, " "), function(x) paste(x[1:2], collapse = " "), "")
  expect_equal(tools[1:2], c("pyroe make-splici", "piscem build"))
  expect_equal(sum(tools == "piscem map-sc"), 2)
  expect_true(all(grepl("-r parsimony", grep("^alevin-fry quant", calls, value = TRUE))))
  expect_equal(length(qc_calls), 2)
  expect_true(all(file.exists(res$qc)))
  expect_equal(basename(res$qc[["s1"]]), "s1_alevinQC.html")
  expect_equal(basename(qc_calls[[1]]$mapDir), "map")
  expect_true(file.exists(file.path(w, "sc", "counts.rds")))
  expect_equal(length(readRDS(file.path(w, "sc", "counts.rds"))), 2)
})

test_that("run_alevin_qc fails clearly without alevinQC when auto_install is FALSE", {
  withr::local_options(sashimi.auto_install = FALSE)
  skip_if(requireNamespace("alevinQC", quietly = TRUE))
  expect_error(run_alevin_qc(tempdir()), "alevinQC")
})

test_that("missing required config options are reported by name", {
  expect_error(salmon(list(salmon = list(quant = list(out_dir = tempdir())))),
               "salmon.reference.index_dir")
})

test_that("presets can be used by name, and a preset file inside the package resolves against the working directory", {
  withr::local_dir(tempdir())
  cfg <- read_config("mouse")
  expect_equal(cfg$general$data_dir, file.path(normalizePath(tempdir(), winslash = "/"), "data/261210"))
  shipped <- system.file("extdata", "config_mouse_ensembl110.yaml", package = "sashimi")
  cfg2 <- read_config(shipped)
  expect_equal(cfg2$general$data_dir, cfg$general$data_dir)
  cfg3 <- read_config("mouse", base_dir = "/proj")
  expect_equal(cfg3$general$data_dir, "/proj/data/261210")
  err <- tryCatch(read_config("nope.yaml"), error = conditionMessage)
  expect_match(err, "write_config_template")
  expect_match(err, "working directory")
})

test_that("a missing data_dir gives an actionable error", {
  expect_error(sashimi:::.config_sheet(NULL, file.path(tempdir(), "nodata"), tempdir(), "x"), "does not exist")
})
