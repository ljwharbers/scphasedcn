# cdna_support(): cDNA allelic support of tumour-mode clone events on a simulated genome. 13 autosomes of 150 Mb, one
# phased SNP per 100 kb unit; clone C1 (30 cells) carries a 100 Mb loss on chr13 (0-100 Mb), clone C0 (30 cells) is
# the normal clone and the reference pool, clone C2 (10 cells) is neutral. DNA: the C1 cells' reads on the loss are
# all of haplotype A; everywhere else either haplotype. cDNA votes: one vote per UMI per unit, of the DNA major
# haplotype with probability `f_event` for the C1 cells on the loss, 0.5 everywhere else.

sim_cdna_case = function(dir, f_event = 0.8, seed = 1, vote_rate = 0.06, dna_rate = 0.3, shuffle = FALSE,
                         drop_snp = FALSE, cdna_votes = TRUE, f_dna_event = 1) {
  set.seed(seed)
  chroms = paste0("chr", 1:13)
  L = 150e6; span = 1e5
  snps = rbindlist(lapply(chroms, function(ch) data.table(chrom = ch, pos = seq(50001, L, by = span))))
  n = nrow(snps)
  snps[, `:=`(ref = "A", alt = "C", hap_of_alt = sample(1:2, n, replace = TRUE), ps = 1e6 * (match(chrom, chroms)) + 1)]
  cells = data.table(cell = sprintf("cell%03d", 1:70), clone = rep(c("C1", "C0", "C2"), c(30, 30, 10)))
  on_event = snps$chrom == "chr13" & snps$pos <= 100e6
  # DNA: per cell and SNP a read with probability dna_rate; haplotype A on the loss for C1 (probability
  # f_dna_event), else either
  nd = rbinom(1, nrow(cells) * n, dna_rate)
  di = sample.int(nrow(cells), nd, replace = TRUE); dj = sample.int(n, nd, replace = TRUE)
  key = unique(data.table(i = di, j = dj))
  hapA = runif(nrow(key)) < ifelse(cells$clone[key$i] == "C1" & on_event[key$j], f_dna_event, 0.5)
  alt = ifelse(snps$hap_of_alt[key$j] == 1L, hapA, !hapA)
  dna = list(DP = sparseMatrix(i = key$j, j = key$i, x = 1, dims = c(n, nrow(cells))),
             AD = sparseMatrix(i = key$j, j = key$i, x = as.numeric(alt), dims = c(n, nrow(cells))))
  # cDNA votes per cell x unit
  nv = rbinom(1, nrow(cells) * n, vote_rate)
  vi = sample.int(nrow(cells), nv, replace = TRUE); vj = sample.int(n, nv, replace = TRUE)
  vk = unique(data.table(i = vi, j = vj))
  pA = ifelse(cells$clone[vk$i] == "C1" & on_event[vk$j], f_event, 0.5)
  vA = runif(nrow(vk)) < pA
  votes = data.table(cell = cells$cell[vk$i], chrom = snps$chrom[vk$j], ps = snps$ps[vk$j],
                     bin_start = floor((snps$pos[vk$j] - 1) / span) * span, nA = as.integer(vA), nB = as.integer(!vA))
  altc = ifelse(snps$hap_of_alt[vk$j] == 1L, vA, !vA)
  cd = list(DP = sparseMatrix(i = vk$j, j = vk$i, x = 1, dims = c(n, nrow(cells))),
            AD = sparseMatrix(i = vk$j, j = vk$i, x = as.numeric(altc), dims = c(n, nrow(cells))))
  ord = if (shuffle) sample.int(nrow(cells)) else seq_len(nrow(cells))
  ddir = file.path(dir, "extract"); cdir = file.path(dir, "cdna")
  dir.create(ddir, recursive = TRUE, showWarnings = FALSE); dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  write_alleles_h5ad(list(DP = dna$DP[, ord], AD = dna$AD[, ord], snps = snps), cells[ord, .(cell)], file.path(ddir, "alleles_dna.h5ad"))
  ksnp = if (drop_snp) seq_len(n)[-5] else seq_len(n)
  write_alleles_h5ad(list(DP = cd$DP[ksnp, ord], AD = cd$AD[ksnp, ord], snps = snps[ksnp]), cells[ord, .(cell)],
                     file.path(cdir, "alleles_cdna.h5ad"))
  if (cdna_votes) fwrite(votes[sample.int(nrow(votes))], file.path(cdir, "cdna_votes.tsv.gz"), sep = "\t")
  segs = rbindlist(lapply(c("C0", "C1", "C2"), function(k) {
    s = data.table(clone = k, chrom = chroms, start = 0, end = L, state = "1:1", label = "neutral", confident = TRUE)
    if (k == "C1") s = rbind(s[chrom != "chr13"],
                             data.table(clone = k, chrom = "chr13", start = c(0, 100e6), end = c(100e6, L),
                                        state = c("1:0", "1:1"), label = c("loss", "neutral"), confident = TRUE))
    s
  }))
  asg = cells[ord][, `:=`(posterior = 0.99, assigned = TRUE, confident = TRUE, multiplet = FALSE, doublet_like = FALSE,
                          ref_pool = clone == "C0")]
  res = structure(list(mode = "tumour", segments = segs, assignments = asg,
                       clones = data.table(clone = c("C0", "C1", "C2"), normal = c(TRUE, FALSE, FALSE), doublet = FALSE)),
                  class = "scphasedcn")
  list(result = res, dir = ddir, cdna = file.path(cdir, "alleles_cdna.h5ad"))
}

test_that("cdna_support: a planted cDNA shift on a long loss is supported via the 10 Mb class", {
  d = file.path(tempfile("cdna"), "a"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_s3_class(r, "cdna_support")
  expect_equal(nrow(r$events), 1L)
  e = r$events
  expect_equal(e$clones, "C1")
  expect_equal(e$comparison, "reference pool")
  # 50 and 20 Mb tiles off chr13: 36 and 84 (< min_null 100); 10 Mb: 180
  expect_equal(e$null_size, 10e6)
  expect_equal(e$null_n, 180L)
  expect_equal(e$p_min, 1 / 181)
  expect_equal(e$outcome, "supported")
  expect_true(e$support)
  expect_equal(e$p, e$p_min)
  expect_gt(e$f_cdna_carriers, 0.7)
  expect_lt(abs(e$f_cdna_comparison - 0.5), 0.05)
  expect_equal(e$f_dna_carriers, 1)
  expect_false(e$provisional)
  # realised false-support rate per size class, with its tile count; classes under 100 tiles not established
  nr = r$null_rates
  expect_equal(nr$null_size, c(10e6, 20e6, 50e6))
  expect_equal(nr$established, c(TRUE, FALSE, FALSE))
  expect_true(all(nr$rate_all <= 0.15))
  # with min_null 30 the 50 Mb class (36 tiles off chr13) is used
  r2 = cdna_support(s$result, s$dir, s$cdna, min_null = 30, verbose = FALSE)
  expect_equal(r2$events$null_size, 50e6)
  expect_equal(r2$events$null_n, 36L)
})

test_that("cdna_support: no cDNA shift is not supported; the tile p-values are near uniform", {
  d = file.path(tempfile("cdna"), "b"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.5, seed = 2)
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  e = r$events
  expect_equal(e$outcome, "not supported")
  expect_false(e$support)
  expect_gt(e$p, 0.05)
  expect_gt(e$expected_shift, e$min_shift)
  # leave-one-chromosome-out p of every 10 Mb null tile
  t = r$tiles[null_size == 10e6]
  p = vapply(seq_len(nrow(t)), function(i) (1 + sum(t$stat[t$chrom != t$chrom[i]] >= t$stat[i])) / (1 + sum(t$chrom != t$chrom[i])), 0)
  expect_gt(mean(p), 0.4); expect_lt(mean(p), 0.6)
  expect_lt(mean(p <= 0.05), 0.12)
  expect_lt(abs(mean(p <= 0.5) - 0.5), 0.12)
})

test_that("cdna_support: too few carrier UMIs or too small a null is no power, never not supported", {
  d = file.path(tempfile("cdna"), "c"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.5, seed = 3, vote_rate = 0.001)
  r = cdna_support(s$result, s$dir, s$cdna, min_umi = 50, min_null = 50, verbose = FALSE)
  expect_lt(r$events$n_umi, 50)
  expect_equal(r$events$outcome, "no power")
  expect_equal(r$events$reason, "too few carrier UMIs")
  r2 = cdna_support(s$result, s$dir, s$cdna, min_null = 500, verbose = FALSE)
  expect_equal(r2$events$outcome, "no power")
  expect_equal(r2$events$reason, "null too small")
  expect_true(is.na(r2$events$p))
})

test_that("cdna_support: an expected shift below the detectable shift is no power, not 'not supported'", {
  d = file.path(tempfile("cdna"), "c2"); on.exit(unlink(dirname(d), recursive = TRUE))
  # a weak DNA imbalance, sparse cDNA, no cDNA shift
  s = sim_cdna_case(d, f_event = 0.5, seed = 6, vote_rate = 0.002, f_dna_event = 0.55)
  r = cdna_support(s$result, s$dir, s$cdna, min_umi = 20, verbose = FALSE)
  e = r$events
  expect_gt(e$p, 0.05)
  expect_lt(e$expected_shift, e$min_shift)
  expect_equal(e$outcome, "no power")
  expect_equal(e$reason, "expected shift below the detectable shift")
  expect_false(e$support)
})

test_that("cdna_support: a tile class longer than every neutral stretch has no tiles (typed, empty)", {
  terr = data.table(chrom = c("chr1", "chr2"), start = c(0, 5e6), end = c(15e6, 12e6))
  t = cdna_tiles(terr, 20e6)
  expect_equal(nrow(t), 0L)
  expect_equal(names(t), c("chrom", "start", "end"))
  expect_equal(nrow(t[chrom != "chr1"]), 0L)
  expect_equal(nrow(cdna_tiles(terr, 5e6)), 4L)
})

test_that("cdna_support: refuses a mismatched SNP table and a normal-mode result", {
  d = file.path(tempfile("cdna"), "d"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, drop_snp = TRUE, vote_rate = 0.01)
  expect_error(cdna_support(s$result, s$dir, s$cdna, verbose = FALSE), "SNP tables")
  nm = s$result; nm$mode = "normal"
  expect_error(cdna_support(nm, s$dir, s$cdna, verbose = FALSE), "normal-mode")
})

test_that("cdna_support: results do not depend on the cell order; the h5ad fallback matches the votes", {
  d1 = file.path(tempfile("cdna"), "e1"); d2 = file.path(tempfile("cdna"), "e2")
  on.exit(unlink(c(dirname(d1), dirname(d2)), recursive = TRUE))
  s1 = sim_cdna_case(d1, f_event = 0.7, seed = 4)
  s2 = sim_cdna_case(d2, f_event = 0.7, seed = 4, shuffle = TRUE)
  for (oe in c(FALSE, TRUE)) {
    r1 = cdna_support(s1$result, s1$dir, s1$cdna, orient_exclude_carriers = oe, verbose = FALSE)
    r2 = cdna_support(s2$result, s2$dir, s2$cdna, orient_exclude_carriers = oe, verbose = FALSE)
    expect_equal(r1$events, r2$events)
    expect_equal(r1$null_rates, r2$null_rates)
    expect_equal(r1$tiles, r2$tiles)
  }
  # the cross-fitted orientation still sees the planted shift
  expect_equal(r1$events$outcome, "supported")
  # without the vote table the SNP-level counts of the h5ad are used (one SNP per unit here: the same numbers)
  unlink(file.path(dirname(s1$cdna), "cdna_votes.tsv.gz"))
  r3 = cdna_support(s1$result, s1$dir, s1$cdna, verbose = FALSE)
  r1 = cdna_support(s2$result, s2$dir, s2$cdna, verbose = FALSE)
  expect_equal(r3$events, r1$events)
  expect_true(any(grepl("SNP-level", r3$notes)))
})

test_that("cdna_support: a CN-LOH event is provisional", {
  d = file.path(tempfile("cdna"), "f"); on.exit(unlink(dirname(d), recursive = TRUE))
  s = sim_cdna_case(d, f_event = 0.8, seed = 5)
  s$result$segments[clone == "C1" & chrom == "chr13" & start == 0, `:=`(state = "2:0", label = "cnloh")]
  r = cdna_support(s$result, s$dir, s$cdna, verbose = FALSE)
  expect_true(r$events$provisional)
  expect_equal(r$events$outcome, "supported")
})

test_that("call_scn.R --cdna: needs tumour mode and an existing file, and fails before any work", {
  # the script loads the installed package: run it under R CMD check (or SCPHASEDCN_TEST_CLI=true after an install)
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  run = function(...) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                               c(system.file("scripts", "call_scn.R", package = "scphasedcn"), ...),
                                               stdout = TRUE, stderr = TRUE))
  d = tempfile("cdnacli"); on.exit(unlink(d, recursive = TRUE))
  write_sim_dataset(simulate_scn(n_cells = 12, seed = 1), d)
  out = file.path(d, "never")
  f = file.path(d, "alleles_cdna.h5ad"); writeLines("x", f)
  log = run("--dir", d, "--out", out, "--sex", "female", "--mode", "normal", "--cdna", f)
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--cdna needs tumour mode", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  log = run("--dir", d, "--out", out, "--sex", "female", "--mode", "tumour", "--cdna", file.path(d, "missing.h5ad"))
  expect_false(is.null(attr(log, "status")))
  expect_true(any(grepl("--cdna: no cDNA allele layer", log, fixed = TRUE)), info = paste(log, collapse = "\n"))
  expect_false(dir.exists(out))
})

test_that("call_scn.R --cdna: tumour mode end to end writes cdna_support.tsv and a NOTES line", {
  skip_if_not(testthat::is_checking() || isTRUE(as.logical(Sys.getenv("SCPHASEDCN_TEST_CLI", "FALSE"))))
  run = function(...) suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                               c(system.file("scripts", "call_scn.R", package = "scphasedcn"), ...),
                                               stdout = TRUE, stderr = TRUE))
  s = sim_tum2
  d = tempfile("cdnacli_tum"); on.exit(unlink(d, recursive = TRUE))
  invisible(capture.output(suppressMessages(write_sim_dataset(s, d))))
  cs = s$scn$bins[, .(len = max(end)), by = chrom]
  cen = file.path(d, "centromeres.tsv")
  fwrite(cs[, .(chrom, cstart = 1, cen_left = 0.4 * len, cen_right = 0.4 * len, cend = len)], cen, sep = "\t")
  # the DNA allele counts stand in for a cDNA layer (same SNP table; no vote table: the SNP-level fallback)
  cdir = file.path(d, "cdna"); dir.create(cdir)
  file.copy(file.path(d, "alleles_dna.h5ad"), file.path(cdir, "alleles_cdna.h5ad"))
  out = file.path(d, "out")
  log = run("--dir", d, "--out", out, "--sex", "male", "--mode", "tumour", "--centromeres", cen, "--cores", "1",
            "--seed=3", "--cdna", file.path(cdir, "alleles_cdna.h5ad"))
  expect_null(attr(log, "status"), info = paste(tail(log, 30), collapse = "\n"))
  expect_true(file.exists(file.path(out, "cdna_support.tsv")))
  expect_true(file.exists(file.path(out, "clone_segments.tsv")))
  notes = readLines(file.path(out, "NOTES.md"))
  expect_true(any(grepl("cDNA support (cdna_support.tsv)", notes, fixed = TRUE)), info = paste(notes, collapse = "\n"))
})
