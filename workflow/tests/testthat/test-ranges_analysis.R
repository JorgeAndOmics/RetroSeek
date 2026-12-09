# testthat coverage for workflow/scripts/ranges/*.R
#
# Focused on the per-hit `query_coverage` path introduced after the broken
# probe_lengths lookup was retired. Sources only the leaf modules so we
# don't drag in plyranges / GenomicRanges machinery the orchestrator needs.

suppressMessages({
  library(testthat)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
  library(dplyr)
  library(tibble)
})

.script_dir <- file.path("..", "..", "scripts", "ranges")
source(file.path(.script_dir, "granges_build.R"))


# Synthetic per-hit BLAST tibble - minimal columns build_blast_gr reads.
.fake_blast_df <- function(viruses, probes, align_len, qstart = 1L, qend = 100L) {
  n <- length(viruses)
  tibble::tibble(
    accession        = rep("chr1", n),
    hsp_sbjct_start  = seq.int(1L, by = 1000L, length.out = n),
    hsp_sbjct_end    = seq.int(1L, by = 1000L, length.out = n) + 99L,
    strand           = rep("+", n),
    label            = rep("Gammaretrovirus", n),
    virus            = viruses,
    hsp_bits         = rep(50, n),
    hsp_identity     = rep(40L, n),
    hsp_align_length = align_len,
    species          = rep("Test_species", n),
    probe            = probes,
    hsp_evalue       = rep(1e-10, n),
    hsp_query_start  = rep(qstart, n),
    hsp_query_end    = rep(qend, n)
  )
}


test_that(
  "build_blast_gr attaches per-hit query_coverage when probe_lengths provided",
  {
    blast_df <- .fake_blast_df(
      viruses   = c("ALV", "RSV"),
      probes    = c("POL", "POL"),
      align_len = c(100L, 200L)
    )
    probe_lengths <- c("ALV|POL" = 500L, "RSV|POL" = 1000L)
    gr <- build_blast_gr(blast_df, probe_lengths = probe_lengths)
    qcov <- S4Vectors::mcols(gr)$query_coverage

    expect_length(qcov, 2L)
    expect_equal(qcov[1], 100 / 500)   # 0.2
    expect_equal(qcov[2], 200 / 1000)  # 0.2
  }
)


test_that(
  "query_coverage is clamped to [0, 1] when align_length exceeds probe length",
  {
    blast_df <- .fake_blast_df(
      viruses   = c("ALV"),
      probes    = c("POL"),
      align_len = c(5000L)            # absurdly large vs probe
    )
    probe_lengths <- c("ALV|POL" = 500L)
    gr <- build_blast_gr(blast_df, probe_lengths = probe_lengths)
    expect_equal(S4Vectors::mcols(gr)$query_coverage, 1)
  }
)


test_that("query_coverage is NA for (virus, probe) keys missing from probe_lengths", {
  blast_df <- .fake_blast_df(
    viruses   = c("ALV", "UnknownVirus"),
    probes    = c("POL", "POL"),
    align_len = c(100L, 100L)
  )
  probe_lengths <- c("ALV|POL" = 500L)   # UnknownVirus|POL absent
  gr <- build_blast_gr(blast_df, probe_lengths = probe_lengths)
  qcov <- S4Vectors::mcols(gr)$query_coverage
  expect_equal(qcov[1], 0.2)
  expect_true(is.na(qcov[2]))
})


test_that("build_blast_gr returns NA query_coverage when probe_lengths is NULL", {
  blast_df <- .fake_blast_df(
    viruses = c("ALV"), probes = c("POL"), align_len = c(100L)
  )
  gr <- build_blast_gr(blast_df, probe_lengths = NULL)
  expect_true(all(is.na(S4Vectors::mcols(gr)$query_coverage)))
})


test_that("query_coverage matches the (virus, probe) key on heterogeneous input", {
  # Cross-check the join by mixing several (virus, probe) combos and probe
  # lengths and confirming each hit picks up its own normaliser.
  blast_df <- .fake_blast_df(
    viruses   = c("ALV", "ALV", "RSV", "MMTV"),
    probes    = c("POL", "GAG", "ENV", "PR160"),
    align_len = c(50L,  75L,   60L,   90L)
  )
  probe_lengths <- c(
    "ALV|POL"   = 500L,
    "ALV|GAG"   = 300L,
    "RSV|ENV"   = 400L,
    "MMTV|PR160" = 900L
  )
  gr <- build_blast_gr(blast_df, probe_lengths = probe_lengths)
  qcov <- S4Vectors::mcols(gr)$query_coverage
  expect_equal(qcov, c(50 / 500, 75 / 300, 60 / 400, 90 / 900))
})


# ---------------------------------------------------------------------------
# annotate_ltr_flanked_hits KEEPS every candidate (nothing discarded) and labels
# each with `Parent`, the greatest-overlap element: the anchor the taxonomic
# classifier groups a locus's per-gene hits by.
#
# It no longer emits a domain label. Domain evidence is classified once, in the
# scan, at LOCUS grain, and lives in the catalog (ADR-016). An element-grain
# `domain_tier` beside it meant one column name with two different answers.
# ---------------------------------------------------------------------------
source(file.path(.script_dir, "validation.R"))

.parent_fixture <- function() {
  retros <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(100, 1000, 2000), c(500, 1500, 2500)),
    strand = "+", ID = c("retroA", "retroB", "retroC")
  )
  candidates <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(150, 350, 1100, 2100), c(300, 450, 1200, 2200)),
    strand = "+", probe = c("POL", "GAG", "POL", "ENV")
  )
  list(retros = retros, candidates = candidates)
}

test_that(
  "annotate_ltr_flanked_hits keeps all candidates and attaches greatest-overlap Parent",
  {
    f <- .parent_fixture()
    out <- annotate_ltr_flanked_hits(f$candidates, f$retros)
    expect_equal(length(out), length(f$candidates))   # nothing discarded
    expect_equal(as.character(S4Vectors::mcols(out)$Parent),
                 c("retroA", "retroA", "retroB", "retroC"))
  }
)

test_that("annotate_ltr_flanked_hits emits no domain label", {
  # The catalog owns domain_tier now; a second one here would be a trap.
  f <- .parent_fixture()
  out <- annotate_ltr_flanked_hits(f$candidates, f$retros)
  expect_false("domain_tier" %in% names(S4Vectors::mcols(out)))
  expect_false("domain_hit_class" %in% names(S4Vectors::mcols(out)))
})

test_that("annotate_ltr_flanked_hits gives NA parents when there are no elements", {
  # The stage itself never passes candidates without elements (find_candidate_hits
  # returns none then), but a direct caller got "0 elements in value to replace".
  # With no element, no candidate has a parent.
  f <- .parent_fixture()
  out <- annotate_ltr_flanked_hits(f$candidates, f$retros[FALSE])
  expect_equal(length(out), length(f$candidates))
  expect_true(all(is.na(S4Vectors::mcols(out)$Parent)))
  expect_type(S4Vectors::mcols(out)$Parent, "character")
})

test_that("annotate_ltr_flanked_hits on empty input returns a typed-empty GRanges", {
  f <- .parent_fixture()
  out <- annotate_ltr_flanked_hits(f$candidates[FALSE], f$retros)
  expect_equal(length(out), 0L)
  expect_true("Parent" %in% names(S4Vectors::mcols(out)))
})


# ---------------------------------------------------------------------------
# find_orphan_hits is the exact strand-aware complement of
# find_candidate_hits: the reduced BLAST hits overlapping NO retrotransposon.
# These are the non-LTR-associated hits recovered into the orphan tier.
# ---------------------------------------------------------------------------
test_that("find_orphan_hits returns hits overlapping no retrotransposon", {
  retros <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(100, 500), strand = "+", ID = "retroA"
  )
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(150, 1000), c(300, 1100)), strand = "+",
    probe = c("POL", "ENV")
  )
  # hit 1 overlaps retroA (LTR-flanked); hit 2 is far away (orphan)
  un <- find_orphan_hits(hits, retros)
  expect_equal(length(un), 1L)
  expect_equal(IRanges::start(un), 1000L)
  # complement invariant: candidate + orphan partition the input exactly
  cand <- find_candidate_hits(hits, retros)
  expect_equal(length(cand) + length(un), length(hits))
})

test_that("find_orphan_hits keeps everything when there are no retrotransposons", {
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(1, 1000), c(99, 1100)), strand = "+",
    probe = c("POL", "GAG")
  )
  retros <- GenomicRanges::GRanges()
  expect_equal(length(find_orphan_hits(hits, retros)), 2L)
})

test_that("find_orphan_hits is strand-aware (opposite-strand retro does not anchor)", {
  retros <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(100, 500), strand = "-", ID = "retroA"
  )
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(150, 300), strand = "+", probe = "POL"
  )
  # + hit vs - retro: no strand-aware overlap -> the hit is orphan
  expect_equal(length(find_orphan_hits(hits, retros)), 1L)
})

test_that("find_orphan_hits on empty input returns empty", {
  retros <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(100, 500), strand = "+", ID = "retroA"
  )
  expect_equal(length(find_orphan_hits(GenomicRanges::GRanges(), retros)), 0L)
})


# ---------------------------------------------------------------------------
# cluster_orphan_hits merges ONLY physically-overlapping orphan hits (ADR-010):
# co-location is evidence; gap-separated hits stay separate. Clusters wider than
# the per-genome max provirus length are FLAGGED `oversized`, not dropped.
# ---------------------------------------------------------------------------
test_that("cluster_orphan_hits merges overlapping hits but NOT gap-separated ones", {
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(100, 150, 5000), c(200, 300, 5100)),
    strand = "+", probe = c("POL", "GAG", "ENV")
  )
  # hits 1 [100-200] and 2 [150-300] OVERLAP -> one cluster; hit 3 [5000-5100]
  # is gap-separated -> its own cluster (a proximity window would have merged it).
  out <- cluster_orphan_hits(hits, max_provirus_len = 100000L)
  parents <- as.character(S4Vectors::mcols(out)$Parent)
  expect_equal(parents[1], parents[2])
  expect_false(parents[1] == parents[3])
  expect_equal(length(unique(parents)), 2L)
  expect_true(all(as.character(S4Vectors::mcols(out)$oversized) == "False"))
})

test_that("cluster_orphan_hits does NOT merge adjacent-but-non-overlapping hits", {
  # 300 bp gap between the two - a proximity window merged these; overlap does not.
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(100, 500), c(200, 600)), strand = "+",
    probe = c("POL", "GAG")
  )
  expect_equal(length(unique(cluster_orphan_hits(hits, 100000L)$Parent)), 2L)
})

test_that("cluster_orphan_hits flags clusters wider than the max-provirus cap", {
  # two overlapping hits spanning [100-5100] (~5001 bp).
  hits <- GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(100, 150), c(5000, 5100)), strand = "+",
    probe = c("POL", "GAG")
  )
  over  <- cluster_orphan_hits(hits, max_provirus_len = 1000L)     # span above the cap
  under <- cluster_orphan_hits(hits, max_provirus_len = 100000L)   # span below the cap
  expect_true(all(as.character(S4Vectors::mcols(over)$oversized)  == "True"))
  expect_true(all(as.character(S4Vectors::mcols(under)$oversized) == "False"))
})

test_that("cluster_orphan_hits on empty input returns a typed-empty GRanges", {
  out <- cluster_orphan_hits(GenomicRanges::GRanges(), 1000L)
  expect_equal(length(out), 0L)
  expect_true(all(c("Parent", "oversized") %in% names(S4Vectors::mcols(out))))
})


# ---------------------------------------------------------------------------
# chain_orphan_clusters joins neighbouring overlap clusters into one provirus
# (ADR-027): same strand, gap <= max_gap, no LTR element in the gap, and the
# chain no wider than the per-genome cap. `n_segments` counts joined clusters.
# ---------------------------------------------------------------------------
.no_elements <- GenomicRanges::GRanges()

# Orphan hits on one sequence, clustered as the stage does before chaining.
.clustered <- function(starts, ends, strands, seqnames = "chr1") {
  hits <- GenomicRanges::GRanges(
    seqnames, IRanges::IRanges(starts, ends), strand = strands,
    probe = rep("POL", length(starts))
  )
  cluster_orphan_hits(hits, max_provirus_len = 100000L)
}

.parents  <- function(gr) as.character(S4Vectors::mcols(gr)$Parent)
.segments <- function(gr) S4Vectors::mcols(gr)$n_segments

# chain_orphan_clusters with the test defaults: 3 kb gap, 20 kb cap, no elements.
.chain <- function(hits, gap = 3000, cap = 20000, elements = .no_elements) {
  chain_orphan_clusters(hits, elements, max_gap = gap, max_provirus_len = cap)
}

test_that("chain_orphan_clusters rejoins the Molossus Delta provirus (108 bp apart)", {
  # L267 (ENV) and L1106 (GAG, POL): minus strand, 108 bases between them.
  hits <- .clustered(c(8675059, 8676523), c(8676414, 8680705), c("-", "-"),
                     seqnames = "CM138274.1")
  out <- .chain(hits)
  expect_equal(unique(.parents(out)), "orphan_CM138274.1_8675059")
  expect_equal(.segments(out), c(2L, 2L))
})

test_that("chain_orphan_clusters joins at a gap of max_gap, not max_gap + 1", {
  # Gap = bases between: a piece ending at 100 and one starting at 401 have 300.
  join  <- .clustered(c(1, 401), c(100, 500), c("+", "+"))
  apart <- .clustered(c(1, 402), c(100, 500), c("+", "+"))
  expect_length(unique(.parents(.chain(join, gap = 300))), 1L)
  expect_length(unique(.parents(.chain(apart, gap = 300))), 2L)
})

test_that("chain_orphan_clusters keeps opposite strands and other sequences apart", {
  strands <- .clustered(c(1, 200), c(100, 300), c("+", "-"))
  expect_length(unique(.parents(.chain(strands))), 2L)
  seqs <- .clustered(c(1, 200), c(100, 300), c("+", "+"),
                     seqnames = c("chr1", "chr2"))
  expect_length(unique(.parents(.chain(seqs))), 2L)
})

test_that("chain_orphan_clusters never bridges an LTR element", {
  hits <- .clustered(c(1, 2001), c(100, 2100), c("+", "+"))
  element <- GenomicRanges::GRanges("chr1", IRanges::IRanges(500, 1500), strand = "-")
  out <- .chain(hits, elements = element)
  expect_length(unique(.parents(out)), 2L)
  expect_equal(.segments(out), c(1L, 1L))
})

test_that("chain_orphan_clusters starts a new chain when the cap is reached", {
  # Three pieces 100 bp apart; the first two span 1-2100 (2100 bp), adding the
  # third would span 3200 bp, over a 2500 bp cap.
  hits <- .clustered(c(1, 1101, 2201), c(1000, 2100, 3200), c("+", "+", "+"))
  out <- .chain(hits, cap = 2500)
  expect_equal(.parents(out), c("orphan_chr1_1", "orphan_chr1_1", "orphan_chr1_2201"))
  expect_equal(.segments(out), c(2L, 2L, 1L))
})

test_that("chain_orphan_clusters does not skip an opposite-strand cluster in between", {
  # Joining the outer + pieces would make the chain overlap the - locus, and the
  # catalog must stay non-overlapping.
  hits <- .clustered(c(1, 1100, 1300), c(1000, 1150, 4000), c("+", "-", "+"))
  expect_length(unique(.parents(.chain(hits))), 3L)
})

test_that("chain_orphan_clusters never chains a cluster whose strands tie", {
  # Cluster 1 holds one + and one - hit (overlapping): no strand to follow.
  hits <- .clustered(c(1, 50, 300), c(100, 150, 400), c("+", "-", "+"))
  out <- .chain(hits)
  expect_length(unique(.parents(out)), 2L)
  expect_equal(.segments(out), c(1L, 1L, 1L))
})

test_that("chain_orphan_clusters follows the majority strand of a cluster", {
  # Cluster 1 holds two + hits and one - hit: it is a + cluster and chains.
  hits <- .clustered(c(1, 20, 40, 300), c(100, 120, 140, 400), c("+", "+", "-", "+"))
  out <- .chain(hits)
  expect_length(unique(.parents(out)), 1L)
  expect_equal(unique(.segments(out)), 2L)
})

test_that("chain_orphan_clusters with max_gap 0 keeps overlap clusters (ADR-010)", {
  hits <- .clustered(c(1, 50, 200, 5000), c(100, 150, 300, 5100), c("+", "+", "+", "+"))
  out <- .chain(hits, gap = 0)
  expect_equal(.parents(out), .parents(hits))
  expect_equal(.segments(out), c(1L, 1L, 1L, 1L))
})

test_that("chain_orphan_clusters keeps the hits, their order and oversized", {
  hits <- .clustered(c(300, 1), c(400, 100), c("+", "+"))
  out <- .chain(hits)
  expect_equal(IRanges::start(out), IRanges::start(hits))
  expect_equal(S4Vectors::mcols(out)$oversized, S4Vectors::mcols(hits)$oversized)
  expect_equal(unique(.parents(out)), "orphan_chr1_1")
})

test_that("chain_orphan_clusters on empty input returns a typed-empty GRanges", {
  empty <- cluster_orphan_hits(GenomicRanges::GRanges(), 1000L)
  out <- .chain(empty)
  expect_equal(length(out), 0L)
  columns <- names(S4Vectors::mcols(out))
  expect_true(all(c("Parent", "oversized", "n_segments") %in% columns))
})


# ---------------------------------------------------------------------------
# read_pipeline_options resilience guard (io.R)
#
# A config truncated / mis-encoded so `parameters$probe_min_length` (or
# main_probes) is lost must STOP loudly rather than silently collapse the
# Phase-2 filter mask to length 0 and drop every hit. Regression guard for the
# "0 of N kept for every genome" incident (invalid em-dash byte truncated the
# server config mid-parse, above probe_min_length).
# ---------------------------------------------------------------------------
source(file.path(.script_dir, "io.R"))

.min_valid_config <- function() {
  list(parameters = list(
    probe_min_length = list(POL = 400L, GAG = 200L),
    main_probes      = c("POL", "GAG")
  ))
}

test_that(
  "read_pipeline_options accepts a config with probe_min_length + main_probes",
  {
    opts <- read_pipeline_options(.min_valid_config())
    expect_equal(unname(opts$probe_min_length[["POL"]]), 400L)
    expect_equal(opts$main_probes, c("POL", "GAG"))
  }
)

test_that(
  "read_pipeline_options STOPS when probe_min_length is missing (truncated config)",
  {
    cfg <- .min_valid_config()
    cfg$parameters$probe_min_length <- NULL          # emulate truncation above this key
    expect_error(read_pipeline_options(cfg), "truncated or mis-encoded")
  }
)

test_that("read_pipeline_options reads orphan_chain_gap, 3000 when absent (ADR-027)", {
  expect_equal(read_pipeline_options(.min_valid_config())$orphan_chain_gap, 3000)
  cfg <- .min_valid_config()
  cfg$parameters$orphan_chain_gap <- 0L
  expect_equal(read_pipeline_options(cfg)$orphan_chain_gap, 0)
})

test_that("read_pipeline_options STOPS when main_probes is missing", {
  cfg <- .min_valid_config()
  cfg$parameters$main_probes <- NULL
  expect_error(read_pipeline_options(cfg), "truncated or mis-encoded")
})


test_that(
  "share_seqlevels gives both objects every sequence name, keeping their order",
  {
    # Hits and LTR elements sit on different scaffolds. Comparing two GRanges with
    # different sequence levels warns every time (36 noise warnings per model-5
    # run); sharing the levels removes the cause. Each object keeps its own level
    # order first, because GRanges sort by it and output row order must not move.
    hits <- GenomicRanges::GRanges(c("chr2", "chr1"),
                                   IRanges::IRanges(c(1, 1), width = 10))
    elements <- GenomicRanges::GRanges(c("scaf9", "chr1"),
                                       IRanges::IRanges(c(5, 5), width = 10))
    shared <- share_seqlevels(hits, elements)

    expect_setequal(GenomeInfoDb::seqlevels(shared$a), c("chr1", "chr2", "scaf9"))
    expect_setequal(GenomeInfoDb::seqlevels(shared$b), c("chr1", "chr2", "scaf9"))
    expect_equal(GenomeInfoDb::seqlevels(shared$a)[1:2], GenomeInfoDb::seqlevels(hits))
    expect_equal(GenomeInfoDb::seqlevels(shared$b)[1:2],
                 GenomeInfoDb::seqlevels(elements))
    expect_silent(GenomicRanges::findOverlaps(shared$a, shared$b))
    expect_equal(as.character(GenomicRanges::seqnames(shared$a)), c("chr2", "chr1"))
  }
)


# ---------------------------------------------------------------------------
# remove_ltr_elements: the Dfam filter (ADR-026) takes elements whose arms are
# LINE/SINE/DNA out of the LTRdigest data, so their ERV hits become orphans.
# Everything that belongs to an element goes with it: its arms, its protein
# matches, and the repeat_region container with that container's TSDs. The
# fixture is a real GFF3 import, so `Parent` has its true list type.
# ---------------------------------------------------------------------------
# One GFF3 row: sequence chr1, source LTRharvest, the given type, span, strand and
# attributes. Built by a helper so the fixtures stay readable.
.gff_row <- function(type, start, end, strand, attributes) {
  paste("chr1", "LTRharvest", type, start, end, ".", strand, ".", attributes,
        sep = "\t")
}

.import_gff3 <- function(rows) {
  path <- tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3", rows), path)
  rtracklayer::import(path, format = "gff3")
}

.ltrdigest_fixture <- function() {
  rows <- c(
    .gff_row("repeat_region", 96, 905, "+", "ID=repeat_region1"),
    .gff_row("target_site_duplication", 96, 100, "+", "Parent=repeat_region1"),
    .gff_row("LTR_retrotransposon", 101, 900, "+",
             "ID=LTR_retrotransposon1;Parent=repeat_region1"),
    .gff_row("long_terminal_repeat", 101, 200, "+", "Parent=LTR_retrotransposon1"),
    .gff_row("long_terminal_repeat", 801, 900, "+", "Parent=LTR_retrotransposon1"),
    .gff_row("protein_match", 300, 500, "+",
             "Parent=LTR_retrotransposon1;name=RVT_1"),
    .gff_row("repeat_region", 2996, 3905, "-", "ID=repeat_region2"),
    .gff_row("target_site_duplication", 2996, 3000, "-", "Parent=repeat_region2"),
    .gff_row("LTR_retrotransposon", 3001, 3900, "-",
             "ID=LTR_retrotransposon2;Parent=repeat_region2"),
    .gff_row("long_terminal_repeat", 3001, 3100, "-", "Parent=LTR_retrotransposon2"),
    .gff_row("long_terminal_repeat", 3801, 3900, "-", "Parent=LTR_retrotransposon2"),
    .gff_row("protein_match", 3300, 3500, "-",
             "Parent=LTR_retrotransposon2;name=RVT_1")
  )
  .import_gff3(rows)
}

test_that("remove_ltr_elements removes the element and everything that belongs to it", {
  skip_if_not_installed("rtracklayer")
  ltr <- .ltrdigest_fixture()
  out <- remove_ltr_elements(ltr, "LTR_retrotransposon1")
  expect_equal(length(ltr), 12L)
  expect_equal(length(out), 6L)
  expect_equal(sum(out$type == "LTR_retrotransposon"), 1L)
  expect_equal(as.character(out$ID[out$type == "LTR_retrotransposon"]),
               "LTR_retrotransposon2")
  # Nothing of the dropped element is left: no arm, no domain, no container, no TSD.
  parents <- vapply(as.list(out$Parent), function(p) if (length(p)) p[[1]] else "",
                    character(1))
  expect_false(any(parents %in% c("LTR_retrotransposon1", "repeat_region1")))
  expect_false("repeat_region1" %in% as.character(out$ID))
})

test_that("remove_ltr_elements with no ids returns the data unchanged", {
  skip_if_not_installed("rtracklayer")
  ltr <- .ltrdigest_fixture()
  expect_equal(length(remove_ltr_elements(ltr, character(0))), length(ltr))
})

test_that("remove_ltr_elements ignores ids that are not in the data", {
  skip_if_not_installed("rtracklayer")
  ltr <- .ltrdigest_fixture()
  expect_equal(length(remove_ltr_elements(ltr, "LTR_retrotransposon99")), length(ltr))
})

test_that("remove_ltr_elements can remove every element", {
  skip_if_not_installed("rtracklayer")
  ltr <- .ltrdigest_fixture()
  out <- remove_ltr_elements(ltr, c("LTR_retrotransposon1", "LTR_retrotransposon2"))
  expect_equal(length(out), 0L)
})

test_that("remove_ltr_elements keeps a container that still holds another element", {
  skip_if_not_installed("rtracklayer")
  # Two elements in ONE repeat_region: dropping one must not orphan the other.
  ltr <- .import_gff3(c(
    .gff_row("repeat_region", 96, 1905, "+", "ID=repeat_region1"),
    .gff_row("LTR_retrotransposon", 101, 900, "+",
             "ID=LTR_retrotransposon1;Parent=repeat_region1"),
    .gff_row("LTR_retrotransposon", 1001, 1900, "+",
             "ID=LTR_retrotransposon2;Parent=repeat_region1")
  ))
  out <- remove_ltr_elements(ltr, "LTR_retrotransposon1")
  expect_true("repeat_region1" %in% as.character(out$ID))
  expect_equal(sum(out$type == "LTR_retrotransposon"), 1L)
})
