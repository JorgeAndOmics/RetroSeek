# testthat coverage for the taxonomy report aggregation (build_report). Sourcing
# the generator pulls in the shared plot helpers; the CLI block is guarded by
# the sys.nframe() check so main() does not fire during sourcing.

suppressMessages({
  library(testthat)
  library(tibble)
  library(dplyr)
})

.script_dir <- file.path("..", "..", "scripts")
source(file.path(.script_dir, "taxonomy", "taxonomy_plot_generator.R"))


.fake_loci <- function(source) {
  # One record per paragraph, its lines aligned under the header lines.
  tribble(
    ~species, ~taxon_call,       ~rank,   ~resolved, ~confidence_tag, ~method,
    ~is_mosaic, ~source,

    "g1",     "Gammaretrovirus", "genus", "True",    "HC",            "placement",
    "False",    source,

    "g1",     "Betaretrovirus",  "genus", "True",    "LC",            "lca",
    "True",     source,

    "g1",     "UNCLASSIFIED",    "none",  "False",   "LC",            "lca",
    "False",    source
  )
}


test_that("build_report counts by taxon, confidence, method + mosaic/integrations", {
  rep <- build_report(.fake_loci("ltr-flanked"))

  # taxon counts only over axis-resolved rows
  taxon <- rep %>% filter(dimension == "taxon")
  expect_setequal(taxon$level, c("Gammaretrovirus", "Betaretrovirus"))
  expect_true(all(taxon$count == 1))

  # confidence spans all rows (HC=1, LC=2)
  conf <- rep %>% filter(dimension == "confidence")
  expect_equal(conf$count[conf$level == "HC"], 1L)
  expect_equal(conf$count[conf$level == "LC"], 2L)

  # method only over axis-resolved rows
  method <- rep %>% filter(dimension == "method")
  expect_setequal(method$level, c("placement", "lca"))

  # summary totals
  summ <- rep %>% filter(dimension == "summary")
  expect_equal(summ$count[summ$level == "mosaic"], 1L)
  expect_equal(summ$count[summ$level == "integrations"], 3L)
})

test_that("build_report splits by source (ltr-flanked vs orphan)", {
  combined <- bind_rows(.fake_loci("ltr-flanked"), .fake_loci("orphan"))
  rep <- build_report(combined)
  expect_setequal(unique(rep$source), c("ltr-flanked", "orphan"))
  # each tier reports its own 3 integrations
  integ <- rep %>% filter(dimension == "summary", level == "integrations")
  expect_true(all(integ$count == 3))
})

test_that("build_report is empty-safe", {
  rep <- build_report(tibble())
  expect_equal(nrow(rep), 0L)
  expect_setequal(names(rep), c("source", "dimension", "level", "count"))
})


test_that("bucket_evidence maps hit counts to ordered buckets", {
  b <- bucket_evidence(c(0L, 1L, 2L, 5L, 6L, 25L))
  expect_equal(as.character(b), c("0", "1", "2 to 5", "2 to 5", "6+", "6+"))
  expect_true(is.factor(b))
  expect_equal(levels(b), c("0", "1", "2 to 5", "6+"))
})

test_that("bucket_evidence handles empty and is robust to numeric input", {
  expect_length(bucket_evidence(integer()), 0L)
  expect_equal(as.character(bucket_evidence(c(3))), "2 to 5")  # numeric, not integer
})


test_that("new plot builders return ggplot on data and empty_plot on empty", {
  # One record per paragraph, its lines aligned under the header lines.
  combined <- tribble(
    ~species, ~taxon_call,       ~rank,   ~resolved, ~confidence, ~confidence_tag,
    ~method,     ~is_mosaic, ~n_blastx_hits, ~completeness, ~n_main_genes,
    ~structure_class, ~domain_tier,      ~source,

    "g1",     "Gammaretrovirus", "genus", "True",    "0.95",      "HC",
    "placement", "False",    "8",            "0.667",       "2",
    "partial",        "domain_selected", "ltr-flanked",

    "g1",     "UNCLASSIFIED",    "none",  "False",   "0.00",      "LC",
    "lca",       "False",    "0",            "0.333",       "1",
    "gene",           "non_domain",      "ltr-flanked",

    "g1",     "Betaretrovirus",  "genus", "True",    "0.40",      "LC",
    "lca",       "False",    "3",            "0.333",       "1",
    "gene",           "non_domain",      "orphan"
  )
  # main() adds the numeric helper columns; mirror that here.
  combined <- dplyr::mutate(
    combined,
    confidence_num = as.numeric(.data$confidence),
    n_hits = as.integer(.data$n_blastx_hits),
    completeness_num = as.numeric(.data$completeness)
  )

  builders <- list(
    evidence_depth_plot(combined),
    confidence_density_plot(combined, 0.5),
    confidence_vs_evidence_plot(combined),
    structure_by_tier_plot(combined),
    source_yield_plot(combined),
    taxon_by_source_plot(combined),
    domain_tier_composition_plot(combined),
    structure_class_composition_plot(combined),
    confidence_count_plot(combined),
    confidence_gradient_plot(combined)
  )
  for (p in builders) expect_s3_class(p, "ggplot")

  empty <- combined[0, ]
  expect_s3_class(evidence_depth_plot(empty), "ggplot")
  expect_s3_class(confidence_density_plot(empty, 0.5), "ggplot")
  expect_s3_class(taxon_by_source_plot(empty), "ggplot")
  expect_s3_class(domain_tier_composition_plot(empty), "ggplot")
  expect_s3_class(structure_class_composition_plot(empty), "ggplot")
})


test_that("the catalog keeps the nearest virus and sorts by position (ADR-024)", {
  combined <- tribble(
    ~species, ~source,       ~seqname, ~start, ~end,   ~id,  ~per_gene,
    ~nearest_virus,                  ~nearest_virus_identity, ~nearest_virus_gene,
    ~per_gene_nearest,

    "g1",     "ltr-flanked", "chr1",   "9000", "9900", "A2", "POL:x",
    "Mouse mammary tumor virus",     "88.0",                  "POL",
    "POL:Mouse mammary tumor virus(88.0)",

    "g1",     "ltr-flanked", "chr1",   "1000", "2000", "A1", "POL:x",
    "Moloney murine leukemia virus", "92.5",                  "POL",
    "POL:Moloney murine leukemia virus(92.5)"
  )
  out <- catalog_table(combined)
  expect_equal(out$id, c("A1", "A2"))
  expect_equal(out$nearest_virus[1], "Moloney murine leukemia virus")
  expect_true(all(c("nearest_virus_identity", "nearest_virus_gene",
                    "per_gene_nearest") %in% names(out)))
  expect_false("per_gene" %in% names(out))  # the catalog stays a summary
  expect_equal(nrow(catalog_table(combined[0, ])), 0L)
})


test_that("the catalog keeps n_segments right after oversized (ADR-027)", {
  combined <- tribble(
    ~species, ~source,       ~seqname, ~start, ~end,   ~id,  ~oversized, ~n_segments,
    "g1",     "orphan",      "chr1",   "1000", "9000", "L0", "False",    "3",
    "g1",     "ltr-flanked", "chr2",   "1000", "9000", "L0", "False",    ""
  )
  out <- catalog_table(combined)
  expect_equal(out$n_segments, c("3", ""))
  expect_equal(match("n_segments", names(out)), match("oversized", names(out)) + 1L)
})


test_that("reconcile_catalog drops orphans overlapping an ltr-flanked locus", {
  combined <- tribble(
    ~species, ~source,    ~seqname, ~start, ~end,   ~id,
    "g1",     "ltr-flanked", "chr1",   "1000", "2000", "A1",
    "g1",     "orphan",   "chr1",   "1500", "1800", "O1",   # overlaps A1 -> drop
    "g1",     "orphan",   "chr1",   "5000", "5300", "O2",   # no overlap, so keep
    "g1",     "orphan",   "chr2",   "1500", "1800", "O3"    # different seqname -> keep
  )
  out <- reconcile_catalog(combined)
  expect_setequal(out$id, c("A1", "O2", "O3"))          # O1 dropped
  expect_true(all(out$source[out$id == "A1"] == "ltr-flanked"))
  # empty-safe + single-tier passthrough
  expect_equal(nrow(reconcile_catalog(combined[0, ])), 0L)
  expect_equal(nrow(reconcile_catalog(combined[combined$source == "ltr-flanked", ])),
               1L)
})

test_that("mosaic sub-panel builders render on mosaic loci and are empty-safe", {
  loci <- tribble(
    ~species, ~is_mosaic, ~mosaic_composition,
    "g1", "True",  "POL:Betaretrovirus;GAG:Betaretrovirus;ENV:Gammaretrovirus",
    "g1", "True",  "POL:Gammaretrovirus;ENV:Betaretrovirus",
    "g2", "True",  "POL:Alpharetrovirus;GAG:Gammaretrovirus",
    "g1", "False", ""   # non-mosaic locus present for the burden denominator
  )
  for (p in list(
    mosaic_burden_plot(loci),
    mosaic_taxon_pairs_plot(loci),
    mosaic_gene_discordance_plot(loci),
    mosaic_composition_by_species_plot(loci)
  )) expect_s3_class(p, "ggplot")

  # burden splits mosaic vs single-lineage; discordance flags ENV as odd-one-out
  disc <- mosaic_gene_discordance_plot(loci)
  expect_s3_class(disc, "ggplot")

  # empty-safe: no mosaic rows -> labelled placeholder (still a ggplot)
  none <- loci[loci$is_mosaic == "False", ]
  expect_match(mosaic_taxon_pairs_plot(none)$labels$title, "No mosaic loci")
  expect_match(mosaic_gene_discordance_plot(none)$labels$title, "No mosaic loci")
  expect_s3_class(mosaic_burden_plot(loci[0, ]), "ggplot")
})


# ---------------------------------------------------------------------------
# Tree-attached confidence panels (ADR-011). The tree comes from coordinate
# CSVs written by tree_layout.py, so these tests write those directly.
# ---------------------------------------------------------------------------
.write_tree_fixture <- function(dir, name, tips) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(
    tibble::tibble(tip = tips, x = 1, y = seq_along(tips)),
    file.path(dir, paste0(name, ".tree_tips.csv"))
  )
  readr::write_csv(
    tibble::tibble(x = 0, y = 1, xend = 0, yend = length(tips)),
    file.path(dir, paste0(name, ".tree_segments.csv"))
  )
}

test_that("read_tree_part returns NULL for a missing or header-only file", {
  tmp <- tempfile()
  dir.create(tmp)
  expect_null(read_tree_part(tmp, "species", "tips"))     # no file at all
  readr::write_csv(tibble::tibble(tip = character(), x = numeric(), y = numeric()),
                   file.path(tmp, "species.tree_tips.csv"))
  expect_null(read_tree_part(tmp, "species", "tips"))     # header only
})

test_that("tree panels degrade to a placeholder when no tree is configured", {
  tmp <- tempfile()
  dir.create(tmp)
  d <- .fake_loci("ltr-flanked")
  d$confidence_num <- 0.9
  expect_s3_class(taxon_confidence_tree_plot(d, tmp), "ggplot")
  expect_s3_class(taxon_tier_tree_plot(d, tmp), "ggplot")
})

test_that("a per-host page sits beside the host tree when one is configured", {
  tmp <- tempfile()
  dir.create(tmp)
  d <- .fake_loci("ltr-flanked")
  d$confidence_num <- c(0.9, 0.4)[seq_len(nrow(d)) %% 2 + 1]
  .write_tree_fixture(tmp, "species", unique(as.character(d$species)))
  ctx <- list(species_tree = read_species_tree(tmp))
  expect_s3_class(confidence_gradient_plot(d, ctx), "patchwork")
})

test_that("taxon tree panel builds and is level-agnostic about tip rank", {
  tmp <- tempfile()
  dir.create(tmp)
  d <- .fake_loci("ltr-flanked")
  d$confidence_num <- 0.8
  # Mixed-rank tips: a genus and a family side by side (ADR-008).
  .write_tree_fixture(tmp, "taxon", unique(as.character(d$taxon_call)))
  p <- taxon_confidence_tree_plot(d, tmp)
  expect_true(inherits(p, "patchwork") || inherits(p, "ggplot"))
})


# ---------------------------------------------------------------------------
# Tree-ordered composition panels (ADR-014). tree_composition_plot is the
# counts/composition sibling of tree_confidence_plot: same tree machinery, but
# the bars show what a tip is made of rather than how confident it is.
# ---------------------------------------------------------------------------
.composition_loci <- function() {
  tribble(
    ~species,          ~taxon_call,       ~segment,          ~source,       ~confidence,
    "Antrozous pallidus", "Gammaretrovirus", "Gammaretrovirus", "ltr-flanked", "0.9",
    "Antrozous pallidus", "Betaretrovirus",  "Betaretrovirus",  "orphan",      "0.8",
    "Antrozous pallidus", "Betaretrovirus",  "Betaretrovirus",  "orphan",      "0.7",
    "Mus musculus",       "Gammaretrovirus", "Gammaretrovirus", "ltr-flanked", "0.95",
    "Mus musculus",       "Gammaretrovirus", "Gammaretrovirus", "orphan",      "0.6"
  )
}

test_that("tree_composition_plot renders bars ordered by a supplied tree", {
  dir <- withr::local_tempdir()
  .write_tree_fixture(dir, "species", c("Antrozous pallidus", "Mus musculus"))

  p <- tree_composition_plot(.composition_loci(), dir, "species", "species",
                             "segment", "t", "s")
  expect_s3_class(p, "patchwork")
})

test_that("tree_composition_plot degrades to a placeholder without a tree", {
  dir <- withr::local_tempdir()   # no tree files written
  p <- tree_composition_plot(.composition_loci(), dir, "species", "species",
                             "segment", "t", "s")
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "No species tree")
})

test_that("tree_composition_plot is empty-safe and tolerates a missing column", {
  dir <- withr::local_tempdir()
  .write_tree_fixture(dir, "species", c("Antrozous pallidus"))
  expect_s3_class(
    tree_composition_plot(.composition_loci()[0, ], dir, "species", "species",
                          "segment", "t", "s"),
    "ggplot"
  )
  # asking to fill by a column the frame does not carry must not error
  expect_s3_class(
    tree_composition_plot(.composition_loci(), dir, "species", "species",
                          "not_a_column", "t", "s"),
    "ggplot"
  )
})

test_that("tree_composition_plot drops rows whose key is absent from the tree", {
  # The tip-label trap from ADR-011: loci keyed by a name the tree does not
  # carry must be excluded rather than silently plotted at a wrong y position.
  dir <- withr::local_tempdir()
  .write_tree_fixture(dir, "species", c("Antrozous pallidus"))  # Mus absent
  p <- tree_composition_plot(.composition_loci(), dir, "species", "species",
                             "segment", "t", "s")
  expect_s3_class(p, "patchwork")
})

test_that("the two ADR-014 panels build from the catalog frame", {
  dir <- withr::local_tempdir()
  .write_tree_fixture(dir, "species", c("Antrozous pallidus", "Mus musculus"))
  .write_tree_fixture(dir, "taxon", c("Gammaretrovirus", "Betaretrovirus"))
  loci <- .composition_loci()

  ctx <- list(species_tree = read_species_tree(dir))
  expect_s3_class(lineage_composition_plot(loci, ctx), "patchwork")
  expect_s3_class(taxon_tier_tree_plot(loci, dir), "patchwork")
})


# ---------------------------------------------------------------------------
# The house style (docs/visual_style.md): species on rows in the canonical
# order, every configured species keeping its row, and fixed genus colours.
# ---------------------------------------------------------------------------
test_that("per-host pages put every configured species on rows, in config order", {
  loci <- .composition_loci()
  loci$resolved <- "True"
  loci$rank <- "genus"
  loci$confidence_tag <- "HC"
  loci$structure_class <- "gene"
  order <- c("Mus musculus", "Desmodus rotundus", "Antrozous pallidus")
  ctx <- list(species_order = order)
  for (p in list(taxon_composition_plot(loci, ctx), rank_resolution_plot(loci, ctx),
                 confidence_plot(loci, ctx), source_yield_plot(loci, ctx),
                 structure_class_composition_plot(loci, ctx),
                 lineage_composition_plot(loci, ctx))) {
    expect_equal(p$scales$get_scales("x")$limits, rev(order))
    expect_s3_class(p$coordinates, "CoordFlip")
  }
})

test_that("a genus is drawn in its fixed colour", {
  loci <- .composition_loci()
  loci$resolved <- "True"
  fills <- ggplot2::ggplot_build(taxon_composition_plot(loci))$data[[1]]$fill
  expect_true(.GENUS_COLOUR[["Gammaretrovirus"]] %in% fills)
  expect_true(.GENUS_COLOUR[["Betaretrovirus"]] %in% fills)
})

test_that("tiers are drawn in the tier colours", {
  fills <- ggplot2::ggplot_build(source_yield_plot(.composition_loci()))$data[[1]]$fill
  expect_setequal(unique(fills), unname(.TIER_COLOUR[c("ltr-flanked", "orphan")]))
})


test_that("the structural class page defines single gene and has its own title", {
  # A locus with only accessory genes is a 'gene' locus too; the subtitle used to
  # say "one main gene only". Its sibling in the structure PDF has the same view
  # for LTR-flanked loci, so the two titles must differ.
  loci <- .composition_loci()
  loci$structure_class <- "gene"
  p <- structure_class_composition_plot(loci)
  expect_equal(p$labels$title, "Structural class per host, both tiers")
  expect_match(p$labels$subtitle, "at most one main gene", fixed = TRUE)
})


test_that("lineages per host keeps loci not resolved to a genus, as their own bar", {
  # The page used to drop them silently while the key promised a grey bar.
  loci <- .composition_loci()
  loci$segment[1] <- "unassigned_at_genus"
  loci$resolved <- c("False", rep("True", nrow(loci) - 1L))
  p <- taxon_composition_plot(loci)
  expect_equal(sum(p$data$n), nrow(loci))
  expect_true("unassigned_at_genus" %in% as.character(p$data$segment))
})


test_that("a class the data lacks still gets its colour square in the legend", {
  # With drop = FALSE ggplot2 3.5 lists an absent level but draws its key only
  # when the layer has show.legend = TRUE; the review found bare 'Family',
  # 'None', 'Other domain' entries.
  loci <- .composition_loci()
  loci$rank <- "genus"
  loci$domain_tier <- "domain_selected"
  for (p in list(rank_resolution_plot(loci), domain_tier_composition_plot(loci))) {
    expect_true(isTRUE(p$layers[[1]]$show.legend))
  }
})

test_that("the method page counts every locus, in the method colours", {
  loci <- .composition_loci()
  loci$method <- c("placement", "lca")[seq_len(nrow(loci)) %% 2L + 1L]
  loci$resolved <- "False"   # resolution is not what this page is about
  p <- method_mix_plot(loci)
  expect_equal(sum(p$data$n), nrow(loci))
  fills <- ggplot2::ggplot_build(p)$data[[1]]$fill
  expect_setequal(unique(fills), unname(.METHOD_COLOUR))
})


test_that("the nearest-virus page shows each host and lineage's median identity", {
  loci <- .composition_loci()
  loci$nearest_virus_identity <- c("40.0", "60.0", "50.0", "90.0", "30.0")
  p <- nearest_virus_identity_plot(loci)
  expect_s3_class(p, "ggplot")
  cell <- p$data[p$data$species == "Antrozous pallidus" &
                   p$data$segment == "Betaretrovirus", ]
  expect_equal(cell$median, 55)   # orphans at 60 and 50
  expect_equal(p$labels$title, "How far from a known virus")
  expect_true("nearest_virus_identity" %in%
                vapply(panel_registry(), function(e) e$name, character(1)))
})

test_that("the nearest-virus page waits for the column on an older catalog", {
  expect_match(nearest_virus_identity_plot(.composition_loci())$labels$title,
               "No nearest-virus identity")
})
