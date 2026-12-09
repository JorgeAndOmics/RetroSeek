# =============================================================================
# ranges_analysis.R - orchestrator
# =============================================================================
# Phase-separated pipeline that integrates tBLASTn results with LTRdigest
# annotations. The heavy lifting is in workflow/scripts/ranges/*.R;
# this file only argument-parses, sources the modules, and wires the data
# flow phase by phase. Each section is intentionally short so the high-level
# data shape is visible at a glance.
#
# Phases:
#   1. Load inputs (config, BLAST parquet, LTRdigest GFF3, probes, FASTA).
#   2. Build the BLAST GRanges and apply quality / length filters.
#   3. Reduce overlapping ranges per (probe x virus|label) -> composite metrics.
#   4. Globally reduce per probe across virus|label groupings.
#   5. Process LTRdigest into retrotransposons, domains-with-probes, and
#      flanking LTRs.
#   6. Identify LTR-flanked (valid) hits: those overlapping an LTR element
#      a Pfam-domain probe in the same retrotransposon).
#   7. Build the per-row plot dataframe + attach probe_category to all tracks.
#   8. Export GFF3 / BED6 / parquet / overlap matrix / manifest.

suppressMessages({
  library(argparse)
  library(GenomicRanges)
  library(plyranges)
  library(dplyr)
})


# ----------------------------------------------------------------------------
# Locate sibling scripts + source modules
# ----------------------------------------------------------------------------
.resolve_script_dir <- function() {
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile)) return(dirname(ofile))
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0L) return(dirname(sub("^--file=", "", file_arg[1])))
  "scripts"
}
.script_dir <- .resolve_script_dir()
source(file.path(.script_dir, "utils", "log.R"))  # line contract, run_main (ADR-021)
source(file.path(.script_dir, "range_aggregation_strategies.R"))
source(file.path(.script_dir, "ranges", "io.R"))
source(file.path(.script_dir, "ranges", "granges_build.R"))
source(file.path(.script_dir, "ranges", "filtering.R"))
source(file.path(.script_dir, "ranges", "reductions.R"))
source(file.path(.script_dir, "ranges", "validation.R"))
source(file.path(.script_dir, "ranges", "plot_dataframe.R"))
source(file.path(.script_dir, "ranges", "stage_dataframe.R"))
source(file.path(.script_dir, "ranges", "exporters.R"))


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
parser <- ArgumentParser(
  description = "Process tBLASTn and LTRdigest integration overlaps"
)
parser$add_argument("--fasta",                    required = TRUE)
parser$add_argument("--blast",                    required = TRUE)
parser$add_argument("--ltrdigest",                required = TRUE)
parser$add_argument("--probes",                   required = TRUE)
parser$add_argument("--probe_dict",               required = TRUE,
                    help = paste("Post-fetch probe_dict parquet (with",
                                 "genbank_seq populated). Used to compute",
                                 "per-hit query_coverage."))
parser$add_argument("--config",                   required = TRUE)
parser$add_argument("--ltr_arm_filter",           required = FALSE, default = NULL,
                    help = paste("Per-element Dfam verdicts (ltr_arm_filter.py,",
                                 "ADR-026). Elements marked drop leave the",
                                 "LTRdigest data, so their hits become orphans.",
                                 "Omitted when Dfam is off: nothing is dropped."))
parser$add_argument("--original_ranges",          required = TRUE)
parser$add_argument("--orphans_ranges",         required = TRUE,
                    help = paste("GFF3 of non-LTR-associated orphans (reduced",
                                 "BLAST hits overlapping no retrotransposon).",
                                 "Recovered + classified as the orphans tier."))
parser$add_argument("--element_hits_ranges",             required = TRUE)
parser$add_argument("--element_hits_ranges_reduced",     required = TRUE)
parser$add_argument("--flanking_ltr_ranges",      required = TRUE)
parser$add_argument("--overlap_matrix_parquet",   required = TRUE)
parser$add_argument("--overlap_matrix_csv",       required = TRUE)
# Per-genome ranges-analysis tables (final_loci / homology_loci / ltr_structure
# / reduction_multiplicity / counts). Each is written as both parquet (under
# --ranges_analysis_parquet_dir, pipeline-internal) and CSV (under
# --ranges_analysis_csv_dir, user-facing); filenames derive from --genome.
parser$add_argument("--ranges_analysis_parquet_dir", required = TRUE)
parser$add_argument("--ranges_analysis_csv_dir",     required = TRUE)
parser$add_argument("--genome",                      required = TRUE)
parser$add_argument("--manifest",                 required = FALSE)
parser$add_argument("--log", default = NULL,
                    help = "job log file; the Snakemake log: path")
args <- parser$parse_args()
log_job(args$log, "ranges_analysis")


# ----------------------------------------------------------------------------
# Pipeline counts (written as the per-genome counts table in Phase 8)
# ----------------------------------------------------------------------------
.counts <- list()
record_count <- function(key, value) {
  .counts[[key]] <<- value
}


# ----------------------------------------------------------------------------
# The orphan tier: hits outside every LTR element, grouped into loci
# ----------------------------------------------------------------------------
# Overlapping hits form one cluster (ADR-010); neighbouring clusters on one strand
# then join into one provirus (ADR-027). Both steps write the synthetic `Parent`
# the classifier groups a locus by, as an LTR element does for its hits. The cap
# is the widest real provirus in this genome (ground truth): a cluster wider than
# that is flagged `oversized` (kept), and a chain never grows past it.
# Counts: `orphans` the hits, `orphan_clusters` the overlap clusters,
# `orphan_chains` the loci after joining, `orphans_oversized` the flagged clusters.
build_orphan_tier <- function(gr_global, retrotransposons, max_gap) {
  max_provirus_len <- if (length(retrotransposons) > 0L)
    max(BiocGenerics::width(retrotransposons)) else Inf
  orphan_hits <- cluster_orphan_hits(find_orphan_hits(gr_global, retrotransposons),
                                     max_provirus_len)
  cluster_ids <- as.character(S4Vectors::mcols(orphan_hits)$Parent)
  oversized   <- as.character(S4Vectors::mcols(orphan_hits)$oversized)
  orphan_hits <- chain_orphan_clusters(orphan_hits, retrotransposons, max_gap,
                                       max_provirus_len)
  chain_ids   <- S4Vectors::mcols(orphan_hits)$Parent
  record_count("orphans",           length(orphan_hits))
  record_count("orphan_clusters",   length(unique(cluster_ids)))
  record_count("orphan_chains",     length(unique(chain_ids)))
  record_count("orphans_oversized", length(unique(cluster_ids[oversized == "True"])))
  orphan_hits
}


# ----------------------------------------------------------------------------
# main(): the eight phases. Run through run_main() so warnings are logged and
# every ending is recorded the same way (ADR-021).
# ----------------------------------------------------------------------------
main <- function(args) {
  log_info("processing ranges for %s", tools::file_path_sans_ext(basename(args$blast)))


  # ----------------------------------------------------------------------------
  # Phase 1. Load inputs
  # ----------------------------------------------------------------------------
  log_section("Phase 1: loading config, FASTA, BLAST parquet, LTRdigest, probes")
  config        <- read_config(args$config)
  opts          <- read_pipeline_options(config)
  chrom_lengths <- load_chrom_lengths(args$fasta)
  blast_df      <- load_blast_parquet(args$blast)
  ltr_data      <- load_ltrdigest_gff3(args$ltrdigest)
  probes        <- load_probes(args$probes)
  probe_lengths <- load_probe_lengths(args$probe_dict)
  record_count("raw_blast_hits",       nrow(blast_df))
  record_count("ltrdigest_features",   length(ltr_data))


  # ----------------------------------------------------------------------------
  # Phase 2. Build the BLAST GRanges + filter
  # ----------------------------------------------------------------------------
  log_section("Phase 2: building BLAST GRanges and applying filters")
  gr <- build_blast_gr(blast_df, probe_lengths = probe_lengths)
  .pre_n <- length(gr)
  gr <- filter_blast_gr(gr, opts$probe_min_length, opts$bitscore_threshold,
                        opts$identity_threshold)
  gr <- attach_min_gapwidth(gr, opts$probe_min_length)
  record_count("filtered_blast_hits",  length(gr))
  log_info("%d of %d hits kept", length(gr), .pre_n)
  # One set of sequence names for hits and LTRdigest features, so comparing them
  # never warns about levels missing on one side (see share_seqlevels).
  .shared  <- share_seqlevels(gr, ltr_data)
  gr       <- .shared$a
  ltr_data <- .shared$b
  # Dfam filter (ADR-026): elements whose LTR arms are LINE, SINE or DNA repeats
  # leave the LTRdigest data here, before anything is sorted into LTR-flanked or
  # orphan, so the ERV hits that sat in them fall out as orphans below.
  dropped_elements <- load_dropped_elements(args$ltr_arm_filter)
  ltr_data <- remove_ltr_elements(ltr_data, dropped_elements)
  record_count("ltr_elements_dropped_dfam", length(dropped_elements))
  if (length(dropped_elements) > 0L) {
    log_info("Dfam filter: %d LTR elements dropped (a non-LTR arm)",
             length(dropped_elements))
  }


  # ----------------------------------------------------------------------------
  # Phase 3. First reduction (per probe x virus | label)
  # ----------------------------------------------------------------------------
  log_section("Phase 3: first reduction (per probe x virus|label)")
  gr_virus <- reduce_first(gr, opts$merge_option, opts)
  gr_virus <- attach_probe_id(gr_virus)
  record_count("first_reduced_ranges", length(gr_virus))


  # ----------------------------------------------------------------------------
  # Phase 4. Global reduction (per probe across groupings)
  # ----------------------------------------------------------------------------
  log_section("Phase 4: global reduction (per probe across groupings)")
  gr_global <- reduce_global(gr_virus, opts)
  gr_global <- attach_probe_id(gr_global)
  record_count("global_reduced_ranges", length(gr_global))


  # ----------------------------------------------------------------------------
  # Phase 5. LTRdigest processing (retros + domains + flanking LTRs)
  # ----------------------------------------------------------------------------
  log_section("Phase 5: extracting retrotransposons, domains, flanking LTRs")
  retrotransposons  <- extract_retrotransposons(ltr_data, resize_bp = opts$ltr_resize)
  # LTRdigest's protein domains, UNCLASSIFIED. The curated table is applied once,
  # in the domain scan, on accessions and at locus grain (ADR-016). Here they are
  # only counted, which is what LTRdigest can honestly report about an element.
  all_domains       <- extract_all_domains(ltr_data)
  flanking_ltrs     <- extract_flanking_ltrs(ltr_data)
  record_count("retrotransposons",      length(retrotransposons))
  record_count("all_domains",           length(all_domains))
  record_count("flanking_ltrs",         length(flanking_ltrs))


  # ----------------------------------------------------------------------------
  # Phase 6. LTR-flanked (valid) hits
  # ----------------------------------------------------------------------------
  # The former "candidate" tier is gone (ADR-016). It was `find_candidate_hits`
  # output, and "valid" was the same rows with a `Parent` attached: identical
  # counts in every genome (Homo 36,348 = 36,348; Mus 153,248 = 153,248), two GFF3
  # tracks holding the same features, and two funnel bars of the same height. Once
  # ADR-009 stopped valid from filtering anything, the distinction had no content.
  log_section("Phase 6: annotating ltr-flanked (valid) hits")
  element_hits         <- annotate_ltr_flanked_hits(
    find_candidate_hits(gr_virus,  retrotransposons), retrotransposons
  )
  element_hits_reduced <- annotate_ltr_flanked_hits(
    find_candidate_hits(gr_global, retrotransposons), retrotransposons
  )
  record_count("element_hits_ranges",               length(element_hits))
  record_count("element_hits_ranges_reduced",       length(element_hits_reduced))

  # Non-LTR-associated orphans: the complement of the candidate set on the
  # globally-reduced hits (reduced, to avoid emitting redundant near-duplicate
  # orphans). Recovered into the orphan tier and classified by their own
  # sequence. Counted here so the loss funnel sees what falls outside every LTR.
  orphan_hits <- build_orphan_tier(gr_global, retrotransposons, opts$orphan_chain_gap)

  # NOTE: the composite ERV "assembly" tier is no longer built here. It is now a
  # view of the genus-classified loci produced by the taxonomy_classify stage
  # (grouped by LTR element, labelled by genus call). See taxonomy_classify_loci.py
  # and the erv-like plot panel (erv_like_plot_generator.R reads the genus loci).


  # ----------------------------------------------------------------------------
  # Phase 7. Plot dataframe + probe-category tagging
  # ----------------------------------------------------------------------------
  log_section("Phase 7: plot dataframe + probe_category tagging")
  # Plot dataframe is built from the valid-reduced tier (the final, LTR-integrated
  # output) rather than gr_virus (the homology-only original tier). The middle
  # stage is visualised separately by stage_plot_generator.R.
  plot_df <- build_plot_dataframe(
    element_hits_reduced, probes$df_sum, opts$main_probes,
    opts$agg_virus, opts$agg_concat_separator
  )
  gr_virus             <- attach_probe_category(gr_virus,             opts$main_probes,
                                                opts$agg_concat_separator)
  gr_global            <- attach_probe_category(gr_global,            opts$main_probes,
                                                opts$agg_concat_separator)
  element_hits         <- attach_probe_category(element_hits,         opts$main_probes,
                                                opts$agg_concat_separator)
  element_hits_reduced <- attach_probe_category(element_hits_reduced, opts$main_probes,
                                                opts$agg_concat_separator)
  orphan_hits          <- attach_probe_category(orphan_hits,          opts$main_probes,
                                                opts$agg_concat_separator)


  # ----------------------------------------------------------------------------
  # Phase 8. Export tracks + tables + manifest
  # ----------------------------------------------------------------------------
  log_section("Phase 8: exporting tracks, BED6, tables (parquet + csv), manifest")
  gen_ver <- resolve_generator_version()

  # Original tier: unreduced GFF3 only. The reduced exports were retired (only
  # valid keeps a reduced track); gr_global is still computed above because
  # element_hits_reduced and the reduction_multiplicity table depend on it.
  track_exporter(gr_virus,               args$original_ranges,          gen_ver)

  # Orphan tier: orphan hits exported with the same probe=/label= GFF3
  # attributes as the valid track PLUS the synthetic Parent= of their chain and
  # n_segments= (build_orphan_tier), so the classifier's build_loci groups them
  # into non-overlapping orphan proviruses, like LTR-flanked ones.
  track_exporter(orphan_hits,        args$orphans_ranges,         gen_ver)

  track_exporter(element_hits,         args$element_hits_ranges,         gen_ver)
  track_exporter(element_hits_reduced, args$element_hits_ranges_reduced, gen_ver)
  bed_exporter(element_hits_reduced,
               sub("\\.gff3$", ".bed", args$element_hits_ranges_reduced))

  track_exporter(flanking_ltrs,          args$flanking_ltr_ranges,      gen_ver)

  overlap_matrix_exporter(gr_virus, element_hits,
                          args$overlap_matrix_parquet, args$overlap_matrix_csv)

  # Per-genome ranges-analysis tables - each written as parquet (pipeline-internal)
  # + CSV (user-facing), named {genome}.{table}.{parquet,csv}.
  .table_path <- function(table, ext) {
    dir <- if (ext == "parquet") args$ranges_analysis_parquet_dir else
      args$ranges_analysis_csv_dir
    file.path(dir, sprintf("%s.%s.%s", args$genome, table, ext))
  }
  write_one <- function(table, df) {
    write_table(df, .table_path(table, "parquet"), .table_path(table, "csv"))
  }

  write_one("final_loci", plot_df)
  write_one("homology_loci",
            build_stage_hits_df(gr_virus, retrotransposons, element_hits))
  write_one("ltr_structure",
            build_stage_ltr_df(retrotransposons, flanking_ltrs, all_domains,
                               ltr_data, gr_virus))
  write_one("reduction_multiplicity", build_stage_reduced_df(gr_global))
  # Genomic counts as their own long-form table - the run manifest no longer
  # carries genomic data, and the refinement-funnel plots read this.
  write_one("counts", tibble::tibble(
    metric = names(.counts),
    value  = as.integer(unlist(.counts, use.names = FALSE))
  ))
  # Provirus overlap / LTR-interaction tables - feed the new provirus plots.
  write_one("provirus_overlap", build_stage_overlap_df(gr_virus))
  write_one("ltr_interaction",
            build_stage_ltr_interaction_df(gr_virus, retrotransposons, all_domains))
  write_one("probe_domain_overlap",
            build_stage_probe_domain_df(gr_virus, all_domains))
  # Pre/post-reduction total range length (bp) - numeric (not in the integer
  # counts table, to avoid overflow on large genomes).
  write_one("reduction_coverage", tibble::tibble(
    metric = c("total_bp_unreduced", "total_bp_reduced"),
    value  = c(sum(BiocGenerics::width(gr_virus)),
               sum(BiocGenerics::width(gr_global)))
  ))

  if (!is.null(args$manifest)) {
    emit_manifest(args, gen_ver, opts, args$manifest)
  }

  log_ok("%s element hits, %s orphan loci, from %s filtered hits",
         format(length(element_hits), big.mark = ","),
         format(.counts[["orphan_chains"]], big.mark = ","),
         format(.counts[["filtered_blast_hits"]], big.mark = ","))
}

run_main(function() main(args))
