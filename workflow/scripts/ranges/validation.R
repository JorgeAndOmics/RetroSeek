# -----------------------------------------------------------------------------
# Module ranges/validation.R
# -----------------------------------------------------------------------------
# Refinement steps applied to the reduced BLAST GRanges:
#
#   - candidate hits  = reduced BLAST hits that overlap an LTR retrotransposon
#                       (ERV); these are the LTR-flanked candidates for ERV identity.
#   - LTR-flanked hits   = the candidate set, LABELLED (not filtered): every
#                       candidate is kept and annotated with its enclosing
#                       element (`Parent`). Nothing is discarded - the
#                       "valid" tier is now the whole LTR-flanked set carrying the
#                       labels needed to judge domain support downstream (ADR-009).
#   - orphan hits     = the strand-aware complement: hits overlapping no element.
#
# This replaces the earlier find_element_hits filter (which dropped every LTR-flanked
# hit lacking a matching Pfam domain) with a findOverlaps + per-retrotransposon
# probe-set membership annotation.

suppressMessages({
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
})


# Subset `gr_hits` to those overlapping any retrotransposon.
find_candidate_hits <- function(gr_hits, retrotransposons) {
  if (length(gr_hits) == 0L || length(retrotransposons) == 0L) return(gr_hits[FALSE])
  # Strand-aware overlap: BLAST hits carry +/- strand; LTR retrotransposons
  # carry +/-/* (the * cases are LTRs whose strand LTRharvest could not infer).
  # GenomicRanges' findOverlaps with ignore.strand=FALSE treats * as wildcard,
  # so * retros still match either-strand BLAST hits while +/- mismatches
  # (a + BLAST hit vs a - retro) correctly do NOT overlap.
  ov <- GenomicRanges::findOverlaps(gr_hits, retrotransposons, ignore.strand = FALSE)
  gr_hits[unique(S4Vectors::queryHits(ov))]
}


# The strand-aware complement of find_candidate_hits: reduced BLAST hits that
# overlap NO retrotransposon. These are the non-LTR-associated orphans - solo
# ORFs, degraded proviruses, and candidate novel retroviruses whose LTRs are too
# diverged for LTRharvest to pair. They are recovered into the orphan tier and
# classified by their own sequence (taxonomy_classify_loci.py --source orphan).
# With no retrotransposons, every hit is an orphan.
find_orphan_hits <- function(gr_hits, retrotransposons) {
  if (length(gr_hits) == 0L) return(gr_hits[FALSE])
  if (length(retrotransposons) == 0L) return(gr_hits)
  ov <- GenomicRanges::findOverlaps(gr_hits, retrotransposons, ignore.strand = FALSE)
  ltr_flanked <- unique(S4Vectors::queryHits(ov))
  gr_hits[setdiff(seq_along(gr_hits), ltr_flanked)]
}


# Cluster orphan (non-LTR-associated) hits by physical OVERLAP only and stamp each
# with a synthetic `Parent`, so the taxonomic classifier's build_loci groups them
# into single, non-overlapping orphan loci - the grouping an LTR-flanked provirus gets
# from its LTR element, but keyed on co-location because an orphan has no element
# (ADR-010). Only hits whose ranges OVERLAP (or are book-ended) merge; gap-separated
# hits stay separate. Strand is ignored (a degraded provirus's genes may be on
# either strand); the locus strand is later taken as the member-strand mode.
#
# Overlap is EVIDENCE the hits are the same feature (vs. the retired proximity
# window, which INFERRED a provirus from nearness). Consequence: adjacent genes
# (gag/pol/env occupy distinct, non-overlapping positions) do NOT merge, so orphan
# loci are mostly single-gene - a deliberate, conservative deduplication rather
# than speculative multi-gene assembly. Orphan loci stay flagged `source=orphan`.
#
# `max_provirus_len` is the per-genome ground-truth cap: the widest LTRdigest
# LTR_retrotransposon. A cluster wider than any real provirus can't be one, so it
# is FLAGGED (`oversized`), not dropped, for downstream filtering. Inf = no cap.
cluster_orphan_hits <- function(orphan_hits, max_provirus_len = Inf) {
  if (length(orphan_hits) == 0L) {
    S4Vectors::mcols(orphan_hits)$Parent    <- character(0)
    S4Vectors::mcols(orphan_hits)$oversized <- character(0)
    return(orphan_hits)
  }
  # Overlap-only: reduce merges ranges separated by a gap < min.gapwidth, so
  # min.gapwidth = 1 keeps only overlapping / book-ended ranges together.
  clusters <- GenomicRanges::reduce(orphan_hits, min.gapwidth = 1L,
                                    ignore.strand = TRUE)
  cl_oversized <- BiocGenerics::width(clusters) > max_provirus_len
  ov <- GenomicRanges::findOverlaps(orphan_hits, clusters, ignore.strand = TRUE)
  cl <- rep(NA_integer_, length(orphan_hits))
  cl[S4Vectors::queryHits(ov)] <- S4Vectors::subjectHits(ov)
  S4Vectors::mcols(orphan_hits)$Parent <- sprintf(
    "orphan_%s_%d",
    as.character(GenomicRanges::seqnames(clusters))[cl],
    BiocGenerics::start(clusters)[cl]
  )
  # String bool to match the classifier's convention (parse_valid_full reads it).
  S4Vectors::mcols(orphan_hits)$oversized <- ifelse(cl_oversized[cl], "True", "False")
  orphan_hits
}


# Join neighbouring orphan overlap clusters into one provirus (ADR-027). Overlap
# clustering leaves gag, pol and env of one degraded provirus as separate loci,
# because they sit side by side without overlapping. A cluster joins the chain
# before it when all of these hold:
#   - same sequence and same strand (a cluster's strand is its hits' majority
#     strand; a tie never chains);
#   - at most `max_gap` bases between them;
#   - no LTR element (either strand) in between: a chain must not bridge an
#     LTR-flanked provirus;
#   - the chain stays within `max_provirus_len` (the widest LTR element of the
#     genome); reaching it starts a new chain.
# Only the cluster directly before is compared: skipping an opposite-strand cluster
# would make the chain overlap that cluster's locus.
# Gene order is deliberately NOT a condition: `canonical_order` stays a result
# that can disagree, and its excess over the LTR-flanked rate measures wrong joins.
#
# Input: hits carrying cluster_orphan_hits' `Parent` and `oversized`. Output: the
# same hits in the same order, `Parent` rewritten to `orphan_<seqname>_<start of
# chain>` and a new integer `n_segments` (clusters in the chain; 1 = no join).
# max_gap = 0 returns the overlap clusters unchanged (they never touch).
chain_orphan_clusters <- function(orphan_hits, retrotransposons, max_gap,
                                  max_provirus_len = Inf) {
  if (length(orphan_hits) == 0L) {
    S4Vectors::mcols(orphan_hits)$n_segments <- integer(0)
    return(orphan_hits)
  }
  clusters <- .orphan_cluster_table(orphan_hits)
  joins    <- .joins_previous(clusters, retrotransposons, max_gap)
  first    <- .chain_first_cluster(clusters, joins, max_provirus_len)
  chain_parent <- sprintf("orphan_%s_%d", clusters$seqname, clusters$start[first])
  n_segments   <- as.integer(table(first)[as.character(first)])

  cluster_ids <- as.character(S4Vectors::mcols(orphan_hits)$Parent)
  hit_cluster <- match(cluster_ids, clusters$parent)
  S4Vectors::mcols(orphan_hits)$Parent     <- chain_parent[hit_cluster]
  S4Vectors::mcols(orphan_hits)$n_segments <- n_segments[hit_cluster]
  orphan_hits
}


# One row per overlap cluster (its `Parent`): sequence, span and majority strand
# ("*" on a tie), sorted along each sequence.
.orphan_cluster_table <- function(hits) {
  parent <- as.character(S4Vectors::mcols(hits)$Parent)
  strand <- as.character(GenomicRanges::strand(hits))
  plus   <- tapply(strand == "+", parent, sum)
  minus  <- tapply(strand == "-", parent, sum)
  clusters <- data.frame(
    parent  = names(plus),
    seqname = as.character(tapply(as.character(GenomicRanges::seqnames(hits)), parent,
                                  function(x) x[1])),
    start   = as.integer(tapply(BiocGenerics::start(hits), parent, min)),
    end     = as.integer(tapply(BiocGenerics::end(hits), parent, max)),
    strand  = ifelse(plus > minus, "+", ifelse(minus > plus, "-", "*")),
    stringsAsFactors = FALSE
  )
  clusters[order(clusters$seqname, clusters$start), , drop = FALSE]
}


# Whether each cluster may join the one before it (rules above; the gap is the
# number of bases between them). The first cluster never does.
.joins_previous <- function(clusters, retrotransposons, max_gap) {
  prev <- c(NA_integer_, seq_len(nrow(clusters) - 1L))
  gap  <- clusters$start - clusters$end[prev] - 1L
  near <- !is.na(prev) &
    clusters$seqname == clusters$seqname[prev] &
    clusters$strand != "*" &
    clusters$strand == clusters$strand[prev] &
    gap <= max_gap
  near & !.element_in_gap(clusters, prev, near, retrotransposons)
}


# TRUE where an LTR element overlaps the gap between a cluster and the one
# before it. Only rows in `check` are tested; the rest are FALSE.
.element_in_gap <- function(clusters, prev, check, retrotransposons) {
  blocked <- rep(FALSE, nrow(clusters))
  if (!any(check) || length(retrotransposons) == 0L) return(blocked)
  gaps <- GenomicRanges::GRanges(
    clusters$seqname[check],
    IRanges::IRanges(clusters$end[prev[check]] + 1L, clusters$start[check] - 1L)
  )
  shared <- share_seqlevels(gaps, retrotransposons)
  blocked[check] <- IRanges::overlapsAny(shared$a, shared$b, ignore.strand = TRUE)
  blocked
}


# Index of the first cluster of each cluster's chain. A cluster starts a new chain
# unless it joins the previous one AND the chain would stay within the cap.
# Sequential on purpose: the cap depends on where the current chain began.
.chain_first_cluster <- function(clusters, joins, max_provirus_len) {
  first <- seq_len(nrow(clusters))
  for (i in seq_len(nrow(clusters))[-1L]) {
    if (!joins[i]) next
    chain_start <- first[i - 1L]
    width_if_joined <- clusters$end[i] - clusters$start[chain_start] + 1L
    if (width_if_joined <= max_provirus_len) first[i] <- chain_start
  }
  first
}


# Annotate every candidate (LTR-flanked) hit WITHOUT discarding any. Emits one
# mcols column:
#
#   Parent   greatest-overlap LTR_retrotransposon id - the anchor the taxonomic
#            classifier groups a locus's per-gene hits by.
#
# `domain_tier` no longer lives here (ADR-016). It was computed from LTRdigest's
# domain NAMES at ELEMENT grain, while the catalog's `domain_tier` is computed
# from the domain scan's ACCESSIONS at LOCUS grain. Two columns with one name and
# two answers is a trap, so the curated classification happens once, in the scan.
# What LTRdigest still contributes is `n_domains_total`, a count (stage_dataframe.R).
annotate_ltr_flanked_hits <- function(gr_candidates, retrotransposons) {
  if (length(gr_candidates) == 0L || length(retrotransposons) == 0L) {
    # No candidate, or no element to anchor to: every candidate's parent is NA,
    # the same value the overlap loop gives a candidate with no element.
    S4Vectors::mcols(gr_candidates)$Parent <- rep(NA_character_, length(gr_candidates))
    return(gr_candidates)
  }

  ov    <- GenomicRanges::findOverlaps(gr_candidates, retrotransposons,
                                       ignore.strand = FALSE)
  qhits <- S4Vectors::queryHits(ov)
  shits <- S4Vectors::subjectHits(ov)
  ov_widths <- IRanges::width(GenomicRanges::pintersect(
    gr_candidates[qhits], retrotransposons[shits], ignore.strand = TRUE
  ))
  S4Vectors::mcols(gr_candidates)$Parent <- .widest_overlap(
    qhits, ov_widths, as.character(retrotransposons$ID)[shits], length(gr_candidates)
  )
  gr_candidates
}

# Per query, the id of the overlap with the greatest width; NA without one. The
# first of equally wide overlaps wins (strict `>`), in findOverlaps order.
.widest_overlap <- function(qhits, widths, ids, n) {
  parent_of <- rep(NA_character_, n)
  best_w    <- rep(-1L, n)
  for (i in seq_along(qhits)) {
    q <- qhits[i]
    if (widths[i] > best_w[q]) {
      best_w[q] <- widths[i]
      parent_of[q] <- ids[i]
    }
  }
  parent_of
}
