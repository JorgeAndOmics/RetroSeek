# Architectural Decision Records

Short, append-only records of significant architectural decisions. One file per decision, numbered sequentially.

## Format

Use [`ADR-000-template.md`](ADR-000-template.md) as the starting point. Keep each ADR concise (~ 1 page): context, decision, consequences, alternatives considered.

## Index

| #     | Title                                                                 | Status   |
|-------|-----------------------------------------------------------------------|----------|
| 001   | [Single conda/mamba env instead of per-rule `--use-conda`](ADR-001-single-mamba-env.md) | Accepted |
| 002   | [Configurable metadata aggregation strategies](ADR-002-aggregation-strategies.md) | Accepted |
| 003   | [Retroviral-only pre-filter for LTR_retriever](ADR-003-ltr-retriever-pre-filter.md) | Accepted |
| 004   | [`SPECIES_POST` -> Snakemake checkpoint + runtime `species_with_hits` resolver](ADR-004-species-post-checkpoint.md) | Accepted |
| 005   | [LTR_retriever runner script](ADR-005-ltr-retriever-runner.md) | Accepted |
| 006   | [Genome FASTA normalization](ADR-006-fasta-normalization.md) | Accepted |
| 007   | [Per-locus ERV taxonomic classification (genus calls)](ADR-007-taxonomic-classification.md) | Accepted |
| 008   | [Rank-agnostic taxonomic classification (axis-taxon calls)](ADR-008-rank-agnostic-classification.md) | Accepted |
| 009   | [Anchored domain-tiering, structural ERV class, orphan relabeling](ADR-009-anchored-domain-tiering-and-structure-class.md) | Accepted |
| 010   | [Orphan proximity-clustering, fragment->orphan rename, authoritative catalog](ADR-010-orphan-clustering-and-authoritative-catalog.md) | Accepted |
| 011   | [Phylogeny-aware plots, rank segmentation, anchored->ltr-flanked](ADR-011-phylogeny-aware-plots-and-rank-segmentation.md) | Accepted |
| 012   | [Hotspot detection on the assembled ERV catalog](ADR-012-hotspot-on-the-assembled-catalog.md) | Accepted |
| 014   | [Publishing placement evidence + cophylogeny](ADR-014-publishing-placement-evidence-and-cophylogeny.md) | Accepted |
| 015   | [Domain evidence from one symmetric scan, curated by accession](ADR-015-domain-evidence-by-symmetric-scan.md) | Accepted |
| 016   | [One domain classification, at locus grain](ADR-016-one-domain-classification.md) | Accepted |
| 017   | [Native solo-LTR detection, using detected LTRs as bait](ADR-017-native-solo-ltr-detection.md) | Accepted |
| 018   | [One visual system for every figure, one PDF per stage](ADR-018-one-visual-system.md) | Accepted |
| 019   | [Pin the Pfam release and record it](ADR-019-pinned-pfam-release.md) | Accepted |
| 020   | [One stage table, one workflow per run, and a guard on the heavy searches](ADR-020-one-stage-table-one-workflow.md) | Accepted |
| 021   | [One console convention, drawn by the launcher](ADR-021-one-console-convention.md) | Accepted |
| 022   | [Three gene lists, one job each](ADR-022-three-gene-lists.md) | Accepted |
| 023   | [LTR families from the solo-LTR bait arms](ADR-023-ltr-families.md) | Accepted |
| 024   | [Nearest reference virus, with its identity](ADR-024-nearest-reference-virus.md) | Accepted |
| 025   | [A placement weight floor for the gene call](ADR-025-placement-weight-floor.md) | Accepted |
| 026   | [Drop LTR elements whose arms are LINE, SINE or DNA, using Dfam](ADR-026-dfam-ltr-element-filter.md) | Accepted |
| 027   | [Assemble orphan loci into proviruses by strand and distance](ADR-027-orphan-provirus-assembly.md) | Accepted |
| 028   | [Locus ids are unique within a genome](ADR-028-unique-locus-ids.md) | Accepted |
| 029   | [ERV-L in the classification reference, from GenBank](ADR-029-ervl-reference.md) | Accepted |

## When to write a new ADR

- Tool / library selected or replaced.
- Significant refactor of the pipeline structure or data layout.
- A reversible default is chosen that someone might want to revisit.
- A convention is locked in that affects future contributions.

## Status values

- **Proposed** - under discussion, not yet agreed.
- **Accepted** - decision made, implemented.
- **Deprecated** - superseded, replacement noted inline.
- **Superseded** - replaced by a later ADR (reference it).
