# ADR-028: Locus ids are unique within a genome

- **Status**: Accepted
- **Date**: 2026-12-10
- **Deciders**: Jorge González García
- **Amends**: [ADR-010](ADR-010-orphan-clustering-and-authoritative-catalog.md) (the catalog joins the two tiers)

## Context

The classifier runs once per tier, and each run numbered its loci from `L0`. The
catalog puts both tiers in one table, so the same `id` appeared twice in a genome:
on the model genomes (2026-10-19) 23,180 of 41,372 catalog rows shared a (species, id) pair
with a row of the other tier.

The pipeline itself never mixed them up. Ids are looked up only inside one tier's
classifier run, the domain join uses `{seqname}|{parent}`, and the catalog is
reconciled by coordinates. The risk was every reader of the catalog: a script that
looks a locus up by species and id gets two rows, and the validation scripts did
exactly that before they switched to their own key.

## Options

1. **A letter per tier.** LTR-flanked loci keep `L0, L1, ...`; orphan loci become
   `O0, O1, ...`. One mapping in the classifier, no new column.
2. **A new `locus_key` column** (for example `ltr-flanked:L12`). Adds a public column
   and leaves the duplicates in `id` and in the GFF3 and BED feature names.

## Decision

Option 1. `taxonomy_classify_loci.ID_PREFIX` maps each tier to its letter, and
`--source` accepts only those two tiers, so a new tier must choose a letter before it
can run. The number is still the locus's position in its tier's track, so an id is
stable across reruns of the same input, and the orphan locus that was `L12` is now
`O12`.

## Consequences

- An `id` is unique within a genome in `catalog.csv`, the per-genome loci and orphan
  tables, and the taxonomy GFF3 and BED tracks. Across genomes it is not: key on
  species and id.
- Catalogs written before this change keep their duplicates. A reader of an old
  catalog still needs species, source and id.
- The solo-LTR table's `source_loci` lists LTR-flanked loci only, so it never needed
  the change; it now joins the catalog by species and id without ambiguity.
- Ids are positions, not identities: a change upstream (a new filter, a new genome
  build) renumbers them. Joins across runs still use coordinates or
  `{seqname}|{parent}`.
