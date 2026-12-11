# ADR-029: ERV-L in the classification reference, from GenBank

- **Status**: Accepted
- **Date**: 2026-12-10
- **Deciders**: Jorge González García
- **Amends**: [ADR-007](ADR-007-taxonomic-classification.md) (the reference is no longer
  NCBI RefSeq only), [ADR-008](ADR-008-rank-agnostic-classification.md) (the axis can hold a
  curated taxon NCBI does not have)

## Context

The classification reference held only RefSeq proteins of the exogenous retrovirus
genera. ERV-L, the large endogenous Class III lineage of mammals, has no exogenous
virus and no RefSeq protein, so it could not be called at all. Its loci went to the
nearest genus the reference did hold. The validation notebooks measured this on the
model genomes (2026-10-15 and 10-19): on RT trees built with Dfam ERV-L references,
114 of 170 Epsilonretrovirus calls and all 53 foamy-genus calls sit nearest an ERV-L,
and RepeatMasker names 166 of 167 of them Class III. Epsilonretrovirus had 3 POL
proteins in the reference, all from fish viruses, which is why it attracted them.

Two constraints shaped the fix:

- **The NCBI part cannot be rebuilt for free.** It is fetched once and pinned; a new
  fetch does not return the same proteins. Any change to the `taxonomy_reference`
  rule re-runs it.
- **The evidence must stay independent.** The validation measured the problem with
  Dfam ERV-L consensuses. Putting the same sequences into the reference would make
  the same check confirm itself.

## Options

1. **Dfam ERV-L consensuses** (as the validation used), RT domain cut out. Best bat
   coverage, but the validation would lose its independent test.
2. **Split the Dfam set**: half in the reference, half held out. Independent, but
   halves the ERV-L diversity in both.
3. **GenBank proteins** for the pipeline, Dfam for validation only. Fully independent
   sources; few proteins, from mouse and human.

## Decision

Option 3. The reference gains a curated part, committed in `data/config/`:

| Accession | Protein | Gene | Source |
|---|---|---|---|
| `CAA73251.1` | MuERV-L Pro-Pol-dUTPase polyprotein, 1,182 aa | POL | GenBank Y12713, as annotated |
| `CAA73250.1` | MuERV-L Gag polyprotein, 581 aa | GAG | GenBank Y12713, as annotated |
| `X89211.1_pol` | HERV-L pol, 718 aa | POL | GenBank X89211: the authors' 8-part pseudo CDS join, translated (frame 1, standard code), its 3 stop codons written as X |

GenBank holds little else: the other ERV-L entries are PCR fragments of about 100
amino acids (mouse, human, elephants, sirenians, hyrax), many with stops, too short
for the placement trees. None is from a bat.

- **Taxon** `ERV-L`, rank genus, parent *Retroviridae* (`curated_taxonomy.tsv`); ERV
  class Class III (`erv_class.tsv`). Not under *Spumaretrovirinae*: ERV-L is the foamy
  viruses' kin but not an ICTV member, so a locus split between ERV-L and a foamy
  virus resolves to *Retroviridae*, not to a subfamily it does not belong to.
- **Genes POL and GAG only.** A gene that only one taxon carries becomes
  presence-diagnostic in the classifier, so ERV-L gets no gene of its own (its dUTPase
  is part of the Pro-Pol polyprotein).
- **A local combine step.** `taxonomy_reference_combined` writes
  `data/taxonomy_reference/combined/`: the NCBI files plus the curated ones, the ERV
  classes, and a manifest naming both parts. The classifier, the placement trees and
  the tree layout read `combined/`. The NCBI rule is unchanged, so adding the curated
  part re-fetches nothing. The step refuses a protein in both parts, a curated row
  without a sequence, a curated taxon NCBI already has, and a taxon with no place in
  the taxonomy.
- **Colour**: a dark stone of its own, in the foamy viruses' family but darker than
  any of their shades (`docs/visual_style.md`).

## Consequences

- Loci now called Epsilonretrovirus, foamy genera or Lentivirus that are really
  Class III should move to ERV-L. The validation predicts about 114 + 53 on the
  model genomes. `taxon_call`, `segment`, `erv_class` and `nearest_virus` change for
  those loci; `ref_version` changes for every locus.
- **Measured on the model genomes (2026-12-11).** 2,033 loci are now ERV-L, far more
  than the 167 predicted, because the prediction only counted loci that already had a
  wrong genus. Most came from loci that had no genus at all: 1,583 were
  `unassigned_at_genus` (called *Retroviridae*, *Spumaretrovirinae* or
  *Orthoretrovirinae*). The rest: 232 from Epsilonretrovirus, 91 from the foamy
  genera, 72 from Gammaretrovirus, 32 from Betaretrovirus and 19 from Lentivirus.
  `unassigned_at_genus` fell from 2,586 to 1,001; the foamy genera from 97 to 4. By
  species (LTR-flanked + orphan): mouse 709 + 273, human 131 + 735, *Desmodus* 15 +
  103, *Molossus* 1 + 49, *Antrozous* 2 + 15. Mouse loci sit at a median 97% identity
  to MuERV-L. Human and bat loci sit at 72% and 34 to 40%, nearest MuERV-L
  almost always (HERV-L and MuERV-L are 72% identical, so most human ERV-L loci are
  as far from one as from the other, and the longer MuERV-L protein scores higher).
  Locus coordinates, `n_segments` and structure are unchanged on every locus.
- **Thin coverage.** Two pol sequences, both from Euarchontoglires, stand for a
  lineage that spans placental mammals. A bat ERV-L is distant from both, but still
  far closer to them than to the fish epsilonretroviruses. Whether it is close enough
  is the question the validation must answer.
- **How this is validated**: the validation notebooks keep the Dfam ERV-L set, which
  the pipeline never sees. A locus the pipeline now calls ERV-L should sit with the
  Dfam ERV-L references on the independent RT trees, and RepeatMasker should name it
  Class III. RepeatMasker also uses Dfam, so it is not independent of the trees, only
  of the pipeline.
- **A stale BLAST database is no longer reused.** The classifier kept the blastx
  database in its workdir and skipped rebuilding it when one existed; the model
  genomes still had databases from October, without ERV-L. It now rebuilds every
  run (under a second), and `ref_version` fingerprints the sequences as well as
  the table.
- Editing `erv_class.tsv` now reaches the classifier: it is an input of the combine
  step. Before, the NCBI rule only copied it when the whole reference was rebuilt.
- More curated lineages can be added the same way: rows in the three curated files,
  from a source the validation does not use.
