# ADR-027: Assemble orphan loci into proviruses by strand and distance

- **Status**: Accepted
- **Date**: 2026-12-09
- **Deciders**: Jorge González García
- **Amends**: [ADR-010](ADR-010-orphan-clustering-and-authoritative-catalog.md) (orphan clustering)
- **Builds on**: [ADR-022](ADR-022-three-gene-lists.md) (`gene_order`, read by `canonical_order`),
  [ADR-026](ADR-026-dfam-ltr-element-filter.md) (whose dropped elements fall to the orphan tier)

## Context

ADR-010 groups orphan hits (retroviral hits outside every LTR element) only where they
physically overlap. gag, pol and env lie side by side without overlapping, so an orphan
provirus is reported gene by gene: the spike-in validation measured a median of 4 to 5
orphan loci per planted provirus. Counts of orphan loci therefore measure pieces of
retroviral sequence, not integrations, and an orphan never reaches `structure_class =
full`. ADR-026 made this larger: each LTR element it drops leaves its hits behind as
about two orphan loci (mouse: 471 fewer LTR-flanked loci, 909 more orphans).

ADR-010 had tried a proximity window (`orphan_merge_gap`) and removed it, because
"near each other, so probably one provirus" was inference. The question for this ADR is
whether the genome gives positive evidence for a join. It does (measured 2026-12-09 on
the five model genomes, after ADR-026):

| Evidence | Result |
|---|---|
| Gaps between hits inside LTR-flanked proviruses (known grouping) | 93 to 99% are 3 kb or less, in every genome |
| Orphan loci with a same-strand neighbour within 3 kb | 45 to 59%; widening to 6 kb adds about 2% (a clear break) |
| Chains of 2+ different genes, order along the strand | gag, pol, env in 93 to 100%; reversed in 0 to 1% |
| `canonical_order = False` among LTR-flanked multi-gene loci | 0.9% (51 of 5,571) |
| Chains with solo-LTR bait hits at both ends | 0 to 1% |

Random neighbours would read env before gag about as often as gag before env. They
almost never do, so the joined pieces behave like one provirus. LTR evidence at the
chain ends is not usable: the solo bait comes from young LTR elements and orphan
proviruses are older, so their LTRs rarely match it.

## Decision

1. **Chain overlap clusters into proviruses.** After `cluster_orphan_hits`,
   `chain_orphan_clusters` (`ranges/validation.R`) walks each sequence's overlap
   clusters in coordinate order and joins a cluster to the chain before it when all hold:
   - both have the same strand (a cluster's strand is its hits' majority strand; a tie
     never chains);
   - the gap between them is at most `parameters.orphan_chain_gap` bp (default 3,000);
   - no LTR element lies in the gap (a chain must not bridge an LTR-flanked provirus,
     which `reconcile_catalog` would otherwise resolve by dropping the whole chain);
   - it is the cluster directly before: an opposite-strand cluster in between ends
     the chain, since skipping it would make the chain overlap that locus (16 of
     31,648 model-5 loci are affected);
   - the joined span stays within the per-genome cap of ADR-010 (the widest LTR
     element); reaching the cap starts a new chain.
   The chain rewrites the synthetic `Parent` (`orphan_<seqname>_<chainStart>`), so the
   classifier groups the chain as one locus exactly as it groups an LTR element.
2. **Gene order is a result, not a rule.** Blocking joins that break `gene_order` would
   make every assembled orphan canonical by construction, and `canonical_order` would
   say nothing for this tier. It stays a column; non-canonical chains above the 0.9%
   LTR-flanked rate estimate wrong joins.
3. **Provenance: `n_segments`.** Each orphan locus records how many overlap clusters it
   joins (1 is ADR-010's locus). Blank for LTR-flanked loci, whose grouping comes from
   the element.
4. **`orphan_chain_gap: 0` restores ADR-010.** Only overlapping or touching clusters
   join, which is what overlap clustering already did.

## Consequences

- Orphan loci become proviruses where the evidence allows: about half as many loci on
  the model genomes, and multi-gene orphans reach `partial` and `full` structure, mosaic
  calls and canonical order checks like LTR-flanked loci. A count of orphan loci now
  approximates integrations.
- `source = orphan` is unchanged: the tier is still lower confidence than LTR-flanked
  proviruses (no LTR pair confirms it).
- `oversized` keeps its meaning (a single overlap cluster wider than the cap); chains
  never exceed the cap.
- The loss funnel's "Orphan loci" step (`orphans_total`, counted by the classifier) now
  counts chains; the ranges counts table adds `orphan_chains` beside `orphan_clusters`.
- A new public column (`n_segments`) and a new config field (`orphan_chain_gap`).
- Not done here: raising LTRharvest's maximum LTR length (backlog 21.2), which would
  move some orphans, such as long-LTR proviruses, into the LTR-flanked tier instead.

## Validation

Two checks with known answers, kept outside the pipeline (no QC table).

**Answer key: LTR-flanked proviruses with their grouping removed.** Each element's
hits lose their `Parent` and go through `cluster_orphan_hits` and
`chain_orphan_clusters` at 3 kb, without the element guard (every gap inside an element
overlaps it). An element whose hits form one chain is recovered; a chain holding hits
of two elements is a wrong join. Elements with two or more overlap clusters:

| Genome | Elements tested | Recovered as one chain | Wrong joins |
|---|---|---|---|
| *Antrozous pallidus* | 673 | 93.0% | 0.11% |
| *Desmodus rotundus* | 284 | 86.3% | 0% |
| *Homo sapiens* | 1,781 | 97.1% | 0.04% |
| *Molossus molossus* | 813 | 93.1% | 0.27% |
| *Mus musculus* | 2,874 | 95.3% | 0.16% |

At gap 0 no element is recovered and none is wrongly joined, as expected.

**Spike-in: aged proviruses planted in a synthetic genome.** The same run at gap 0
and gap 3,000, counting catalog loci on each detected insert:

| Planted insert | Detected | Loci per insert, gap 0 (median, mean) | Gap 3,000 | Inserts with a `full` locus, gap 0 | Gap 3,000 |
|---|---|---|---|---|---|
| gag-pol-env, no LTRs | 81 | 4, 4.11 | 1, 1.01 | 19 | 70 |
| gag-pol-env with LTRs | 292 | 5, 4.66 | 1, 1.18 | 65 | 231 |
| gag-pol | 48 | 3, 2.75 | 1, 1.00 | 1 | 4 |
| env | 47 | 1, 1.85 | 1, 1.00 | 1 | 3 |

No locus spans two inserts. The inserts lie at least 87 kb apart, so this run cannot
test joins between neighbouring proviruses; the answer key covers that. The few
partial inserts with a `full` locus have that locus inside the insert itself (probe
cross-hits, already seen at gap 0), not joined to a neighbour. Genus calls are
unchanged or better (0.96 to 0.98 for inserts with LTRs).

**Model-5 rerun.** Ranges analysis onward on the five model genomes, before and after:

| Genome | Orphan loci | `full` orphans | Out of order, chained orphans (LTR-flanked) | Mosaic, chained orphans (LTR-flanked) |
|---|---|---|---|---|
| *Antrozous pallidus* | 2,975 to 1,516 | 0 to 63 | 0.6% (0.5%) | 5.7% (8.6%) |
| *Desmodus rotundus* | 1,679 to 925 | 0 to 34 | 0% (0.4%) | 14.9% (6.0%) |
| *Homo sapiens* | 6,074 to 3,133 | 1 to 159 | 0.9% (2.2%) | 6.1% (4.7%) |
| *Molossus molossus* | 3,919 to 1,621 | 0 to 207 | 2.0% (1.4%) | 8.6% (3.6%) |
| *Mus musculus* | 16,918 to 8,671 | 12 to 351 | 5.9% (0.6%) | 11.9% (4.2%) |

Rates are over multi-gene loci. LTR-flanked loci are unchanged and no catalog records
overlap. Out-of-order chains stay near the LTR-flanked rate except in *Mus*, the
densest ERV genome here, where about 100 chains (5%) are the estimated wrong joins; a
solo LTR between two copies does not block a join, as only LTR elements do. The higher
mosaic rate is mostly real recombinants: in *Mus*, 137 of 146 LTR-flanked mosaics and
179 of 233 orphan mosaics share one composition, a Betaretrovirus core with a
Gammaretrovirus envelope, an env swap known from the literature (Henzy and Johnson
2013); in *Desmodus* every mosaic of both tiers is Alpha with Gamma.
