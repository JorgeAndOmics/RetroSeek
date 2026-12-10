[![portfolio](https://img.shields.io/badge/my_portfolio-000?style=for-the-badge&logo=ko-fi&logoColor=white)](https://github.com/JorgeAndOmics?tab=repositories)
[![linkedin](https://img.shields.io/badge/linkedin-0A66C2?style=for-the-badge&logo=linkedin&logoColor=white)](https://www.linkedin.com/in/jorge-gonzalez-garcia/)

![Logo](https://i.postimg.cc/Vs3JLfVM/High-Resolution-Color-Logo-cropped.png)

[![CI](https://github.com/JorgeAndOmics/RetroSeek/actions/workflows/ci.yml/badge.svg)](https://github.com/JorgeAndOmics/RetroSeek/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/Python-3.11-blue?logo=python&logoColor=white)
![R](https://img.shields.io/badge/R-4.3-blue?logo=r&logoColor=white)
![Snakemake](https://img.shields.io/badge/Snakemake-8%2B-brightgreen)
![Bioconductor](https://img.shields.io/badge/Bioconductor-R%20ecosystem-lightgrey?logo=r&logoColor=white)
![NCBI](https://img.shields.io/badge/NCBI-Entrez%20%26%20Datasets-lightblue)
![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)

# RetroSeek

**RetroSeek** is an end-to-end Snakemake pipeline that detects, categorises, and annotates endogenous retroviral (ERV) integrations across arbitrarily many host genomes in parallel. It combines configurable homology search (BLAST+), *de novo* LTR discovery with domain profiling (GenomeTools + Pfam), and R-based range analysis, producing publication-ready tracks, tables, and figures.

Built for reproducibility, resilience, and scalable execution on workstations, HPC clusters, and cloud environments.

## Quick start

```bash
# 1. Clone
git clone https://github.com/JorgeAndOmics/RetroSeek.git
cd RetroSeek

# 2. Create and activate the conda/mamba env (single env, all deps)
make env
conda activate RetroSeek

# 3. Configure
#    The defaults in data/config/config.yaml use repo-relative paths
#    (data/, results/, logs/) so the toy-genome smoke run works out of
#    the box. For production runs pointing at external storage:
cp data/config/config.example.yaml data/config/config.local.yaml
#    Edit data/config/config.local.yaml - set the four `root` paths and
#    `input.probe_csv` to your data, then pass --configfile to RetroSeek.
#    config.local.yaml is gitignored.
#    config.yaml is values-only; browse any field's docs in the terminal:
#      ./RetroSeek --config-help [KEY]   (see docs/configuration.md)

# 4. Run any stage via the CLI
./RetroSeek --probe-extractor
./RetroSeek --blast --cores all --configfile data/config/config.local.yaml
./RetroSeek --ranges-analysis --cores all --skip-validation

# 5. (Optional) Per-locus ERV taxonomic classification - build the reference
#    once, then assign each valid locus a calibrated genus call.
make reference            # or: ./RetroSeek --build-reference   (network)
./RetroSeek --classify --cores all --skip-validation

# 6. Or everything after the discovery searches, dry run first
./RetroSeek --downstream --configfile data/config/config.local.yaml -n
```

See [`docs/usage.md`](docs/usage.md) for full invocation reference, [`docs/architecture.md`](docs/architecture.md) for the pipeline design, and [`docs/development.md`](docs/development.md) for contributor setup.

## Features

- Automated genome acquisition via NCBI Datasets, with BLAST database and GenomeTools suffix-array generation per genome.
- Configurable homology-based search via BLAST+ and *de novo* LTR discovery via LTRharvest / LTRdigest, reconciled into high-confidence ERV candidate tracks.
- **Phylogenetic placement outputs**: the `.jplace` evidence behind every taxon call is published (iTOL-ready) rather than left in scratch, alongside per-genome heat-trees showing where a genome's ERV load sits on the retroviral phylogeny, EDPL placement-uncertainty tables, and a co-phylogeny comparison asking whether ERV complements track host ancestry. See [ADR-014](docs/adr/ADR-014-publishing-placement-evidence-and-cophylogeny.md).
- **Solo-LTR detection**, finding the single LTRs left behind when a provirus's two LTRs recombine and excise everything between them; genome-wide, such solos are thought to outnumber intact proviruses in mammals by one to two orders of magnitude. The LTR arms of ERV-bearing elements are used as `blastn` bait, and what is left after removing intact-element flanks and lone LTRs beside surviving coding sequence is a solo candidate. Not every bait arm is a retroviral LTR: some LTRharvest elements are pairs of LINE or SINE copies, whose arms catch thousands of non-retroviral repeats. The arms are therefore grouped into LTR families (`cd-hit-est`), optionally named with curated Dfam models, and solo candidates are reported per repeat class; the ERV LTR class is the retroviral solo count. Solos inherit taxonomy from the element whose arm matched them. See [`docs/solo_ltr.md`](docs/solo_ltr.md) and [ADR-023](docs/adr/ADR-023-ltr-families.md).
- **Per-locus taxonomic classification** assigning each valid ERV locus a calibrated **genus call** (rank, confidence, mosaic, ERV class) - POL/GAG by phylogenetic placement, weighted-LCA otherwise - against an independent, genus-comprehensive reference built from NCBI, plus curated GenBank proteins for ERV-L, the endogenous Class III lineage that has no exogenous virus ([ADR-029](docs/adr/ADR-029-ervl-reference.md)). Replaces best-bitscore probe-label transfer; the per-locus table is the genus-founded ERV assembly. Probe-/gene-agnostic and reproducible. See [`docs/taxonomy_classification/`](docs/taxonomy_classification/) and [ADR-007](docs/adr/ADR-007-taxonomic-classification.md).
- **Orphan provirus assembly**: proviruses whose LTRs are too old or too long to be paired are still reported whole. Their gene pieces join along one strand when they sit close together with no LTR element between them, so a locus count approximates integrations rather than gene fragments. See [ADR-027](docs/adr/ADR-027-orphan-provirus-assembly.md).
- Modular R analysis layer (GenomicRanges / plyranges) producing overlap matrices and hotspot detection (deterministic negative-binomial GLM).
- Configurable metadata aggregation across merged ranges (list / concatenate / best / majority / first / strict) so downstream code can choose lossless vs single-valued columns per field. See [`docs/configuration.md`](docs/configuration.md#aggregation-strategies) and [ADR-002](docs/adr/ADR-002-aggregation-strategies.md).
- Publication-ready figures: one multi-page vector PDF per stage in a single colour-blind-safe visual system, with host species on rows beside the host phylogeny ([visual style](docs/visual_style.md)).
- A readable run: one line per finished job, warnings and errors with their fix, a progress bar and a closing summary, while every job keeps its own complete log ([console style](docs/console_style.md)).
- Single-environment reproducibility (`data/config/environment.yml`) covering Python, R, Bioconductor, and all external bio tools.
- Intuitive CLI delegating to Snakemake - resume from checkpoints after interruption, compose with any Snakemake flag.

> **Feature maturity:** `--hotspot-detection` is *experimental* - functional but lightly tested and subject to change.

## Requirements

- **Mamba** (recommended) or **Conda**. No other system deps - the env provides BLAST+, GenomeTools, NCBI Datasets, Python 3.11, R 4.3, Bioconductor, and all libraries.
- A valid **email address for the NCBI Entrez API**, set under `execution.entrez_email` in `config.yaml` (required by NCBI ToS).
- Optional: an [NCBI API key](https://support.nlm.nih.gov/kbArticle/?pn=KA-05317) for faster remote queries.

## CLI

```
./RetroSeek [STAGE FLAGS] [RUN OPTIONS] [SNAKEMAKE OPTIONS]
```

Stages are grouped by phase (`./RetroSeek -h`). Any number of them can be combined:
they run as one Snakemake workflow, in dependency order.

| Phase | Flag | Stage |
|---|---|---|
| Setup | `--download-genomes` | Download genomes via NCBI Datasets |
| | `--download-hmm` | Fetch the pinned Pfam release |
| | `--download-dfam` | Fetch the pinned Dfam curated models (optional: LTR-family labels and the LTR-element filter) |
| | `--build-reference` | Build the classification reference (Entrez + placement trees; once) |
| | `--probe-extractor` | Fetch the probe sequences via Entrez |
| Indexing | `--blast-dbs` | BLAST nucleotide databases per genome |
| | `--suffix-arrays` | GenomeTools suffix arrays per genome |
| Discovery | `--ltr-candidates` | LTRharvest candidate discovery |
| | `--ltr-domains` | LTRdigest annotation of each element |
| | `--blast` | tBLASTn of every probe against every genome |
| Analysis | `--ranges-analysis` | Integrate BLAST + LTR evidence into element-hit and orphan tracks |
| | `--domain-scan` | Curated Pfam domains on element and orphan loci |
| | `--classify` | Per-locus ERV genus calls, IGV tracks, taxonomy and loss PDFs |
| | `--segment` | Split the catalog by taxon at `classification.segment_rank` |
| | `--solo-ltr-detector` | Solo-LTR detection with its evidence tree |
| | `--hotspot-detection` | Deterministic NB-GLM hotspot detection |
| | `--placement-trees` | Placement evidence: heat-trees and co-phylogeny |
| Figures | `--generate-global-plots` | Homology, integration and structure PDFs, and a short highlights PDF of the headline findings |

| Option | Meaning |
|---|---|
| `--downstream` | Every Analysis and Figures stage |
| `-skp`, `--skip-validation` | Skip the slow NCBI checks and prompts; the fast checks always run |
| `--allow-heavy` | Let a heavy search run although its stage was not requested |
| `--stop-on-error` | Stop at the first failed job (by default the rest finish) |
| `--config-help [KEY]` | Print documentation for a config field, then exit |

Before a run, the launcher checks the config, the tools and the Pfam library, and
refuses to start if a heavy search (LTRharvest, LTRdigest, tBLASTn, downloads) would
rerun without being asked for. Any other option is forwarded to Snakemake (e.g.
`-n`, `--cores`, `--profile`, `--latency-wait`). The command exits non-zero when
anything failed.

## Examples

Generate BLAST databases across all available cores:

```bash
./RetroSeek --blast-dbs --cores all
```

LTR candidate discovery, four genomes at a time, resume-friendly:

```bash
./RetroSeek --ltr-candidates --cores 4 --latency-wait 60
```

Integrate BLAST + LTR evidence using an HPC profile:

```bash
./RetroSeek --ranges-analysis --profile hpc_cluster --latency-wait 90
```

## Documentation

- [`docs/project_map.md`](docs/project_map.md) - the pipeline on one page: stages, outputs, and which file answers which question.
- [`docs/pipeline_flow.md`](docs/pipeline_flow.md) - flow diagrams: every rule from genomes to catalog, solos and hotspots.
- [`docs/architecture.md`](docs/architecture.md) - pipeline design, rule graph, data flow.
- [`docs/usage.md`](docs/usage.md) - CLI reference and configuration overview.
- [`docs/configuration.md`](docs/configuration.md) - field-by-field config reference.
- [`docs/solo_ltr.md`](docs/solo_ltr.md) - what a solo LTR is, why detecting one is a subtraction rather than a classification, and how the method is calibrated.
- [`docs/development.md`](docs/development.md) - contributor guide: env, TDD, branch rules, commit style.
- [`docs/adr/`](docs/adr/) - architectural decision records.
- [`CHANGELOG.md`](CHANGELOG.md) - released changes (Keep a Changelog format).

## Showcase

Figures are generated from a representative multi-genome run with **anonymised
demo labels** (`Species A...`, `Provirus A...`): real host and provirus names are
replaced, while retroviral genera, gene names (POL/GAG/ENV) and the underlying
distributions are kept. Regenerate them with
[`workflow/scripts/demo_figures.R`](workflow/scripts/demo_figures.R).

![Range counts per species](data/images/bar.png)
![Bitscore distribution per probe](data/images/raincloud.png)
![Provirus by species hit balloon plot](data/images/balloon.png)
![Provirus proportions waffle](data/images/waffle.png)
![Species to probe alluvial](data/images/sankey_a.png)
![ERV-like composition heatmap](data/images/erv_like_heatmap.png)

## Acknowledgements

![TCD](data/images/TCD.jpg)

Developed within the *Ní Leathlobhair* lab at Moyne Institute, Trinity College Dublin.

## Contributing

See [`docs/development.md`](docs/development.md) for workflow, branching, and commit conventions. Pull requests and questions welcome - please open a GitHub issue.

## License

[MIT](LICENSE)

## References

- Camacho, C. *et al.* (2009). BLAST+: Architecture and applications. *BMC Bioinformatics, 10*, 421. https://doi.org/10.1186/1471-2105-10-421
- Gremme, G., Steinbiss, S., & Kurtz, S. (2013). GenomeTools: A comprehensive software library for efficient processing of structured genome annotations. *IEEE/ACM TCBB, 10*(3), 645-656. https://doi.org/10.1109/TCBB.2013.68
- Sayers, E. W. *et al.* (2022). Database resources of the NCBI. *Nucleic Acids Research, 50*(D1), D20-D26. https://doi.org/10.1093/nar/gkab1112
- Huber, W. *et al.* (2015). Orchestrating high-throughput genomic analysis with Bioconductor. *Nature Methods, 12*(2), 115-121. https://doi.org/10.1038/nmeth.3252
- Mölder, F. *et al.* (2021). Sustainable data analysis with Snakemake. *F1000Research, 10*, 33. https://doi.org/10.12688/f1000research.29032.2
