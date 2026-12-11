# Pipeline flow

How RetroSeek goes from genomes and probes to classified ERV loci, solo LTRs, hotspots
and figures. Rule names are the Snakemake rules in `workflow/Snakefile`; the flags in
brackets are the launcher stages (`./RetroSeek -h`). Every box is one rule or one
group of rules (a per-genome `*_setup` worker and its aggregate).

## 1. Overview

```mermaid
flowchart TD
    IN["Inputs: genome accessions, probe CSV, config"]

    subgraph PREP ["Preparation: download and index"]
        P1["Genomes and BLAST databases"]
        P2["Reference data: Pfam, Dfam, taxonomy reference"]
    end

    subgraph DISC ["Discovery"]
        D1["LTR candidates and domains<br/>LTRharvest, LTRdigest"]
        D2["Homology search<br/>tBLASTn of every probe vs every genome"]
    end

    FILT{"Dfam on?"}
    FILTR["Dfam filter: drop LTR elements<br/>whose arms are LINE, SINE or DNA"]

    RA["Range analysis<br/>hits x LTR elements"]
    ELH["LTR-flanked hits<br/>inside an LTR element"]
    ORP["Orphan hits<br/>outside every element"]

    DOM["Domain scan: curated Pfam domains per locus"]
    CLS["Classification: genus per locus<br/>blastx + placement on gene trees"]
    CAT[("Catalog: one table of every locus")]

    SOLO["Solo-LTR detection<br/>bait, blastn, subtraction, families"]
    HOT["Hotspot detection<br/>negative-binomial GLM per window"]
    PLOTS["Figures and reports<br/>global, taxonomy, placement, solo, highlights"]
    LOSS["Loss analysis<br/>what each stage keeps"]

    IN --> PREP
    PREP --> DISC
    D1 --> FILT
    D2 --> RA
    FILT -- yes --> FILTR --> RA
    FILT -- no --> RA
    D1 --> RA
    RA --> ELH
    RA --> ORP
    ELH --> DOM
    ORP --> DOM
    DOM --> CLS --> CAT
    CAT --> SOLO
    RA --> SOLO
    CAT --> HOT
    RA -. "hotspot.input: original" .-> HOT
    CAT --> PLOTS
    SOLO --> PLOTS
    HOT --> PLOTS
    RA --> LOSS
    CAT --> LOSS
```

## 2. Detail A: from genomes to range analysis

Launcher stages: `--download-genomes`, `--download-hmm`, `--download-dfam`,
`--build-reference`, `--probe-extractor`, `--blast-dbs`, `--suffix-arrays`,
`--ltr-candidates`, `--ltr-domains`, `--blast`, `--ranges-analysis`.

```mermaid
flowchart TD
    ACC["Genome accessions (config.species)"]
    PROBES["Probe CSV: retroviral proteins per gene"]

    subgraph PREP ["Acquire and prepare"]
        GDL["genome_downloader<br/>NCBI datasets"]
        GNORM["genome_fasta_normalizer<br/>clean FASTA names"]
        BDB["blast_db_generator<br/>makeblastdb"]
        LIDX["ltr_index_generator<br/>gt suffixerator"]
        PEX["probe_extractor<br/>Entrez fetch to probe_dict"]
        DFD["dfam_downloader<br/>Dfam curated models, optional"]
    end

    subgraph LTRS ["LTR discovery"]
        LHV["ltr_harvester<br/>gt ltrharvest: LTR pairs"]
        LDG["ltr_digester<br/>gt ltrdigest: domains, polypurine tracts"]
    end

    subgraph HOM ["Homology search"]
        FBL["full_genome_blaster<br/>tBLASTn, every probe x genome"]
        PKL["blast_pkl2parquet<br/>checkpoint: which genomes have hits"]
        SEG["species_segmenter<br/>segment hits by probe type"]
    end

    AF["ltr_arm_filter<br/>only if Dfam on: cluster arms, label with Dfam,<br/>drop elements with a LINE, SINE or DNA arm"]

    RA["ranges_analysis.R<br/>filter hits, reduce, overlap with LTR elements"]
    TRK["Tracks: original, element_hits, orphans, flanking_ltr"]
    RTB["Tables: final_loci, homology_loci, ltr_structure,<br/>counts, overlap matrix"]

    ACC --> GDL --> GNORM
    GNORM --> BDB
    GNORM --> LIDX
    PROBES --> PEX
    LIDX --> LHV --> LDG
    PEX --> FBL
    BDB --> FBL
    FBL --> PKL --> SEG

    LDG --> AF
    SEG --> AF
    DFD --> AF
    AF -. "verdicts" .-> RA
    LDG --> RA
    SEG --> RA
    PEX --> RA
    RA --> TRK
    RA --> RTB
```

## 3. Detail B: from range analysis to the catalog and its figures

Launcher stages: `--domain-scan`, `--classify`, `--segment`, `--generate-global-plots`,
`--placement-trees`. The genome FASTA is read by the domain scan and both
classification rules (not drawn, to keep the arrows readable).

```mermaid
flowchart TD
    TRK["Tracks: element_hits and orphans (from range analysis)"]
    RTB["Range-analysis tables"]

    subgraph REF ["Reference data (built once)"]
        PFH["pfam_hmm_downloader"]
        PFS["pfam_subset_builder<br/>curated domain subset"]
        TREF["taxonomy_reference<br/>NCBI RefSeq proteins and taxonomy (network)"]
        TCUR["taxonomy_reference_combined<br/>plus the curated ERV-L proteins, ERV classes"]
        TREFT["taxonomy_reference_trees<br/>per-gene placement trees"]
    end

    DSC["domain_scanner<br/>hmmsearch of curated Pfam domains, per locus"]

    subgraph CLS ["Classification: genus per locus"]
        TCL["taxonomy_classify<br/>LTR-flanked loci: blastx + EPA-ng placement"]
        TOR["taxonomy_orphans<br/>orphan loci, same method"]
    end

    CATLG[("catalog.csv<br/>every locus: coordinates, genus, domains, confidence")]

    subgraph OUT ["Figures and reports"]
        PFIG["placement_figures<br/>gappa heat trees, EDPL"]
        PCOPH["placement_cophylogeny<br/>ERV tree vs host tree"]
        FIGS["taxonomy_plot_generator, taxonomy_segments,<br/>highlights_generator, erv_like_plot_generator"]
        GLOB["plot_generator, stage_plot_generator<br/>global figures"]
        LOSSA["loss_analysis<br/>per-stage funnel, novel candidates"]
    end

    PFH --> PFS --> DSC
    TRK --> DSC
    DSC --> TCL
    DSC --> TOR
    TRK --> TCL
    TRK --> TOR
    TREFT --> TCL
    TREFT --> TOR
    TREF --> TCUR --> TREFT
    TCL --> CATLG
    TOR --> CATLG

    TCL --> PFIG --> PCOPH
    TOR --> PFIG
    CATLG --> FIGS
    CATLG --> LOSSA
    RTB --> LOSSA
    RTB --> GLOB
```

## 4. Detail C: solo LTRs and hotspots

Launcher stages: `--solo-ltr-detector`, `--hotspot-detection`. The solo stage reads what range
analysis and classification wrote and can add its solos to the catalog. Hotspots count
one event per catalog locus by default (ADR-012); `hotspot.input: original` counts raw hits instead.

```mermaid
flowchart TD
    FLK["flanking_ltr track<br/>both arms of every LTR element"]
    LCI[("Catalog loci<br/>which elements host an ERV")]
    ORPH["Orphan track"]
    LDG["LTRdigest elements"]
    DFD["dfam_downloader, optional"]

    SBB["solo_bait_builder<br/>arms of ERV-bearing elements, long enough"]
    SFAM["solo_family_builder, solo_family_pooled<br/>cd-hit-est LTR families"]
    SFD["solo_family_dfam<br/>Dfam class per family, optional"]
    SBL["solo_blaster<br/>blastn of the bait against the genome"]
    SFI["solo_finder<br/>subtract: intact, mono-LTR at orphan, solo"]
    SAN["solo_annotator<br/>genus by homology, ratios, per-class counts"]
    STR["solo_tree<br/>evidence tree: mafft, iqtree"]
    SPL["solo_plot_generator, solo_plot_summary<br/>PDFs"]

    HSD["hotspot_detector<br/>deterministic negative-binomial GLM per window"]
    HPLOT["Hotspot tables and figures"]

    FLK --> SBB
    LCI --> SBB
    SBB --> SFAM
    SFAM --> SFD
    DFD --> SFD
    SBB --> SBL --> SFI
    LDG --> SFI
    ORPH --> SFI
    LCI --> SFI
    SFI --> SAN
    SFAM --> SAN
    SFD -.-> SAN
    SAN --> STR --> SPL
    SAN -. "if classification.include_solo_ltr" .-> LCI

    LCI --> HSD
    ORIG["original track: raw hits, if hotspot.input is original"] -.-> HSD
    HSD --> HPLOT
```

## 5. Reading the diagrams

- **Solid arrow**: the rule needs the other's output. **Dashed arrow**: optional (a
  switch in the config), or a setting rather than a file.
- **`blast_pkl2parquet` is a checkpoint**: only after it has run does Snakemake know
  which genomes have hits, so the stages after it are listed per genome that has any.
- **The catalog is built after range analysis.** That is why the Dfam filter cannot read
  it and instead labels every LTR element that overlaps a probe hit (ADR-026).
- **Heavy rules** (genome download, probe extraction, tBLASTn, LTR index, LTRharvest,
  LTRdigest, Pfam download) are never rerun by `--downstream`; the launcher's guard
  stops a run that would start one (see `docs/usage.md`).
- **Orphans** are ERV hits outside every LTR element. Overlapping hits form one piece
  (ADR-010), neighbouring pieces on one strand join into one provirus (ADR-027), and each
  orphan provirus is classified by its own sequence like an LTR-flanked locus.
- **Solo LTRs** are found by subtraction, not classification: every copy of a
  known-retroviral LTR minus the copies that are demonstrably something else
  (ADR-017, `docs/solo_ltr.md`).
