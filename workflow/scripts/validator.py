"""Input checks the launcher runs before a pipeline run.

The preflight (config schema, tools, Pfam library) always runs; the slower
validation (NCBI probe lookups, genome FASTAs) and the confirmation prompt are
skipped with `-skp`.
"""

# -------------------
# DEPENDENCIES
# -------------------

import csv
import logging
import os
import shutil
import sys
import time
from pathlib import Path

import pandas as pd
import pandera as pa
import yamale
from Bio import Entrez, SeqIO

import defaults
import stages

# The Pfam check reuses the subset builder's own accession logic, so the preflight
# and the rule cannot disagree about what "missing" means.
sys.path.insert(0, str(Path(__file__).resolve().parent / "domains"))
from subset_pfam import missing_accessions, missing_message, wanted_accessions

# Likewise the genome check reads the file the normalizer rule links `{genome}.fa`
# to, chosen by that rule's own picker.
sys.path.insert(0, str(Path(__file__).resolve().parent / "blast_search"))
from genome_fasta_normalizer import pick_canonical_source

logger = logging.getLogger(__name__)

# Stages whose inputs come from NCBI: the slow probe check and the API-key prompt
# only serve these.
NCBI_STAGES = ("--download-genomes", "--probe-extractor", "--build-reference")
# Stages that read the curated Pfam subset: the preflight checks the library first.
PFAM_STAGES = ("--domain-scan", "--classify")

# -----------------------------
# YAML VALIDATION
# -----------------------------

# Keys that older configs carry, and what replaced them. The strict schema rejects
# them anyway; this turns "unexpected key" into something a user can act on.
RETIRED_KEYS: dict[tuple[str, ...], str] = {
    (
        "display",
        "display_snakemake_info",
    ): "display.verbosity (quiet | normal | verbose)",
    (
        "display",
        "display_operation_info",
    ): "display.verbosity: verbose shows the detail",
    ("display", "display_requests_warning"): (
        "display.verbosity: retries show at verbose, a failed fetch is always an error"
    ),
    ("logging",): "nothing: the terminal colours are fixed now (ADR-021)",
    (
        "plots",
        "circle_plot_bitscore_threshold",
    ): "nothing: the circle-plot stage was removed",
    ("parameters", "probe_to_pair"): "nothing: the probe-pair stage was removed",
    ("parameters", "pair_max_gap"): "nothing: the probe-pair stage was removed",
}


def _value_at(config: dict[str, object], path: tuple[str, ...]) -> object:
    """The value at a key path, or None when any key on the way is missing."""
    node: object = config
    for key in path:
        node = node.get(key) if isinstance(node, dict) else None
        if node is None:
            return None
    return node


def retired_key_messages(config: dict[str, object]) -> list[str]:
    """One message per retired key present in `config`, naming its replacement.

    A retired key set to null (a bare `key:` in YAML) counts as absent.
    """
    return [
        f"Config key `{'.'.join(path)}` was retired; delete it. Replaced by: "
        f"{replacement}. See docs/configuration.md."
        for path, replacement in RETIRED_KEYS.items()
        if _value_at(config, path) is not None
    ]


# -----------------------------
# THE THREE GENE LISTS (ADR-022)
# -----------------------------

_MAIN_PROBES = ("parameters", "main_probes")
# The two newer lists, and what happens while a config does not set them.
_GENE_LIST_FALLBACKS: dict[tuple[str, ...], str] = {
    ("parameters", "gene_order"): (
        "canonical_order compares each locus's genes with the order of main_probes "
        "({order}), which is rarely their 5' to 3' order"
    ),
    ("classification", "gene_priority"): (
        "the locus call ranks genes in the order of main_probes ({order})"
    ),
}
_GENE_LISTS = (_MAIN_PROBES, *_GENE_LIST_FALLBACKS)


def _gene_list(config: dict[str, object], path: tuple[str, ...]) -> list[str]:
    """The gene names at a config path; an absent or non-list value is no names."""
    value = _value_at(config, path)
    return [str(name) for name in value] if isinstance(value, list) else []


def _list_errors(key: str, names: list[str]) -> list[str]:
    """What is wrong with one gene list: a repeated name, or one not in upper case."""
    errors = []
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        errors.append(
            f"Config list `{key}` repeats {', '.join(repeated)}; list each gene once."
        )
    not_upper = [name for name in names if name != name.upper()]
    if not_upper:
        errors.append(
            f"Config list `{key}` has names that are not upper case "
            f"({', '.join(not_upper)}); the pipeline upper-cases probe names."
        )
    return errors


def gene_list_errors(config: dict[str, object]) -> list[str]:
    """Problems in the three gene lists that must stop a run.

    The R and the Python halves of the pipeline read these lists separately, and
    they agree only on unique, upper-case names.
    """
    return [
        error
        for path in _GENE_LISTS
        for error in _list_errors(".".join(path), _gene_list(config, path))
    ]


def gene_list_notes(config: dict[str, object], probes: set[str] | None) -> list[str]:
    """Things about the gene lists worth a warning, not a stop.

    A list the config does not set falls back to ``main_probes``, and the note
    says what that means. A listed name that is not a probe is probably a typo.

    Args:
        config: The loaded configuration.
        probes: The probe table's upper-cased gene names, or None when the table
            could not be read (the names are then not checked).
    """
    main_order = ", ".join(_gene_list(config, _MAIN_PROBES))
    notes = []
    for path in _GENE_LISTS:
        key, names = ".".join(path), _gene_list(config, path)
        fallback = _GENE_LIST_FALLBACKS.get(path)
        if fallback and not names:
            consequence = fallback.format(order=main_order)
            notes.append(
                f"Config list `{key}` is not set: {consequence}. Add it to the "
                'config (docs/configuration.md, "The three gene lists").'
            )
        unknown = [] if probes is None else [n for n in names if n not in probes]
        if unknown:
            notes.append(
                f"Config list `{key}` names {', '.join(unknown)}, which the probe "
                "table does not contain."
            )
    return notes


def dfam_filter_notes(
    chosen: list[stages.Stage], config: dict[str, object]
) -> list[str]:
    """A note when ranges analysis will run with Dfam off, so no LTR element is filtered.

    With Dfam on, elements whose LTR arms are LINE, SINE or DNA repeats leave the LTR
    set before it is built (ADR-026). With it off they stay, and their arms seed the
    solo-LTR search, which then counts every L1 or Alu copy as a solo LTR. The run
    works either way, so this is a warning and never a stop. It fires for ranges
    analysis and for the solo stage, where the inflated counts show (ranges analysis
    may rerun upstream of it without being chosen); one note however many of them
    are chosen, none otherwise.

    Args:
        chosen: The stages this run asks for.
        config: The loaded configuration; an unset switch counts as off.
    """
    affected = {"ranges_analysis", "solo_ltr_detector"}
    if not any(affected & set(stage.targets) for stage in chosen):
        return []
    solo = config.get("solo_ltr")
    families = solo.get("families") if isinstance(solo, dict) else None
    if isinstance(families, dict) and families.get("dfam"):
        return []
    return [
        "Dfam is off (`solo_ltr.families.dfam`): LTR elements whose arms are LINE, "
        "SINE or DNA repeats are not filtered out, so their arms seed the solo-LTR "
        "search and inflate the solo counts. Set it to true and run --download-dfam "
        "once to filter them (ADR-026)."
    ]


def probe_names(csv_file: str | Path) -> set[str] | None:
    """The probe table's gene names, upper-cased as the pipeline uses them.

    Names are not trimmed, because the pipeline does not trim them either. None
    when the table cannot be read or has no ``Probe`` column; the probe CSV
    check reports that.
    """
    try:
        with Path(csv_file).open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if "Probe" not in (reader.fieldnames or []):
                return None
            return {row["Probe"].upper() for row in reader if row["Probe"]}
    except (OSError, UnicodeDecodeError, csv.Error):
        return None


def yaml_validator(yaml_file: str | Path, yaml_schema: str) -> bool:
    """Check the YAML configuration file against a Yamale schema.

    Retired keys are reported first, as errors; the schema is checked only
    when there are none. Each schema error is logged as a warning.

    Args:
        yaml_file: Path to the YAML configuration file.
        yaml_schema: Path to the YAML schema file.

    Returns:
        True if the configuration is valid, False otherwise.
    """
    try:
        schema = yamale.make_schema(yaml_schema)
        data = yamale.make_data(yaml_file)
        retired = retired_key_messages(data[0][0])
        for message in retired:
            logger.error(message)
        if retired:
            return False
        yamale.validate(schema, data)
        logger.info("YAML configuration file is valid.")
        return True

    except yamale.YamaleError as e:
        for results in e.results:
            for error in results.errors:
                logger.warning(f"Configuration error: {error}")
        return False


# -----------------------------
# CSV VALIDATION
# -----------------------------


def _ncbi_has_protein(accession: str) -> bool:
    """Whether NCBI's protein database knows `accession`; 0.3 s per lookup.

    A lookup that fails for any reason (network, NCBI error) counts as not
    found: the probe CSV then fails validation, which is the safe side.
    """
    time.sleep(0.3)
    Entrez.email = defaults.ENTREZ_EMAIL
    try:
        with Entrez.esearch(db="protein", term=accession) as handle:  # type: ignore[no-untyped-call]
            record = Entrez.read(handle)  # type: ignore[no-untyped-call]
            return int(record["Count"]) > 0
    except Exception:  # any failure reads as "not found" (docstring)
        return False


def check_ncbi(series: pd.Series) -> pd.Series:
    """Check if accession IDs exist in the NCBI protein database.

    Its name appears in the schema's error message ("<Check check_ncbi>").
    """
    logger.debug("Checking NCBI entries...")
    return series.apply(_ncbi_has_protein)


def _probe_csv_schema() -> pa.DataFrameSchema:
    """Every probe CSV column present and filled; accessions known to NCBI."""
    return pa.DataFrameSchema(  # type: ignore[no-untyped-call]
        {
            "Label": pa.Column(str, nullable=False),
            "Name": pa.Column(str, nullable=False),
            "Abbreviation": pa.Column(str, nullable=False),
            "Probe": pa.Column(str, nullable=False),
            "Accession": pa.Column(
                str, nullable=False, checks=pa.Check(check_ncbi, element_wise=False)
            ),
        }
    )


def csv_validator(csv_file: str) -> bool:
    """Check the probe CSV for its required columns and NCBI accessions.

    Every column (Label, Name, Abbreviation, Probe, Accession) must be
    present and filled, and every accession must be found in the NCBI
    protein database (`_ncbi_has_protein`).

    Args:
        csv_file: Path to the probe CSV.

    Returns:
        True if the CSV passes, False otherwise (the reason is logged as a
        warning).

    Raises:
        pandas.errors.ParserError: If the CSV content is malformed.
    """
    try:
        _probe_csv_schema().validate(pd.read_csv(csv_file))
    except (pa.errors.SchemaError, FileNotFoundError, KeyError) as e:
        logger.warning(f"CSV input error: {e}")
        return False
    logger.info("CSV input file is valid.")
    return True


# -----------------------------
# FASTA VALIDATION
# -----------------------------


def genome_fasta(species_dir: Path, genome: str) -> str:
    """The FASTA file a genome's `{genome}.fa` stands for, before any run.

    The `genome_fasta_normalizer_setup` rule links `{genome}.fa` to a file
    with another extension in its `EXT_PREFERENCE` when no `.fa` exists; this is the file
    that link will point at. Nothing in `species_dir` is changed.

    Args:
        species_dir: The folder that holds the genome FASTA files.
        genome: The genome name, which is the FASTA file's stem.

    Returns:
        The chosen file's path, or the `{genome}.fa` path when there is none
        yet (the FASTA check then reports it missing).

    Raises:
        RuntimeError: When the files are ambiguous; `preflight` stops the run on
            that before validation gets here.
    """
    try:
        return str(pick_canonical_source(species_dir, genome))
    except FileNotFoundError:
        return str(species_dir / f"{genome}.fa")


def ambiguous_genomes(species_dir: Path, genomes: list[str]) -> list[str]:
    """Why each genome's FASTA files cannot be told apart, one message each.

    The normalizer rule refuses the same cases, but Snakemake runs it only while
    `{genome}.fa` is missing, so a `.fa` link contradicting the file beside it
    would be used as it is. A genome with no file yet is not a problem here:
    the downloader or the FASTA check deals with it.
    """
    problems = (_ambiguity(species_dir, genome) for genome in genomes)
    return [problem for problem in problems if problem]


def _ambiguity(species_dir: Path, genome: str) -> str | None:
    """The normalizer's refusal for this genome's files, or None when it has none."""
    try:
        pick_canonical_source(species_dir, genome)
    except FileNotFoundError:
        return None
    except RuntimeError as ambiguous:
        return str(ambiguous)
    return None


def fasta_validator(fasta_file: str) -> bool:
    """Check that a FASTA file exists, holds records, and every record has an ID.

    Args:
        fasta_file: Path to the FASTA file.

    Returns:
        True if valid, False otherwise (the reason is logged as a warning).
    """
    if not Path(fasta_file).exists():
        logger.warning(f"FASTA file does not exist: {fasta_file}")
        return False

    try:
        records = list(SeqIO.parse(fasta_file, "fasta"))  # type: ignore[no-untyped-call]
        if not records:
            logger.warning("FASTA file is empty or has no valid records.")
            return False

        for i, record in enumerate(records):
            if not record.id:
                logger.warning(f"Record {i + 1} is missing a header.")
                return False

        logger.info(f"FASTA file {fasta_file} is valid.")
        return True

    except Exception as e:
        logger.warning(f"Error parsing FASTA: {e}")
        return False


# -----------------------------
# PREFLIGHT: FAST CHECKS THAT ALWAYS RUN
# -----------------------------


def missing_tools(tools: list[str]) -> list[str]:
    """The executables in `tools` that are not on PATH."""
    return [tool for tool in tools if shutil.which(tool) is None]


def pfam_problem(hmm_path: Path, classes_tsv: Path) -> str | None:
    """Why the Pfam library cannot serve the curated table, or None if it can.

    A library that is not there yet is not a problem: the pinned release will be
    downloaded (and the heavy-rule guard asks for --download-hmm first).
    """
    if not hmm_path.exists():
        return None
    missing = missing_accessions(hmm_path, wanted_accessions(classes_tsv))
    return missing_message(missing, hmm_path) if missing else None


def uses_pfam(chosen: list[stages.Stage]) -> bool:
    """Whether any chosen stage reads the curated Pfam subset."""
    return any(stage.flag in PFAM_STAGES for stage in chosen)


def _tools_problem(chosen: list[stages.Stage]) -> str | None:
    """What to do about the tools the chosen stages call but cannot find."""
    absent = missing_tools(["snakemake", *stages.tools(chosen)])
    if not absent:
        return None
    return (
        f"Not installed: {', '.join(absent)}. Activate the RetroSeek conda "
        "environment, or add them with `make env-update`."
    )


def _pfam_library_problem(chosen: list[stages.Stage]) -> str | None:
    """The Pfam library's problem, for stages that read the curated subset."""
    if not uses_pfam(chosen):
        return None
    logger.info("Checking the Pfam library against the curated table...")
    return pfam_problem(
        Path(defaults.PATH_DICT["HMM_PROFILE_DIR"]) / "Pfam-A.hmm",
        Path(defaults.PFAM_DOMAIN_CLASSES),
    )


def _report(*problems: str | None) -> bool:
    """Log each problem as an error; True when there was none."""
    found = [problem for problem in problems if problem]
    for problem in found:
        logger.error(problem)
    return not found


def preflight(chosen: list[stages.Stage]) -> bool:
    """Checks that take seconds and save hours; `-skp` does not skip them.

    The config against its schema, the tools the chosen stages call, genome
    FASTA files that cannot be told apart, the three gene lists, and, for stages
    that read the curated Pfam subset, the Pfam library itself. Schema problems
    are logged by `yaml_validator`, the others as errors, each check's before the
    next starts. Gene-list notes (a list not set, a name that is no probe) are
    warnings and do not stop the run. The same goes for the Dfam note (Dfam off,
    so LTR elements are not filtered).
    """
    schema_ok = yaml_validator(
        yaml_schema=str(Path(defaults.PATH_DICT["CONFIG_DIR"]) / "schema.yaml"),
        yaml_file=defaults.CONFIG_FILE,
    )
    # One statement per check, in this order: each logs before the next runs, and
    # every check runs even when an earlier one failed.
    tools_ok = _report(_tools_problem(chosen))
    species_db = Path(defaults.PATH_DICT["SPECIES_DB"])
    genomes_ok = _report(*ambiguous_genomes(species_db, defaults.SPECIES))
    genes_ok = _report(*gene_list_errors(defaults.config))
    for note in gene_list_notes(defaults.config, probe_names(defaults.PROBE_CSV)):
        logger.warning(note)
    for note in dfam_filter_notes(chosen, defaults.config):
        logger.warning(note)
    pfam_ok = _report(_pfam_library_problem(chosen))
    return schema_ok and tools_ok and genomes_ok and genes_ok and pfam_ok


# -----------------------------
# INTERACTIVE PROMPTS
# -----------------------------


def ask(question: str, default: str = "") -> str:
    """Ask the user a question, falling back to `default` when nobody answers.

    Unattended runs (CI, an agent, `nohup`) have no terminal attached, so a
    bare `input()` raises EOFError and takes the whole pipeline down before
    Snakemake is ever reached. An empty answer means the same thing as no
    answer at all: use the default.

    Args:
        question: Prompt shown to the user.
        default: Answer to assume when the user just hits enter, or when there
            is no terminal to ask.

    Returns:
        The user's answer, or `default`.
    """
    try:
        return input(question) or default
    except EOFError:
        logger.info("No terminal attached. Continuing with the default answer.")
        return default


# -----------------------------
# NCBI API KEY VALIDATION
# -----------------------------


def validate_ncbi_key() -> None:
    """Make sure an NCBI API key is set in the environment, prompting if it is not.

    An empty answer skips it with a warning: NCBI retrievals then run slower.
    """
    if "NCBI_API_KEY" not in os.environ:
        logger.warning(
            'No NCBI API key found. You can set it with: export NCBI_API_KEY="your_api_key".'
        )
        if api_key := ask("Enter your NCBI API key [Leave empty to skip]: "):
            os.environ["NCBI_API_KEY"] = api_key
            logger.info("NCBI API key set in environment variables.")
        else:
            logger.warning("No NCBI API key provided. Expect slower NCBI retrievals.")
    else:
        logger.info("NCBI API key is set in the environment variables.")


# -----------------------------
# MASTER VALIDATION ENTRYPOINT
# -----------------------------


def main_validator(fasta_files: list[str] | None, chosen: list[stages.Stage]) -> bool:
    """Run the slow checks that `-skp` skips.

    These are NCBI lookups of every probe accession and the API-key prompt (only
    for stages that talk to NCBI), and the genome FASTAs (only when no species
    map is configured).

    Args:
        fasta_files: The genome FASTA files to check, or None.
        chosen: The stages about to run.

    Returns:
        True if all checks pass, False otherwise.
    """
    logger.debug("Starting input validation process...")
    uses_ncbi = any(stage.flag in NCBI_STAGES for stage in chosen)

    csv_ok = (
        csv_validator(csv_file=defaults.config["input"]["probe_csv"])
        if uses_ncbi
        else True
    )

    if not defaults.USE_SPECIES_DICT and fasta_files:
        fasta_results = [fasta_validator(f) for f in fasta_files]
        fasta_ok = all(fasta_results)
    else:
        fasta_ok = True

    if uses_ncbi:
        validate_ncbi_key()

    return all([csv_ok, fasta_ok])


# -----------------------------
# INTERACTIVE CONFIRMATION
# -----------------------------


def green_light(all_valid: bool) -> bool:
    """Ask the user to confirm the run, once all validations have passed.

    Failed validation returns False without asking. The answer is Y or N
    (either case, Y by default); any other answer asks again.

    Args:
        all_valid: Whether all validations were successful.

    Returns:
        True if the user wants to proceed, False otherwise.
    """
    if not all_valid:
        logger.error(
            "Validation failed; the reasons are listed above. Nothing was run."
        )
        return False

    logger.info("Validation passed.")
    time.sleep(0.1)

    proceed = ask("Proceed [Y/n]: ", default="Y")
    if proceed.upper() == "Y":
        logger.info(
            "RetroSeek started. Depending on your system, this may take some time."
        )
        return True
    if proceed.upper() == "N":
        logger.warning("Workflow aborted by user.")
        return False
    logger.warning("Invalid input. Please try again.")
    return green_light(all_valid)


# -----------------------------
# ENTRYPOINT
# -----------------------------


def validation_run(
    chosen: list[stages.Stage], fasta_files: list[str] | None = None
) -> bool:
    """The slow, skippable validation, then the confirmation prompt.

    Args:
        chosen: The stages about to run.
        fasta_files: The genome FASTA files to check. Defaults to none.

    Returns:
        True if validation passes and the user confirms the run, False
        otherwise.
    """
    all_valid = main_validator(fasta_files=fasta_files or [], chosen=chosen)

    return green_light(all_valid=all_valid)
