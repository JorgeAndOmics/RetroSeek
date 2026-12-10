# =============================================================================
# taxonomy_reference_combine.py
# =============================================================================
# The classification reference in two parts (ADR-029): the proteins fetched from
# NCBI RefSeq once and pinned, and a small curated set committed in data/config
# for lineages RefSeq does not hold (ERV-L, which has no exogenous virus). This
# script writes the package the classifier reads: both protein sets, one table,
# one taxonomy, the ERV classes and a manifest naming each part.
#
# Kept apart from the NCBI build on purpose: editing the curated set reruns only
# this local step, never the network fetch, which would not return the same
# proteins twice.
#
# Fails (PipelineError) on anything that would make a call ambiguous or blank: a
# protein in both parts, a curated row without exactly one sequence, a curated
# taxon NCBI already has, a curated taxon with no place in the taxonomy or no
# ERV class.
# =============================================================================

"""Combine the pinned NCBI reference with the committed curated proteins."""

from __future__ import annotations

import argparse
import csv
import hashlib
import logging
import shutil
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from log import OK, PipelineError, job_logging, run_main

logger = logging.getLogger(__name__)

REFERENCE_COLUMNS = ["accession", "taxon", "gene", "defline"]
FIX_CURATED = "Fix data/config/curated_reference.* or curated_taxonomy.tsv."


@dataclass(frozen=True)
class CuratedFiles:
    """The committed part of the reference, all in data/config.

    Attributes:
        faa: The curated proteins, one FASTA record per accession.
        csv: Their table, with the same columns as the NCBI one.
        taxonomy: Where each curated taxon sits (name, parent, rank).
        erv_class: The ERV class of every genus, NCBI and curated.
    """

    faa: Path
    csv: Path
    taxonomy: Path
    erv_class: Path


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    """The rows of a reference table; its columns must be exactly REFERENCE_COLUMNS."""
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
    if reader.fieldnames != REFERENCE_COLUMNS:
        raise PipelineError(
            f"{path.name} has columns {reader.fieldnames}, expected {REFERENCE_COLUMNS}.",
            hint=FIX_CURATED,
        )
    return rows


def read_tsv_rows(path: Path) -> list[dict[str, str]]:
    """The rows of a taxonomy table (name, parent, rank)."""
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_ids(path: Path) -> list[str]:
    """The sequence ids of a FASTA file: the first word of each header."""
    with path.open(encoding="utf-8") as fh:
        headers = [line[1:].split() for line in fh if line.startswith(">")]
    if not all(headers):
        raise PipelineError(f"{path.name} has an empty FASTA header.", hint=FIX_CURATED)
    return [words[0] for words in headers]


def _repeated(values: list[str]) -> list[str]:
    return sorted(v for v, n in Counter(values).items() if n > 1)


def check_sequences(rows: list[dict[str, str]], ids: list[str]) -> None:
    """Every table row has exactly one sequence, and every sequence one row."""
    named = [r["accession"] for r in rows]
    problems = {
        "no sequence for": sorted(set(named) - set(ids)),
        "no table row for": sorted(set(ids) - set(named)),
        "two sequences for": _repeated(ids),
        "two table rows for": _repeated(named),
    }
    _raise_if_any("Curated proteins and their table disagree", problems)


def check_no_shared_accessions(
    ncbi: list[dict[str, str]], curated: list[dict[str, str]]
) -> None:
    """A protein must belong to one part, or its taxon would be ambiguous."""
    shared = sorted({r["accession"] for r in ncbi} & {r["accession"] for r in curated})
    _raise_if_any("Curated proteins clash with NCBI", {"already in NCBI": shared})


def merge_taxonomy(
    ncbi: list[dict[str, str]],
    curated: list[dict[str, str]],
    curated_taxa: set[str],
) -> list[dict[str, str]]:
    """The NCBI taxonomy plus the curated taxa, each placed once under a known parent.

    A curated taxon may sit under an NCBI node or under another curated taxon, but
    must not be an NCBI taxon itself: its proteins would then mix with RefSeq's.
    """
    ncbi_names = {r["name"] for r in ncbi}
    curated_names = [r["name"] for r in curated]
    known = ncbi_names | set(curated_names)
    problems = {
        "already in NCBI": sorted((set(curated_names) | curated_taxa) & ncbi_names),
        "listed twice": _repeated(curated_names),
        "unknown parent": sorted(
            r["parent"] for r in curated if r["parent"] not in known
        ),
        "no taxonomy row": sorted(curated_taxa - known),
    }
    _raise_if_any("Curated taxonomy does not fit the NCBI one", problems)
    return ncbi + curated


def check_erv_classes(erv_class: Path, curated_taxa: set[str]) -> None:
    """Every curated taxon has an ERV class, or its loci would get a blank one."""
    classed = {r["genus"] for r in read_tsv_rows(erv_class)}
    _raise_if_any(
        "ERV classes incomplete", {"no ERV class for": sorted(curated_taxa - classed)}
    )


def _raise_if_any(what: str, problems: dict[str, list[str]]) -> None:
    """One error naming every problem found, or nothing when all lists are empty."""
    found = [f"{label} {items}" for label, items in problems.items() if items]
    if found:
        raise PipelineError(f"{what}: {'; '.join(found)}.", hint=FIX_CURATED)


def _concatenate_fasta(parts: list[Path], out: Path) -> None:
    """Join FASTA files so a part without a final newline never fuses two records."""
    texts = [p.read_text(encoding="utf-8") for p in parts]
    out.write_text(
        "".join(t if t.endswith("\n") else t + "\n" for t in texts), encoding="utf-8"
    )


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=REFERENCE_COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["name", "parent", "rank"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def _md5(path: Path) -> str:
    # A fingerprint for provenance, not a security check.
    return hashlib.md5(path.read_bytes(), usedforsecurity=False).hexdigest()


def write_manifest(
    out: Path,
    ncbi_dir: Path,
    curated: CuratedFiles,
    n_ncbi: int,
    curated_rows: list[dict[str, str]],
) -> None:
    """Provenance: a fingerprint of every input file, and what each part added."""
    by_taxon = Counter(r["taxon"] for r in curated_rows)
    lines = [
        "# RetroSeek classification reference: NCBI part plus curated part (ADR-029)",
        f"total_proteins: {n_ncbi + len(curated_rows)}",
        f"reference_csv_md5: {_md5(out / 'retro_reference.csv')}",
        f"reference_faa_md5: {_md5(out / 'retro_reference.faa')}",
        f"ncbi_proteins: {n_ncbi}",
        f"ncbi_manifest_md5: {_md5(ncbi_dir / 'manifest.yaml')}",
        f"curated_faa_md5: {_md5(curated.faa)}",
        f"curated_csv_md5: {_md5(curated.csv)}",
        f"curated_taxonomy_md5: {_md5(curated.taxonomy)}",
        f"erv_class_md5: {_md5(curated.erv_class)}",
        "curated_taxa:",
    ]
    lines += [f"  {taxon}: {n}" for taxon, n in sorted(by_taxon.items())]
    (out / "manifest.yaml").write_text("\n".join(lines) + "\n", encoding="utf-8")


def combine(ncbi_dir: Path, curated: CuratedFiles, out_dir: Path) -> None:
    """Write the combined reference package into out_dir; see the module header."""
    ncbi_rows = read_csv_rows(ncbi_dir / "retro_reference.csv")
    curated_rows = read_csv_rows(curated.csv)
    check_sequences(curated_rows, fasta_ids(curated.faa))
    check_no_shared_accessions(ncbi_rows, curated_rows)
    curated_taxa = {r["taxon"] for r in curated_rows}
    taxonomy = merge_taxonomy(
        read_tsv_rows(ncbi_dir / "taxonomy.tsv"),
        read_tsv_rows(curated.taxonomy),
        curated_taxa,
    )
    check_erv_classes(curated.erv_class, curated_taxa)

    out_dir.mkdir(parents=True, exist_ok=True)
    _concatenate_fasta(
        [ncbi_dir / "retro_reference.faa", curated.faa], out_dir / "retro_reference.faa"
    )
    _write_csv(out_dir / "retro_reference.csv", ncbi_rows + curated_rows)
    _write_tsv(out_dir / "taxonomy.tsv", taxonomy)
    shutil.copyfile(curated.erv_class, out_dir / "erv_class.tsv")
    write_manifest(out_dir, ncbi_dir, curated, len(ncbi_rows), curated_rows)


def main(argv: list[str] | None = None) -> None:
    """Command-line entry: combine the two parts of the reference."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--ncbi-dir", type=Path, required=True, help="the pinned NCBI package"
    )
    p.add_argument("--curated-faa", type=Path, required=True)
    p.add_argument("--curated-csv", type=Path, required=True)
    p.add_argument("--curated-taxonomy", type=Path, required=True)
    p.add_argument("--erv-class", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--log", type=Path, help="job log (the Snakemake log: path)")
    a = p.parse_args(argv)
    job_logging(a.log, "taxonomy_reference_combined")
    curated = CuratedFiles(
        a.curated_faa, a.curated_csv, a.curated_taxonomy, a.erv_class
    )
    combine(a.ncbi_dir, curated, a.out_dir)
    logger.log(OK, "combined reference written to %s", a.out_dir)


if __name__ == "__main__":
    run_main(main)
