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
# Fails (PipelineError) on anything that would make a call ambiguous: a protein
# in both parts, a curated row without a sequence, a curated taxon NCBI already
# has, or a curated taxon with no place in the taxonomy.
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
    """The rows of a reference table (accession, taxon, gene, defline)."""
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def read_tsv_rows(path: Path) -> list[dict[str, str]]:
    """The rows of a taxonomy table (name, parent, rank)."""
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_ids(path: Path) -> list[str]:
    """The sequence ids of a FASTA file: the first word of each header."""
    with path.open(encoding="utf-8") as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def check_sequences(rows: list[dict[str, str]], ids: list[str]) -> None:
    """Every table row has exactly one sequence, and every sequence a row."""
    named = [r["accession"] for r in rows]
    missing = sorted(set(named) - set(ids))
    unlisted = sorted(set(ids) - set(named))
    repeated = sorted(a for a, n in Counter(ids + named).items() if n > 2)
    if missing or unlisted or repeated:
        raise PipelineError(
            f"Curated proteins and their table disagree: no sequence for {missing}, "
            f"no table row for {unlisted}, listed twice: {repeated}.",
            hint=FIX_CURATED,
        )


def check_no_shared_accessions(
    ncbi: list[dict[str, str]], curated: list[dict[str, str]]
) -> None:
    """A protein must belong to one part, or its taxon would be ambiguous."""
    shared = sorted({r["accession"] for r in ncbi} & {r["accession"] for r in curated})
    if shared:
        raise PipelineError(
            f"Curated proteins already in the NCBI reference: {shared}.",
            hint=FIX_CURATED,
        )


def merge_taxonomy(
    ncbi: list[dict[str, str]],
    curated: list[dict[str, str]],
    curated_taxa: set[str],
) -> list[dict[str, str]]:
    """The NCBI taxonomy plus the curated taxa, each under a known parent."""
    known = {r["name"] for r in ncbi}
    clash = sorted(r["name"] for r in curated if r["name"] in known)
    orphaned = sorted(r["parent"] for r in curated if r["parent"] not in known)
    unplaced = sorted(curated_taxa - known - {r["name"] for r in curated})
    if clash or orphaned or unplaced:
        raise PipelineError(
            f"Curated taxonomy does not fit the NCBI one: already there {clash}, "
            f"unknown parents {orphaned}, taxa with no row {unplaced}.",
            hint=FIX_CURATED,
        )
    return ncbi + curated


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
    curated_csv: Path,
    n_ncbi: int,
    curated: list[dict[str, str]],
) -> None:
    """Provenance: what each part contributed, and the hash the classifier reports."""
    by_taxon = Counter(r["taxon"] for r in curated)
    lines = [
        "# RetroSeek classification reference: NCBI part plus curated part (ADR-029)",
        f"total_proteins: {n_ncbi + len(curated)}",
        f"reference_csv_md5: {_md5(out / 'retro_reference.csv')}",
        f"ncbi_proteins: {n_ncbi}",
        f"ncbi_manifest_md5: {_md5(ncbi_dir / 'manifest.yaml')}",
        f"curated_csv_md5: {_md5(curated_csv)}",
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
    taxonomy = merge_taxonomy(
        read_tsv_rows(ncbi_dir / "taxonomy.tsv"),
        read_tsv_rows(curated.taxonomy),
        {r["taxon"] for r in curated_rows},
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    faa_parts = [ncbi_dir / "retro_reference.faa", curated.faa]
    (out_dir / "retro_reference.faa").write_text(
        "".join(p.read_text(encoding="utf-8") for p in faa_parts), encoding="utf-8"
    )
    _write_csv(out_dir / "retro_reference.csv", ncbi_rows + curated_rows)
    _write_tsv(out_dir / "taxonomy.tsv", taxonomy)
    shutil.copyfile(curated.erv_class, out_dir / "erv_class.tsv")
    write_manifest(out_dir, ncbi_dir, curated.csv, len(ncbi_rows), curated_rows)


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
