"""Unit tests for combining the NCBI reference with the curated set (ADR-029).

The NCBI part is fetched once and pinned; the curated part is committed. The
combined package must hold both, refuse anything that would make a protein or a
taxon ambiguous, and record where each part came from.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import taxonomy_reference_combine as trc

from log import PipelineError

NCBI_CSV = (
    "accession,taxon,gene,defline\n"
    "NP_1.1,Gammaretrovirus,POL,pol protein [Murine leukemia virus]\n"
)
NCBI_TAXONOMY = (
    "name\tparent\trank\n"
    "Retroviridae\t\tfamily\n"
    "Orthoretrovirinae\tRetroviridae\tsubfamily\n"
    "Gammaretrovirus\tOrthoretrovirinae\tgenus\n"
)
CURATED_CSV = (
    "accession,taxon,gene,defline\n"
    "CAA73251.1,ERV-L,POL,Pro-Pol-dUTPase polyprotein [MuERV-L]\n"
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path: Path) -> dict:
    """A one-protein NCBI package and a one-protein curated set."""
    ncbi = tmp_path / "ncbi"
    ncbi.mkdir()
    _write(ncbi / "retro_reference.faa", ">NP_1.1\nMKVL\n")
    _write(ncbi / "retro_reference.csv", NCBI_CSV)
    _write(ncbi / "taxonomy.tsv", NCBI_TAXONOMY)
    _write(ncbi / "manifest.yaml", "total_proteins: 1\n")
    return {
        "ncbi_dir": ncbi,
        "curated": trc.CuratedFiles(
            faa=_write(tmp_path / "curated.faa", ">CAA73251.1\nMRGG\n"),
            csv=_write(tmp_path / "curated.csv", CURATED_CSV),
            taxonomy=_write(
                tmp_path / "curated_taxonomy.tsv",
                "name\tparent\trank\nERV-L\tRetroviridae\tgenus\n",
            ),
            erv_class=_write(
                tmp_path / "erv_class.tsv", "genus\terv_class\nERV-L\tClass III\n"
            ),
        ),
        "out_dir": tmp_path / "combined",
    }


class TestCombine:
    def test_both_parts_reach_the_combined_package(self, inputs) -> None:
        trc.combine(**inputs)
        out = inputs["out_dir"]
        faa = (out / "retro_reference.faa").read_text(encoding="utf-8")
        assert ">NP_1.1" in faa
        assert ">CAA73251.1" in faa
        csv_lines = (
            (out / "retro_reference.csv").read_text(encoding="utf-8").splitlines()
        )
        assert csv_lines[0] == "accession,taxon,gene,defline"
        assert [line.split(",")[1] for line in csv_lines[1:]] == [
            "Gammaretrovirus",
            "ERV-L",
        ]

    def test_the_curated_taxon_joins_the_taxonomy(self, inputs) -> None:
        trc.combine(**inputs)
        rows = (
            (inputs["out_dir"] / "taxonomy.tsv")
            .read_text(encoding="utf-8")
            .splitlines()
        )
        assert rows[-1] == "ERV-L\tRetroviridae\tgenus"
        assert len(rows) == 5  # header, three NCBI rows, one curated

    def test_erv_classes_are_copied(self, inputs) -> None:
        trc.combine(**inputs)
        copied = (inputs["out_dir"] / "erv_class.tsv").read_text(encoding="utf-8")
        assert "ERV-L\tClass III" in copied

    def test_the_manifest_names_both_sources(self, inputs) -> None:
        trc.combine(**inputs)
        manifest = (inputs["out_dir"] / "manifest.yaml").read_text(encoding="utf-8")
        assert "total_proteins: 2" in manifest
        assert "ncbi_proteins: 1" in manifest
        assert "  ERV-L: 1" in manifest
        assert "reference_csv_md5:" in manifest


class TestRefusals:
    def test_an_accession_in_both_parts_is_refused(self, inputs) -> None:
        _write(inputs["curated"].csv, NCBI_CSV.replace("Gammaretrovirus", "ERV-L"))
        _write(inputs["curated"].faa, ">NP_1.1\nMKVL\n")
        with pytest.raises(PipelineError, match=r"NP_1\.1"):
            trc.combine(**inputs)

    def test_a_curated_row_without_a_sequence_is_refused(self, inputs) -> None:
        _write(inputs["curated"].faa, ">SOMETHING_ELSE\nMRGG\n")
        with pytest.raises(PipelineError, match=r"CAA73251\.1"):
            trc.combine(**inputs)

    def test_a_taxon_ncbi_already_has_is_refused(self, inputs) -> None:
        _write(
            inputs["curated"].taxonomy,
            "name\tparent\trank\nGammaretrovirus\tRetroviridae\tgenus\n",
        )
        with pytest.raises(PipelineError, match="Gammaretrovirus"):
            trc.combine(**inputs)

    def test_a_parent_missing_from_the_taxonomy_is_refused(self, inputs) -> None:
        _write(
            inputs["curated"].taxonomy,
            "name\tparent\trank\nERV-L\tSpumaretrovirinae\tgenus\n",
        )
        with pytest.raises(PipelineError, match="Spumaretrovirinae"):
            trc.combine(**inputs)

    def test_a_curated_taxon_missing_from_the_taxonomy_is_refused(self, inputs) -> None:
        _write(inputs["curated"].csv, CURATED_CSV.replace("ERV-L", "ERV-K"))
        with pytest.raises(PipelineError, match="ERV-K"):
            trc.combine(**inputs)

    def test_a_curated_protein_in_an_ncbi_taxon_is_refused(self, inputs) -> None:
        _write(inputs["curated"].csv, CURATED_CSV.replace("ERV-L", "Gammaretrovirus"))
        with pytest.raises(PipelineError, match="Gammaretrovirus"):
            trc.combine(**inputs)

    def test_a_curated_taxon_without_an_erv_class_is_refused(self, inputs) -> None:
        _write(inputs["curated"].erv_class, "genus\terv_class\nLentivirus\tClass II\n")
        with pytest.raises(PipelineError, match="ERV-L"):
            trc.combine(**inputs)

    def test_a_taxonomy_row_listed_twice_is_refused(self, inputs) -> None:
        row = "ERV-L\tRetroviridae\tgenus\n"
        _write(inputs["curated"].taxonomy, "name\tparent\trank\n" + row + row)
        with pytest.raises(PipelineError, match="ERV-L"):
            trc.combine(**inputs)

    def test_an_empty_fasta_header_is_refused(self, inputs) -> None:
        _write(inputs["curated"].faa, ">CAA73251.1\nMRGG\n>\nMKK\n")
        with pytest.raises(PipelineError, match="empty"):
            trc.combine(**inputs)

    def test_a_curated_table_with_other_columns_is_refused(self, inputs) -> None:
        _write(
            inputs["curated"].csv,
            "accession,taxon,gene,defline,source\nCAA73251.1,ERV-L,POL,pol [MuERV-L],x\n",
        )
        with pytest.raises(PipelineError, match="source"):
            trc.combine(**inputs)


class TestRobustness:
    def test_a_curated_taxon_may_sit_under_another_curated_taxon(self, inputs) -> None:
        _write(
            inputs["curated"].taxonomy,
            "name\tparent\trank\nERV-L\tRetroviridae\tgenus\nMERVL\tERV-L\tspecies\n",
        )
        trc.combine(**inputs)
        rows = (inputs["out_dir"] / "taxonomy.tsv").read_text(encoding="utf-8")
        assert "MERVL\tERV-L\tspecies" in rows

    def test_an_ncbi_fasta_without_a_final_newline_keeps_records_apart(
        self, inputs
    ) -> None:
        _write(inputs["ncbi_dir"] / "retro_reference.faa", ">NP_1.1\nMKVL")
        trc.combine(**inputs)
        lines = (inputs["out_dir"] / "retro_reference.faa").read_text(encoding="utf-8")
        assert ">CAA73251.1" in lines.splitlines()

    def test_the_manifest_fingerprints_every_curated_file(self, inputs) -> None:
        trc.combine(**inputs)
        manifest = (inputs["out_dir"] / "manifest.yaml").read_text(encoding="utf-8")
        for key in ("curated_faa_md5", "curated_csv_md5", "curated_taxonomy_md5"):
            assert f"{key}:" in manifest


def test_the_committed_curated_set_is_consistent() -> None:
    """The files in data/config pass the same checks the rule applies."""
    config = Path(__file__).resolve().parents[2] / "data" / "config"
    rows = trc.read_csv_rows(config / "curated_reference.csv")
    trc.check_sequences(rows, trc.fasta_ids(config / "curated_reference.faa"))
    assert {r["taxon"] for r in rows} == {"ERV-L"}
    # ERV-L carries no gene of its own: a gene only one taxon has would call
    # that taxon on its own (auto_diagnostic in the classifier).
    assert {r["gene"] for r in rows} <= {"POL", "GAG"}


def test_the_committed_curated_set_holds_only_deposited_proteins() -> None:
    """No experimental proteins in the committed set (ADR-029 amendment, 2026-12-13).

    Every curated protein is a GenBank protein as its authors deposited it, never a
    translation we made or a frame-repaired model, whose stops show up as X.
    """
    config = Path(__file__).resolve().parents[2] / "data" / "config"
    sequences = _fasta_sequences(config / "curated_reference.faa")
    for accession, sequence in sequences.items():
        # GenBank protein ids: three letters, then five digits (older) or seven.
        assert re.fullmatch(r"[A-Z]{3}(\d{5}|\d{7})\.\d+", accession), accession
        assert "X" not in sequence, accession
        assert "*" not in sequence, accession


def _fasta_sequences(path: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            sequences[name] = ""
        else:
            sequences[name] += line.strip()
    return sequences
