"""Unit tests for the per-locus classifier internals (taxonomy_classify_loci).

These pin the data-derived, gene-agnostic contract: diagnostic genes are
discovered from the reference (never hard-coded), loci are grouped by their
LTR-element ``Parent``, and the assembled record carries the taxon-founded
structural metrics (completeness, canonical order, mosaic). A locus is 'resolved'
when its call lands on a declared axis taxon (ADR-008, rank-agnostic). A separate
test covers the gappa-output parser used by the placement branch.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, ClassVar

import pandas as pd
import pytest
import taxonomy_classify_loci as tcl
import taxonomy_lca as tlca
import taxonomy_placement as tplace

from log import PipelineError

# Default (retroviral-genus) axis used by most tests - matches the fallback taxonomy.
_AXIS = {
    "Alpharetrovirus",
    "Betaretrovirus",
    "Gammaretrovirus",
    "Deltaretrovirus",
    "Epsilonretrovirus",
    "Lentivirus",
    "Spumaretrovirus",
}


class TestAutoDiagnostic:
    def test_single_taxon_gene_is_diagnostic(self) -> None:
        gene_of = {"a1": "REX", "a2": "REX", "a3": "POL"}
        taxon_of = {
            "a1": "Deltaretrovirus",
            "a2": "Deltaretrovirus",
            "a3": "Gammaretrovirus",
        }
        diag = tcl.auto_diagnostic(gene_of, taxon_of)
        assert diag["REX"] == "Deltaretrovirus"

    def test_multi_taxon_gene_not_diagnostic(self) -> None:
        gene_of = {"a1": "POL", "a2": "POL"}
        taxon_of = {"a1": "Gammaretrovirus", "a2": "Betaretrovirus"}
        assert "POL" not in tcl.auto_diagnostic(gene_of, taxon_of)

    def test_other_catchall_never_diagnostic(self) -> None:
        gene_of = {"a1": "OTHER"}
        taxon_of = {"a1": "Lentivirus"}
        assert "OTHER" not in tcl.auto_diagnostic(gene_of, taxon_of)


class TestRefMaps:
    def test_returns_taxon_gene_maps_and_axis(self, tmp_path) -> None:
        csv = tmp_path / "retro_reference.csv"
        csv.write_text(
            "accession,taxon,gene,defline\n"
            "A1,Lentivirus,POL,pol protein\n"
            "A2,Gammaretrovirus,GAG,gag protein\n"
            "A3,Lentivirus,ENV,env protein\n",
            encoding="utf-8",
        )
        taxon_of, gene_of, axis = tcl._ref_maps(csv)
        assert taxon_of["A1"] == "Lentivirus"
        assert gene_of["A2"] == "GAG"
        # axis = the distinct declared reference taxa (any rank)
        assert axis == {"Lentivirus", "Gammaretrovirus"}


class TestLocusIds:
    """Ids are unique within a genome: each tier has its own letter (ADR-028)."""

    @staticmethod
    def _feats() -> list[dict[str, str]]:
        return [
            {
                "seqname": "chr1",
                "start": s,
                "end": e,
                "strand": "+",
                "gene": "POL",
                "parent": parent,
                "label": "",
            }
            for s, e, parent in (("1", "9", "a"), ("20", "29", "b"))
        ]

    def test_ltr_flanked_ids_start_with_l(self) -> None:
        assert [lc["id"] for lc in tcl.build_loci(self._feats())] == ["L0", "L1"]

    def test_orphan_ids_start_with_o(self) -> None:
        loci = tcl.build_loci(self._feats(), prefix=tcl.ID_PREFIX["orphan"])
        assert [lc["id"] for lc in loci] == ["O0", "O1"]

    def test_the_two_tiers_never_share_a_letter(self) -> None:
        assert len(set(tcl.ID_PREFIX.values())) == len(tcl.ID_PREFIX)

    def test_unknown_source_is_refused(self) -> None:
        parser = tcl._build_arg_parser()
        assert parser.parse_args(["x.gff3", "x.fna", "--source", "orphan"])
        with pytest.raises(SystemExit):
            parser.parse_args(["x.gff3", "x.fna", "--source", "orphans"])


class TestReferenceDatabase:
    """The blastx database always matches the reference it was built from."""

    def test_a_changed_reference_rebuilds_the_database(self, tmp_path: Path) -> None:
        faa = tmp_path / "ref.faa"
        db = tmp_path / "work" / "ref_db"
        db.parent.mkdir()
        faa.write_text(">A1\nMKVLAAGGHHKK\n", encoding="utf-8")
        tcl.build_db(faa, db)
        first = db.with_suffix(".pin").read_bytes()
        faa.write_text(">A1\nMKVLAAGGHHKK\n>B2\nMRGGQVPLRKDL\n", encoding="utf-8")
        tcl.build_db(faa, db)
        assert db.with_suffix(".pin").read_bytes() != first

    def test_ref_version_follows_the_sequences_too(self, tmp_path: Path) -> None:
        (tmp_path / "retro_reference.csv").write_text(
            "accession\nA1\n", encoding="utf-8"
        )
        (tmp_path / "retro_reference.faa").write_text(">A1\nMKV\n", encoding="utf-8")
        before = tcl._ref_version(tmp_path)
        (tmp_path / "retro_reference.faa").write_text(">A1\nMKW\n", encoding="utf-8")
        assert tcl._ref_version(tmp_path) != before


class TestBuildLoci:
    def test_features_group_by_parent(self) -> None:
        feats = [
            {
                "seqname": "chr1",
                "start": "100",
                "end": "200",
                "strand": "+",
                "gene": "POL",
                "parent": "retro1",
                "label": "MLV",
            },
            {
                "seqname": "chr1",
                "start": "210",
                "end": "300",
                "strand": "+",
                "gene": "GAG",
                "parent": "retro1",
                "label": "MLV",
            },
        ]
        loci = tcl.build_loci(feats)
        assert len(loci) == 1
        locus = loci[0]
        assert set(locus["genes"]) == {"POL", "GAG"}
        assert locus["start"] == 100
        assert locus["end"] == 300

    def test_parentless_features_become_own_locus(self) -> None:
        feats = [
            {
                "seqname": "chr1",
                "start": "1",
                "end": "9",
                "strand": "+",
                "gene": "POL",
                "parent": "",
                "label": "",
            },
            {
                "seqname": "chr1",
                "start": "20",
                "end": "29",
                "strand": "+",
                "gene": "POL",
                "parent": "",
                "label": "",
            },
        ]
        assert len(tcl.build_loci(feats)) == 2

    def test_same_gene_coords_merged_to_span(self) -> None:
        feats = [
            {
                "seqname": "chr1",
                "start": "100",
                "end": "150",
                "strand": "+",
                "gene": "POL",
                "parent": "r",
                "label": "",
            },
            {
                "seqname": "chr1",
                "start": "180",
                "end": "260",
                "strand": "+",
                "gene": "POL",
                "parent": "r",
                "label": "",
            },
        ]
        locus = tcl.build_loci(feats)[0]
        assert locus["genes"]["POL"] == (100, 260)


_GENE_ORDER = ["GAG", "POL", "ENV"]  # 5' to 3'
_MAIN_PROBES = ["POL", "GAG", "ENV"]  # the owner's list: POL first


class TestGeneLists:
    """Three lists, three jobs (ADR-022).

    ``main_probes`` says which genes are main, ``gene_priority`` which gene's
    call wins, ``gene_order`` how the genes lie 5' to 3'. They used to be one
    list, so a POL-first list (best calls) marked a textbook provirus as not
    canonical.
    """

    @staticmethod
    def _locus(genes: dict[str, tuple[int, int]], strand: str = "+", **extra) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": strand,
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "probe_label_set": "",
            **extra,
        }

    def _order(self, locus: dict, gene_order: list[str] | None = None) -> str:
        rec = tcl._assemble(
            [locus], {}, {}, "vTEST", _MAIN_PROBES, {}, 0.10, _AXIS,
            gene_order=gene_order or _GENE_ORDER,
        )[0]  # fmt: skip
        return rec["canonical_order"]

    def test_a_textbook_provirus_is_canonical_on_its_own_strand(self) -> None:
        forward = {"GAG": (100, 200), "POL": (300, 500), "ENV": (600, 700)}
        backward = {"ENV": (100, 200), "POL": (300, 500), "GAG": (600, 700)}
        assert self._order(self._locus(forward, "+")) == "True"
        assert self._order(self._locus(backward, "-")) == "True"

    def test_genes_running_against_the_strand_are_not_canonical(self) -> None:
        forward = {"GAG": (100, 200), "POL": (300, 500), "ENV": (600, 700)}
        assert self._order(self._locus(forward, "-")) == "False"

    def test_a_scrambled_provirus_is_not_canonical(self) -> None:
        scrambled = {"POL": (100, 200), "GAG": (300, 500), "ENV": (600, 700)}
        assert self._order(self._locus(scrambled, "+")) == "False"

    def test_a_provirus_and_its_mirror_image_get_the_same_answer(self) -> None:
        """Genes are ordered by their 5' end: the start on +, the end on -.

        PRO often sits inside the span of a POL polyprotein hit. Sorting both
        strands by start would call the plus-strand copy rearranged and its
        minus-strand mirror canonical.
        """
        order = ["GAG", "PRO", "POL", "ENV"]
        plus = {"GAG": (100, 200), "PRO": (250, 290), "POL": (240, 500)}
        # The same provirus mirrored around position 300.
        minus = {gene: (600 - end, 600 - start) for gene, (start, end) in plus.items()}
        assert self._order(self._locus(plus, "+"), order) == "False"
        assert self._order(self._locus(minus, "-"), order) == "False"
        nested_after = {"GAG": (100, 200), "POL": (240, 500), "PRO": (250, 290)}
        mirrored = {g: (600 - e, 600 - s) for g, (s, e) in nested_after.items()}
        assert (
            self._order(self._locus(nested_after, "+"), ["GAG", "POL", "PRO"]) == "True"
        )
        assert self._order(self._locus(mirrored, "-"), ["GAG", "POL", "PRO"]) == "True"

    def test_two_genes_are_enough_to_check(self) -> None:
        assert (
            self._order(self._locus({"GAG": (100, 200), "ENV": (600, 700)})) == "True"
        )
        assert (
            self._order(self._locus({"ENV": (100, 200), "GAG": (600, 700)})) == "False"
        )

    def test_fewer_than_two_listed_genes_cannot_be_checked(self) -> None:
        assert self._order(self._locus({"POL": (100, 200)})) == ""
        assert self._order(self._locus({"POL": (100, 200), "REC": (300, 400)})) == ""

    def test_a_tied_or_unknown_strand_cannot_be_checked(self) -> None:
        genes = {"GAG": (100, 200), "POL": (300, 500)}
        assert self._order(self._locus(genes, "+", strand_tie=True)) == ""
        assert self._order(self._locus(genes, "")) == ""

    def test_an_accessory_gene_can_take_part_in_the_order(self) -> None:
        locus = self._locus({"GAG": (100, 200), "PRO": (250, 290), "POL": (300, 500)})
        rec = tcl._assemble(
            [locus], {}, {}, "vTEST", _MAIN_PROBES, {}, 0.10, _AXIS,
            gene_order=["GAG", "PRO", "POL", "ENV"],
        )[0]  # fmt: skip
        assert rec["canonical_order"] == "True"
        assert rec["n_main_genes"] == "2"  # PRO orders, it does not count as main
        assert rec["completeness"] == f"{2 / 3:.3f}"

    def test_without_a_gene_order_the_main_list_is_used(self) -> None:
        locus = self._locus({"POL": (100, 200), "GAG": (300, 500)})
        rec = tcl._assemble([locus], {}, {}, "vTEST", _MAIN_PROBES, {}, 0.10, _AXIS)[0]
        assert rec["canonical_order"] == "True"  # POL then GAG, as MAIN lists them

    def test_the_winning_gene_follows_gene_priority_not_main_probes(self) -> None:
        locus = self._locus({"POL": (100, 200), "GAG": (300, 500)})
        hits = {
            "L0|POL": [("Gammaretrovirus", 100.0)],
            "L0|GAG": [("Betaretrovirus", 100.0)],
        }
        gag_first = ["GAG", "POL"]
        by_main = tcl._assemble([locus], hits, {}, "v", gag_first, {}, 0.10, _AXIS)[0]
        by_priority = tcl._assemble(
            [locus], hits, {}, "v", gag_first, {}, 0.10, _AXIS,
            gene_priority=["POL", "GAG"],
        )[0]  # fmt: skip
        assert by_main["taxon_call"] == "Betaretrovirus"
        assert by_priority["taxon_call"] == "Gammaretrovirus"

    def test_a_listed_gene_outranks_an_unlisted_one(self) -> None:
        # The priority list may be longer than main_probes: an unlisted gene must
        # still come after every listed one.
        locus = self._locus({"ENV": (100, 200), "REC": (300, 400)})
        hits = {
            "L0|ENV": [("Gammaretrovirus", 100.0)],
            "L0|REC": [("Betaretrovirus", 100.0)],
        }
        rec = tcl._assemble(
            [locus], hits, {}, "v", ["POL"], {}, 0.10, _AXIS,
            gene_priority=["POL", "GAG", "ENV"],
        )[0]  # fmt: skip
        assert rec["taxon_call"] == "Gammaretrovirus"

    def test_a_split_strand_vote_is_flagged_on_the_locus(self) -> None:
        feats = [
            {"seqname": "c", "start": "1", "end": "9", "strand": strand, "gene": gene,
             "parent": "r", "label": ""}
            for strand, gene in (("+", "GAG"), ("-", "POL"))
        ]  # fmt: skip
        assert tcl.build_loci(feats)[0]["strand_tie"] is True
        feats[1]["strand"] = "+"
        assert tcl.build_loci(feats)[0]["strand_tie"] is False

    def test_gene_lists_are_read_upper_cased_from_the_command_line(self) -> None:
        assert tcl._comma_list(" pol, gag,,ENV ") == ["POL", "GAG", "ENV"]
        assert tcl._comma_list("") == []


class TestAssembleStructure:
    def _locus(self, genes: dict[str, tuple[int, int]]) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "probe_label_set": "",
        }

    def test_completeness_and_the_locus_call(self) -> None:
        # Two of three main genes: 2/3 complete. (Gene order: TestGeneLists.)
        loci = [self._locus({"POL": (100, 200), "GAG": (210, 300)})]
        hits = {
            "L0|POL": [("Gammaretrovirus", 100.0)],
            "L0|GAG": [("Gammaretrovirus", 90.0)],
        }
        rec = tcl._assemble(
            loci, hits, {}, "vTEST", ["POL", "GAG", "ENV"], {}, 0.10, _AXIS
        )[0]
        assert rec["completeness"] == f"{2 / 3:.3f}"
        assert rec["n_main_genes"] == "2"
        assert rec["taxon_call"] == "Gammaretrovirus"
        assert rec["resolved"] == "True"
        assert rec["is_mosaic"] == "False"

    def test_mosaic_flagged_when_genes_disagree(self) -> None:
        loci = [self._locus({"POL": (100, 200), "GAG": (210, 300)})]
        hits = {
            "L0|POL": [("Gammaretrovirus", 100.0)],
            "L0|GAG": [("Betaretrovirus", 100.0)],
        }
        rec = tcl._assemble(loci, hits, {}, "vTEST", ["POL", "GAG"], {}, 0.10, _AXIS)[0]
        assert rec["is_mosaic"] == "True"
        assert "POL:Gammaretrovirus" in rec["mosaic_composition"]
        assert "GAG:Betaretrovirus" in rec["mosaic_composition"]

    def test_diagnostic_gene_calls_by_presence(self) -> None:
        loci = [self._locus({"REX": (100, 200)})]
        rec = tcl._assemble(
            loci, {}, {}, "vTEST", ["POL"], {"REX": "Deltaretrovirus"}, 0.10, _AXIS
        )[0]
        assert rec["taxon_call"] == "Deltaretrovirus"
        assert rec["method"] == "presence"


class TestAxisResolution:
    """A call is resolved when it lands on a declared axis taxon (ADR-008).

    The axis taxon may sit at any rank; there is no rank=='genus' test.
    Off-axis LCA-backoffs are recorded (taxon_call + rank) but not marked
    resolved.
    """

    def _locus(self, genes: dict[str, tuple[int, int]]) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "probe_label_set": "",
        }

    def test_axis_member_is_resolved(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        hits = {"L0|POL": [("Lentivirus", 100.0)]}
        rec = tcl._assemble(loci, hits, {}, "v", ["POL"], {}, 0.10, {"Lentivirus"})[0]
        assert rec["taxon_call"] == "Lentivirus"
        assert rec["resolved"] == "True"

    def test_backoff_off_axis_is_not_resolved(self) -> None:
        # Near-tie Gamma/Beta -> weighted-LCA backs off to Orthoretrovirinae
        # (a subfamily, NOT an axis member) -> recorded but resolved == False.
        loci = [self._locus({"POL": (100, 200)})]
        hits = {"L0|POL": [("Gammaretrovirus", 600.0), ("Betaretrovirus", 590.0)]}
        rec = tcl._assemble(loci, hits, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["taxon_call"] == "Orthoretrovirinae"
        assert rec["rank"] == "subfamily"
        assert rec["resolved"] == "False"

    def test_non_genus_axis_member_resolves(self, tmp_path) -> None:
        # A family-rank axis member (Bornaviridae) is a first-class resolved call -
        # the rank-agnostic guarantee. Requires the taxon in the loaded taxonomy.
        tsv = tmp_path / "taxonomy.tsv"
        tsv.write_text(
            "name\tparent\trank\nRiboviria\t\trealm\nBornaviridae\tRiboviria\tfamily\n",
            encoding="utf-8",
        )
        saved_parent, saved_rank = dict(tlca.RETRO_PARENT), dict(tlca.RANK_OF)
        try:
            tlca.load_taxonomy(tsv)
            loci = [self._locus({"POL": (100, 200)})]
            hits = {"L0|POL": [("Bornaviridae", 100.0)]}
            rec = tcl._assemble(
                loci, hits, {}, "v", ["POL"], {}, 0.10, {"Bornaviridae"}
            )[0]
            assert rec["taxon_call"] == "Bornaviridae"
            assert rec["rank"] == "family"
            assert rec["resolved"] == "True"
        finally:
            tlca.RETRO_PARENT, tlca.RANK_OF = saved_parent, saved_rank


class TestGappaParse:
    def test_parses_taxopath_and_confidence(self, tmp_path) -> None:
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text(
            "name\tLWR\taLWR\ttaxopath\n"
            "L0|POL\t0.9\t0.95\tRetroviridae;Orthoretrovirinae;Gammaretrovirus\n",
            encoding="utf-8",
        )
        parsed = tplace._parse_gappa(tsv)
        path, conf = parsed["L0|POL"]
        assert path.endswith("Gammaretrovirus")
        assert abs(conf - 0.95) < 1e-9

    def test_missing_file_returns_empty(self, tmp_path) -> None:
        assert tplace._parse_gappa(tmp_path / "nope.tsv") == {}

    def test_unreadable_confidence_reads_zero_and_is_reported(
        self, tmp_path, caplog: pytest.LogCaptureFixture
    ) -> None:
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text(
            "name\taLWR\ttaxopath\n"
            "L0|POL\tnan%\tRetroviridae\n"
            "L1|POL\t0,5\tRetroviridae\n"
            "L2|POL\t0.5\tRetroviridae\n",
            encoding="utf-8",
        )
        with caplog.at_level("WARNING"):
            parsed = tplace._parse_gappa(tsv)
        assert [parsed[q][1] for q in ("L0|POL", "L1|POL", "L2|POL")] == [0.0, 0.0, 0.5]
        assert "2 of 3" in caplog.text

    @pytest.mark.parametrize(
        "header",
        ["query\taLWR\ttaxopath", "name\taLWR\tpath", "name\tfract\ttaxopath"],
    )
    def test_a_header_without_its_columns_stops_the_job(
        self, tmp_path, header: str
    ) -> None:
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text(header + "\nL0|POL\t0.5\tRetroviridae\n")
        with pytest.raises(PipelineError, match=r"per_query\.tsv"):
            tplace._parse_gappa(tsv)

    def test_lwr_alone_is_enough(self, tmp_path) -> None:
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text("name\tLWR\ttaxopath\nL0|POL\t0.7\tRetroviridae\n")
        assert tplace._parse_gappa(tsv) == {"L0|POL": ("Retroviridae", 0.7)}

    def test_a_row_too_short_for_the_name_is_skipped(self, tmp_path) -> None:
        # gappa never writes one, but a truncated file must not raise IndexError
        # when `name` sits after `taxopath`.
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text(
            "taxopath\taLWR\tname\n"
            "Retroviridae\t0.5\n"
            "Retroviridae\t0.7\tL1|POL\n"
        )  # fmt: skip
        assert tplace._parse_gappa(tsv) == {"L1|POL": ("Retroviridae", 0.7)}

    def test_clean_table_logs_nothing(self, tmp_path, caplog) -> None:
        tsv = tmp_path / "per_query.tsv"
        tsv.write_text("name\taLWR\ttaxopath\nL0|POL\t0.5\tRetroviridae\n")
        with caplog.at_level("WARNING"):
            tplace._parse_gappa(tsv)
        assert caplog.text == ""


class TestPlaceableQuery:
    """A placement query needs enough informative sites to reach epa-ng.

    It must overlap the reference at >= _MIN_PLACEMENT_SITES standard-AA
    columns; degenerate rows (all-gap, all-X, or a single residue) crash epa-ng
    ('no non-gap sites'), so they are dropped and fall back to LCA.
    """

    def test_informative_site_count_ignores_gaps_and_ambiguous(self) -> None:
        assert tplace._informative_site_count("--M-K-P--") == 3
        assert tplace._informative_site_count("acdefg") == 6  # lowercase counts
        assert tplace._informative_site_count("---X-*.?-") == 0

    def test_enough_sites_is_placeable(self) -> None:
        assert tplace._is_placeable("A" * tplace._MIN_PLACEMENT_SITES)
        assert tplace._is_placeable(
            "-A-" * tplace._MIN_PLACEMENT_SITES
        )  # gaps interspersed

    def test_degenerate_rows_dropped(self) -> None:
        assert not tplace._is_placeable("---------")  # all gap
        assert not tplace._is_placeable("XXXX")  # translated all-stop -> X
        assert not tplace._is_placeable(
            "-" * 2000 + "F" + "-" * 800
        )  # the L8113 case: 1 site
        assert not tplace._is_placeable(
            "A" * (tplace._MIN_PLACEMENT_SITES - 1)
        )  # just under
        assert not tplace._is_placeable("")


class TestConfidenceTag:
    """confidence_tag (HC/LC) compares locus confidence with a threshold.

    The threshold is user-adjustable (classification.confidence_min, default
    0.5) and applies to every method alike.
    """

    def _locus(self, genes: dict[str, tuple[int, int]]) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "probe_label_set": "",
        }

    def test_clean_call_is_high_confidence(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        hits = {"L0|POL": [("Lentivirus", 100.0)]}  # single taxon -> conf 1.000
        rec = tcl._assemble(loci, hits, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["confidence"] == "1.000"
        assert rec["confidence_tag"] == "HC"

    def test_unclassified_is_low_confidence(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]  # no hits
        assert rec["taxon_call"] == tlca.UNCLASSIFIED
        assert rec["confidence"] == "0.000"
        assert rec["confidence_tag"] == "LC"

    def test_threshold_is_inclusive_at_boundary(self) -> None:
        # presence call has confidence exactly 1.000; threshold 1.0 -> still HC
        loci = [self._locus({"REX": (100, 200)})]
        rec = tcl._assemble(
            loci,
            {},
            {},
            "v",
            ["POL"],
            {"REX": "Deltaretrovirus"},
            0.10,
            _AXIS,
            confidence_min=1.0,
        )[0]
        assert rec["confidence"] == "1.000"
        assert rec["confidence_tag"] == "HC"

    def test_threshold_is_config_adjustable(self) -> None:
        # a clean 1.000 call tagged LC only under an (extreme) threshold above 1
        loci = [self._locus({"POL": (100, 200)})]
        hits = {"L0|POL": [("Lentivirus", 100.0)]}
        rec = tcl._assemble(
            loci, hits, {}, "v", ["POL"], {}, 0.10, _AXIS, confidence_min=1.5
        )[0]
        assert rec["confidence_tag"] == "LC"


class TestBlastxEvidenceAndSource:
    def _locus(self, genes: dict[str, tuple[int, int]]) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "probe_label_set": "",
        }

    def test_n_blastx_hits_counts_all_gene_hits(self) -> None:
        loci = [self._locus({"POL": (100, 200), "GAG": (210, 300)})]
        hits = {
            "L0|POL": [("Gammaretrovirus", 100.0), ("Gammaretrovirus", 90.0)],
            "L0|GAG": [("Gammaretrovirus", 80.0)],
        }
        rec = tcl._assemble(loci, hits, {}, "v", ["POL", "GAG"], {}, 0.10, _AXIS)[0]
        assert rec["n_blastx_hits"] == "3"

    def test_no_blastx_hit_is_zero(self) -> None:
        # the candidate-novel-retrovirus signal: valid structure, zero homology
        loci = [self._locus({"POL": (100, 200)})]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["n_blastx_hits"] == "0"

    def test_source_defaults_ltr_flanked(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["source"] == "ltr-flanked"

    def test_source_is_stamped(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        rec = tcl._assemble(
            loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS, source="orphan"
        )[0]
        assert rec["source"] == "orphan"


class TestStructureClass:
    """ADR-009: discrete full / partial / gene structural class over gene content.

    A single main gene is 'gene'; a multi-gene locus is 'full' once completeness
    clears structure_full_min, else 'partial'. Gene-content only, no LTR-pair term.
    """

    def _locus(self, genes: dict[str, tuple[int, int]]) -> dict:
        return {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": min(s for s, _ in genes.values()),
            "end": max(e for _, e in genes.values()),
            "genes": genes,
            "domain_tier": "domain_selected",
            "probe_label_set": "",
        }

    def test_single_main_gene_is_gene(self) -> None:
        loci = [self._locus({"POL": (100, 200)})]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL", "GAG", "ENV"], {}, 0.10, _AXIS)[
            0
        ]
        assert rec["structure_class"] == "gene"

    def test_all_main_genes_is_full_at_default_threshold(self) -> None:
        genes = {"POL": (100, 200), "GAG": (210, 300), "ENV": (310, 400)}
        loci = [self._locus(genes)]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL", "GAG", "ENV"], {}, 0.10, _AXIS)[
            0
        ]
        assert rec["completeness"] == "1.000"
        assert rec["structure_class"] == "full"  # completeness 1.0 >= 1.0 default

    def test_incomplete_multigene_is_partial_at_default(self) -> None:
        loci = [self._locus({"POL": (100, 200), "GAG": (210, 300)})]
        rec = tcl._assemble(loci, {}, {}, "v", ["POL", "GAG", "ENV"], {}, 0.10, _AXIS)[
            0
        ]
        assert rec["structure_class"] == "partial"  # 2/3 < 1.0

    def test_lower_threshold_promotes_partial_to_full(self) -> None:
        loci = [self._locus({"POL": (100, 200), "GAG": (210, 300)})]
        rec = tcl._assemble(
            loci,
            {},
            {},
            "v",
            ["POL", "GAG", "ENV"],
            {},
            0.10,
            _AXIS,
            structure_full_min=0.66,
        )[0]
        assert rec["structure_class"] == "full"  # 2/3 >= 0.66


class TestDomainEvidence:
    """Domain evidence comes from the domain scan, joined on `{seqname}|{parent}`.

    The scan is domains/scan_domains.py; a `domain_tier=` attribute on the track
    is not read.

    The column that matters most is `domain_source`: without it, 99.04% of
    `non_domain` rows meant "never assessed" and were indistinguishable from the
    292 that meant "assessed and empty".
    """

    def _feat(self, gene: str, start: str, end: str, parent: str) -> dict[str, str]:
        return {
            "seqname": "chr1",
            "start": start,
            "end": end,
            "strand": "+",
            "gene": gene,
            "parent": parent,
            "label": "MLV",
        }

    def _scan(
        self, tmp_path: Path, hits: list[dict[str, str]], scanned: list[str]
    ) -> tuple[Path, Path, Path]:
        parquet = tmp_path / "d.parquet"
        pd.DataFrame(
            hits, columns=["locus_id", "source", "pfam_acc", "pfam_name"]
        ).to_parquet(parquet, index=False)
        classes = tmp_path / "classes.tsv"
        classes.write_text(
            "pfam_acc\tpfam_name\tclass\n"
            "PF00665\trve\tretroviral_diagnostic\n"
            "PF02994\tTransposase_22\tnon_ltr\n"
        )
        roster = tmp_path / "scanned.txt"
        roster.write_text("\n".join(scanned) + "\n")
        return parquet, classes, roster

    def test_hit_sets_tier_evidence_and_names(self, tmp_path: Path) -> None:
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        args = self._scan(
            tmp_path,
            [
                {
                    "locus_id": "chr1|retro1",
                    "source": "ltr-flanked",
                    "pfam_acc": "PF00665",
                    "pfam_name": "rve",
                }
            ],
            ["chr1|retro1"],
        )
        tcl.annotate_loci_with_domains(loci, *args)
        assert loci[0]["domain_tier"] == "domain_selected"
        assert loci[0]["domain_evidence"] == "retroviral_diagnostic"
        assert loci[0]["domain_names"] == "rve"
        assert loci[0]["domain_source"] == "scan"

    def test_scanned_but_empty_is_non_domain_not_unscanned(
        self, tmp_path: Path
    ) -> None:
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        tcl.annotate_loci_with_domains(loci, *self._scan(tmp_path, [], ["chr1|retro1"]))
        assert loci[0]["domain_tier"] == "non_domain"
        assert loci[0]["domain_source"] == "scan"

    def test_locus_absent_from_the_roster_is_not_scanned(self, tmp_path: Path) -> None:
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        tcl.annotate_loci_with_domains(loci, *self._scan(tmp_path, [], []))
        assert loci[0]["domain_source"] == "not_scanned"

    def test_l1_domain_is_unlisted_not_selected(self, tmp_path: Path) -> None:
        """An L1 transposase domain is unlisted, not a selected POL domain.

        The retired regex matched `ase` against Transposase_22 and called it
        POL. Curation must place it in non_ltr, which is not a selected class.
        """
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        args = self._scan(
            tmp_path,
            [
                {
                    "locus_id": "chr1|retro1",
                    "source": "ltr-flanked",
                    "pfam_acc": "PF02994",
                    "pfam_name": "Transposase_22",
                }
            ],
            ["chr1|retro1"],
        )
        tcl.annotate_loci_with_domains(loci, *args)
        assert loci[0]["domain_evidence"] == "non_ltr"
        assert loci[0]["domain_tier"] == "domain_unlisted"

    def test_assemble_emits_all_four_columns(self, tmp_path: Path) -> None:
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        args = self._scan(
            tmp_path,
            [
                {
                    "locus_id": "chr1|retro1",
                    "source": "ltr-flanked",
                    "pfam_acc": "PF00665",
                    "pfam_name": "rve",
                }
            ],
            ["chr1|retro1"],
        )
        tcl.annotate_loci_with_domains(loci, *args)
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["domain_tier"] == "domain_selected"
        assert rec["domain_evidence"] == "retroviral_diagnostic"
        assert rec["domain_names"] == "rve"
        assert rec["domain_source"] == "scan"

    def test_unannotated_loci_report_not_scanned(self) -> None:
        """Running the classifier without a scan must say so, not claim absence."""
        loci = tcl.build_loci([self._feat("POL", "100", "200", "retro1")])
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["domain_source"] == "not_scanned"
        assert rec["domain_tier"] == "non_domain"


class TestOversized:
    """ADR-010: the `oversized` flag travels from orphan GFF3 to the output.

    The flag marks an orphan overlap-cluster wider than any real provirus. It
    rides the orphan GFF3, carries through build_loci, and is emitted.
    """

    def _feat(self, oversized: str) -> dict[str, str]:
        return {
            "seqname": "chr1",
            "start": "1",
            "end": "9",
            "strand": "+",
            "gene": "POL",
            "parent": "orphan_chr1_1",
            "label": "",
            "oversized": oversized,
        }

    def test_build_loci_carries_oversized(self) -> None:
        assert tcl.build_loci([self._feat("True")])[0]["oversized"] == "True"
        assert tcl.build_loci([self._feat("False")])[0]["oversized"] == "False"

    def test_missing_attr_defaults_false(self) -> None:
        feat = {
            "seqname": "chr1",
            "start": "1",
            "end": "9",
            "strand": "+",
            "gene": "POL",
            "parent": "",
            "label": "",
        }
        assert tcl.build_loci([feat])[0]["oversized"] == "False"

    def test_assemble_emits_oversized_and_in_schema(self) -> None:
        loci = tcl.build_loci([self._feat("True")])
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["oversized"] == "True"
        assert "oversized" in tcl.LOCI_COLUMNS


class TestNSegments:
    """ADR-027: an orphan chain's `n_segments` travels from GFF3 to the output.

    It counts the overlap clusters joined into one orphan provirus. LTR-flanked
    loci are grouped by their element, so they carry it blank.
    """

    def _feat(self, start: str, gene: str, n_segments: str) -> dict[str, str]:
        return {
            "seqname": "chr1",
            "start": start,
            "end": str(int(start) + 99),
            "strand": "+",
            "gene": gene,
            "parent": "orphan_chr1_1",
            "label": "",
            "oversized": "False",
            "n_segments": n_segments,
        }

    def test_a_chain_is_one_locus_with_its_segment_count(self) -> None:
        chain = [self._feat("1", "GAG", "2"), self._feat("500", "POL", "2")]
        loci = tcl.build_loci(chain)
        assert len(loci) == 1
        assert loci[0]["n_segments"] == "2"
        assert sorted(loci[0]["genes"]) == ["GAG", "POL"]

    def test_ltr_flanked_features_leave_it_blank(self) -> None:
        feat = self._feat("1", "POL", "")
        del feat["n_segments"]
        assert tcl.build_loci([feat])[0]["n_segments"] == ""

    def test_members_that_disagree_stop_the_run(self) -> None:
        # Two chains sharing one Parent would merge into one locus with a wrong
        # count; that can only come from a broken or hand-merged track.
        chain = [self._feat("1", "GAG", "2"), self._feat("500", "POL", "3")]
        with pytest.raises(PipelineError, match="n_segments"):
            tcl.build_loci(chain)

    def test_assemble_emits_n_segments_after_oversized(self) -> None:
        loci = tcl.build_loci([self._feat("1", "POL", "3")])
        rec = tcl._assemble(loci, {}, {}, "v", ["POL"], {}, 0.10, _AXIS)[0]
        assert rec["n_segments"] == "3"
        columns = tcl.LOCI_COLUMNS
        assert columns.index("n_segments") == columns.index("oversized") + 1


class TestGateAndCounts:
    def _rec(
        self,
        taxon: str,
        n_hits: str,
        structure_class: str = "gene",
        domain_tier: str = "domain_selected",
    ) -> dict[str, str]:
        return {
            "taxon_call": taxon,
            "n_blastx_hits": n_hits,
            "structure_class": structure_class,
            "domain_tier": domain_tier,
        }

    def test_gate_drops_only_unclassified(self) -> None:
        recs = [
            self._rec("Lentivirus", "5"),
            self._rec(tlca.UNCLASSIFIED, "0"),
            self._rec("Gammaretrovirus", "3"),
        ]
        kept = tcl.gate_classified(recs)
        assert [r["taxon_call"] for r in kept] == ["Lentivirus", "Gammaretrovirus"]

    def test_ltr_flanked_counts(self) -> None:
        recs = [
            self._rec("Lentivirus", "5"),
            self._rec(tlca.UNCLASSIFIED, "0"),
            self._rec(tlca.UNCLASSIFIED, "2"),
        ]
        counts = {
            c["metric"]: c["value"]
            for c in tcl.classification_counts(recs, recs, "ltr-flanked")
        }
        assert counts["loci_total"] == 3
        assert counts["loci_classified"] == 1
        assert counts["loci_unclassified"] == 2
        assert counts["loci_no_blastx_hit"] == 1  # only the n_hits == "0" one

    def test_ltr_flanked_counts_carry_structure_and_tier(self) -> None:
        recs = [
            self._rec(
                "Lentivirus", "5", structure_class="full", domain_tier="domain_selected"
            ),
            self._rec(
                "Gammaretrovirus",
                "3",
                structure_class="partial",
                domain_tier="domain_unlisted",
            ),
            self._rec(
                "Betaretrovirus", "1", structure_class="gene", domain_tier="non_domain"
            ),
        ]
        counts = {
            c["metric"]: c["value"]
            for c in tcl.classification_counts(recs, recs, "ltr-flanked")
        }
        assert counts["structure_full"] == 1
        assert counts["structure_partial"] == 1
        assert counts["structure_gene"] == 1
        assert counts["loci_domain_selected"] == 1
        assert counts["loci_domain_unlisted"] == 1
        assert counts["loci_non_domain"] == 1

    def test_orphan_counts_use_pre_and_post_gate(self) -> None:
        all_recs = [
            self._rec("Lentivirus", "5"),
            self._rec(tlca.UNCLASSIFIED, "0"),
        ]
        kept = tcl.gate_classified(all_recs)
        counts = {
            c["metric"]: c["value"]
            for c in tcl.classification_counts(all_recs, kept, "orphan")
        }
        assert counts["orphans_total"] == 2
        assert counts["orphans_recovered"] == 1


def test_loci_columns_cover_record_keys() -> None:
    """The fixed parquet schema must include every key the assembler emits."""
    loci = [
        {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": 1,
            "end": 9,
            "genes": {"POL": (1, 9)},
            "probe_label_set": "",
        }
    ]
    rec = tcl._assemble(
        loci, {"L0|POL": [("Lentivirus", 50.0)]}, {}, "v", ["POL"], {}, 0.10, _AXIS
    )[0]
    assert set(rec).issubset(set(tcl.LOCI_COLUMNS))
    # erv_class resolves through the loaded/fallback map
    assert "erv_class" in rec
    assert rec["taxon_call"] == "Lentivirus"
    assert rec["resolved"] == "True"
    assert tlca.rank_of("Lentivirus") == "genus"


class TestSegmentOf:
    """Rank roll-up for the by-segment stage (ADR-011).

    Rank-agnostic by construction: `segment_rank` is any rank string and no
    taxon name is hard-coded, so the same code segments by genus or by family.
    """

    @pytest.fixture(autouse=True)
    def hierarchy(self, tmp_path):
        tsv = tmp_path / "taxonomy.tsv"
        tsv.write_text(
            "name\tparent\trank\n"
            "Retroviridae\t\tfamily\n"
            "Orthoretrovirinae\tRetroviridae\tsubfamily\n"
            "Gammaretrovirus\tOrthoretrovirinae\tgenus\n",
            encoding="utf-8",
        )
        saved_parent, saved_rank = dict(tlca.RETRO_PARENT), dict(tlca.RANK_OF)
        try:
            tlca.load_taxonomy(tsv)
            yield
        finally:
            tlca.RETRO_PARENT, tlca.RANK_OF = saved_parent, saved_rank

    def test_a_call_already_at_the_rank_is_its_own_segment(self):
        assert tcl.segment_of("Gammaretrovirus", "genus") == "Gammaretrovirus"

    def test_a_finer_call_rolls_up_to_the_requested_rank(self):
        assert tcl.segment_of("Gammaretrovirus", "family") == "Retroviridae"
        assert tcl.segment_of("Gammaretrovirus", "subfamily") == "Orthoretrovirinae"

    def test_a_coarser_call_is_unassigned_not_invented(self):
        # A family-level call has no genus ancestor; giving it one would be
        # precision the evidence does not support.
        assert tcl.segment_of("Retroviridae", "genus") == "unassigned_at_genus"

    def test_rank_agnostic_across_ranks(self):
        # Same call, different requested ranks -> different, correct answers.
        call = "Gammaretrovirus"
        assert {
            r: tcl.segment_of(call, r) for r in ("genus", "subfamily", "family")
        } == {
            "genus": "Gammaretrovirus",
            "subfamily": "Orthoretrovirinae",
            "family": "Retroviridae",
        }

    def test_unknown_taxon_is_unassigned(self):
        assert tcl.segment_of("NotATaxon", "genus") == "unassigned_at_genus"

    def test_empty_rank_disables_segmentation(self):
        assert tcl.segment_of("Gammaretrovirus", "") == ""


def test_loci_columns_carry_segment_fields():
    assert "segment" in tcl.LOCI_COLUMNS
    assert "segment_rank" in tcl.LOCI_COLUMNS


# ---------------------------------------------------------------- parsers
# Characterization tests (quality campaign, 2026-09-26): they pin what the
# GFF3 / FASTA readers do today, oddities included, so a refactor cannot
# change a result unnoticed.

_VALID_GFF3 = (
    "##gff-version 3\n"
    "chr1\tRetroSeek\thit\t100\t200\t.\t-\t.\t"
    "ID=h1;probe=pol;Parent=LTR_retrotransposon7;label=ALV%3b RSV;oversized=True\n"
    "chr1\tRetroSeek\thit\t300\t400\t.\t.\t.\tID=h2\n"
)


class TestParseValidFull:
    def test_attributes_are_read_and_normalised(self, tmp_path: Path) -> None:
        gff3 = tmp_path / "valid.gff3"
        gff3.write_text(_VALID_GFF3)
        first, second = tcl.parse_valid_full(gff3)
        assert first == {
            "seqname": "chr1",
            "start": "100",
            "end": "200",
            "strand": "-",
            "gene": "POL",
            "parent": "LTR_retrotransposon7",
            "label": "ALV; RSV",
            "oversized": "True",
            "n_segments": "",
        }
        assert second == {
            "seqname": "chr1",
            "start": "300",
            "end": "400",
            "strand": "+",
            "gene": "OTHER",
            "parent": "",
            "label": "",
            "oversized": "False",
            "n_segments": "",
        }

    def test_n_segments_is_read_from_the_orphan_track(self, tmp_path: Path) -> None:
        gff3 = tmp_path / "orphans.gff3"
        gff3.write_text(
            "##gff-version 3\n"
            "chr1\tRetroSeek\thit\t100\t200\t.\t+\t.\t"
            "ID=h1;probe=ENV;Parent=orphan_chr1_100;oversized=False;n_segments=3\n"
        )
        assert tcl.parse_valid_full(gff3)[0]["n_segments"] == "3"

    def test_a_key_inside_a_longer_key_is_not_read(self, tmp_path: Path) -> None:
        gff3 = tmp_path / "valid.gff3"
        gff3.write_text(
            "chr1\tRetroSeek\thit\t1\t9\t.\t+\t.\tsubprobe=env;probe=pol;xParent=p\n"
        )
        (record,) = tcl.parse_valid_full(gff3)
        assert record["gene"] == "POL"
        assert record["parent"] == ""

    def test_a_damaged_row_stops_the_read(self, tmp_path: Path) -> None:
        # The track is the pipeline's own: a short row means a damaged file, and
        # skipping it would drop a locus without a word.
        gff3 = tmp_path / "valid.gff3"
        gff3.write_text(_VALID_GFF3 + "short\tline\n")
        with pytest.raises(PipelineError, match=r"valid\.gff3, line 4"):
            tcl.parse_valid_full(gff3)


class TestRegionIO:
    def test_region_bed_is_zero_based_and_clamped(self, tmp_path: Path) -> None:
        loci = [
            {"id": "L0", "seqname": "c", "strand": "-", "genes": {"POL": (1, 90)}},
            {"id": "L1", "seqname": "c", "strand": "+", "genes": {"GAG": (0, 5)}},
        ]
        bed = tmp_path / "regions.bed"
        tcl.write_region_bed(loci, bed)
        assert bed.read_text() == "c\t0\t90\tL0|POL\t.\t-\nc\t0\t5\tL1|GAG\t.\t+\n"

    def test_load_regions_joins_lines_and_strips_strand_suffix(
        self, tmp_path: Path
    ) -> None:
        fna = tmp_path / "regions.fna"
        fna.write_text(">L0|POL(-) extra\nACG\nTTT\n>L1|GAG\nAAA\n")
        assert tcl._load_regions(fna) == {"L0|POL": "ACGTTT", "L1|GAG": "AAA"}

    def test_translate_frame_both_strands(self) -> None:
        dna = "ATGGCCTAA"  # M A *
        assert tcl.translate_frame(dna, 1) == "MA*"
        assert tcl.translate_frame(dna, 2) == "WP"
        assert tcl.translate_frame(dna, -1) == "LGH"


class TestPlacementBranch:
    def test_placement_on_axis_beats_lca(self) -> None:
        loci = [
            {
                "id": "L0",
                "seqname": "c",
                "start": 1,
                "end": 9,
                "strand": "+",
                "parent": "P",
                "genes": {"POL": (1, 9)},
                "probe_label_set": "",
            }
        ]
        hits = {"L0|POL": [("Betaretrovirus", 100.0)]}
        placement = {
            "L0|POL": {
                "taxon_call": "Gammaretrovirus",
                "rank": "genus",
                "confidence": "0.900",
                "method": "placement",
            }
        }
        (rec,) = tcl._assemble(loci, hits, placement, "v", ["POL"], {}, 0.1, _AXIS)
        assert (rec["taxon_call"], rec["method"]) == ("Gammaretrovirus", "placement")

    def test_off_axis_placement_falls_back_to_lca(self) -> None:
        loci = [
            {
                "id": "L0",
                "seqname": "c",
                "start": 1,
                "end": 9,
                "strand": "+",
                "parent": "P",
                "genes": {"POL": (1, 9)},
                "probe_label_set": "",
            }
        ]
        hits = {"L0|POL": [("Betaretrovirus", 100.0)]}
        placement = {
            "L0|POL": {
                "taxon_call": "Retroviridae",
                "rank": "family",
                "confidence": "0.900",
                "method": "placement",
            }
        }
        (rec,) = tcl._assemble(loci, hits, placement, "v", ["POL"], {}, 0.1, _AXIS)
        assert (rec["taxon_call"], rec["method"]) == ("Betaretrovirus", "lca")


class TestPlacementWeightFloor:
    """A placement wins only at or above classification.placement_min_weight.

    Below it the gene falls back to its blastx call: weak placements disagree
    with blastx a fifth of the time (Workbench measurements/2026-10-02).
    """

    _LOCI: ClassVar[list[dict[str, Any]]] = [
        {
            "id": "L0",
            "seqname": "c",
            "start": 1,
            "end": 9,
            "strand": "+",
            "parent": "P",
            "genes": {"POL": (1, 9)},
            "probe_label_set": "",
        }
    ]
    _HITS: ClassVar[dict[str, list[tuple[str, float]]]] = {
        "L0|POL": [("Betaretrovirus", 100.0)]
    }

    def _call(self, weight: str, floor: float | None) -> tuple[str, str]:
        placement = {
            "L0|POL": {
                "taxon_call": "Gammaretrovirus",
                "rank": "genus",
                "confidence": weight,
                "method": "placement",
            }
        }
        kwargs = {} if floor is None else {"placement_min_weight": floor}
        (rec,) = tcl._assemble(
            self._LOCI, self._HITS, placement, "v", ["POL"], {}, 0.1, _AXIS, **kwargs
        )
        return rec["taxon_call"], rec["method"]

    def test_a_placement_below_the_floor_yields_to_blastx(self) -> None:
        assert self._call("0.650", 0.8) == ("Betaretrovirus", "lca")

    def test_a_placement_at_the_floor_still_wins(self) -> None:
        assert self._call("0.800", 0.8) == ("Gammaretrovirus", "placement")

    def test_without_a_floor_any_placement_wins(self) -> None:
        assert self._call("0.200", None) == ("Gammaretrovirus", "placement")


class TestNearestVirus:
    """Each locus names its nearest reference virus and how close it is (ADR-024).

    The genus call keeps only the taxon; the virus behind the best hit was lost.
    A bare name misleads (a mouse locus "is" Simian retrovirus 8 at 45% amino-acid
    identity), so the identity always travels with it.
    """

    _REF = (
        "accession,taxon,gene,defline\n"
        "A1,Gammaretrovirus,POL,A1 pol [Moloney murine leukemia virus]\n"
        "A2,Betaretrovirus,GAG,A2 gag [Mouse mammary tumor virus]\n"
        "A3,Betaretrovirus,ENV,A3 env protein\n"
        "A4,Gammaretrovirus,ENV,A4 env [strain X] [Feline leukemia virus]\n"
    )

    def test_the_virus_is_the_last_bracket_of_the_defline(self, tmp_path) -> None:
        ref = tmp_path / "retro_reference.csv"
        ref.write_text(self._REF)
        names = tcl._virus_names(ref)
        assert names["A1"] == "Moloney murine leukemia virus"
        assert names["A4"] == "Feline leukemia virus"
        assert names["A3"] == "A3"  # no bracket: the accession stands in

    def test_blastx_keeps_each_regions_best_reference_and_identity(
        self, tmp_path
    ) -> None:
        hits = tmp_path / "hits.tsv"
        hits.write_text(
            "L0|POL(+)\tA1\t300.0\t1\t92.5\n"
            "L0|POL(+)\tA4\t350.0\t2\t60.0\n"
            "L0|POL(+)\tUNKNOWN\t900.0\t1\t99.0\n"  # not in the reference: ignored
        )
        taxon_of = {"A1": "Gammaretrovirus", "A4": "Gammaretrovirus"}
        virus_of = {
            "A1": "Moloney murine leukemia virus",
            "A4": "Feline leukemia virus",
        }
        _, best = tcl._read_blastx(hits, taxon_of, virus_of)
        assert best["L0|POL"] == tcl.BestHit("Feline leukemia virus", 60.0, 350.0, 2)

    @staticmethod
    def _record(
        genes: list[str], best_ref: dict, placement: dict | None = None, **lists
    ) -> dict:
        locus = {
            "id": "L0",
            "seqname": "chr1",
            "parent": "r",
            "strand": "+",
            "start": 1,
            "end": 900,
            "genes": {g: (100 * i + 1, 100 * i + 90) for i, g in enumerate(genes)},
            "probe_label_set": "",
        }
        return tcl._assemble(
            [locus], {}, placement or {}, "v", ["POL", "GAG", "ENV"], {}, 0.10, _AXIS,
            best=best_ref, **lists,
        )[0]  # fmt: skip

    def test_the_headline_gene_follows_gene_priority(self) -> None:
        best_ref = {
            "L0|GAG": tcl.BestHit("Mouse mammary tumor virus", 55.0, 400.0, 1),
            "L0|POL": tcl.BestHit("Moloney murine leukemia virus", 92.5, 300.0, 1),
        }
        rec = self._record(["GAG", "POL"], best_ref, gene_priority=["POL", "GAG"])
        assert rec["nearest_virus"] == "Moloney murine leukemia virus"
        assert rec["nearest_virus_identity"] == "92.5"
        assert rec["nearest_virus_gene"] == "POL"
        assert rec["per_gene_nearest"] == (
            "GAG:Mouse mammary tumor virus(55.0);POL:Moloney murine leukemia virus(92.5)"
        )

    def test_the_nearest_virus_comes_from_the_gene_behind_the_taxon_call(
        self,
    ) -> None:
        # GAG is placed in Betaretrovirus and makes the call, although POL is
        # listed first: the nearest virus must come from GAG too, or the row
        # would name a gammaretrovirus beside a betaretrovirus call.
        best_ref = {
            "L0|GAG": tcl.BestHit("Mouse mammary tumor virus", 55.0, 400.0, 1),
            "L0|POL": tcl.BestHit("Moloney murine leukemia virus", 92.5, 300.0, 1),
        }
        placed = {
            "L0|GAG": {
                "taxon_call": "Betaretrovirus",
                "rank": "genus",
                "confidence": "1.000",
                "method": "placement",
            }
        }
        rec = self._record(
            ["GAG", "POL"], best_ref, placed, gene_priority=["POL", "GAG"]
        )
        assert rec["taxon_call"] == "Betaretrovirus"
        assert (rec["nearest_virus_gene"], rec["nearest_virus"]) == (
            "GAG",
            "Mouse mammary tumor virus",
        )

    def test_unlisted_genes_fall_back_to_the_strongest_hit(self) -> None:
        best_ref = {
            "L0|PRO": tcl.BestHit("Mouse mammary tumor virus", 40.0, 120.0, 1),
            "L0|OTHER": tcl.BestHit("Feline leukemia virus", 70.0, 90.0, 1),
        }
        rec = self._record(["PRO", "OTHER"], best_ref, gene_priority=["POL"])
        # Neither gene is listed, so the best-scoring one heads the locus.
        assert rec["nearest_virus_gene"] == "PRO"

    def test_a_locus_without_reference_hits_leaves_the_columns_blank(self) -> None:
        rec = self._record(["POL"], {})
        assert [rec[c] for c in tcl.NEAREST_COLUMNS] == ["", "", "", ""]
        assert set(tcl.NEAREST_COLUMNS) <= set(tcl.LOCI_COLUMNS)
