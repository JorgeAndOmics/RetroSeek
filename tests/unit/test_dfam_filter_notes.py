"""The launcher's note that Dfam is off (validator.dfam_filter_notes, ADR-026).

With Dfam off, LTR elements whose arms are LINE, SINE or DNA stay in the LTR set and
their arms seed the solo-LTR search, which then counts every L1 or Alu copy as a solo
LTR. The run still works, so this is a warning, never a stop. The note reads the
guard's dry-run job counts. What can go wrong quietly: warning on runs where ranges
analysis does not run, staying silent when the switch is simply absent from the
config, or missing ranges analysis when it reruns upstream of another stage.
"""

from __future__ import annotations

import validator as v

RANGES_RERUNS = {
    "ranges_analysis_setup": 5,
    "ranges_analysis": 1,
    "solo_finder_setup": 5,
}


def _config(dfam: object) -> dict[str, object]:
    families = {} if dfam is None else {"dfam": dfam}
    return {"solo_ltr": {"families": families}}


def test_warns_when_ranges_analysis_runs_with_dfam_off():
    (note,) = v.dfam_filter_notes(RANGES_RERUNS, _config(False))
    assert "solo_ltr.families.dfam" in note
    assert "LINE" in note


def test_silent_when_dfam_is_on():
    assert v.dfam_filter_notes(RANGES_RERUNS, _config(True)) == []


def test_silent_when_ranges_analysis_does_not_run():
    downstream_only = {"solo_finder_setup": 5, "solo_annotator_setup": 5}
    assert v.dfam_filter_notes(downstream_only, _config(False)) == []
    assert v.dfam_filter_notes({}, _config(False)) == []


def test_an_unset_switch_counts_as_off():
    assert len(v.dfam_filter_notes(RANGES_RERUNS, _config(None))) == 1
    assert len(v.dfam_filter_notes(RANGES_RERUNS, {})) == 1
