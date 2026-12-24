"""Correction tables (specfast.doppler.calib.Corrections)."""

import numpy as np
import pytest

from specfast.doppler.calib import Corrections


def test_a_frame_missing_from_a_correction_table_reads_nan_and_warns(tmp_path):
    """A frame the table does not list has no recorded correction: NaN, not
    a silent 0 (which would claim a zero correction was measured)."""
    p = tmp_path / "corr.csv"
    p.write_text("file,tel,dv\nframeA.fits,0,1.5\nframeB.fits,1,0.0\n")
    c = Corrections(p, "dv", ("T1", "T2"))
    assert c.get("frameA.proc.fits", 0) == 1.5
    assert c.get("frameB", 1) == 0.0
    with pytest.warns(UserWarning, match="not in the table"):
        assert np.isnan(c.get("frameC.fits", 0))
    assert np.isnan(c.get("frameA.fits", 1))
    assert c.missing == {("frameC", 0), ("frameA", 1)}
