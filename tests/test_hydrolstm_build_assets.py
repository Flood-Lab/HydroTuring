"""Offline unit checks for reproducible build input verification (no weights)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

FILE = Path(__file__).resolve().parents[1] / 'models/hydrolstm/build_assets.py'
spec = importlib.util.spec_from_file_location('hydrolstm_build_assets_test', FILE)
assert spec is not None and spec.loader is not None
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def test_blob_oid_matches_empty_git_blob():
    assert m.blob_oid(b'') == 'e69de29bb2d1d6434b8b29ae775ad8c2e48c5391'


def test_missing_upstream_file_fails_closed(tmp_path):
    with pytest.raises(FileNotFoundError, match='Pinned upstream asset absent'):
        m.retrieve(tmp_path, fetch=False)


def test_untrusted_modified_asset_is_rejected(tmp_path):
    path = next(iter(m.ASSETS))
    item = tmp_path / path
    item.parent.mkdir(parents=True)
    item.write_text('modified')
    with pytest.raises(ValueError, match='Git blob SHA-1 mismatch'):
        m.retrieve(tmp_path, fetch=False)


def test_pinned_revision_has_no_moving_branch():
    assert len(m.REV) == 40
    assert '/main/' not in m.BASE and '/master/' not in m.BASE
    assert m.MEMBER == 6


def make_normalization_source(
    root,
    *,
    invalid_q=None,
    invalid_flag=None,
    outside_training=False,
):
    """Create synthetic forcing and observations without upstream assets."""
    import numpy as np
    import pandas as pd

    dates = pd.date_range("1980-08-30", "2000-10-01", freq="D")
    n = len(dates)
    t = np.arange(n, dtype=np.float64)

    forcing = root / (
        "data/basin_mean_forcing/maurer_extended/18/"
        "11473900_lump_maurer_forcing_leap.txt"
    )
    obs = root / "data/usgs_streamflow/18/11473900_streamflow_qc.txt"
    topo = root / "data/camels_attributes_v2.0/camels_topo.txt"

    for path in (forcing, obs, topo):
        path.parent.mkdir(parents=True, exist_ok=True)

    forcing_rows = pd.DataFrame({
        "Year": dates.year,
        "Mnth": dates.month,
        "Day": dates.day,
        "prcp(mm/day)": 1.0 + t % 13,
        "tmax(C)": 20.0 + 5.0 * np.sin(t / 30.0),
        "tmin(C)": 10.0 + 3.0 * np.sin(t / 30.0),
    })

    forcing.write_text(
        "synthetic\nsynthetic\n250000000\n"
        + forcing_rows.to_csv(sep=" ", index=False),
        encoding="utf-8",
    )

    topo.write_text(
        "gauge_id;gauge_lat\n11473900;40.0\n",
        encoding="utf-8",
    )

    observations = pd.DataFrame({
        "basin": 11473900,
        "year": dates.year,
        "month": dates.month,
        "day": dates.day,
        "q_cfs": t % 21,
        "flag": "A",
    })

    target = (
        pd.Timestamp("2000-10-01")
        if outside_training
        else pd.Timestamp("1990-01-01")
    )
    mask = dates == target

    if invalid_q is not None:
        observations.loc[mask, "q_cfs"] = invalid_q

    if invalid_flag is not None:
        observations.loc[mask, "flag"] = invalid_flag

    observations.to_csv(
        obs,
        sep=" ",
        index=False,
        header=False,
        na_rep="NaN",
    )

    return root


def test_normalization_accepts_valid_training_records(tmp_path):
    import numpy as np

    source = make_normalization_source(tmp_path)
    x_mean, x_range, y_mean, y_range, meta = m._normalization(source)

    assert x_mean.shape == x_range.shape == (66,)
    assert np.isfinite(x_mean).all()
    assert np.all(x_range > 0)
    assert y_mean > 0
    assert y_range > 0
    assert meta["training_days"] == 7305

    # The valid synthetic dataset includes zero discharge.
    # Verify the response normalization independently.
    q_train = np.arange(32, 32 + 7305, dtype=np.float64) % 21
    factor = (28316846.592 * 86400) / (250000000 * 1e6)

    assert y_mean == pytest.approx(q_train.mean() * factor)
    assert y_range == pytest.approx(np.ptp(q_train) * factor)


@pytest.mark.parametrize(
    "q,flag",
    [
        (-999.0, "M"),
        (-1.0, "A"),
        (5.0, "M"),
    ],
    ids=[
        "missing-sentinel",
        "negative-discharge",
        "missing-flag",
    ],
)
def test_normalization_rejects_invalid_training_records(
    tmp_path, q, flag
):
    source = make_normalization_source(
        tmp_path,
        invalid_q=q,
        invalid_flag=flag,
    )

    with pytest.raises(
        ValueError,
        match="Invalid training streamflow",
    ):
        m._normalization(source)


def test_normalization_rejects_nonfinite_training_records(tmp_path):
    source = make_normalization_source(
        tmp_path,
        invalid_q=float("nan"),
    )

    with pytest.raises(ValueError, match="non-finite"):
        m._normalization(source)


def test_normalization_ignores_invalid_records_outside_training(tmp_path):
    import numpy as np

    clean = make_normalization_source(tmp_path / "clean")

    contaminated = make_normalization_source(
        tmp_path / "outside",
        invalid_q=-999.0,
        invalid_flag="M",
        outside_training=True,
    )

    expected = m._normalization(clean)
    actual = m._normalization(contaminated)

    for a, b in zip(actual[:4], expected[:4]):
        np.testing.assert_array_equal(a, b)

    assert actual[4] == expected[4]
