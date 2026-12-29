import contextlib
import io
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "rdmulti-matplotlib"))

import numpy as np
import pandas as pd
import pytest

from rdmulti import rdmc, rdmcplot, rdms
from rdrobust import rdrobust


DATA_DIR = Path(__file__).resolve().parents[2]
# Bandwidth selection can drift by a few parts in 10 million across numerical
# stacks. Keep the historical values with a one-part-per-million relative bound.
BANDWIDTH_RTOL = 1e-6


def quiet_call(fn, *args, **kwargs):
    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        return fn(*args, **kwargs)


def unbox(value):
    return value[0] if isinstance(value, tuple) else value


def multicutoff_data():
    data_path = DATA_DIR / "simdata_multic.csv"
    if not data_path.exists():
        pytest.skip("repository illustration data not available")
    data = pd.read_csv(data_path)
    return data["y"], data["x"], data["c"]


def test_rdmc_matches_illustration_baseline():
    y, x, c = multicutoff_data()
    result = quiet_call(rdmc, y, x, c)

    np.testing.assert_allclose(
        unbox(result.Coefs).to_numpy(dtype=float),
        np.array([[484.83090323, 297.98107945, 398.91490949, 436.40049184]]),
        rtol=1e-6,
        atol=1e-6,
    )
    np.testing.assert_allclose(
        unbox(result.Pv).to_numpy(dtype=float),
        np.array([[7.84407236e-48, 8.54527540e-16, 0.0, 7.41987105e-04]]),
        rtol=1e-6,
        atol=1e-6,
    )
    np.testing.assert_allclose(
        unbox(result.H).to_numpy(dtype=float),
        np.array(
            [
                [14.6619828, 11.9522678, np.nan, 13.6840172],
                [14.6619828, 11.9522678, np.nan, 13.6840172],
            ]
        ),
        rtol=BANDWIDTH_RTOL,
        atol=1e-8,
        equal_nan=True,
    )
    np.testing.assert_allclose(
        unbox(result.Nh).to_numpy(dtype=float),
        np.array([[149.0, 120.0, 269.0, 273.0], [140.0, 126.0, 266.0, 277.0]]),
    )
    np.testing.assert_allclose(
        unbox(result.W),
        np.array([[0.54018692, 0.45981308]]),
        rtol=1e-8,
        atol=1e-8,
    )


def test_bandwidths_can_differ_between_sides():
    y, x, c = multicutoff_data()
    hmat = [[10, 15], [12, 9]]
    bmat = [[14, 20], [16, 13]]
    result = quiet_call(rdmc, y, x, c, hmat=hmat, bmat=bmat)
    multi = quiet_call(rdms, y, x, [33, 66], hmat=hmat, bmat=bmat)
    figure = quiet_call(rdmcplot, y, x, c, hmat=hmat, nodraw=True)

    for h, b in ((unbox(result.H), unbox(result.Bbw)), (multi["H"], multi["Bbw"])):
        np.testing.assert_array_equal(h.iloc[:, :2], np.transpose(hmat))
        np.testing.assert_array_equal(b.iloc[:, :2], np.transpose(bmat))
    assert len(figure["cfail"]) == 0
    for i, cutoff in enumerate((33, 66)):
        single = quiet_call(rdrobust, y[c == cutoff], x[c == cutoff], c=cutoff, h=hmat[i], b=bmat[i])
        np.testing.assert_allclose(unbox(result.Coefs).iloc[0, i], single.Estimate.iloc[0, 0])
        assert figure["X0"].iloc[:, i].min() >= cutoff - hmat[i][0]
        assert figure["X1"].iloc[:, i].max() <= cutoff + hmat[i][1]


def test_rdmc_ignores_missing_cutoffs():
    y, x, c = multicutoff_data()
    c = c.astype(float).copy()
    c[:50] = np.nan
    result = quiet_call(rdmc, y, x, c)

    assert len(result.cfail) == 0
    assert unbox(result.Coefs).columns.tolist() == ["1", "2", "weighted", "pooled"]


def test_header_shows_the_confidence_level(capsys):
    y, x, c = multicutoff_data()
    rdmc(y, x, c, level=90)
    rdmc(y, x, c, level=90, conventional=True)
    rdms(y, x, [33, 66], level=90)
    output = capsys.readouterr().out

    assert output.count("90% CI") == 3
    assert "95% CI" not in output


def test_rdms_matches_cumulative_cutoff_baseline():
    data_path = DATA_DIR / "simdata_cumul.csv"
    if not data_path.exists():
        pytest.skip("repository illustration data not available")
    data = pd.read_csv(data_path)
    cvec = np.array([data["c"][0], data["c"][1]])
    result = quiet_call(rdms, data["y"], data["x"], cvec)

    np.testing.assert_allclose(
        result["Coefs"].to_numpy(dtype=float),
        np.array([[395.4918261, 342.87249624, np.nan]]),
        rtol=1e-8,
        atol=1e-8,
        equal_nan=True,
    )
    np.testing.assert_allclose(
        result["Pv"].to_numpy(dtype=float),
        np.array([[1.59995659e-145, 3.42385007e-120, np.nan]]),
        rtol=1e-8,
        atol=1e-8,
        equal_nan=True,
    )
    np.testing.assert_allclose(
        result["H"].to_numpy(dtype=float),
        np.array([[15.10927597, 12.22129226, np.nan], [15.10927597, 12.22129226, np.nan]]),
        rtol=BANDWIDTH_RTOL,
        atol=1e-8,
        equal_nan=True,
    )
    np.testing.assert_allclose(
        result["Nh"].to_numpy(dtype=float),
        np.array([[140.0, 142.0, np.nan], [146.0, 123.0, np.nan]]),
        equal_nan=True,
    )


def test_rdmcplot_illustration_data_shape_is_stable():
    y, x, c = multicutoff_data()
    result = quiet_call(rdmcplot, y, x, c, nodraw=True)

    assert result["clist"].tolist() == [33.0, 66.0]
    assert result["Xmean"].shape == (2000, 2)
    assert result["Ymean"].shape == (2000, 2)
    assert result["X0"].shape == (2000, 2)
    assert result["X1"].shape == (2000, 2)
    np.testing.assert_allclose(
        result["Xmean"].head(5).to_numpy(dtype=float),
        np.array(
            [
                [0.53786151, 0.43492039],
                [1.76309871, 1.35887772],
                [2.78515738, 2.23753276],
                [3.85971366, 2.97432617],
                [4.78789688, 3.90511753],
            ]
        ),
        rtol=1e-6,
        atol=1e-6,
    )


def test_rdmcplot_confidence_intervals_belong_to_the_bins():
    y, x, c = multicutoff_data()
    result = quiet_call(rdmcplot, y, x, c, ci=95, nopoly=True, noxline=True, nodraw=True)

    for mean, lower, upper in zip("Ymean1 Ymean2".split(), "CI_l_1 CI_l_2".split(), "CI_r_1 CI_r_2".split()):
        bins = result["Ymean"][mean].notna()
        assert 0 < bins.sum() < 200
        assert result["CI_l"][lower][~bins].isna().all()
        assert result["CI_r"][upper][~bins].isna().all()
        assert (result["CI_l"][lower][bins] <= result["Ymean"][mean][bins]).all()
        assert (result["CI_r"][upper][bins] >= result["Ymean"][mean][bins]).all()
    assert all(line.get_linestyle() == "None" for line in result["rdmc_plot"].lines)


def test_rdmcplot_draws_ten_cutoffs_and_the_given_markers():
    rng = np.random.default_rng(1)
    cutoffs = np.arange(5, 95, 9)
    c = np.repeat(cutoffs, 200)
    x = rng.uniform(0, 100, len(c))
    markers = ["o", "s", "^", "v", "D", "x", "+", "*", "p", "h"]
    result = quiet_call(rdmcplot, rng.normal(size=len(c)), x, c, pch_bins=markers, nopoly=True, noxline=True, nodraw=True)

    assert len(result["cfail"]) == 0
    assert [line.get_marker() for line in result["rdmc_plot"].lines] == markers


@pytest.mark.parametrize("command", ["rdmc", "rdms"])
def test_level_applies_to_the_pooled_estimate(command):
    y, x, c = multicutoff_data()

    def pooled(**options):
        if command == "rdmc":
            result = vars(quiet_call(rdmc, y, x, c, **options))
        else:
            result = quiet_call(rdms, y, x, np.array([33, 66]), xnorm=x - c, **options)
        return (unbox(ci).to_numpy(dtype=float)[:, -1] for ci in (result["CI"], result["CI_cl"]))

    def direct(**options):
        return rdrobust(y, x - c, **options).ci.to_numpy(dtype=float)

    cases = [({"level": level, "pooled_opt": "h=20"}, {"level": level, "h": 20}) for level in (90, 95, 99)]
    cases.append(({"level": 90}, {"level": 90}))
    # A level in pooled_opt is kept.
    cases.append(({"level": 90, "pooled_opt": "h=20, level=99"}, {"level": 99, "h": 20}))
    for options, expected in cases:
        robust, conventional = pooled(**options)
        np.testing.assert_allclose(robust, direct(**expected)[2], rtol=1e-10)
        np.testing.assert_allclose(conventional, direct(**expected)[0], rtol=1e-10)
