"""Unit tests for the ``orphans.pickling`` module.

Only the parts of the module that do not require the optional ``rubin_sim``
dependency are exercised (redshift sampling and configuration generation).
"""

import pickle
import warnings

import numpy as np
import pytest
import afterglowpy as grb

import orphans.pickling as pkg


def test_sample_redshifts_short_range():
    """Short-GRB redshifts must stay within the GW-detector window."""
    zs = pkg.sample_redshifts(1000, z_max=0.1)
    assert len(zs) == 1000
    assert zs.min() >= 0.001
    assert zs.max() <= 0.1


def test_sample_redshifts_long_range():
    """Long-GRB redshifts must stay within [0.001, 10]."""
    zs = pkg.sample_redshifts(1000, z_max=10.0)
    assert len(zs) == 1000
    assert zs.min() >= 0.001
    assert zs.max() <= 10.0


def test_generate_configs_short(tmp_path):
    """``generate_configs`` writes the expected number of valid short-GRB configs."""
    out = tmp_path / "configs_short"
    pkg.generate_configs(20, pop_type="realistic", grb_type="short", filename=str(out))
    with open(f"{out}.pkl", "rb") as f:
        configs = pickle.load(f)
    assert len(configs) == 20
    for cfg in configs:
        assert cfg["jetType"] == grb.jet.PowerLaw
        assert cfg["specType"] == 0
        assert cfg["E0"] > 0
        assert 0.001 <= cfg["z"] <= 0.1
        assert cfg["thetaWing"] > cfg["thetaCore"]


def test_generate_configs_long(tmp_path):
    """``generate_configs`` handles the long-GRB branch as well."""
    out = tmp_path / "configs_long"
    pkg.generate_configs(10, pop_type="realistic", grb_type="long", filename=str(out))
    with open(f"{out}.pkl", "rb") as f:
        configs = pickle.load(f)
    assert len(configs) == 10
    for cfg in configs:
        assert cfg["jetType"] == grb.jet.PowerLaw
        assert 0.001 <= cfg["z"] <= 10.0
        assert cfg["thetaWing"] > cfg["thetaCore"]


def test_old_generate_configs_deprecated(tmp_path):
    """``old_generate_configs`` warns and still writes its two pickle files."""
    out = str(tmp_path / "old_configs")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        pkg.old_generate_configs(10, filename=out)
    assert any(issubclass(w.category, DeprecationWarning) for w in rec)
    assert (tmp_path / "old_configs_005_10.pkl").exists()
    assert (tmp_path / "old_configs_015_10.pkl").exists()


def test_apply_extinction_mapping():
    """Each filter color is shifted by the expected extinction band."""
    a_lambda = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)  # (u, g, r, i, z, y)
    mags = [10.0, 11.0, 12.0, 13.0, 14.0, 15.0]
    colors = ["b", "c", "g", "orange", "r", "m"]
    out = pkg._apply_extinction(mags, colors, a_lambda)
    assert out == [11.0, 13.0, 15.0, 17.0, 19.0, 21.0]


def test_load_baseline_requires_rubin_sim():
    """Loading the baseline survey without rubin_sim raises ImportError."""
    if pkg.get_baseline is not None:
        pytest.skip("rubin_sim is installed")
    with pytest.raises(ImportError):
        pkg._load_baseline_observations()
