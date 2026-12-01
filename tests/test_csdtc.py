import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

from csdtc import TOUCHSTONE_DIR, bbq as b, circuit_check as cc, epr_spectrum as nd, tolerance as tol
from csdtc.touchstone import PORTS, parse_touchstone

EXPECTED = pathlib.Path(__file__).parent / "expected"


def load(name):
    return json.loads((EXPECTED / name).read_text(encoding="utf-8"))


def test_no_ansys_dependency():
    src = str(pathlib.Path(__file__).resolve().parents[1] / "src")
    code = (f"import sys; sys.path.insert(0, {src!r});"
            "import csdtc.bbq, csdtc.tolerance, csdtc.circuit_check, csdtc.epr_spectrum;"
            "bad=[m for m in sys.modules if m.split('.')[0] in ('ansys','pyEPR','pyaedt','shapely')];"
            "sys.exit(1 if bad else 0)")
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0


@pytest.mark.parametrize("name", b.DATASETS.values())
def test_touchstone_is_passive_and_ordered(name):
    data, order = parse_touchstone(TOUCHSTONE_DIR / name)
    assert sorted(order) == sorted(PORTS)
    f = np.array([x for x, _ in data])
    assert len(f) >= 10 and np.all(np.diff(f) > 0) and f[0] == pytest.approx(0.5e9) and f[-1] >= 6.0e9
    for _, S in data:
        assert S.shape == (5, 5)
        assert np.linalg.norm(S, 2) <= 1.0 + 1e-6  # passive structure


def test_circuit_model_reproduces_paper_table_si():
    f1, f2, fm, fp, zz = cc.solve(11.9, keep=7)
    assert (f1, f2) == pytest.approx((3.945, 4.443), abs=0.005)
    assert (fm, fp) == pytest.approx((5.987, 6.358), abs=0.015)
    assert zz == pytest.approx(-35.4, abs=0.5)  # paper: -35.4 kHz; this model: -35.2 kHz


def test_bbq_matches_circuit_model():
    """Built-in validation: node-level BBQ must agree with the exact circuit diagonalisation."""
    v = b.validate()
    assert v["bbq_ZZ"] == pytest.approx(v["circuit_ZZ"], abs=0.5)
    assert v["f"] == pytest.approx(load("bbq_results.json")["validation"]["f"], abs=2e-3)


@pytest.fixture(scope="module")
def results():
    return {lab: b.analyse(TOUCHSTONE_DIR / fn) for lab, fn in b.DATASETS.items()}


@pytest.mark.parametrize("label", list(b.DATASETS))
def test_bbq_regression(results, label):
    exp = load("bbq_results.json")[label]
    for key in ("5port", "node_T", "node_open5"):
        assert results[label][key]["ZZ"] == pytest.approx(exp[key]["ZZ"], abs=0.5)  # kHz
        assert results[label][key]["f"] == pytest.approx(exp[key]["f"], abs=5e-3)   # GHz


def test_design_ranking(results):
    zz = {k: v["5port"]["ZZ"] for k, v in results.items()}
    assert zz["cpw_retuned"] == pytest.approx(-39.6, abs=0.5)
    assert abs(zz["cpw_retuned"]) < abs(zz["cpw0"]) < abs(zz["base"])
    assert abs(zz["bridge2"]) < abs(zz["base"])  # airbridges remove most of the direct coupling


@pytest.fixture(scope="module")
def Bp():
    return b.port_susceptance(TOUCHSTONE_DIR / b.DATASETS["cpw_retuned"])[0]


def test_tolerance_nominal_and_corners(Bp):
    exp = load("tolerance_cpw_retuned.json")
    zz0, dressed = tol.bbq_perturbed(Bp, 0.0, 0.0, cut=7)
    assert zz0 == pytest.approx(exp["nominal_cut7_ZZ_kHz"], abs=0.2)
    assert dressed == pytest.approx(exp["nominal_dressed_GHz"], abs=2e-3)
    grid = np.array(exp["ZZ_kHz_grid"])  # rows: dLJ5, columns: dC34
    for (i, j) in ((0, 0), (0, 10), (10, 0), (10, 10), (5, 5)):
        dl, dc = exp["dL_pct"][i], exp["dC_pct"][j]
        zz, _ = tol.bbq_perturbed(Bp, tol.C34_NOM_FF * dc / 100, dl / 100, cut=6)
        assert zz == pytest.approx(grid[i, j], abs=0.2)


def test_tolerance_does_not_leak_global_state(Bp):
    ej, l = nd.EJ.copy(), b.L.copy()
    tol.bbq_perturbed(Bp, 3.0, 0.1)
    assert np.array_equal(nd.EJ, ej) and np.array_equal(b.L, l)


def test_tolerance_box_stats_match_report():
    exp = load("tolerance_cpw_retuned.json")
    dc, dl, grid = (np.array(exp[k]) for k in ("dC_pct", "dL_pct", "ZZ_kHz_grid"))
    assert tol.box_stats(dc, dl, grid, 5) == exp["box_pm5_pct"]
    assert tol.box_stats(dc, dl, grid, 10) == exp["box_pm10_pct"]
