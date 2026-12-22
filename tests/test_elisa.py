import pytest
import numpy as np

from lab_tools.analytical.elisa import StandardCurve, predict_unknowns


@pytest.fixture
def standard_data():
    """Create a clean 5-point standard dataset following a typical 4PL shape."""
    conc = np.array([1000.0, 500.0, 100.0, 10.0, 1.0])
    # Generated from 4PL with A=0.1, D=3.0, C=50, B=1.0
    od = 3.0 + (0.1 - 3.0) / (1.0 + (conc / 50.0) ** 1.0)
    return conc, od


@pytest.fixture
def linear_data():
    """Log‑log linear dataset."""
    conc = np.array([100, 10, 1, 0.1])
    m, b = 0.8, 0.5
    od = np.exp(b) * (conc ** m)
    return conc, od


def test_4pl_fit(standard_data):
    conc, od = standard_data
    curve = StandardCurve(conc, od, model="4pl")
    curve.fit()
    assert curve.r_squared > 0.999
    assert "A" in curve.params
    # Check parameters close to true values
    assert abs(curve.params["D"] - 3.0) < 0.1
    assert abs(curve.params["A"] - 0.1) < 0.1


def test_linear_fit(linear_data):
    conc, od = linear_data
    curve = StandardCurve(conc, od, model="linear")
    curve.fit()
    assert curve.r_squared > 0.999
    assert "slope" in curve.params
    assert abs(curve.params["slope"] - 0.8) < 0.01


def test_predict_concentration_4pl(standard_data):
    conc, od = standard_data
    curve = StandardCurve(conc, od, model="4pl")
    curve.fit()
    # Test known concentration
    test_od = 1.5  # roughly corresponds to conc ~ ?
    pred_conc = curve.predict_conc(np.array([test_od]))[0]
    assert np.isfinite(pred_conc)
    assert pred_conc > 0


def test_predict_concentration_linear(linear_data):
    conc, od = linear_data
    curve = StandardCurve(conc, od, model="linear")
    curve.fit()
    test_od = 5.0
    pred = curve.predict_conc(np.array([test_od]))[0]
    expected = (test_od / np.exp(0.5)) ** (1 / 0.8)
    assert np.isclose(pred, expected, rtol=0.01)


def test_outlier_detection(standard_data):
    conc, od = standard_data
    # Introduce an outlier
    od[2] += 2.0
    curve = StandardCurve(conc, od, model="4pl", outlier_threshold=1.2)
    curve.fit()
    assert len(curve.outliers) >= 1


def test_error_handling():
    with pytest.raises(ValueError):
        StandardCurve([1, 2], [1, 2], model="4pl")  # too few points
    with pytest.raises(ValueError):
        StandardCurve([1, 2, 3], [1, 2, 3], model="invalid")
    with pytest.raises(ValueError):
        StandardCurve([1, 2], [1, 2, 3], model="linear")


def test_predict_unknowns(standard_data):
    conc, od = standard_data
    curve = StandardCurve(conc, od, model="4pl")
    curve.fit()
    unknown_ods = np.array([2.0, 0.5])
    sample_ids = np.array(["S1", "S2"])
    result = predict_unknowns(curve, unknown_ods, sample_ids)
    assert len(result) == 2
    assert "Concentration" in result[0]
    assert float(result[0]["Concentration"]) > 0


def test_4pl_covariance_shape(standard_data):
    conc, od = standard_data
    curve = StandardCurve(conc, od, model="4pl")
    curve.fit()
    assert curve.pcov is not None
    assert curve.pcov.shape == (4, 4)


def test_4pl_concentration_ci(standard_data):
    conc, od = standard_data
    rng = np.random.default_rng(0)
    od_noisy = od + rng.normal(0, 0.01, size=od.shape)
    curve = StandardCurve(conc, od_noisy, model="4pl")
    curve.fit()
    lower, upper = curve.concentration_ci(1.5)
    assert np.isfinite(lower) and np.isfinite(upper)
    assert lower < upper


def test_drop_outliers_refit_changes_parameters():
    conc = np.array([1000.0, 500.0, 200.0, 100.0, 10.0, 1.0, 0.5])
    od_clean = 3.0 + (0.1 - 3.0) / (1.0 + (conc / 50.0) ** 1.0)
    od_bad = od_clean.copy()
    od_bad[3] += 3.0

    curve_keep = StandardCurve(
        conc.copy(), od_bad.copy(), model="4pl", outlier_threshold=1.2
    )
    curve_keep.fit()
    params_keep = dict(curve_keep.params)

    curve_drop = StandardCurve(
        conc.copy(), od_bad.copy(), model="4pl", outlier_threshold=1.2
    )
    curve_drop.fit_drop_outliers()

    assert curve_drop.dropped_outliers
    assert not curve_drop.outliers
    assert any(
        abs(params_keep[k] - curve_drop.params[k]) > 1e-6
        for k in ("A", "B", "C", "D")
    )
    assert "Dropped outliers" in curve_drop.summary()


def test_cli_json_output(standard_data, tmp_path, capsys):
    import json
    from lab_tools.analytical.elisa import main as elisa_main

    conc, od = standard_data
    rows = ["Type,Concentration,OD,SampleID"]
    for c, o in zip(conc, od):
        rows.append(f"Standard,{c},{o},")
    rows.append("Unknown,,1.5,S1")
    csv_path = tmp_path / "standards.csv"
    csv_path.write_text("\n".join(rows) + "\n")

    rc = elisa_main(["--input", str(csv_path), "--json"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["model"] == "4pl"
    assert "params" in payload
    assert payload["r_squared"] is not None
    assert isinstance(payload["outliers"], list)
    assert isinstance(payload["dropped_outliers"], list)
    assert len(payload["unknowns"]) == 1
    assert payload["unknowns"][0]["SampleID"] == "S1"
    assert payload["unknowns"][0]["Concentration"] is not None
