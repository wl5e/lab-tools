import pytest
import tempfile
import os
import lab_tools.microbiology.media_fill as mfa

def test_wilson_ci_normal():
    rate, lo, hi = mfa.wilson_ci(100, 5, 1.96)
    assert 0.01 <= lo <= rate <= hi <= 0.15
    assert rate == 0.05

def test_wilson_ci_zero_success():
    rate, lo, hi = mfa.wilson_ci(50, 0, 1.96)
    assert rate == 0.0
    assert lo == 0.0
    assert hi > 0.0

def test_wilson_ci_all_success():
    rate, lo, hi = mfa.wilson_ci(50, 50, 1.96)
    assert rate == 1.0
    assert hi == 1.0
    assert lo < 1.0

def test_get_z_valid():
    assert mfa.get_z(0.05) == 1.96

def test_get_z_invalid():
    with pytest.raises(ValueError):
        mfa.get_z(0.03)

def test_parse_csv_valid():
    csv_content = "batch,n,contaminated\nB1,100,2\nB2,150,0\n"
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        f.write(csv_content)
        fname = f.name
    rows = mfa.parse_csv(fname)
    os.unlink(fname)
    assert len(rows) == 2
    assert rows[0]['batch'] == 'B1'
    assert rows[0]['n'] == 100
    assert rows[0]['x'] == 2

def test_parse_csv_missing_column():
    csv_content = "batch,contaminated\nB1,2\n"
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        f.write(csv_content)
        fname = f.name
    with pytest.raises(ValueError, match="Missing required"):
        mfa.parse_csv(fname)
    os.unlink(fname)

def test_parse_csv_invalid_number():
    csv_content = "batch,n,contaminated\nB1,100,not_a_number\n"
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        f.write(csv_content)
        fname = f.name
    with pytest.raises(ValueError):
        mfa.parse_csv(fname)
    os.unlink(fname)

def test_cochran_armitage_no_trend():
    res = [
        mfa.BatchResult('B1', 100, 5, 0.05, 0.02, 0.1),
        mfa.BatchResult('B2', 100, 5, 0.05, 0.02, 0.1),
        mfa.BatchResult('B3', 100, 5, 0.05, 0.02, 0.1)
    ]
    Z, p = mfa.cochran_armitage_trend(res)
    assert abs(Z) < 0.01
    assert p > 0.4

def test_cochran_armitage_increasing():
    res = [
        mfa.BatchResult('B1', 100, 2, 0.02, 0.005, 0.07),
        mfa.BatchResult('B2', 100, 4, 0.04, 0.01, 0.10),
        mfa.BatchResult('B3', 100, 8, 0.08, 0.03, 0.16)
    ]
    Z, p = mfa.cochran_armitage_trend(res)
    assert Z > 1.5
    assert p < 0.1

def test_aggregate():
    res = [
        mfa.BatchResult('B1', 200, 4, 0.02, 0.01, 0.04),
        mfa.BatchResult('B2', 300, 6, 0.02, 0.01, 0.04)
    ]
    agg = mfa.aggregate(res, 0.05)
    assert agg.n == 500
    assert agg.x == 10
    assert agg.rate == 0.02
    assert 0.01 <= agg.ci_lower <= agg.rate <= agg.ci_upper <= 0.04

def test_full_analysis_csv(tmp_path):
    # Create a simple CSV file and run compute_analysis to check output file
    csv_file = tmp_path / "test.csv"
    csv_file.write_text("batch,n,contaminated\nB1,1000,5\nB2,1000,8\n")
    out_file = tmp_path / "out.csv"
    summary = mfa.compute_analysis(str(csv_file), str(out_file), 0.05)
    assert "Aggregate" in summary
    assert out_file.exists()
    with open(out_file) as f:
        lines = f.readlines()
    assert len(lines) >= 4  # header + 2 batch rows + TOTAL + blank + trend


def test_plan_sample_size_basic():
    assert mfa.plan_sample_size(0.001, 0.95) == 2996
    assert mfa.plan_sample_size(0.01, 0.95) == 300


def test_plan_sample_size_high_confidence():
    assert mfa.plan_sample_size(0.001, 0.99) == 4606


def test_plan_sample_size_invalid():
    with pytest.raises(ValueError):
        mfa.plan_sample_size(0, 0.95)
    with pytest.raises(ValueError):
        mfa.plan_sample_size(0.001, 1.0)


def test_plan_cli(capsys):
    rc = mfa.main(['plan', '--target-rate', '0.001', '--confidence', '0.95'])
    assert rc == 0
    out = capsys.readouterr().out
    assert '2996' in out


def test_plan_cli_prints_rate_and_confidence(capsys):
    rc = mfa.main(['plan', '--target-rate', '0.001', '--confidence', '0.95'])
    assert rc == 0
    out = capsys.readouterr().out
    assert 'Target rate: 0.001' in out
    assert 'Confidence: 0.95' in out


def test_plan_cli_json(capsys):
    import json
    rc = mfa.main(['plan', '--target-rate', '0.001', '--confidence', '0.95', '--json'])
    assert rc == 0
    out = capsys.readouterr().out
    data = json.loads(out)
    assert data['sample_size'] == 2996
    assert data['target_rate'] == 0.001
    assert data['confidence'] == 0.95
    assert 'upper_bound' in data


def test_analysis_cli_json(tmp_path, capsys):
    import json
    csv_file = tmp_path / "test.csv"
    csv_file.write_text("batch,n,contaminated\nB1,1000,5\nB2,1000,8\n")
    rc = mfa.main(['--input', str(csv_file), '--alpha', '0.05', '--json'])
    assert rc == 0
    out = capsys.readouterr().out
    data = json.loads(out)
    assert len(data['batches']) == 2
    assert data['aggregate']['n'] == 2000
    assert data['aggregate']['contaminated'] == 13
    assert 'rate' in data['aggregate']
    assert 'ci_lower' in data['aggregate']
    assert 'ci_upper' in data['aggregate']
    assert 'z' in data['trend_test']
    assert 'p_value' in data['trend_test']
