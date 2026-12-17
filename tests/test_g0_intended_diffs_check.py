"""Tests for tools/g0_intended_diffs_check.py with small synthetic outputs.

Source: reports 759, 769, 771 (ROADMAP item 12).
"""

import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOOL = runpy.run_path(str(ROOT / "tools" / "g0_intended_diffs_check.py"))
REAL_TSV = ROOT / "docs" / "G0" / "INTENDED_DIFFS_v0.8.0-alpha.tsv"

OLD, NEW = "0.7.0-alpha", "0.8.0-alpha"
HEADER = "case\tfile\tline\tkind\tbefore\tafter\tsource\n"


def _txt(v):
    return f"a\nb\nGRIBS v{v}   (schema 0.5.0-alpha)\nd\n"


def _json(v):
    lines = [f"l{i}" for i in range(1, 11)]
    lines[3] = f'    "version": "{v}",'
    lines[8] = f'    "program_version": "{v}",'
    return "\n".join(lines) + "\n"


def _write(root, v, png=b"PNG-" + b"\x00\x01\x02", csv="t,p\n0,1\n"):
    d = root / "results_golden_g1"
    d.mkdir(parents=True)
    (d / "summary.txt").write_text(_txt(v), encoding="utf-8")
    (d / "summary.json").write_text(_json(v), encoding="utf-8")
    (d / "time_history.csv").write_text(csv, encoding="utf-8")
    (d / "ballistics.png").write_bytes(png + v.encode())
    return d


def _tsv(tmp_path):
    rows = [
        ("g1", "summary.txt", "3", "line", f"GRIBS v{OLD}   (schema 0.5.0-alpha)", f"GRIBS v{NEW}   (schema 0.5.0-alpha)"),
        ("g1", "summary.json", "4", "line", f'    "version": "{OLD}",', f'    "version": "{NEW}",'),
        ("g1", "summary.json", "9", "line", f'    "program_version": "{OLD}",', f'    "program_version": "{NEW}",'),
        ("g1", "ballistics.png", "", "binary", OLD, NEW),
    ]
    p = tmp_path / "diffs.tsv"
    p.write_text(HEADER + "".join("\t".join(r + ("test",)) + "\n" for r in rows) + "# note\n", encoding="utf-8")
    return p


def _run(tmp_path, base, new, tsv=None):
    return TOOL["main"](["--tsv", str(tsv or _tsv(tmp_path)), "--base", str(base), "--new", str(new), "--cases", "g1"])


def test_a_listed_diffs_only_gives_zero(tmp_path, capsys):
    _write(tmp_path / "base", OLD)
    _write(tmp_path / "new", NEW)
    assert _run(tmp_path, tmp_path / "base", tmp_path / "new") == 0
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 4 and all(line.startswith("OK ") for line in out)


def test_b_unlisted_line_diff_gives_one(tmp_path, capsys):
    _write(tmp_path / "base", OLD)
    d = _write(tmp_path / "new", NEW)
    (d / "summary.txt").write_text(_txt(NEW).replace("\nb\n", "\nB\n"), encoding="utf-8")
    assert _run(tmp_path, tmp_path / "base", tmp_path / "new") == 1
    assert "UNEXPECTED g1 summary.txt line 2" in capsys.readouterr().out


def test_c_listed_diff_missing_gives_one(tmp_path, capsys):
    _write(tmp_path / "base", OLD)
    d = _write(tmp_path / "new", NEW)
    (d / "summary.json").write_text(_json(OLD), encoding="utf-8")
    assert _run(tmp_path, tmp_path / "base", tmp_path / "new") == 1
    assert "MISSING g1 summary.json line 4" in capsys.readouterr().out


def test_d_leading_space_only_diff_gives_one(tmp_path, capsys):
    _write(tmp_path / "base", OLD)
    d = _write(tmp_path / "new", NEW)
    (d / "summary.json").write_text(_json(NEW).replace('    "version"', '  "version"'), encoding="utf-8")
    assert _run(tmp_path, tmp_path / "base", tmp_path / "new") == 1
    assert "UNEXPECTED g1 summary.json line 4" in capsys.readouterr().out


def test_e_unnamed_binary_one_byte_diff_gives_one(tmp_path, capsys):
    _write(tmp_path / "base", OLD)
    d = _write(tmp_path / "new", NEW)
    (d / "time_history.csv").write_bytes(b"t,p\n0,2\n")
    assert _run(tmp_path, tmp_path / "base", tmp_path / "new") == 1
    assert "UNEXPECTED g1 time_history.csv" in capsys.readouterr().out


def test_f_real_tsv_has_four_rows_for_g1_to_g6():
    rows = TOOL["load_tsv"](REAL_TSV)
    for i in range(1, 7):
        assert len([r for r in rows if r["case"] == f"g{i}"]) == 4, f"g{i}"
