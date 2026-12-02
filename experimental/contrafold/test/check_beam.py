"""Compare the public fold CLI and the sparse beam probe with the existing exact probe."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

cli, probe = sys.argv[1:]
zero = " ".join(["0"] * 12)
moved = "-0.25 0 0 0.6 -0.2 0 0 0 0 0 0.1 0"


def probe_results(commands):
    run = subprocess.run([probe], input="\n".join(commands) + "\n", text=True,
                         capture_output=True, check=True)
    return [json.loads(row) for row in run.stdout.splitlines()]


def compare_pairs(result, expected):
    left = {(i, j): p for i, j, p in result}
    right = {(i, j): p for i, j, p in expected}
    assert all(math.isclose(left.get(k, 0.), right.get(k, 0.), abs_tol=1e-10)
               for k in left.keys() | right.keys()), (left, right)


def fold(seq, scaffold, *settings, bpp=True):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "pairs"
        cmd = [cli, "fold", "--energy-model", "contrafold", "--sequence", seq,
               "--scaffold", scaffold, *settings]
        if bpp:
            cmd.extend(["--bpp", str(path)])
        output = subprocess.check_output(cmd, text=True)
        rows = []
        if bpp:
            for line in path.read_text().strip().splitlines()[1:]:
                i, j, p = line.split()
                rows.append((int(i), int(j), float(p)))
        return output, rows


for seq, scaffold in [("GCGAAACGCGAAACGC", "." * 16), ("GGGGGAACCAACCC", "((.....)).....")]:
    results = probe_results([
        f"R case {seq} {scaffold}", f"B case {zero}", f"Q q {seq} {scaffold} 100 {zero}",
        f"B case {moved}", f"Q q {seq} {scaffold} 100 {moved}",
        f"Q q {seq} {scaffold} 1 {zero}", f"Q q {seq} {scaffold} 0 {zero}",
        f"B case {zero}",
    ])
    _, exact, wide, exact_moved, wide_moved, narrow, invalid, restored = results
    for a, b in [(exact, wide), (exact_moved, wide_moved), (exact, restored)]:
        assert math.isclose(a["logZ"], b["logZ"], abs_tol=1e-10)
        compare_pairs(a["bpp"], b["bpp"])
    assert "error" in invalid
    assert narrow["logZ"] < exact["logZ"] - 1e-4  # finite beam actually pruned mass
    exact_text, exact_pairs = fold(seq, scaffold, "--exact")
    compare_pairs(exact_pairs, exact["bpp"])
    for ranking in ["outer", "baseline"]:
        text, rows = fold(seq, scaffold, "--beam", "100", "--ranking", ranking)
        assert exact_text == text
        compare_pairs(rows, exact["bpp"])
    text, rows = fold(seq, scaffold, "--beam", "1")
    compare_pairs(rows, narrow["bpp"])
    assert fold(seq, scaffold, "--beam", "1", bpp=False)[0] == text
    if "(" in scaffold:
        probabilities = {(i, j): p for i, j, p in narrow["bpp"]}
        assert probabilities[1, 9] == probabilities[2, 8] == 1
        assert abs(wide_moved["logZ"] - wide["logZ"]) > 1e-4
        assert "(([[[..))..]]]" in exact_text  # best structure includes crossing pairs
