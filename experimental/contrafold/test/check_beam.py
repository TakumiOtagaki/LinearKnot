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

# Restore the scaffold constant once, after inference. The target contains
# two G-C pairs on one side of the crossing and one on the other.
seq = "GAAAGAAACAAAGAAACAAAC"
for delta in [zero, moved]:
    weights = []
    for g, target in [("(.......)...(.......)", "(...[...)...(...]...)"),
                      ("....(...........)....", "[...(...]...[...)...]")]:
        _, exact, fixed, wide = probe_results([
            f"R a {seq} {g}", f"E a {delta}", f"L a {target}",
            f"Q q {seq} {g} 100 {delta}"])
        w = fixed["target_log_weight_with_scaffold_pairs"]
        weights.append(w)
        for result in (exact, wide):
            assert math.isclose(result["scaffold_pair_score"], g.count("(")*1.544290641,
                                abs_tol=2e-7)
            assert abs(result["logZ_with_scaffold_pairs"] - result["logZ"]
                       - result["scaffold_pair_score"]) < 1e-10
        assert abs(w - exact["logZ_with_scaffold_pairs"] - fixed["log_probability"]) < 1e-10
    assert abs(weights[0] - weights[1]) < 1e-10

for mode in [("--exact",), ("--beam", "1")]:
    g = "(.......)...(.......)"
    a, pa = fold(seq, g, *mode)
    b, pb = fold(seq, g, *mode, "--include-scaffold-pairs")
    assert pa == pb
    assert a.splitlines()[3].split()[0] == b.splitlines()[3].split()[0]
    for i, precision in [(3, .011), (4, .00011)]:
        def energy(text):
            fields = text.splitlines()[i].split()
            return float(fields[-1].strip("()") if i == 3 else fields[-2])
        assert abs(energy(b) - energy(a) + exact["RT"] * 2 * 1.544290641) < precision

# A crossing interval spans an ordinary pair generated in a sibling branch.
seq = "GAAAGAAAGAAACAAAGAAACAAACAAAC"
g = "....(...........(.......)...)"
target = "[...(...[...]...(...]...)...)"
commands = [f"R x {seq} {g}"]
for shift in [0., 1e-5, -1e-5]:
    commands += [f"E x {shift} " + "0 " * 11, f"L x {target}"]
_, _, center, _, plus, _, minus = probe_results(commands)
assert center["reachable"]
assert abs(center["log_probability"] + 9.505014857872016) < 1e-9
diff = (plus["log_probability"] - minus["log_probability"]) / 2e-5
assert abs(diff - center["gradient_log_probability"][0]) < 1e-7

# The exact fold path filters zero-mass splits. The independent probe still
# traverses the full schedule. Exercise sibling stems and a nested scaffold.
for seq, g in [
    ("GGGGGAACCAACCC" * 2, "((.....))....." * 2),
    ("GAAAGAAAGAAACAAAGAAACAAACAAAC", "....(...........(.......)...)"),
    ("GCGAAACGCGAAACGC" * 2, "." * 32),
    ("GGGGGAACCAACCC" * 3, "((.....))....." * 3),
    ("GGGGGAACCAACCC", "((.x...))..X.."),
]:
    _, reference = probe_results([f"R test {seq} {g}", f"B test {zero}"])
    text, probabilities = fold(seq, g, "--exact", "--bpp-cutoff", "0")
    compare_pairs(probabilities, reference["bpp"])
    assert fold(seq, g, "--exact", bpp=False)[0] == text
    assert math.isclose(float(text.splitlines()[4].split()[-2]),
                        -reference["RT"] * reference["logZ"], abs_tol=1e-4)
