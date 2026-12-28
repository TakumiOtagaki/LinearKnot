"""Compare random two-layer structures with the external Knotergy CLI."""
import argparse
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess


def density(pairs):
    """CParty sec. 2.1.1. Count bands separately in each crossing component."""
    neighbors = [set() for _ in pairs]
    for a, (i, j, _) in enumerate(pairs):
        for b, (k, l, _) in enumerate(pairs):
            if i < k < j < l:
                neighbors[a].add(b)
                neighbors[b].add(a)
    depth = 0
    seen = set()
    for a, adj in enumerate(neighbors):
        if not adj or a in seen:
            continue
        component = set()
        todo = [a]
        while todo:
            v = todo.pop()
            if v not in component:
                component.add(v)
                todo.extend(neighbors[v])
        seen.update(component)
        # A band's outermost pair covers its full span. Equal crossing
        # neighborhoods alone do not merge disjoint stems.
        spans = []
        for v in component:
            i, j, _ = pairs[v]
            if not any(neighbors[w] == neighbors[v] and pairs[w][0] < i < j < pairs[w][1]
                       for w in component):
                spans.append((i, j))
        for x, _ in spans:
            depth = max(depth, sum(i <= x <= j for i, j in spans))
    return depth


def parse_layers(g, h):
    pairs = []
    for layer, text in enumerate((g, h)):
        stack = []
        for i, c in enumerate(text):
            if c in "([":
                stack.append(i)
            elif c in ")]":
                pairs.append((stack.pop(), i, layer))
    return pairs


def example(rng):
    while True:
        n = rng.randint(12, 64)
        # Balance opens and closes independently on two stacks.
        stacks = [[], []]
        pairs = []
        count = rng.randint(2, min(n // 3, 12))
        for pos in sorted(rng.sample(range(n), 2 * count)):
            available = [i for i in range(2) if stacks[i]]
            if count and (not available or rng.random() < 0.55):
                stacks[rng.randrange(2)].append(pos)
                count -= 1
            else:
                layer = rng.choice(available)
                pairs.append((stacks[layer].pop(), pos, layer))
        if any(j - i < 4 for i, j, _ in pairs):
            continue
        # All pairs connected through crossings must change color together.
        groups = [{k} for k in range(len(pairs))]
        crossed = False
        for a, (i, j, _) in enumerate(pairs):
            for b, (k, l, _) in enumerate(pairs):
                if i < k < j < l:
                    crossed = True
                    merged = groups[a] | groups[b]
                    for t in merged:
                        groups[t] = merged
        if crossed:
            break
    seq = rng.choices("ACGU", k=n)
    for i, j, _ in pairs:
        seq[i], seq[j] = rng.choice(("AU", "UA", "GC", "CG", "GU", "UG"))
    flips = [rng.randrange(2) for _ in pairs]
    splits = []
    for mode in range(3):
        layers = [["."] * n for _ in range(2)]
        for a, (i, j, color) in enumerate(pairs):
            layer = color ^ (mode if mode < 2 else flips[min(groups[a])])
            layers[layer][i], layers[layer][j] = ("()", "[]")[layer]
        split = tuple("".join(x) for x in layers)
        if split not in splits:
            splits.append(split)
    return "".join(seq), splits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--knotergy", required=True)
    parser.add_argument("--probe", default="build/scfg2_knotergy_probe")
    parser.add_argument("--count", type=int, default=100)
    parser.add_argument("--seed", type=int, default=20261229)
    args = parser.parse_args()
    if args.count < 1:
        parser.error("count must be positive")
    rng = random.Random(args.seed)
    params = str(Path(__file__).resolve().parents[2] / "params/rna_Turner04.par")
    os.environ["CPARTY_FIXED_ENERGY_PARAM_FILE"] = params
    cases = []
    for idx in range(args.count):
        seq, splits = example(rng)
        union = "".join(a if a != "." else b for a, b in zip(*splits[0]))
        output = subprocess.check_output([args.knotergy, "-s", seq, "-r", union,
                                          "-P", params, "--disable-cache", "-d", "2"], text=True)
        ref = float(re.search(r"ENERGY:\s+([-0-9.]+) kcal/mol", output)[1])
        cases.extend((idx, seq, g, h, ref) for g, h in splits)
    data = "".join(f"{s} {g} {h}\n" for _, s, g, h, _ in cases)
    lines = subprocess.check_output([args.probe, "--grammar"], input=data, text=True).splitlines()
    if len(lines) != len(cases):
        raise RuntimeError("missing probe result")
    fixed = {}
    by_depth = {}
    unavailable = errors = 0
    for case, line in zip(cases, lines):
        idx, seq, g, h, ref = case
        energy, _, dp = line.split()
        e = float(energy)
        unavailable += dp == "NA"
        d = density(parse_layers(g, h))
        counts = by_depth.setdefault(d, dict(structures=0, splits=0, unreachable=0))
        counts["structures"] += idx not in fixed
        counts["splits"] += 1
        counts["unreachable"] += dp == "NA"
        # Knotergy CLI rounds to four decimals.
        if not ((dp == "NA") == (d > 2) and math.isfinite(e) and abs(e - ref) <= 0.00005001
                and abs(e - fixed.setdefault(idx, e)) <= 1e-7
                and (dp == "NA" or abs(float(dp) - e) <= 1e-7)):
            if errors < 5:
                print(case, line)
            errors += 1
    print(json.dumps(dict(seed=args.seed, structures=args.count, splits=len(cases),
                          grammar_unreachable=unavailable, by_depth=by_depth, errors=errors)))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
