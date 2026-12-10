#!/usr/bin/env python3
"""Test suite for the longest-induced-cycle solver `lic`.

Usage:  python3 run_tests.py [path/to/lic]

Checks
  1. every pruning variant against an independent brute-force search
     on random d-regular graphs (d = 3..6),
  2. graphs with known values (K_{d+1}, K_{d,d}, hypercubes Q_3..Q_5),
  3. fan necklaces F_{d,m}, which attain the upper bound d*n/(2(d-1)),
  4. non-regular graphs with --no-cutoff,
  5. the --batch and --dataset modes on a generated .asc file.
Exit code 0 if all tests pass.
"""
import os, random, subprocess, sys, tempfile, csv

LIC = sys.argv[1] if len(sys.argv) > 1 else "./lic"
VARIANTS = [[], ["--no-residual"], ["--no-forced"], ["--no-deadfront"],
            ["--no-cutoff"], ["--no-residual", "--no-forced", "--no-cutoff"]]
failures = 0


def fail(msg):
    global failures
    failures += 1
    print("FAIL:", msg)


# ---------------------------------------------------------------- graphs
def random_regular(n, d, rng):
    """Configuration model with rejection of loops and multi-edges.
    Dense cases (d > (n-1)/2) are generated as complements of sparse ones,
    because rejection sampling almost never succeeds for them."""
    if d > (n - 1) / 2:
        sparse = random_regular(n, n - 1 - d, rng) if n - 1 - d > 0 else [[] for _ in range(n)]
        return [[u for u in range(n) if u != v and u not in sparse[v]] for v in range(n)]
    while True:
        pts = [v for v in range(n) for _ in range(d)]
        rng.shuffle(pts)
        edges, ok = set(), True
        for i in range(0, len(pts), 2):
            a, b = sorted((pts[i], pts[i + 1]))
            if a == b or (a, b) in edges:
                ok = False
                break
            edges.add((a, b))
        if ok:
            return to_adj(n, edges)


def random_graph(n, p, rng):
    edges = {(a, b) for a in range(n) for b in range(a + 1, n) if rng.random() < p}
    for v in range(n):  # no isolated vertices (an empty adjacency line is not allowed)
        if not any(v in e for e in edges):
            u = (v + 1) % n
            edges.add((min(u, v), max(u, v)))
    return to_adj(n, edges)


def to_adj(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    return adj


def complete(n):
    return [[u for u in range(n) if u != v] for v in range(n)]


def complete_bipartite(d):
    return [list(range(d, 2 * d)) if v < d else list(range(d)) for v in range(2 * d)]


def hypercube(d):
    return [[v ^ (1 << i) for i in range(d)] for v in range(1 << d)]


def fan_necklace(d, m):
    k = d * m
    edges = {tuple(sorted((i, (i + 1) % k))) for i in range(k)}
    x = k
    for j in range(m):
        for _ in range(d - 2):
            for i in range(d):
                edges.add((j * d + i, x))
            x += 1
    return to_adj(x, edges)


# ------------------------------------------------------------ reference
def brute_force(adj):
    """Longest induced cycle by plain DFS over induced paths (no pruning)."""
    n, S, best = len(adj), [set(a) for a in adj], 0

    def dfs(s, path, inpath):
        nonlocal best
        x = path[-1]
        for w in adj[x]:
            if w == s and len(path) >= 3:
                best = max(best, len(path))
                continue
            if w <= s or w in inpath:
                continue
            if any(p in S[w] for p in path[1:-1]):
                continue
            if s in S[w] and len(path) >= 2:
                best = max(best, len(path) + 1)
                continue
            inpath.add(w); path.append(w)
            dfs(s, path, inpath)
            path.pop(); inpath.remove(w)

    for s in range(n):
        dfs(s, [s], {s})
    return best


# ---------------------------------------------------------------- runner
def as_text(adj):
    return f"{len(adj)}\n" + "\n".join(" ".join(map(str, a)) for a in adj) + "\n"


def run_lic(adj, flags=()):
    try:
        r = subprocess.run([LIC, *flags], input=as_text(adj), capture_output=True,
                           text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return None, "TIMEOUT"
    if r.returncode != 0:
        return None, r.stderr.strip()
    for line in r.stdout.splitlines():
        if "length" in line:
            return int(line.split("length ")[1].split(")")[0]), ""
    return 0, ""


def check(adj, expected, label, flags=()):
    got, err = run_lic(adj, flags)
    if got != expected:
        fail(f"{label} {' '.join(flags)}: expected {expected}, got {got} {err}")
        return False
    return True


# ----------------------------------------------------------------- tests
def test_random_regular():
    rng, count = random.Random(1), 0
    for d in (3, 4, 5, 6):
        for n in range(d + 1, 17):
            if (n * d) % 2:
                continue
            for _ in range(6):
                adj = random_regular(n, d, rng)
                ref = brute_force(adj)
                for f in VARIANTS:
                    check(adj, ref, f"random d={d} n={n}", f)
                count += 1
    print(f"random regular graphs: {count} graphs x {len(VARIANTS)} variants")


def test_known():
    for d in range(3, 7):
        check(complete(d + 1), 3, f"K_{d + 1}")
        check(complete_bipartite(d), 4, f"K_{d},{d}")
    for d, val in ((3, 6), (4, 8), (5, 14)):
        check(hypercube(d), val, f"Q_{d}")
    print("known graphs: K_{d+1}, K_{d,d}, Q_3..Q_5")


def test_fan_necklaces():
    for d in range(3, 7):
        for m in range(1, 4):
            adj = fan_necklace(d, m)
            check(adj, d * m, f"F_{d},{m}")
    print("fan necklaces: d = 3..6, m = 1..3")


def test_non_regular():
    rng = random.Random(2)
    for n in range(5, 14):
        for _ in range(5):
            adj = random_graph(n, 0.35, rng)
            check(adj, brute_force(adj), f"non-regular n={n}", ["--no-cutoff"])
    print("non-regular graphs with --no-cutoff")


def test_modes():
    rng = random.Random(3)
    graphs = [random_regular(12, 4, rng) for _ in range(5)]
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "4_12_tests.asc")
        with open(path, "w") as f:
            for i, adj in enumerate(graphs, 1):
                f.write(f"Graph {i}:\nMin Edge Cut: -1\nGirth: -1\n" + as_text(adj))
        r = subprocess.run([LIC, "--batch", path, "-o", os.path.join(tmp, "out")],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(os.path.join(tmp, "out", "4_12_tests_summary.txt")):
            fail("batch mode: " + r.stderr)
        out_csv = os.path.join(tmp, "data.csv")
        r = subprocess.run([LIC, "--dataset", tmp, "-o", out_csv], capture_output=True, text=True)
        if r.returncode != 0:
            fail("dataset mode: " + r.stderr)
            return
        rows = list(csv.DictReader(open(out_csv)))
        if len(rows) != len(graphs):
            fail(f"dataset mode: expected {len(graphs)} rows, got {len(rows)}")
        for row, adj in zip(rows, graphs):
            if int(row["longest_cycle_len"]) != brute_force(adj):
                fail("dataset mode: wrong value in CSV")
    print("batch and dataset modes")


if __name__ == "__main__":
    test_random_regular()
    test_known()
    test_fan_necklaces()
    test_non_regular()
    test_modes()
    print("ALL TESTS PASSED" if failures == 0 else f"{failures} FAILURE(S)")
    sys.exit(1 if failures else 0)