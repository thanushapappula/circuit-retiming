"""
retime.py - Retiming for clock period minimization (Leiserson-Saxe method)

Usage:
    python retime.py <input_file> [output_file]

Example:
    python retime.py example_input.txt example_output.txt

Steps the program performs (and prints):
    1. Read the circuit (nodes, node delays, edges with register counts)
    2. Compute the W and D matrices
    3. Find the original clock period
    4. For a candidate clock period c:
         a. Write the inequalities (Rule A: edges, Rule B: paths with D > c)
         b. Build the constraint graph
         c. Run Bellman-Ford to solve it (or detect that c is impossible)
    5. Binary search over the candidate values of c to find the smallest one
    6. Build the retimed circuit and write it to the output file
"""

import sys

INF = None  # marks "no path"


# ---------------------------------------------------------------------------
# Step 1: read the circuit file
# ---------------------------------------------------------------------------
def read_circuit(path):
    """Read the input file. Returns (n, delays, edges, max_clock).

    delays: dict node -> delay, nodes are numbered 1..n
    edges:  list of (u, v, registers)
    max_clock: the MaxClockCycle value, or None if the file has none
    """
    n = None
    delays_list = None
    edges = []
    max_clock = None

    with open(path) as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("//") or line.startswith("#"):
                continue
            if "=" not in line:
                continue
            key, value = [s.strip() for s in line.split("=", 1)]

            if key == "TotalNodes":
                n = int(value)
            elif key == "NodeDelays":
                delays_list = [float(x) for x in value.split(",")]
            elif key == "MaxClockCycle":
                max_clock = float(value)
            elif key.startswith("Edge"):
                edges.append((key[4:], int(value)))

    if n is None or delays_list is None:
        raise ValueError("The file must contain TotalNodes and NodeDelays.")
    if len(delays_list) != n:
        raise ValueError("NodeDelays must list exactly TotalNodes values.")

    delays = {i + 1: d for i, d in enumerate(delays_list)}

    parsed_edges = []
    for name, w in edges:
        u, v = parse_edge_name(name, n)
        if w < 0:
            raise ValueError(f"Edge {u}->{v} has a negative register count.")
        parsed_edges.append((u, v, w))

    return n, delays, parsed_edges, max_clock


def parse_edge_name(name, n):
    """Turn '13' into (1, 3). For circuits with 10+ nodes use '1_12' or '1-12'."""
    for sep in ("_", "-", ","):
        if sep in name:
            a, b = name.split(sep)
            return int(a), int(b)
    if n <= 9 and len(name) == 2:
        return int(name[0]), int(name[1])
    raise ValueError(
        f"Cannot read edge name 'Edge{name}'. With 10 or more nodes, "
        f"write edges like Edge1_12=0."
    )


# ---------------------------------------------------------------------------
# Step 2: W and D matrices
# ---------------------------------------------------------------------------
def compute_W_D(n, delays, edges):
    """Leiserson-Saxe trick: give each edge u->v the pair weight
    (registers, -delay(u)) and run Floyd-Warshall on pairs.
    Pairs compare like words in a dictionary: fewest registers first,
    then the most negative second part (= the largest delay).

    W(u,v) = first part of the shortest pair
    D(u,v) = delay(v) - second part
    """
    nodes = range(1, n + 1)
    S = {(u, v): INF for u in nodes for v in nodes}

    for u in nodes:
        S[(u, u)] = (0, 0)
    for u, v, w in edges:
        pair = (w, -delays[u])
        if u != v and (S[(u, v)] is INF or pair < S[(u, v)]):
            S[(u, v)] = pair

    for k in nodes:
        for i in nodes:
            if S[(i, k)] is INF:
                continue
            for j in nodes:
                if S[(k, j)] is INF:
                    continue
                cand = (S[(i, k)][0] + S[(k, j)][0], S[(i, k)][1] + S[(k, j)][1])
                if S[(i, j)] is INF or cand < S[(i, j)]:
                    S[(i, j)] = cand

    W, D = {}, {}
    for u in nodes:
        for v in nodes:
            if S[(u, v)] is INF:
                W[(u, v)] = INF
                D[(u, v)] = INF
            else:
                W[(u, v)] = S[(u, v)][0]
                D[(u, v)] = delays[v] - S[(u, v)][1]
    return W, D


def clock_period(n, W, D):
    """Clock period = the longest delay of a path with no registers."""
    return max(D[(u, v)] for u in range(1, n + 1) for v in range(1, n + 1)
               if W[(u, v)] == 0)


# ---------------------------------------------------------------------------
# Steps 4a-4c: inequalities, constraint graph, Bellman-Ford
# ---------------------------------------------------------------------------
def build_inequalities(n, edges, W, D, c):
    """Each inequality is (u, v, k, reason) meaning r(u) - r(v) <= k."""
    ineq = []
    # Rule A: no edge may end up with negative registers
    for u, v, w in edges:
        ineq.append((u, v, w, f"edge {u}->{v} (w={w})"))
    # Rule B: every path slower than c must get at least one register
    for u in range(1, n + 1):
        for v in range(1, n + 1):
            if D[(u, v)] is not INF and D[(u, v)] > c:
                ineq.append((u, v, W[(u, v)] - 1,
                             f"D({u},{v})={fmt(D[(u, v)])} > c, W={W[(u, v)]}"))
    return ineq


def build_constraint_graph(n, ineq):
    """r(u) - r(v) <= k  becomes an arrow v -> u with weight k.
    When two inequalities give the same arrow, keep the smaller k.
    Node 0 is an extra start node with weight-0 arrows to every node."""
    arcs = {}
    for u, v, k, _ in ineq:
        if (v, u) not in arcs or k < arcs[(v, u)]:
            arcs[(v, u)] = k
    for x in range(1, n + 1):
        arcs[(0, x)] = 0
    return arcs


def bellman_ford(n, arcs, log):
    """Shortest distances from node 0. Returns dict node -> distance,
    or None if there is a negative cycle (meaning c is impossible)."""
    dist = {x: float("inf") for x in range(0, n + 1)}
    dist[0] = 0

    for it in range(1, n + 1):  # n+1 nodes -> n passes
        changed = False
        for (a, b), k in sorted(arcs.items()):
            if dist[a] + k < dist[b]:
                dist[b] = dist[a] + k
                changed = True
        log(f"    pass {it}: " + ", ".join(
            f"r{x}={fmt(dist[x])}" for x in range(1, n + 1)))
        if not changed:
            break

    for (a, b), k in arcs.items():
        if dist[a] + k < dist[b]:
            return None  # still improving -> negative cycle
    return {x: dist[x] for x in range(1, n + 1)}


def test_clock(n, edges, W, D, c, log):
    """Run steps 4a-4c for one value of c. Returns r or None."""
    log("")
    log("=" * 64)
    log(f"Testing clock period c = {fmt(c)}")
    log("=" * 64)

    ineq = build_inequalities(n, edges, W, D, c)
    log(f"Inequalities ({len(ineq)} total), form r(u) - r(v) <= k:")
    for u, v, k, why in ineq:
        log(f"    r{u} - r{v} <= {k:>3}     [{why}]")

    arcs = build_constraint_graph(n, ineq)
    log("Constraint graph (arrow v -> u with weight k for each inequality):")
    for (a, b), k in sorted(arcs.items()):
        log(f"    {a} -> {b}   weight {k}")

    log("Bellman-Ford from node 0:")
    r = bellman_ford(n, arcs, log)
    if r is None:
        log(f"  Negative cycle found -> c = {fmt(c)} is NOT possible.")
    else:
        log(f"  Solution found -> c = {fmt(c)} IS possible, "
            f"r = <{', '.join(fmt(r[x]) for x in range(1, n + 1))}>")
    return r


# ---------------------------------------------------------------------------
# Helpers for printing
# ---------------------------------------------------------------------------
def fmt(x):
    if x is INF:
        return "-"
    if isinstance(x, float) and x == float("inf"):
        return "inf"
    return str(int(x)) if float(x).is_integer() else str(x)


def matrix_text(n, M, title):
    lines = [title, "      " + "".join(f"{'to ' + str(v):>7}" for v in range(1, n + 1))]
    for u in range(1, n + 1):
        lines.append(f"from {u}" + "".join(f"{fmt(M[(u, v)]):>7}" for v in range(1, n + 1)))
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    if len(sys.argv) < 2:
        print("Usage: python retime.py <input_file> [output_file]")
        sys.exit(1)
    in_path = sys.argv[1]
    out_path = sys.argv[2] if len(sys.argv) > 2 else in_path.rsplit(".", 1)[0] + "_retimed.txt"

    report = []
    def log(s=""):
        print(s)
        report.append(s)

    # Step 1
    n, delays, edges, max_clock = read_circuit(in_path)
    log("STEP 1: Input circuit")
    log(f"  Nodes: {n}")
    log("  Node delays: " + ", ".join(f"d({x})={fmt(delays[x])}" for x in range(1, n + 1)))
    log("  Edges (registers): " + ", ".join(f"{u}->{v}:{w}" for u, v, w in edges))
    if max_clock is not None:
        log(f"  MaxClockCycle (upper limit for c): {fmt(max_clock)}")

    # Step 2
    W, D = compute_W_D(n, delays, edges)
    log("")
    log("STEP 2: W and D matrices")
    log(matrix_text(n, W, "W(u,v) = fewest registers on any path u -> v"))
    log("")
    log(matrix_text(n, D, "D(u,v) = largest delay among those fewest-register paths"))

    # Step 3
    phi0 = clock_period(n, W, D)
    log("")
    log(f"STEP 3: Original clock period = {fmt(phi0)} "
        f"(longest path with no registers)")

    # Step 5: candidates and binary search
    candidates = sorted({D[k] for k in D if D[k] is not INF})
    if max_clock is not None:
        candidates = [c for c in candidates if c <= max_clock]
    log("")
    log("STEP 4: Candidate clock periods (distinct values in D): "
        + ", ".join(fmt(c) for c in candidates))
    log("        Binary search for the smallest possible one.")

    best_c, best_r = None, None
    lo, hi = 0, len(candidates) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        c = candidates[mid]
        r = test_clock(n, edges, W, D, c, log)
        if r is not None:
            best_c, best_r = c, r
            hi = mid - 1
        else:
            lo = mid + 1

    log("")
    if best_r is None:
        log("RESULT: no candidate clock period was possible "
            "(check MaxClockCycle or the circuit).")
        sys.exit(2)

    # Normalize so the smallest r is 0 (slide 49: adding a constant changes nothing)
    shift = -min(best_r.values())
    r = {x: best_r[x] + shift for x in best_r}

    # Step 6: retimed circuit
    new_edges = [(u, v, int(w + r[v] - r[u])) for u, v, w in edges]
    W2, D2 = compute_W_D(n, delays, new_edges)
    phi_new = clock_period(n, W2, D2)

    log("STEP 5: Result")
    log(f"  Minimum clock period: {fmt(best_c)}")
    log(f"  Retiming vector (from Bellman-Ford): "
        f"<{', '.join(fmt(best_r[x]) for x in range(1, n + 1))}>")
    log(f"  Same vector shifted so the smallest value is 0: "
        f"<{', '.join(fmt(r[x]) for x in range(1, n + 1))}>")
    log("")
    log("STEP 6: Retimed circuit, w_r(e) = w(e) + r(v) - r(u)")
    for (u, v, w), (_, _, w2) in zip(edges, new_edges):
        log(f"  Edge {u}->{v}: {w} + {fmt(r[v])} - {fmt(r[u])} = {w2}")
    log(f"  Registers: {sum(w for _, _, w in edges)} before, "
        f"{sum(w for _, _, w in new_edges)} after")
    log(f"  Clock period: {fmt(phi0)} before, {fmt(phi_new)} after")

    # Write the retimed circuit in the same format as the input
    with open(out_path, "w") as f:
        f.write("// Retimed circuit (clock period minimization)\n")
        f.write(f"// Original clock period = {fmt(phi0)}, new clock period = {fmt(phi_new)}\n")
        f.write(f"// Retiming vector r = <{', '.join(fmt(r[x]) for x in range(1, n + 1))}>\n\n")
        f.write(f"TotalNodes={n}\n\n")
        f.write("NodeDelays=" + ",".join(fmt(delays[x]) for x in range(1, n + 1)) + "\n\n")
        sep = "" if n <= 9 else "_"
        for u, v, w in new_edges:
            f.write(f"Edge{u}{sep}{v}={w}\n")
        f.write(f"\nClockPeriod={fmt(phi_new)}\n")

    log_path = out_path.rsplit(".", 1)[0] + "_log.txt"
    with open(log_path, "w") as f:
        f.write("\n".join(report) + "\n")

    log("")
    log(f"Retimed circuit written to: {out_path}")
    log(f"Full step-by-step log written to: {log_path}")


if __name__ == "__main__":
    main()
