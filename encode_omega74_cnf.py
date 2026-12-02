"""Exact pure-DIMACS CNF encoder for zero-defect escape packings on Omega_74."""

from __future__ import annotations

from pathlib import Path

KNIGHT_S = ((-2, -1), (-2, 1), (-1, -2), (-1, 2), (1, -2), (1, 2), (2, -1), (2, 1))
OMEGA_STAR = {(r, c) for r in range(11) for c in range(11) if abs(r - 5) + abs(c - 5) <= 6}
PRUNED = {(0, 5), (2, 2), (2, 8), (5, 5), (8, 2), (8, 8), (10, 5)}
OMEGA_74 = sorted(OMEGA_STAR - PRUNED)


def encode_omega_cnf(omega_cells: list[tuple[int, int]]) -> tuple[int, list[list[int]], dict]:
    """Encode zero-defect (delta == 0) forest existence on omega_cells in pure CNF."""
    w_set = set(omega_cells)
    # Halo W_plus = Omega U N(Omega) contains all knight neighbors of interior cells.
    w_plus = sorted(w_set | {(u[0] + dr, u[1] + dc) for u in omega_cells for dr, dc in KNIGHT_S})
    wp_set = set(w_plus)
    M = len(w_plus)

    # All oriented knight arcs (u, v) inside W_plus.
    arcs = [(u, (u[0] + dr, u[1] + dc)) for u in w_plus for dr, dc in KNIGHT_S if (u[0] + dr, u[1] + dc) in wp_set]
    out_nbrs = {u: [v for a_u, v in arcs if a_u == u] for u in w_plus}

    # 1-based DIMACS variables: e[u], p[u, v], and unary order h[u, k] (d_topo(u) >= k).
    e_var = {u: i + 1 for i, u in enumerate(w_plus)}
    p_var = {arc: M + 1 + i for i, arc in enumerate(arcs)}
    h_base = M + len(arcs)

    def h_var(u_idx: int, k: int) -> int:
        # k in 1 .. M-1 (u_idx is 0-based index in w_plus)
        return h_base + u_idx * (M - 1) + k

    n_vars = h_base + M * (M - 1)
    u_idx_map = {u: i for i, u in enumerate(w_plus)}
    clauses: list[list[int]] = []

    # 1. Arc coherence: p[u,v] => e[u], p[u,v] => e[v], and no 2-cycle (u<->v).
    for u, v in arcs:
        pv = p_var[(u, v)]
        clauses.append([-pv, e_var[u]])
        clauses.append([-pv, e_var[v]])
        if u < v:
            clauses.append([-pv, -p_var[(v, u)]])

    # 2. Out-degree in forest F: == e[u] on Omega, <= e[u] on W_plus \ Omega.
    for u in w_plus:
        outs = [p_var[(u, v)] for v in out_nbrs[u]]
        if u in w_set:
            clauses.append([-e_var[u]] + outs)
        for i in range(len(outs)):
            for j in range(i + 1, len(outs)):
                clauses.append([-outs[i], -outs[j]])

    # 3. Strict unary topological order: p[u,v] => d_topo(v) >= d_topo(u) + 1.
    for u in w_plus:
        ui = u_idx_map[u]
        for k in range(2, M):
            clauses.append([-h_var(ui, k), h_var(ui, k - 1)])  # Monotonicity
    for u, v in arcs:
        pv = p_var[(u, v)]
        ui, vi = u_idx_map[u], u_idx_map[v]
        clauses.append([-pv, h_var(vi, 1)])  # Base: d_topo(v) >= 1
        for k in range(1, M - 1):
            clauses.append([-pv, -h_var(ui, k), h_var(vi, k + 1)])  # Propagation
        clauses.append([-pv, -h_var(ui, M - 1)])  # Ceiling: d_topo(u) < M - 1

    # 4. Zero defect delta(x) == 0 on every interior vertex x in Omega.
    for x in omega_cells:
        ex = e_var[x]
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        # Case e[x] == 0 => exactly one empty neighbor in N(x).
        clauses.append([ex] + [e_var[v] for v in nbrs])
        for i in range(len(nbrs)):
            for j in range(i + 1, len(nbrs)):
                clauses.append([ex, -e_var[nbrs[i]], -e_var[nbrs[j]]])
        # Case e[x] == 1 => every empty neighbor v in N(x) shares an F-edge with x.
        for v in nbrs:
            clauses.append([-ex, -e_var[v], p_var[(x, v)], p_var[(v, x)]])

    meta = {"w_plus": w_plus, "arcs": arcs, "e_var": e_var, "p_var": p_var}
    return n_vars, clauses, meta


def write_dimacs(path: Path, n_vars: int, clauses: list[list[int]]) -> None:
    """Write pure DIMACS CNF file (no floats)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii", newline="\n") as f:
        f.write(f"c Omega_74 zero-defect knight escape packing CNF (M=|W_plus|)\n")
        f.write(f"p cnf {n_vars} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(str(lit) for lit in cl) + " 0\n")


if __name__ == "__main__":
    assert len(OMEGA_74) == 74
    n_vars, clauses, meta = encode_omega_cnf(OMEGA_74)
    out_cnf = Path(__file__).resolve().parent / "certificates" / "omega74.cnf"
    write_dimacs(out_cnf, n_vars, clauses)
    print(f"Wrote {out_cnf} | |Omega|={len(OMEGA_74)}, |W_plus|={len(meta['w_plus'])}, vars={n_vars}, clauses={len(clauses)}")
