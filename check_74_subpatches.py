"""Verify all 74 subpatches Omega_74 \\ {x0} (73 cells) are SAT with valid zero-defect escape forests."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from pysat.solvers import Cadical195

from encode_omega74_cnf import KNIGHT_S, OMEGA_74, encode_omega_cnf

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent
OUT_JSON = ROOT / "certificates" / "omega74_73cell_witnesses.json"


def verify_graph_witness_direct(
    omega_sub: list[tuple[int, int]],
    w_plus: list[tuple[int, int]],
    e_map: dict[tuple[int, int], int],
    p_edges: set[tuple[tuple[int, int], tuple[int, int]]],
) -> tuple[bool, list[str]]:
    """Verify forest acyclicity (DFS), out-degrees, and 3-case delta(x)==0 directly on the graph."""
    errors: list[str] = []
    w_set = set(omega_sub)
    wp_set = set(w_plus)

    out_deg = {u: 0 for u in w_plus}
    adj: dict[tuple[int, int], list[tuple[int, int]]] = {u: [] for u in w_plus}
    for u, v in p_edges:
        if u not in wp_set or v not in wp_set:
            errors.append(f"Arc {u}->{v} outside W_plus")
            continue
        if (v[0] - u[0], v[1] - u[1]) not in KNIGHT_S:
            errors.append(f"Arc {u}->{v} not a knight jump")
        if e_map[u] != 1 or e_map[v] != 1:
            errors.append(f"Arc {u}->{v} connects non-empty vertex")
        if (v, u) in p_edges:
            errors.append(f"2-cycle {u}<->{v}")
        out_deg[u] += 1
        adj[u].append(v)

    for u in w_plus:
        if u in w_set:
            if out_deg[u] != e_map[u]:
                errors.append(f"Interior {u}: out_deg={out_deg[u]} != e={e_map[u]}")
        else:
            if out_deg[u] > e_map[u]:
                errors.append(f"Halo {u}: out_deg={out_deg[u]} > e={e_map[u]}")

    # Independent DFS directed-cycle check
    color = {u: 0 for u in w_plus}
    for start in w_plus:
        if color[start] != 0:
            continue
        stack: list[tuple[tuple[int, int], int]] = [(start, 0)]
        color[start] = 1
        while stack:
            node, idx = stack[-1]
            nbrs = adj[node]
            if idx < len(nbrs):
                stack[-1] = (node, idx + 1)
                nxt = nbrs[idx]
                if color[nxt] == 1:
                    errors.append(f"Directed cycle involving {node}->{nxt}")
                    break
                if color[nxt] == 0:
                    color[nxt] = 1
                    stack.append((nxt, 0))
            else:
                color[node] = 2
                stack.pop()

    # Direct 3-case delta(x) check on omega_sub
    for x in omega_sub:
        ex = e_map[x]
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        m = sum(e_map[v] for v in nbrs)
        deg_f = sum((1 if (x, v) in p_edges else 0) + (1 if (v, x) in p_edges else 0) for v in nbrs)
        if ex == 1:
            delta = m - deg_f
        elif m >= 1:
            delta = m - 1
        else:
            delta = 6
        if delta != 0:
            errors.append(f"Non-zero delta({x})={delta} (e={ex}, m={m}, degF={deg_f})")

    return len(errors) == 0, errors


def main() -> int:
    t0 = time.perf_counter()
    assert len(OMEGA_74) == 74
    witnesses = []
    unsat_cells = []

    for idx, x0 in enumerate(OMEGA_74):
        sub = [x for x in OMEGA_74 if x != x0]
        n_vars, clauses, meta = encode_omega_cnf(sub)
        t_s = time.perf_counter()
        with Cadical195(bootstrap_with=clauses) as solver:
            sat = solver.solve()
            dt = time.perf_counter() - t_s
            if not sat:
                print(f"[{idx+1:2d}/74] REMOVED {x0} -> UNSAT in {dt:.3f}s (STOP!)", flush=True)
                unsat_cells.append(list(x0))
                continue
            model = set(solver.get_model())

        w_plus = meta["w_plus"]
        e_var = meta["e_var"]
        p_var = meta["p_var"]
        e_map = {u: (1 if e_var[u] in model else 0) for u in w_plus}
        p_edges = {arc for arc, vid in p_var.items() if vid in model}

        ok, errs = verify_graph_witness_direct(sub, w_plus, e_map, p_edges)
        assert ok, f"Direct graph verification failed after removing {x0}: {errs[:5]}"
        witnesses.append({
            "removed_cell": list(x0),
            "subpatch_size": len(sub),
            "w_plus_size": len(w_plus),
            "solve_s": round(dt, 4),
            "empty_vertices": [list(u) for u in w_plus if e_map[u] == 1],
            "parent_arcs": [[list(u), list(v)] for u, v in sorted(p_edges)],
            "verified_zero_defect_direct": True,
        })
        if (idx + 1) % 10 == 0 or idx == 73:
            print(f"  [{idx+1:2d}/74] removed={x0} -> SAT & direct graph verified ({dt:.2f}s)", flush=True)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "total_tested": len(OMEGA_74),
        "sat_and_verified_count": len(witnesses),
        "unsat_count": len(unsat_cells),
        "unsat_cells": unsat_cells,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "witnesses": witnesses,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"\nBILAN 74 SOUS-PATCHS (73 cases): {len(witnesses)}/74 SAT & vérifiés, {len(unsat_cells)}/74 UNSAT ({payload['elapsed_s']}s)")
    if unsat_cells:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
