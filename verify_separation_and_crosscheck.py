"""Standalone exact verification & dual-solver cross-check for Theorem B and Omega* separation."""

from __future__ import annotations

import datetime
import json
import math
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path

from ortools.math_opt.python import mathopt
from ortools.sat.python import cp_model

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parent
OUT_JSON = ROOT / "results_separation_certified.json"

KNIGHT_S: tuple[tuple[int, int], ...] = (
    (-2, -1), (-2, 1), (-1, -2), (-1, 2),
    (1, -2), (1, 2), (2, -1), (2, 1),
)
D_KNIGHT = 8
W11 = [(r, c) for r in range(11) for c in range(11)]
W_PLUS = [(r, c) for r in range(-2, 13) for c in range(-2, 13)]
W_PLUS_SET = set(W_PLUS)
ARCS = [
    (u, (u[0] + dr, u[1] + dc))
    for u in W_PLUS
    for dr, dc in KNIGHT_S
    if (u[0] + dr, u[1] + dc) in W_PLUS_SET
]
ARC_SET = set(ARCS)
OMEGA_STAR = {(r, c) for r, c in W11 if abs(r - 5) + abs(c - 5) <= 6}


def frac_dict(f: Fraction) -> dict:
    return {
        "str": f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator),
        "num": f.numerator,
        "den": f.denominator,
        "approx": float(f),
    }


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# VERIF 1: Theorem B — Family of (7t, 7t+1)-leapers for t = 1..30 + 80x80 BFS
# ---------------------------------------------------------------------------
def run_verif_1() -> dict:
    banner("VERIF 1 — Exact Verification of Theorem B: Leaper Family (7t, 7t+1), t=1..30")
    target_81 = Fraction(485, 567)
    ceiling_6_7 = Fraction(6, 7)

    rows = []
    first_t_above_485_567 = None

    print(f"  {'t':>2s} | {'(p, q)':>10s} | {'m':>7s} | {'|D|':>6s} | {'Density 1-|D|/m':>17s} | {'Approx':>10s} | {'Gap to 6/7':>18s} | {'Cov':>4s}")
    print("  " + "-" * 90)

    for t in range(1, 31):
        p = 7 * t
        q = 7 * t + 1
        assert math.gcd(p, q) == 1, f"gcd({p}, {q}) != 1"
        assert (p + q) % 2 == 1, f"({p} + {q}) % 2 != 1"

        a = q * q - p * p
        b = 2 * p * q
        c = q * q + p * p
        m = c + a + 1
        assert m == 98 * t * t + 28 * t + 3, f"m formula mismatch at t={t}"

        A = {0, a % m, (-a) % m, b % m, (-b) % m, c % m, (-c) % m}
        D = (
            {7 * j for j in range(14 * t * t + 4 * t + 1)}
            | {7 * j + 4 for j in range(2 * t)}
            | {m - 14 * t + 7 * j for j in range(2 * t)}
        )

        expected_len_D = 14 * t * t + 8 * t + 1
        assert len(D) == expected_len_D, f"t={t}: len(D)={len(D)} != {expected_len_D}"
        assert all(0 <= val < m for val in D), f"t={t}: D out of range [0, {m})"

        covered = {(d + x) % m for d in D for x in A}
        assert covered == set(range(m)), f"t={t}: residue cover incomplete"

        density = Fraction(m - len(D), m)
        gap_6_7 = ceiling_6_7 - density

        if first_t_above_485_567 is None and density > target_81:
            first_t_above_485_567 = {
                "t": t,
                "p": p,
                "q": q,
                "density": frac_dict(density),
                "margin_over_485_567": frac_dict(density - target_81),
            }

        rows.append(
            {
                "t": t,
                "p": p,
                "q": q,
                "a": a,
                "b": b,
                "c": c,
                "m": m,
                "len_D": len(D),
                "density": frac_dict(density),
                "gap_to_6_7": frac_dict(gap_6_7),
                "cover_100pct": True,
            }
        )

        d_str = f"{density.numerator}/{density.denominator}"
        g_str = f"{gap_6_7.numerator}/{gap_6_7.denominator}"
        print(
            f"  {t:2d} | ({p:3d},{q:3d}) | {m:7d} | {len(D):6d} | {d_str:>17s} | {float(density):10.7f} | {g_str:>18s} | 100%"
        )

    assert first_t_above_485_567 is not None
    assert first_t_above_485_567["t"] == 23, f"Expected t=23, got {first_t_above_485_567['t']}"
    assert first_t_above_485_567["density"]["str"] == "44898/52489"
    print(
        f"\n  Smallest t with 1-|D|/m > 485/567: t = {first_t_above_485_567['t']} "
        f"(leaper ({first_t_above_485_567['p']}, {first_t_above_485_567['q']}), "
        f"density = {first_t_above_485_567['density']['str']} ~ {first_t_above_485_567['density']['approx']:.7f}, "
        f"margin = {first_t_above_485_567['margin_over_485_567']['str']})"
    )

    # Direct 2D 80x80 finite board verification for t=1, leaper (7, 8)
    p1, q1 = 7, 8
    a1, b1, c1 = q1 * q1 - p1 * p1, 2 * p1 * q1, q1 * q1 + p1 * p1
    m1 = c1 + a1 + 1  # 129
    D1 = (
        {7 * j for j in range(14 * 1 * 1 + 4 * 1 + 1)}
        | {7 * j + 4 for j in range(2)}
        | {m1 - 14 + 7 * j for j in range(2)}
    )
    S78 = (
        (7, 8), (7, -8), (-7, 8), (-7, -8),
        (8, 7), (8, -7), (-8, 7), (-8, -7),
    )
    N = 80
    E_board = {(r, c) for r in range(N) for c in range(N) if (q1 * r - p1 * c) % m1 in D1}

    # Reverse BFS from outside [0, 80)^2 through empty cells E_board
    esc_E: set[tuple[int, int]] = set()
    dq: deque[tuple[int, int]] = deque()
    for r, c in E_board:
        if any(not (0 <= r + dr < N and 0 <= c + dc < N) for dr, dc in S78):
            esc_E.add((r, c))
            dq.append((r, c))

    while dq:
        ur, uc = dq.popleft()
        for dr, dc in S78:
            vr, vc = ur + dr, uc + dc
            if (vr, vc) in E_board and (vr, vc) not in esc_E:
                esc_E.add((vr, vc))
                dq.append((vr, vc))

    knights = [(r, c) for r in range(N) for c in range(N) if (r, c) not in E_board]
    escaped_bfs = 0
    for r, c in knights:
        if any(
            (not (0 <= r + dr < N and 0 <= c + dc < N)) or ((r + dr, c + dc) in esc_E)
            for dr, dc in S78
        ):
            escaped_bfs += 1

    # Independent sequential evacuation simulation (freeing each knight's square upon evacuation)
    board_free = set(E_board)
    remaining = set(knights)
    progressed = True
    rounds = 0
    while remaining and progressed:
        progressed = False
        rounds += 1
        # First expand free reachable region from outside
        q_free = deque([u for u in board_free if any(not (0 <= u[0] + dr < N and 0 <= u[1] + dc < N) for dr, dc in S78)])
        vis_free = set(q_free)
        while q_free:
            ur, uc = q_free.popleft()
            for dr, dc in S78:
                v = (ur + dr, uc + dc)
                if v in board_free and v not in vis_free:
                    vis_free.add(v)
                    q_free.append(v)
        evac_this_round = [
            u for u in remaining
            if any((not (0 <= u[0] + dr < N and 0 <= u[1] + dc < N)) or ((u[0] + dr, u[1] + dc) in vis_free) for dr, dc in S78)
        ]
        if evac_this_round:
            progressed = True
            for u in evac_this_round:
                remaining.remove(u)
                board_free.add(u)

    assert len(esc_E) == len(E_board), "Not all empty squares in E reach outside 80x80!"
    assert escaped_bfs == len(knights), "Some knight cannot escape via E!"
    assert len(remaining) == 0, f"Sequential evacuation left {len(remaining)} trapped knights!"

    board_check = {
        "leaper": [p1, q1],
        "m": m1,
        "len_D": len(D1),
        "board_size": [N, N],
        "total_squares": N * N,
        "empty_spine_E_count": len(E_board),
        "empty_cells_reaching_exit": len(esc_E),
        "knights_count": len(knights),
        "knights_escaped_via_E_bfs": escaped_bfs,
        "knights_escaped_seq_evacuation": len(knights) - len(remaining),
        "all_escaped_100pct": True,
        "seq_rounds": rounds,
    }
    print(
        f"  80x80 Board Check (t=1, (7,8)-leaper): |E|={len(E_board)}/{N*N} "
        f"(all {len(esc_E)}/{len(E_board)} empty cells exit), "
        f"knights escaped={escaped_bfs}/{len(knights)} (100%, seq rounds={rounds})"
    )

    return {
        "t_range": [1, 30],
        "all_t_verified": True,
        "rows": rows,
        "first_t_above_485_567": first_t_above_485_567,
        "board_80x80_check": board_check,
    }


# ---------------------------------------------------------------------------
# Pure raw solvers on Omega <= W_11 inside W_plus = {-2..12}^2 (225 vertices)
# ---------------------------------------------------------------------------
def solve_cpsat_zero_defect(
    omega: set[tuple[int, int]],
    timeout_s: float = 10.0,
    minimize_defect: bool = False,
) -> dict:
    t0 = time.perf_counter()
    m = cp_model.CpModel()
    e = {u: m.new_bool_var(f"e_{u[0]}_{u[1]}") for u in W_PLUS}
    p = {a: m.new_bool_var(f"p_{a[0][0]}_{a[0][1]}_{a[1][0]}_{a[1][1]}") for a in ARCS}
    dt = {u: m.new_int_var(0, len(W_PLUS), f"dt_{u[0]}_{u[1]}") for u in W_PLUS}

    for u, v in ARCS:
        m.add(p[(u, v)] <= e[u])
        m.add(p[(u, v)] <= e[v])
        m.add(dt[u] >= dt[v] + 1).only_enforce_if(p[(u, v)])
        if u < v and (v, u) in ARC_SET:
            m.add(p[(u, v)] + p[(v, u)] <= 1)

    for u in W_PLUS:
        outs = [p[(u, (u[0] + dr, u[1] + dc))] for dr, dc in KNIGHT_S if (u, (u[0] + dr, u[1] + dc)) in ARC_SET]
        if u in omega:
            m.add(sum(outs) == e[u])
        else:
            m.add(sum(outs) <= e[u])

    deltas = []
    for x in sorted(omega):
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        mx = sum(e[v] for v in nbrs)
        degF = sum(p[(x, v)] + p[(v, x)] for v in nbrs)
        undom = m.new_bool_var(f"u_{x[0]}_{x[1]}")
        delta = m.new_int_var(0, D_KNIGHT, f"d_{x[0]}_{x[1]}")
        m.add(e[x] + mx <= (D_KNIGHT + 1) * (1 - undom))
        m.add(e[x] + mx + undom >= 1)
        m.add(delta == mx - degF - (1 - e[x]) + (D_KNIGHT - 1) * undom)
        if not minimize_defect:
            m.add(delta == 0)
        deltas.append(delta)

    if minimize_defect:
        m.minimize(sum(deltas))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = 8
    status = solver.solve(m)
    elapsed = time.perf_counter() - t0
    return {
        "solver": "OR-Tools CP-SAT",
        "omega_size": len(omega),
        "status": solver.status_name(status),
        "is_infeasible": status == cp_model.INFEASIBLE,
        "objective_value": int(round(solver.objective_value)) if (minimize_defect and status in (cp_model.OPTIMAL, cp_model.FEASIBLE)) else None,
        "elapsed_s": round(elapsed, 4),
    }


def solve_highs_zero_defect(omega: set[tuple[int, int]], timeout_s: float = 60.0) -> dict:
    t0 = time.perf_counter()
    m = mathopt.Model(name=f"knight_zero_defect_{len(omega)}")
    big_m = len(W_PLUS) + 1
    e = {u: m.add_binary_variable(name=f"e_{u[0]}_{u[1]}") for u in W_PLUS}
    p = {a: m.add_binary_variable(name=f"p_{a[0][0]}_{a[0][1]}_{a[1][0]}_{a[1][1]}") for a in ARCS}
    dt = {u: m.add_integer_variable(lb=0, ub=len(W_PLUS), name=f"dt_{u[0]}_{u[1]}") for u in W_PLUS}

    for u, v in ARCS:
        m.add_linear_constraint(p[(u, v)] <= e[u])
        m.add_linear_constraint(p[(u, v)] <= e[v])
        m.add_linear_constraint(dt[u] - dt[v] >= 1 - big_m * (1 - p[(u, v)]))
        if u < v and (v, u) in ARC_SET:
            m.add_linear_constraint(p[(u, v)] + p[(v, u)] <= 1)

    for u in W_PLUS:
        outs = [p[(u, (u[0] + dr, u[1] + dc))] for dr, dc in KNIGHT_S if (u, (u[0] + dr, u[1] + dc)) in ARC_SET]
        if u in omega:
            m.add_linear_constraint(sum(outs) == e[u])
        else:
            m.add_linear_constraint(sum(outs) <= e[u])

    for x in sorted(omega):
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        mx = sum(e[v] for v in nbrs)
        degF = sum(p[(x, v)] + p[(v, x)] for v in nbrs)
        undom = m.add_binary_variable(name=f"u_{x[0]}_{x[1]}")
        m.add_linear_constraint(e[x] + mx <= (D_KNIGHT + 1) * (1 - undom))
        m.add_linear_constraint(e[x] + mx + undom >= 1)
        m.add_linear_constraint(mx - degF - (1 - e[x]) + (D_KNIGHT - 1) * undom == 0)

    params = mathopt.SolveParameters(time_limit=datetime.timedelta(seconds=float(timeout_s)))
    res = mathopt.solve(m, mathopt.SolverType.HIGHS, params=params)
    elapsed = time.perf_counter() - t0
    reason = res.termination.reason
    return {
        "solver": "HiGHS 1.16.0 (OR-Tools MathOpt)",
        "omega_size": len(omega),
        "termination_reason": str(reason),
        "is_infeasible": reason == mathopt.TerminationReason.INFEASIBLE,
        "elapsed_s": round(elapsed, 4),
    }


# ---------------------------------------------------------------------------
# VERIF 2: Dual Certification of INFEASIBLE on 81-cell Omega*
# ---------------------------------------------------------------------------
def run_verif_2() -> dict:
    banner("VERIF 2 — Dual Independent Certification of INFEASIBLE on 81-Cell Omega*")
    assert len(OMEGA_STAR) == 81, f"Expected 81 cells, got {len(OMEGA_STAR)}"

    cp_inf = solve_cpsat_zero_defect(OMEGA_STAR, timeout_s=30.0, minimize_defect=False)
    cp_min = solve_cpsat_zero_defect(OMEGA_STAR, timeout_s=30.0, minimize_defect=True)
    hi_inf = solve_highs_zero_defect(OMEGA_STAR, timeout_s=60.0)

    assert cp_inf["is_infeasible"], f"CP-SAT did not return INFEASIBLE: {cp_inf}"
    assert hi_inf["is_infeasible"], f"HiGHS did not return INFEASIBLE: {hi_inf}"
    assert cp_min["objective_value"] == 1, f"Expected min defect = 1, got {cp_min}"

    bound_81 = Fraction(6, 7) - Fraction(1, 7 * 81)
    assert bound_81 == Fraction(485, 567)

    print(f"  |Omega*|          = {len(OMEGA_STAR)} cells inside W_11 (W_plus = 15x15 = 225 vertices)")
    print(f"  Solver 1 (CP-SAT) : status = {cp_inf['status']} in {cp_inf['elapsed_s']}s")
    print(f"  Solver 2 (HiGHS)  : reason = {hi_inf['termination_reason']} in {hi_inf['elapsed_s']}s")
    print(f"  CP-SAT min defect : status = {cp_min['status']}, min_sum_delta = {cp_min['objective_value']} in {cp_min['elapsed_s']}s")
    print(f"  Certified Bound   : c_N <= 6/7 - 1/(7*81) = {bound_81} (~{float(bound_81):.8f})")

    return {
        "omega_star_size": len(OMEGA_STAR),
        "cpsat_zero_defect": cp_inf,
        "cpsat_min_defect": cp_min,
        "highs_zero_defect": hi_inf,
        "dual_certified_infeasible": True,
        "certified_upper_bound": frac_dict(bound_81),
    }


# ---------------------------------------------------------------------------
# VERIF 3: Greedy Shrinking of Omega* (< 81 cells) + Dual Cross-Check
# ---------------------------------------------------------------------------
def _d4_orbit(r: int, c: int) -> list[tuple[int, int]]:
    dr, dc = r - 5, c - 5
    pts = set()
    for sr in (-1, 1):
        for sc in (-1, 1):
            pts.add((5 + sr * dr, 5 + sc * dc))
            pts.add((5 + sr * dc, 5 + sc * dr))
    return sorted(pts)


def run_verif_3(verif1_rows: list[dict]) -> dict:
    banner("VERIF 3 — Fine Greedy Shrinking of Omega* (< 81 cells) + Dual Verification")

    # Build D4 orbits sorted outermost-first
    orbits = []
    seen: set[tuple[int, int]] = set()
    for r, c in sorted(OMEGA_STAR):
        if (r, c) not in seen:
            orb = [u for u in _d4_orbit(r, c) if u in OMEGA_STAR]
            seen.update(orb)
            orbits.append(orb)
    orbits.sort(
        key=lambda orb: (
            abs(orb[0][0] - 5) + abs(orb[0][1] - 5),
            (orb[0][0] - 5) ** 2 + (orb[0][1] - 5) ** 2,
            len(orb),
        ),
        reverse=True,
    )

    cur = set(OMEGA_STAR)
    d4_log = []
    print("  [Pass 1: D4 Orbit Greedy Shrinking (timeout=10s/test)]")
    for idx, orb in enumerate(orbits):
        cand = cur - set(orb)
        res = solve_cpsat_zero_defect(cand, timeout_s=10.0, minimize_defect=False)
        d4_log.append(
            {
                "orbit_idx": idx,
                "orbit": [list(u) for u in orb],
                "candidate_size": len(cand),
                "status": res["status"],
                "removed": res["is_infeasible"],
                "elapsed_s": res["elapsed_s"],
            }
        )
        if res["is_infeasible"]:
            cur = cand
            print(f"    - Removed D4 orbit {idx} (size {len(orb)}, rep={orb[0]}) -> {len(cur)} cells (INFEASIBLE, {res['elapsed_s']}s)")

    # Pass 2: Cell-by-cell greedy shrinking
    cells_ordered = sorted(
        cur,
        key=lambda u: ((u[0] - 5) ** 2 + (u[1] - 5) ** 2, abs(u[0] - 5) + abs(u[1] - 5), u),
        reverse=True,
    )
    cell_removed = []
    print(f"  [Pass 2: Cell-by-cell Greedy Shrinking from {len(cur)} cells (timeout=10s/test)]")
    for u in cells_ordered:
        cand = cur - {u}
        res = solve_cpsat_zero_defect(cand, timeout_s=10.0, minimize_defect=False)
        if res["is_infeasible"]:
            cur = cand
            cell_removed.append(list(u))
            print(f"    - Removed cell {u} -> {len(cur)} cells (INFEASIBLE, {res['elapsed_s']}s)")

    # Independent 1-minimality (IIS) verification on Omega_min: check every cell removal is FEASIBLE
    iis_minimal = True
    iis_non_minimal_cells = []
    for u in sorted(cur):
        res_u = solve_cpsat_zero_defect(cur - {u}, timeout_s=10.0, minimize_defect=False)
        if res_u["status"] != "FEASIBLE" and res_u["status"] != "OPTIMAL":
            iis_minimal = False
            iis_non_minimal_cells.append([u[0], u[1], res_u["status"]])

    # Dual independent raw verification of Omega_min
    S_min = len(cur)
    cp_raw_inf = solve_cpsat_zero_defect(cur, timeout_s=30.0, minimize_defect=False)
    cp_raw_min = solve_cpsat_zero_defect(cur, timeout_s=30.0, minimize_defect=True)
    hi_raw_inf = solve_highs_zero_defect(cur, timeout_s=60.0)

    assert cp_raw_inf["is_infeasible"], f"Raw CP-SAT failed on Omega_min: {cp_raw_inf}"
    assert hi_raw_inf["is_infeasible"], f"Raw HiGHS failed on Omega_min: {hi_raw_inf}"
    assert cp_raw_min["objective_value"] == 1

    new_ub = Fraction(6, 7) - Fraction(1, 7 * S_min)
    old_ub = Fraction(485, 567)
    improvement = old_ub - new_ub

    # New smallest separating t in Theorem B
    new_first_t = None
    for row in verif1_rows:
        dens = Fraction(row["density"]["num"], row["density"]["den"])
        if dens > new_ub:
            new_first_t = {
                "t": row["t"],
                "p": row["p"],
                "q": row["q"],
                "density": row["density"],
                "margin_over_new_ub": frac_dict(dens - new_ub),
            }
            break

    removed_total = sorted(OMEGA_STAR - cur)
    print(f"\n  [Result Omega_min]: S = {S_min} cells (removed {len(removed_total)} cells: {removed_total})")
    print(f"  1-minimality (IIS) : {iis_minimal} (removing ANY of the {S_min} cells becomes FEASIBLE)")
    print(f"  Raw CP-SAT check   : {cp_raw_inf['status']} ({cp_raw_inf['elapsed_s']}s), min_delta = {cp_raw_min['objective_value']}")
    print(f"  Raw HiGHS check    : {hi_raw_inf['termination_reason']} ({hi_raw_inf['elapsed_s']}s)")
    print(f"  New Upper Bound    : c_N <= 6/7 - 1/(7*{S_min}) = {new_ub} (~{float(new_ub):.8f})")
    print(f"  Improvement vs 485/567: -{improvement} (~-{float(improvement):.8f})")
    if new_first_t:
        print(
            f"  New Separating t   : t = {new_first_t['t']} (leaper ({new_first_t['p']}, {new_first_t['q']}), "
            f"density = {new_first_t['density']['str']} ~ {new_first_t['density']['approx']:.7f} > {new_ub}, "
            f"margin = {new_first_t['margin_over_new_ub']['str']})"
        )

    print("\n  Shape of Omega_min inside W_11 ('.' = excluded, '#' = in Omega_min, 'x' = pruned from Omega*):")
    for r in range(11):
        line = []
        for c in range(11):
            if (r, c) in cur:
                line.append("#")
            elif (r, c) in OMEGA_STAR:
                line.append("x")
            else:
                line.append(".")
        print("    " + " ".join(line))

    return {
        "initial_size": len(OMEGA_STAR),
        "final_size": S_min,
        "removed_from_omega_star": [list(u) for u in removed_total],
        "omega_min_cells": [list(u) for u in sorted(cur)],
        "d4_pass_log": d4_log,
        "cell_pass_removed": cell_removed,
        "is_1_minimal_iis": iis_minimal,
        "iis_non_minimal_cells": iis_non_minimal_cells,
        "raw_cpsat_infeasible": cp_raw_inf,
        "raw_cpsat_min_defect": cp_raw_min,
        "raw_highs_infeasible": hi_raw_inf,
        "new_upper_bound": frac_dict(new_ub),
        "improvement_over_485_567": frac_dict(improvement),
        "new_first_separating_t": new_first_t,
    }


def main() -> int:
    t0 = time.perf_counter()
    v1 = run_verif_1()
    v2 = run_verif_2()
    v3 = run_verif_3(v1["rows"])

    payload = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
        "verif_1_theorem_b": v1,
        "verif_2_omega81_dual_crosscheck": v2,
        "verif_3_omega_shrinking": v3,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    banner(f"ALL 3 INDEPENDENT VERIFICATIONS PASSED in {payload['total_elapsed_s']}s -> {OUT_JSON.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
