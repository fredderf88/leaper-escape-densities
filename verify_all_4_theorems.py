"""Unified standalone verification script for Theorems 1-5 and Z^4/LP follow-up probes."""

from __future__ import annotations

import datetime
import hashlib
import json
import math
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Any

from ortools.sat.python import cp_model

try:
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

from ortools.math_opt.python import mathopt

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent
STATE_PATH = ROOT / "autopilot_state.json"
FOLLOWUP_PATH = ROOT / "results_probe_followup.json"
OUT_JSON = ROOT / "papers" / "verified_metrics.json"

KNIGHT_S: tuple[tuple[int, int], ...] = (
    (-2, -1), (-2, 1), (-1, -2), (-1, 2),
    (1, -2), (1, 2), (2, -1), (2, 1),
)


def banner(msg: str) -> None:
    print(f"\n{'=' * 78}\n{msg}\n{'=' * 78}", flush=True)


def frac_dict(f: Fraction) -> dict[str, Any]:
    return {
        "str": f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator),
        "num": f.numerator,
        "den": f.denominator,
        "approx": round(float(f), 10),
    }


def make_leaper_generators(p: int, q: int) -> tuple[tuple[int, int], ...]:
    pts = {(sp * p, sq * q) for sp in (-1, 1) for sq in (-1, 1)} | {
        (sq * q, sp * p) for sp in (-1, 1) for sq in (-1, 1)
    }
    pts.discard((0, 0))
    return tuple(sorted(pts))


def make_leaper_4gens(p: int, q: int) -> tuple[tuple[int, int], ...]:
    return ((p, q), (q, p), (-p, q), (q, -p))


def verify_board_bfs(S: tuple[tuple[int, int], ...], N_board: int, is_empty_fn: Any) -> dict[str, Any]:
    E_board = {(r, c) for r in range(N_board) for c in range(N_board) if is_empty_fn(r, c)}
    esc_E: set[tuple[int, int]] = set()
    dq: deque[tuple[int, int]] = deque()
    for r, c in E_board:
        if any(not (0 <= r + dr < N_board and 0 <= c + dc < N_board) for dr, dc in S):
            esc_E.add((r, c))
            dq.append((r, c))
    while dq:
        ur, uc = dq.popleft()
        for dr, dc in S:
            v = (ur + dr, uc + dc)
            if v in E_board and v not in esc_E:
                esc_E.add(v)
                dq.append(v)

    total = N_board * N_board
    n_knights = total - len(E_board)
    escaped_knights = 0
    for r in range(N_board):
        for c in range(N_board):
            if (r, c) in E_board:
                continue
            if any(
                (not (0 <= r + dr < N_board and 0 <= c + dc < N_board)) or ((r + dr, c + dc) in esc_E)
                for dr, dc in S
            ):
                escaped_knights += 1

    return {
        "board_size": N_board,
        "total_squares": total,
        "empty_count": len(E_board),
        "empty_escaping": len(esc_E),
        "knights_count": n_knights,
        "knights_escaped": escaped_knights,
        "all_escaped_100pct": (escaped_knights == n_knights) and (len(esc_E) == len(E_board)),
        "density": frac_dict(Fraction(n_knights, total)),
    }


# ---------------------------------------------------------------------------
# 1. THEOREM 1 — Knight (1, 2): Omega_74 + Dual Solver + 5/6 Foliation + HNF
# ---------------------------------------------------------------------------

def solve_omega_cpsat_zero_defect(omega: set[tuple[int, int]], timeout_s: float = 60.0) -> dict[str, Any]:
    t0 = time.perf_counter()
    W_plus = [(r, c) for r in range(-2, 13) for c in range(-2, 13)]
    v_idx = {u: i for i, u in enumerate(W_plus)}
    w_set = set(omega)
    arcs: list[tuple[int, int]] = []
    arc_idx: dict[tuple[int, int], int] = {}
    out_arcs: list[list[int]] = [[] for _ in W_plus]

    def add_arc(ui: int, vi: int) -> None:
        if (ui, vi) not in arc_idx:
            aid = len(arcs)
            arcs.append((ui, vi))
            arc_idx[(ui, vi)] = aid
            out_arcs[ui].append(aid)

    for u in sorted(omega):
        ui = v_idx[u]
        for dr, dc in KNIGHT_S:
            vi = v_idx[(u[0] + dr, u[1] + dc)]
            add_arc(ui, vi)
            add_arc(vi, ui)

    n_v = len(W_plus)
    m = cp_model.CpModel()
    e = [m.new_bool_var(f"e_{i}") for i in range(n_v)]
    p = [m.new_bool_var(f"p_{a}") for a in range(len(arcs))]
    dt = [m.new_int_var(0, n_v - 1, f"dt_{i}") for i in range(n_v)]

    for aid, (ui, vi) in enumerate(arcs):
        m.add(p[aid] <= e[ui])
        m.add(p[aid] <= e[vi])
        m.add(dt[ui] >= dt[vi] + 1).only_enforce_if(p[aid])
        if ui < vi and (vi, ui) in arc_idx:
            m.add(p[aid] + p[arc_idx[(vi, ui)]] <= 1)

    for ui, u in enumerate(W_plus):
        outs = [p[aid] for aid in out_arcs[ui]]
        if u in w_set:
            m.add(sum(outs) == e[ui])
        elif outs:
            m.add(sum(outs) <= e[ui])

    for x in sorted(omega):
        xi = v_idx[x]
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        mx = sum(e[v_idx[v]] for v in nbrs)
        deg_f = sum(p[arc_idx[(xi, v_idx[v])]] + p[arc_idx[(v_idx[v], xi)]] for v in nbrs)
        m.add(mx - deg_f == 1 - e[xi])

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = 10
    status = solver.solve(m)
    return {
        "solver": "OR-Tools CP-SAT",
        "status": solver.status_name(status),
        "is_infeasible": status == cp_model.INFEASIBLE,
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def solve_omega_highs_zero_defect(omega: set[tuple[int, int]], timeout_s: float = 120.0) -> dict[str, Any]:
    t0 = time.perf_counter()
    W_plus = [(r, c) for r in range(-2, 13) for c in range(-2, 13)]
    v_idx = {u: i for i, u in enumerate(W_plus)}
    w_set = set(omega)
    arcs: list[tuple[int, int]] = []
    arc_idx: dict[tuple[int, int], int] = {}
    out_arcs: list[list[int]] = [[] for _ in W_plus]

    def add_arc(ui: int, vi: int) -> None:
        if (ui, vi) not in arc_idx:
            aid = len(arcs)
            arcs.append((ui, vi))
            arc_idx[(ui, vi)] = aid
            out_arcs[ui].append(aid)

    for u in sorted(omega):
        ui = v_idx[u]
        for dr, dc in KNIGHT_S:
            vi = v_idx[(u[0] + dr, u[1] + dc)]
            add_arc(ui, vi)
            add_arc(vi, ui)

    n_v = len(W_plus)
    n_a = len(arcs)
    big_m = float(n_v)

    if HAS_SCIPY:
        off_e, off_p, off_dt = 0, n_v, n_v + n_a
        n_vars = 2 * n_v + n_a
        lbs = [0.0] * n_vars
        ubs = [1.0] * (n_v + n_a) + [float(n_v - 1)] * n_v
        integ = [1] * (n_v + n_a) + [0] * n_v
        rows, cols, vals, rlb, rub = [], [], [], [], []

        def add_r(terms: list[tuple[int, float]], lb: float, ub: float) -> None:
            ri = len(rlb)
            for ci, vi in terms:
                if vi != 0.0:
                    rows.append(ri)
                    cols.append(ci)
                    vals.append(float(vi))
            rlb.append(float(lb))
            rub.append(float(ub))

        for aid, (ui, vi) in enumerate(arcs):
            add_r([(off_p + aid, 1.0), (off_e + ui, -1.0)], -np.inf, 0.0)
            add_r([(off_p + aid, 1.0), (off_e + vi, -1.0)], -np.inf, 0.0)
            add_r([(off_dt + ui, 1.0), (off_dt + vi, -1.0), (off_p + aid, -big_m)], 1.0 - big_m, np.inf)
            if ui < vi and (vi, ui) in arc_idx:
                add_r([(off_p + aid, 1.0), (off_p + arc_idx[(vi, ui)], 1.0)], -np.inf, 1.0)

        for ui, u in enumerate(W_plus):
            outs = out_arcs[ui]
            if u in w_set:
                add_r([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], 0.0, 0.0)
            elif outs:
                add_r([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], -np.inf, 0.0)

        for x in sorted(omega):
            xi = v_idx[x]
            terms: list[tuple[int, float]] = [(off_e + xi, 1.0)]
            for dr, dc in KNIGHT_S:
                vi = v_idx[(x[0] + dr, x[1] + dc)]
                terms.append((off_e + vi, 1.0))
                terms.append((off_p + arc_idx[(xi, vi)], -1.0))
                terms.append((off_p + arc_idx[(vi, xi)], -1.0))
            add_r(terms, 1.0, 1.0)

        A = csc_matrix((vals, (rows, cols)), shape=(len(rlb), n_vars))
        res = milp(
            c=np.zeros(n_vars, dtype=float),
            integrality=np.array(integ, dtype=int),
            bounds=Bounds(np.array(lbs), np.array(ubs)),
            constraints=LinearConstraint(A, np.array(rlb), np.array(rub)),
            options={"time_limit": float(timeout_s), "disp": False},
        )
        return {
            "solver": "HiGHS MILP (scipy.optimize.milp)",
            "status": str(res.message),
            "is_infeasible": int(res.status) == 2,
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }

    # Fallback: OR-Tools MathOpt HiGHS
    mm = mathopt.Model(name="omega74_highs")
    e = [mm.add_binary_variable(name=f"e_{i}") for i in range(n_v)]
    p = [mm.add_binary_variable(name=f"p_{a}") for a in range(n_a)]
    dt = [mm.add_integer_variable(lb=0, ub=n_v - 1, name=f"dt_{i}") for i in range(n_v)]
    for aid, (ui, vi) in enumerate(arcs):
        mm.add_linear_constraint(p[aid] <= e[ui])
        mm.add_linear_constraint(p[aid] <= e[vi])
        mm.add_linear_constraint(dt[ui] - dt[vi] >= 1 - big_m * (1 - p[aid]))
        if ui < vi and (vi, ui) in arc_idx:
            mm.add_linear_constraint(p[aid] + p[arc_idx[(vi, ui)]] <= 1)
    for ui, u in enumerate(W_plus):
        outs = [p[aid] for aid in out_arcs[ui]]
        if u in w_set:
            mm.add_linear_constraint(sum(outs) == e[ui])
        elif outs:
            mm.add_linear_constraint(sum(outs) <= e[ui])
    for x in sorted(omega):
        xi = v_idx[x]
        nbrs = [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S]
        mx = sum(e[v_idx[v]] for v in nbrs)
        deg_f = sum(p[arc_idx[(xi, v_idx[v])]] + p[arc_idx[(v_idx[v], xi)]] for v in nbrs)
        mm.add_linear_constraint(e[xi] + mx - deg_f == 1)
    params = mathopt.SolveParameters(time_limit=datetime.timedelta(seconds=float(timeout_s)))
    res = mathopt.solve(mm, mathopt.SolverType.HIGHS, params=params)
    return {
        "solver": "HiGHS MILP (OR-Tools MathOpt)",
        "status": str(res.termination.reason),
        "is_infeasible": res.termination.reason == mathopt.TerminationReason.INFEASIBLE,
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def verify_theorem_1(state: dict[str, Any]) -> dict[str, Any]:
    banner("THÉORÈME 1 — Cavalier (1,2) : Omega_74, double certification, feuilletage 5/6 & HNF")
    omega_cells = [tuple(u) for u in state["step_1"]["knight_shrink"]["omega_min_cells"]]
    omega_set = set(omega_cells)
    assert len(omega_set) == 74
    omega_star = {(r, c) for r in range(11) for c in range(11) if abs(r - 5) + abs(c - 5) <= 6}
    assert len(omega_star) == 81
    pruned = sorted(omega_star - omega_set)
    assert pruned == [(0, 5), (2, 2), (2, 8), (5, 5), (8, 2), (8, 8), (10, 5)]

    cp_res = solve_omega_cpsat_zero_defect(omega_set, timeout_s=60.0)
    hi_res = solve_omega_highs_zero_defect(omega_set, timeout_s=120.0)
    assert cp_res["is_infeasible"], f"CP-SAT failed on Omega_74: {cp_res}"
    assert hi_res["is_infeasible"], f"HiGHS failed on Omega_74: {hi_res}"

    ub = Fraction(6, 7) - Fraction(1, 7 * 74)
    assert ub == Fraction(443, 518)

    # 5/6 foliation on 6x6 torus & 120x120 BFS
    torus_e = {(r, c) for r in range(6) for c in range(6) if (r + 2 * c) % 6 == 0}
    assert len(torus_e) == 6
    for r in range(6):
        for c in range(6):
            if (r, c) not in torus_e:
                assert any(((r + dr) % 6, (c + dc) % 6) in torus_e for dr, dc in KNIGHT_S)
            else:
                assert ((r + 2) % 6, (c - 1) % 6) in torus_e
    bfs_56 = verify_board_bfs(KNIGHT_S, 120, lambda r, c: (r + 2 * c) % 6 == 0)
    assert bfs_56["all_escaped_100pct"]
    assert Fraction(bfs_56["knights_count"], bfs_56["total_squares"]) == Fraction(5, 6)

    s2a = state["step_2a"]
    assert not s2a["counterexample_found"]
    assert not s2a["disagreements"]

    print(f"  [OK] Omega_74 (pruned={pruned}): CP-SAT={cp_res['status']} ({cp_res['elapsed_s']}s) + HiGHS INFEASIBLE ({hi_res['elapsed_s']}s)", flush=True)
    print(f"  [OK] Borne exacte = {ub} (~{float(ub):.8f}); feuilletage 5/6 120x120 BFS 100% ({bfs_56['knights_count']}/{bfs_56['total_squares']})", flush=True)
    print(f"  [OK] Scan HNF N=6..{s2a['n_max']}: {s2a['unique_lattices_count']} réseaux, N_max_cert={s2a['n_max_certified']}, timeouts={s2a['timeouts_count']}", flush=True)
    return {
        "omega_74_size": 74,
        "omega_74_cells": [list(u) for u in sorted(omega_set)],
        "pruned_from_omega_81": [list(u) for u in pruned],
        "cpsat_cert": cp_res,
        "highs_cert": hi_res,
        "upper_bound": frac_dict(ub),
        "lower_bound_5_6": frac_dict(Fraction(5, 6)),
        "foliation_5_6_120x120_bfs": bfs_56,
        "hnf_scan": {
            "n_min": s2a["n_min"],
            "n_max": s2a["n_max"],
            "unique_lattices": s2a["unique_lattices_count"],
            "n_max_certified": s2a["n_max_certified"],
            "timeouts_count": s2a["timeouts_count"],
            "counterexamples_found": 0,
            "disagreements": 0,
        },
    }


# ---------------------------------------------------------------------------
# 2. THEOREM 2 — Mod-7 Impossibility on 40 Primitive Leapers
# ---------------------------------------------------------------------------

def verify_theorem_2() -> dict[str, Any]:
    banner("THÉORÈME 2 — Impossibilité mod 7 des feuilletages 1D à défaut nul")
    q7 = sorted({(x * x) % 7 for x in range(1, 7)})
    assert q7 == [1, 2, 4]
    pair_sums = []
    for i, x in enumerate(q7):
        for y in q7[i + 1 :]:
            s = (x + y) % 7
            assert s not in q7
            pair_sums.append({"x": x, "y": y, "sum_mod_7": s})

    leapers: list[tuple[int, int]] = []
    q = 2
    while len(leapers) < 40:
        for p in range(1, q):
            if math.gcd(p, q) == 1 and (p + q) % 2 == 1:
                leapers.append((p, q))
                if len(leapers) == 40:
                    break
        q += 1

    rows = []
    for p, q in leapers:
        a = q * q - p * p
        b = 2 * p * q
        c = q * q + p * p
        assert a * a + b * b == c * c
        assert math.gcd(a, math.gcd(b, c)) == 1
        A_int = {0, a, -a, b, -b, c, -c}
        assert len(A_int) == 7
        A_mod7 = {x % 7 for x in A_int}
        assert A_mod7 != set(range(7))
        rows.append({
            "p": p, "q": q, "a": a, "b": b, "c": c,
            "A_mod7": sorted(A_mod7),
        })

    print(f"  [OK] Résidus quadratiques Q7 = {q7}, sommes distinctes = {[r['sum_mod_7'] for r in pair_sums]} (aucune dans Q7)", flush=True)
    print(f"  [OK] 40 premiers sauteurs primitifs vérifiés : gcd(a,b,c)==1, |A|==7, A mod 7 != Z_7", flush=True)
    return {
        "quadratic_residues_mod_7": q7,
        "distinct_sums_mod_7": pair_sums,
        "primitive_leapers_tested": len(rows),
        "all_gcd_1_and_incomplete_mod_7": True,
        "sample_rows": rows[:10],
    }


# ---------------------------------------------------------------------------
# 3. THEOREM 3 — Zebra 16/19 & Family (7t, 7t+1), Separation at t = 21
# ---------------------------------------------------------------------------

def verify_theorem_3(knight_ub: Fraction) -> dict[str, Any]:
    banner("THÉORÈME 3 — Zèbre 16/19 & Famille (7t, 7t+1) pour t=1..30 (séparation t=21)")
    # Zebra (2,3)
    az, bz, cz = 9 - 4, 2 * 2 * 3, 9 + 4  # 5, 12, 13
    mz = 19
    Az = {0, az % mz, (-az) % mz, bz % mz, (-bz) % mz, cz % mz, (-cz) % mz}
    Dz = {0, 4, 8}
    assert {(d + x) % mz for d in Dz for x in Az} == set(range(mz))
    bfs_zebra = verify_board_bfs(make_leaper_generators(2, 3), 120, lambda r, c: ((3 * r - 2 * c) % 19) in Dz)
    assert bfs_zebra["all_escaped_100pct"]

    rows = []
    first_sep = None
    for t in range(1, 31):
        p, q = 7 * t, 7 * t + 1
        assert math.gcd(p, q) == 1 and (p + q) % 2 == 1
        a, b, c = q * q - p * p, 2 * p * q, q * q + p * p
        m = c + a + 1
        assert m == 98 * t * t + 28 * t + 3
        A = {0, a % m, (-a) % m, b % m, (-b) % m, c % m, (-c) % m}
        D_set = (
            {7 * j for j in range(14 * t * t + 4 * t + 1)}
            | {7 * j + 4 for j in range(2 * t)}
            | {m - 14 * t + 7 * j for j in range(2 * t)}
        )
        assert len(D_set) == 14 * t * t + 8 * t + 1
        assert {(d + x) % m for d in D_set for x in A} == set(range(m))
        dens = Fraction(m - len(D_set), m)
        if first_sep is None and dens > knight_ub:
            first_sep = {
                "t": t, "p": p, "q": q, "m": m, "len_D": len(D_set),
                "density": frac_dict(dens),
                "margin_over_knight_ub": frac_dict(dens - knight_ub),
            }
        rows.append({
            "t": t, "p": p, "q": q, "m": m, "len_D": len(D_set),
            "density": frac_dict(dens),
        })

    assert first_sep is not None and first_sep["t"] == 21
    assert Fraction(first_sep["density"]["num"], first_sep["density"]["den"]) == Fraction(37466, 43809)
    assert Fraction(37466, 43809) - Fraction(443, 518) == Fraction(1, 22693062)
    t20_dens = Fraction(rows[19]["density"]["num"], rows[19]["density"]["den"])
    assert t20_dens < knight_ub

    print(f"  [OK] Zèbre (2,3) mod 19 (D={{0,4,8}}): 16/19, BFS 120x120 100% ({bfs_zebra['knights_escaped']}/{bfs_zebra['knights_count']})", flush=True)
    print(f"  [OK] Famille (7t,7t+1) t=1..30: 100% mod m; séparation stricte à t=21 ((147,148): 37466/43809 - 443/518 = 1/22693062)", flush=True)
    return {
        "zebra_16_19": {
            "m": mz, "D": sorted(Dz), "A_mod19": sorted(Az),
            "density": frac_dict(Fraction(16, 19)),
            "bfs_120x120": bfs_zebra,
        },
        "family_7t_rows": rows,
        "separation_t21": first_sep,
        "t20_density": frac_dict(t20_dens),
    }


# ---------------------------------------------------------------------------
# 4. THEOREM 4 — Universal Asymptotic Box Construction in Z^4 -> Z^2
# ---------------------------------------------------------------------------

def find_z4_right_inverse(p: int, q: int) -> tuple[tuple[int, int, int, int], tuple[int, int, int, int]]:
    gens = make_leaper_4gens(p, q)
    dist: dict[tuple[int, int], tuple[int, int, int, int]] = {(0, 0): (0, 0, 0, 0)}
    dq: deque[tuple[int, int]] = deque([(0, 0)])
    while dq:
        if (1, 0) in dist and (0, 1) in dist:
            return dist[(1, 0)], dist[(0, 1)]
        x, y = dq.popleft()
        vec = dist[(x, y)]
        for i, (gx, gy) in enumerate(gens):
            for sgn in (1, -1):
                nx, ny = x + sgn * gx, y + sgn * gy
                if abs(nx) <= 4 * q and abs(ny) <= 4 * q and (nx, ny) not in dist:
                    nvec = list(vec)
                    nvec[i] += sgn
                    dist[(nx, ny)] = tuple(nvec)  # type: ignore[assignment]
                    dq.append((nx, ny))
    raise RuntimeError(f"Right inverse not found for ({p}, {q})")


def box_is_empty(
    r: int, c: int, Lx: tuple[int, int, int, int], Ly: tuple[int, int, int, int],
    w1: tuple[int, int, int, int], w2: tuple[int, int, int, int], L2: int, q: int
) -> bool:
    z0 = r * Lx[0] + c * Ly[0]
    z1 = r * Lx[1] + c * Ly[1]
    z2 = r * Lx[2] + c * Ly[2]
    z3 = r * Lx[3] + c * Ly[3]
    k1, u1 = divmod(z0 * w1[0] + z1 * w1[1] + z2 * w1[2] + z3 * w1[3], L2)
    k2, u2 = divmod(z0 * w2[0] + z1 * w2[1] + z2 * w2[2] + z3 * w2[3], L2)
    if not (q <= u1 < L2 - q and q <= u2 < L2 - q):
        return True
    zz0 = z0 - k1 * w1[0] - k2 * w2[0]
    zz1 = z1 - k1 * w1[1] - k2 * w2[1]
    zz2 = z2 - k1 * w1[2] - k2 * w2[2]
    return ((zz0 + 2 * zz1 + 3 * zz2) % 7) == 0


def verify_theorem_4() -> dict[str, Any]:
    banner("THÉORÈME 4 — Boîte entière Z^4 -> Z^2 : décompte exact sur 7L^2 x 7L^2 & BFS 120x120")
    exact_periods = []
    for p, q in [(1, 2), (2, 3), (1, 4), (3, 4)]:
        Lx, Ly = find_z4_right_inverse(p, q)
        w1 = (q, -p, -q, -p)
        w2 = (p, -q, p, q)
        L2 = 2 * (p * p + q * q)
        P = 7 * L2
        knight_cnt = 0
        for r in range(P):
            for c in range(P):
                if not box_is_empty(r, c, Lx, Ly, w1, w2, L2, q):
                    knight_cnt += 1
        target = Fraction(6, 7) * (Fraction(p * p + q * q - q, p * p + q * q) ** 2)
        actual = Fraction(knight_cnt, P * P)
        assert actual == target, f"Exact count mismatch for ({p},{q}): {actual} != {target}"
        expected_knights = 42 * ((L2 - 2 * q) ** 2)
        assert knight_cnt == expected_knights
        exact_periods.append({
            "p": p, "q": q, "L2": L2, "period_P": P,
            "period_area": P * P,
            "knights_exact": knight_cnt,
            "density": frac_dict(actual),
            "matches_formula_to_single_square": True,
        })
        print(f"  [OK] Période exacte ({p},{q}) sur {P}x{P}: {knight_cnt}/{P*P} = {actual} (~{float(actual):.6f})", flush=True)

    bfs_rows = []
    for p, q in [(1, 2), (2, 3), (3, 8), (5, 12), (8, 15)]:
        Lx, Ly = find_z4_right_inverse(p, q)
        w1 = (q, -p, -q, -p)
        w2 = (p, -q, p, q)
        L2 = 2 * (p * p + q * q)
        bfs = verify_board_bfs(
            make_leaper_generators(p, q),
            120,
            lambda r, c, lx=Lx, ly=Ly, w1_=w1, w2_=w2, l2=L2, q_=q: box_is_empty(r, c, lx, ly, w1_, w2_, l2, q_),
        )
        assert bfs["all_escaped_100pct"], f"BFS failed for ({p},{q}): {bfs}"
        asymp = Fraction(6, 7) * (Fraction(p * p + q * q - q, p * p + q * q) ** 2)
        bfs_rows.append({
            "p": p, "q": q, "L2": L2,
            "bfs_120x120": bfs,
            "asymptotic_density": frac_dict(asymp),
        })
        print(
            f"  [OK] BFS 120x120 ({p:2d},{q:2d}): {bfs['knights_escaped']}/{bfs['knights_count']} cavaliers "
            f"({bfs['empty_escaping']}/{bfs['empty_count']} épines) -> dens_120={bfs['density']['approx']:.6f} vs asymp={float(asymp):.6f}",
            flush=True,
        )

    return {
        "exact_period_checks": exact_periods,
        "bfs_120x120_checks": bfs_rows,
    }


# ---------------------------------------------------------------------------
# 5. Z^4 RIGIDITY PROBE & TEST B FOLLOW-UP SUMMARY
# ---------------------------------------------------------------------------

def verify_followup_probes(followup: dict[str, Any], state: dict[str, Any]) -> dict[str, Any]:
    banner("SONDE Z^4 & DÉCHARGEMENT LP — Consolidation des constats")
    ta = followup["test_a"]
    tb = followup["test_b"]
    assert not ta["disagreements"] and not tb["disagreement"]

    cyls = ta["A2_cylinders"]
    assert all(c["is_feasible"] for c in cyls)
    boxes = ta["A3_boxes_e1_e2"]
    assert all(b["is_feasible"] for b in boxes)

    print(f"  [OK] Sonde Z^4: {len(cyls)}/4 cylindres FEASIBLE (jusqu'à |W|={cyls[-1]['n_W']}); boîtes e1+e2 FEASIBLE (min L1={boxes[-1]['min_l1_dist_between_e1_and_e2_edges']})", flush=True)
    print(f"  [OK] Test B LP stabilisé: W_8={tb['W_8']['best_ub']['str']}, Omega_6={tb['Omega_6']['best_ub']['str']}", flush=True)
    return {
        "z4_probe": {
            "turn_90_infeasible_r": state["step_1"]["probes"]["1a_turn_90"]["infeasible_at_r"],
            "branching_infeasible_r": state["step_1"]["probes"]["1b_branching"]["infeasible_at_r"],
            "skew_lines_b2_infeasible_r": state["step_1"]["probes"]["1d_skew_lines"]["infeasible_at_r"],
            "leaves_in_b3_of_1c_r4": ta["A1_1c_inspection"]["leaves_in_B3_count"],
            "cylinders": [{"L": c["L"], "R_perp": c["R_perp"], "n_W": c["n_W"], "status": c["status"]} for c in cyls],
            "boxes_e1_e2": [
                {"half_side": b["half_side"], "n_W": b["n_W"], "status": b["status"], "min_l1": b["min_l1_dist_between_e1_and_e2_edges"]}
                for b in boxes
            ],
        },
        "lp_discharging_followup": {
            "W_8_best_ub": tb["W_8"]["best_ub"],
            "W_8_iters": tb["W_8"]["iterations"],
            "Omega_6_best_ub": tb["Omega_6"]["best_ub"],
            "Omega_6_iters": tb["Omega_6"]["iterations"],
        },
    }


def verify_drat_certificate() -> dict[str, Any]:
    banner("CERTIFICAT FORMEL SAT/DRAT — Omega_74 (RUP + 74 sous-patchs à 73 cases)")
    import verify_omega74_rup as rup

    cert_dir = ROOT / "certificates"
    cnf_p = cert_dir / "omega74.cnf"
    drat_p = cert_dir / "omega74.drat"
    dt_c = cert_dir / "drat-trim.c"
    w74_p = cert_dir / "omega74_73cell_witnesses.json"
    assert cnf_p.exists() and drat_p.exists() and w74_p.exists()

    w74 = json.loads(w74_p.read_text(encoding="utf-8"))
    assert w74["total_tested"] == 74 and w74["sat_and_verified_count"] == 74 and w74["unsat_count"] == 0

    t0 = time.perf_counter()
    lemmas = rup.verify_drat(cnf_p.read_text("ascii").splitlines(), drat_p.read_text("ascii").splitlines())
    elapsed = round(time.perf_counter() - t0, 3)

    drat_bytes = drat_p.stat().st_size
    dt_sha = hashlib.sha256(dt_c.read_bytes()).hexdigest() if dt_c.exists() else None
    drat_sha = hashlib.sha256(drat_p.read_bytes()).hexdigest()
    cnf_sha = hashlib.sha256(cnf_p.read_bytes()).hexdigest()
    print(f"  [OK] Pure-Python RUP checker: s VERIFIED ({lemmas} lemmas in {elapsed}s)", flush=True)
    print(f"  [OK] 73-cell subpatches: {w74['sat_and_verified_count']}/74 SAT & graph-verified, {w74['unsat_count']} UNSAT", flush=True)
    print(f"  [OK] omega74.drat = {drat_bytes} bytes ({drat_bytes/(1024*1024):.4f} MB), drat-trim.c SHA-256 = {dt_sha or 'not bundled (optional)'}", flush=True)
    return {
        "omega74_cnf_bytes": cnf_p.stat().st_size,
        "omega74_cnf_sha256": cnf_sha,
        "omega74_drat_bytes": drat_bytes,
        "omega74_drat_mb": round(drat_bytes / (1024 * 1024), 4),
        "omega74_drat_sha256": drat_sha,
        "drat_trim_c_sha256": dt_sha,
        "rup_lemmas_verified": lemmas,
        "rup_check_elapsed_s": elapsed,
        "subpatches_73cell_sat": w74["sat_and_verified_count"],
        "subpatches_73cell_unsat": w74["unsat_count"],
    }


def verify_theorem_5_cyclotomic() -> dict[str, Any]:
    """Check 5: exact cyclotomic residue verification for Theorem 5 (q < 30, m in {7, 49})."""
    banner("THÉORÈME 5 — Vérification cyclotomique exacte (q < 30, m in {7, 49})")
    leapers = [
        (p, q)
        for q in range(2, 30)
        for p in range(1, q)
        if math.gcd(p, q) == 1 and (p + q) % 2 == 1
    ]
    total_checks = 0
    per_mod_homs: dict[int, int] = {}

    for m in (7, 49):
        d = m // 7
        surj_homs = [
            (a, b)
            for a in range(m)
            for b in range(m)
            if not (a % 7 == 0 and b % 7 == 0)
        ]
        per_mod_homs[m] = len(surj_homs)
        for p, q in leapers:
            S = make_leaper_generators(p, q)
            for alpha, beta in surj_homs:
                coeffs = [0] * m
                coeffs[0] = -1
                for dr, dc in S:
                    coeffs[(alpha * dr + beta * dc) % m] += 1
                is_divisible = all(
                    coeffs[u + t * d] == coeffs[u]
                    for u in range(d)
                    for t in range(1, 7)
                )
                assert not is_divisible, (
                    f"Unexpected cyclotomic vanishing for (p,q)=({p},{q}), m={m}, l=({alpha},{beta})"
                )
                total_checks += 1

    print(
        f"  [OK] {len(leapers)} sauteurs primitifs (q < 30) : "
        f"{per_mod_homs[7]} homs mod 7 + {per_mod_homs[49]} homs mod 49 chacun "
        f"({total_checks:,} vérifications exactes, 0 annulation)",
        flush=True,
    )
    return {
        "q_max_exclusive": 30,
        "primitive_leapers_tested": len(leapers),
        "mod7_surjective_homs_per_leaper": per_mod_homs[7],
        "mod49_surjective_homs_per_leaper": per_mod_homs[49],
        "total_exact_checks": total_checks,
        "all_nonzero_exact": True,
    }


def main() -> int:
    t0 = time.perf_counter()
    assert ROOT.name == "Cayley_Domination_Lab" and ROOT.parent.name != "Cayley_Domination_Lab"
    state = json.loads(STATE_PATH.read_text(encoding="utf-8"))
    followup = json.loads(FOLLOWUP_PATH.read_text(encoding="utf-8"))

    t1 = verify_theorem_1(state)
    t2 = verify_theorem_2()
    knight_ub = Fraction(t1["upper_bound"]["num"], t1["upper_bound"]["den"])
    t3 = verify_theorem_3(knight_ub)
    t4 = verify_theorem_4()
    t5 = verify_theorem_5_cyclotomic()
    fp = verify_followup_probes(followup, state)
    drat_cert = verify_drat_certificate()

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
        "highs_backend": "scipy.optimize.milp" if HAS_SCIPY else "ortools.math_opt.HIGHS",
        "theorem_1": t1,
        "theorem_2": t2,
        "theorem_3": t3,
        "theorem_4": t4,
        "theorem_5_cyclotomic": t5,
        "followup_probes": fp,
        "omega74_drat_certificate": drat_cert,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    banner(f"TOUS LES 5 THÉORÈMES + SONDES VÉRIFIÉS (EXIT 0) en {payload['total_elapsed_s']}s -> {OUT_JSON.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
