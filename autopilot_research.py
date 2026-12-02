"""Autonomous adaptive research pipeline for connected domination on Cayley graphs."""

from __future__ import annotations

import argparse
import datetime
import json
import math
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent
STATE_PATH = ROOT / "autopilot_state.json"
REPORT_PATH = ROOT / "FINAL_REPORT.md"

KNIGHT_S: tuple[tuple[int, int], ...] = (
    (-2, -1), (-2, 1), (-1, -2), (-1, 2),
    (1, -2), (1, 2), (2, -1), (2, 1),
)

Z4_POS_GENS: tuple[tuple[int, int, int, int], ...] = (
    (1, 0, 0, 0),
    (0, 1, 0, 0),
    (0, 0, 1, 0),
    (0, 0, 0, 1),
)
Z4_S: tuple[tuple[int, int, int, int], ...] = Z4_POS_GENS + tuple(
    tuple(-c for c in g) for g in Z4_POS_GENS
)

FORBIDDEN_WORDS = ("révolutionnaire", "classe mondiale", "historique")


def frac_dict(f: Fraction) -> dict[str, Any]:
    """Serialize an exact Fraction."""
    return {
        "str": f"{f.numerator}/{f.denominator}" if f.denominator != 1 else str(f.numerator),
        "num": f.numerator,
        "den": f.denominator,
        "approx": float(f),
    }


def make_leaper_generators(p: int, q: int) -> tuple[tuple[int, int], ...]:
    """Return canonical symmetric generators for a (p, q)-leaper on Z^2."""
    pts = {(sp * p, sq * q) for sp in (-1, 1) for sq in (-1, 1)} | {
        (sq * q, sp * p) for sp in (-1, 1) for sq in (-1, 1)
    }
    pts.discard((0, 0))
    return tuple(sorted(pts))


def make_leaper_4gens(p: int, q: int) -> tuple[tuple[int, int], ...]:
    """Ordered 4 positive generators corresponding to e_1, e_2, e_3, e_4 in Z^4."""
    return ((p, q), (q, p), (-p, q), (q, -p))


def utc_now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def banner(msg: str) -> None:
    print(f"\n{'=' * 78}\n{msg}\n{'=' * 78}", flush=True)


# ---------------------------------------------------------------------------
# Generic Local Escape Model (CP-SAT + HiGHS MILP + Independent Validator)
# ---------------------------------------------------------------------------

def build_patch_structure(
    interior: list[Any],
    v_all: list[Any],
    nbrs_map: dict[Any, list[Any]],
) -> dict[str, Any]:
    """Precompute indexed graph structure for the local escape model."""
    v_set = set(v_all)
    w_set = set(interior)
    v_idx = {u: i for i, u in enumerate(v_all)}
    arcs: list[tuple[int, int]] = []
    arc_idx: dict[tuple[int, int], int] = {}
    out_arcs: list[list[int]] = [[] for _ in v_all]
    in_arcs: list[list[int]] = [[] for _ in v_all]

    def _add_arc(ui: int, vi: int) -> None:
        if (ui, vi) not in arc_idx:
            aid = len(arcs)
            arcs.append((ui, vi))
            arc_idx[(ui, vi)] = aid
            out_arcs[ui].append(aid)
            in_arcs[vi].append(aid)

    for u in interior:
        ui = v_idx[u]
        for v in nbrs_map[u]:
            if v in v_set:
                vi = v_idx[v]
                _add_arc(ui, vi)
                _add_arc(vi, ui)

    return {
        "W": list(interior),
        "W_set": w_set,
        "V_all": list(v_all),
        "v_idx": v_idx,
        "nbrs_map": nbrs_map,
        "arcs": arcs,
        "arc_idx": arc_idx,
        "out_arcs": out_arcs,
        "in_arcs": in_arcs,
    }


def validate_local_escape_witness(
    patch: dict[str, Any],
    e_vals: list[int],
    p_vals: list[int],
    d_topo_vals: list[int],
    degree_d: int = 8,
    zero_defect_required: bool = False,
) -> dict[str, Any]:
    """Independently verify binary e/p, out-degree, DFS acyclicity, d_topo, and 3-case delta."""
    errors: list[str] = []
    V_all = patch["V_all"]
    W_set = patch["W_set"]
    v_idx = patch["v_idx"]
    arcs = patch["arcs"]
    arc_idx = patch["arc_idx"]
    nbrs_map = patch["nbrs_map"]

    if len(e_vals) != len(V_all) or len(p_vals) != len(arcs) or len(d_topo_vals) != len(V_all):
        return {"valid": False, "errors": ["Dimension mismatch in witness arrays."]}

    for i, ev in enumerate(e_vals):
        if ev not in (0, 1):
            errors.append(f"Non-binary e[{i}]={ev}")

    out_deg = [0] * len(V_all)
    adj: list[list[int]] = [[] for _ in V_all]
    for aid, pv in enumerate(p_vals):
        if pv not in (0, 1):
            errors.append(f"Non-binary p[{aid}]={pv}")
            continue
        if pv == 1:
            ui, vi = arcs[aid]
            if e_vals[ui] != 1 or e_vals[vi] != 1:
                errors.append(f"Active arc {ui}->{vi} connects non-empty vertex.")
            if d_topo_vals[ui] < d_topo_vals[vi] + 1:
                errors.append(f"d_topo violation on {ui}->{vi}: {d_topo_vals[ui]} < {d_topo_vals[vi]}+1")
            out_deg[ui] += 1
            adj[ui].append(vi)

    for ui, u in enumerate(V_all):
        if u in W_set:
            if out_deg[ui] != e_vals[ui]:
                errors.append(f"Interior vertex {u} out_deg={out_deg[ui]} != e={e_vals[ui]}")
        else:
            if out_deg[ui] > e_vals[ui]:
                errors.append(f"Boundary vertex {u} out_deg={out_deg[ui]} > e={e_vals[ui]}")

    # DFS cycle check
    color = [0] * len(V_all)
    for start in range(len(V_all)):
        if color[start] != 0:
            continue
        stack: list[tuple[int, int]] = [(start, 0)]
        color[start] = 1
        while stack:
            node, pos = stack[-1]
            nbrs = adj[node]
            if pos < len(nbrs):
                stack[-1] = (node, pos + 1)
                nxt = nbrs[pos]
                if color[nxt] == 1:
                    errors.append(f"Directed cycle involving {node}->{nxt}")
                    break
                if color[nxt] == 0:
                    color[nxt] = 1
                    stack.append((nxt, 0))
            else:
                color[node] = 2
                stack.pop()

    delta_sum = 0
    for x in patch["W"]:
        xi = v_idx[x]
        ex = e_vals[xi]
        nbrs = nbrs_map[x]
        m = sum(e_vals[v_idx[v]] for v in nbrs)
        deg_f = 0
        for v in nbrs:
            vi = v_idx[v]
            if (xi, vi) in arc_idx:
                deg_f += p_vals[arc_idx[(xi, vi)]]
            if (vi, xi) in arc_idx:
                deg_f += p_vals[arc_idx[(vi, xi)]]
        if ex == 1:
            delta = m - deg_f
        elif m >= 1:
            delta = m - 1
        else:
            delta = degree_d - 2
        if delta < 0:
            errors.append(f"Negative delta at {x}: {delta}")
        if zero_defect_required and delta != 0:
            errors.append(f"Non-zero delta at {x}: {delta}")
        delta_sum += delta

    return {
        "valid": len(errors) == 0,
        "delta_sum": delta_sum,
        "errors": errors,
    }


def _apply_extra_spec_cpsat(
    model: cp_model.CpModel,
    patch: dict[str, Any],
    e_vars: list[Any],
    p_vars: list[Any],
    extra_spec: dict[str, Any] | None,
) -> None:
    """Apply optional local configuration constraints to a CP-SAT model."""
    if not extra_spec:
        return
    v_idx = patch["v_idx"]
    arc_idx = patch["arc_idx"]
    nbrs_map = patch["nbrs_map"]

    for u in extra_spec.get("force_e1", []):
        model.add(e_vars[v_idx[u]] == 1)

    if "degF_origin_ge" in extra_spec:
        o = extra_spec["origin"]
        oi = v_idx[o]
        deg_f = sum(
            p_vars[arc_idx[(oi, v_idx[v])]] + p_vars[arc_idx[(v_idx[v], oi)]]
            for v in nbrs_map[o]
        )
        model.add(deg_f >= int(extra_spec["degF_origin_ge"]))

    if "degF_origin_eq" in extra_spec:
        o = extra_spec["origin"]
        oi = v_idx[o]
        deg_f = sum(
            p_vars[arc_idx[(oi, v_idx[v])]] + p_vars[arc_idx[(v_idx[v], oi)]]
            for v in nbrs_map[o]
        )
        model.add(deg_f == int(extra_spec["degF_origin_eq"]))

    if "exists_triple" in extra_spec:
        triples = extra_spec["exists_triple"]
        z_vars = []
        for idx, (u0, u1, u2) in enumerate(triples):
            z = model.new_bool_var(f"tri_{idx}")
            model.add(z <= e_vars[v_idx[u0]])
            model.add(z <= e_vars[v_idx[u1]])
            model.add(z <= e_vars[v_idx[u2]])
            z_vars.append(z)
        model.add(sum(z_vars) >= 1)


def solve_local_escape_cpsat(
    patch: dict[str, Any],
    degree_d: int = 8,
    zero_defect: bool = True,
    minimize_defect: bool = False,
    extra_spec: dict[str, Any] | None = None,
    timeout_s: float = 60.0,
    num_workers: int = 10,
) -> dict[str, Any]:
    """Solve local escape feasibility or defect minimization via OR-Tools CP-SAT."""
    t0 = time.perf_counter()
    V_all = patch["V_all"]
    W = patch["W"]
    W_set = patch["W_set"]
    v_idx = patch["v_idx"]
    arcs = patch["arcs"]
    arc_idx = patch["arc_idx"]
    out_arcs = patch["out_arcs"]
    nbrs_map = patch["nbrs_map"]
    n_v = len(V_all)

    model = cp_model.CpModel()
    e = [model.new_bool_var(f"e_{i}") for i in range(n_v)]
    p = [model.new_bool_var(f"p_{a}") for a in range(len(arcs))]
    dt = [model.new_int_var(0, n_v - 1, f"dt_{i}") for i in range(n_v)]

    for aid, (ui, vi) in enumerate(arcs):
        model.add(p[aid] <= e[ui])
        model.add(p[aid] <= e[vi])
        model.add(dt[ui] >= dt[vi] + 1).only_enforce_if(p[aid])
        if ui < vi and (vi, ui) in arc_idx:
            model.add(p[aid] + p[arc_idx[(vi, ui)]] <= 1)

    for ui, u in enumerate(V_all):
        outs = [p[aid] for aid in out_arcs[ui]]
        if u in W_set:
            model.add(sum(outs) == e[ui])
        elif outs:
            model.add(sum(outs) <= e[ui])

    deltas = []
    for x in W:
        xi = v_idx[x]
        nbrs = nbrs_map[x]
        mx = sum(e[v_idx[v]] for v in nbrs)
        deg_f = sum(p[arc_idx[(xi, v_idx[v])]] + p[arc_idx[(v_idx[v], xi)]] for v in nbrs)
        if zero_defect and not minimize_defect:
            model.add(mx - deg_f == 1 - e[xi])
        else:
            undom = model.new_bool_var(f"u_{xi}")
            delta = model.new_int_var(0, degree_d, f"d_{xi}")
            model.add(e[xi] + mx <= (degree_d + 1) * (1 - undom))
            model.add(e[xi] + mx + undom >= 1)
            model.add(delta == mx - deg_f - (1 - e[xi]) + (degree_d - 1) * undom)
            if zero_defect:
                model.add(delta == 0)
            deltas.append(delta)

    _apply_extra_spec_cpsat(model, patch, e, p, extra_spec)

    if minimize_defect:
        model.minimize(sum(deltas))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = int(num_workers)
    status = solver.solve(model)
    elapsed = time.perf_counter() - t0
    status_name = solver.status_name(status)

    result: dict[str, Any] = {
        "solver": "OR-Tools CP-SAT",
        "status": status_name,
        "is_infeasible": status == cp_model.INFEASIBLE,
        "is_feasible": status in (cp_model.OPTIMAL, cp_model.FEASIBLE),
        "elapsed_s": round(elapsed, 4),
        "n_interior": len(W),
        "n_total": n_v,
    }
    if minimize_defect and status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        result["objective_value"] = int(round(solver.objective_value))
        result["best_bound_ceil"] = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
    elif minimize_defect and status == cp_model.UNKNOWN:
        # Check if solver got a dual bound even without primal
        try:
            result["best_bound_ceil"] = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
        except Exception:
            result["best_bound_ceil"] = None

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        e_vals = [int(solver.value(var)) for var in e]
        p_vals = [int(solver.value(var)) for var in p]
        dt_vals = [int(solver.value(var)) for var in dt]
        val = validate_local_escape_witness(
            patch, e_vals, p_vals, dt_vals, degree_d=degree_d, zero_defect_required=zero_defect
        )
        assert val["valid"], f"Internal CP-SAT witness validation failed: {val['errors'][:5]}"
        result["witness"] = {
            "e": e_vals,
            "p": p_vals,
            "d_topo": dt_vals,
            "delta_sum": val["delta_sum"],
        }
    return result


def solve_local_escape_highs(
    patch: dict[str, Any],
    degree_d: int = 8,
    zero_defect: bool = True,
    minimize_defect: bool = False,
    extra_spec: dict[str, Any] | None = None,
    timeout_s: float = 60.0,
) -> dict[str, Any]:
    """Independent HiGHS MILP solver via scipy.optimize.milp with sparse constraint matrix."""
    t0 = time.perf_counter()
    V_all = patch["V_all"]
    W = patch["W"]
    W_set = patch["W_set"]
    v_idx = patch["v_idx"]
    arcs = patch["arcs"]
    arc_idx = patch["arc_idx"]
    out_arcs = patch["out_arcs"]
    nbrs_map = patch["nbrs_map"]
    n_v = len(V_all)
    n_a = len(arcs)

    # Variable layout:
    # e: 0 .. n_v-1 (binary)
    # p: n_v .. n_v+n_a-1 (binary)
    # dt: n_v+n_a .. 2*n_v+n_a-1 (continuous [0, n_v-1] — equivalent to integer for binary p)
    off_e = 0
    off_p = n_v
    off_dt = n_v + n_a
    n_vars = 2 * n_v + n_a

    lbs = [0.0] * n_vars
    ubs = [1.0] * (n_v + n_a) + [float(max(1, n_v - 1))] * n_v
    integ = [1] * (n_v + n_a) + [0] * n_v
    obj = [0.0] * n_vars

    # Optional extra variables for exists_triple
    tri_offset = n_vars
    triples = extra_spec.get("exists_triple", []) if extra_spec else []
    if triples:
        n_vars += len(triples)
        lbs.extend([0.0] * len(triples))
        ubs.extend([1.0] * len(triples))
        integ.extend([1] * len(triples))
        obj.extend([0.0] * len(triples))

    # Optional delta / undom variables when minimizing defect
    n_w = len(W)
    undom_offset = n_vars
    delta_offset = n_vars + n_w
    if minimize_defect:
        n_vars += 2 * n_w
        lbs.extend([0.0] * (2 * n_w))
        ubs.extend([1.0] * n_w + [float(degree_d)] * n_w)
        integ.extend([1] * n_w + [0] * n_w)  # delta is forced integer by integer e,p,undom
        obj.extend([0.0] * n_w + [1.0] * n_w)

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    row_lb: list[float] = []
    row_ub: list[float] = []

    def add_row(terms: list[tuple[int, float]], lb: float, ub: float) -> None:
        r = len(row_lb)
        for col, coef in terms:
            rows.append(r)
            cols.append(col)
            vals.append(float(coef))
        row_lb.append(float(lb))
        row_ub.append(float(ub))

    big_m = float(n_v)
    for aid, (ui, vi) in enumerate(arcs):
        # p <= e[ui], p <= e[vi]
        add_row([(off_p + aid, 1.0), (off_e + ui, -1.0)], -np.inf, 0.0)
        add_row([(off_p + aid, 1.0), (off_e + vi, -1.0)], -np.inf, 0.0)
        # dt[ui] - dt[vi] - M * p >= 1 - M
        add_row([(off_dt + ui, 1.0), (off_dt + vi, -1.0), (off_p + aid, -big_m)], 1.0 - big_m, np.inf)
        if ui < vi and (vi, ui) in arc_idx:
            add_row([(off_p + aid, 1.0), (off_p + arc_idx[(vi, ui)], 1.0)], -np.inf, 1.0)

    for ui, u in enumerate(V_all):
        outs = out_arcs[ui]
        if u in W_set:
            terms = [(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)]
            add_row(terms, 0.0, 0.0)
        elif outs:
            terms = [(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)]
            add_row(terms, -np.inf, 0.0)

    for wi, x in enumerate(W):
        xi = v_idx[x]
        nbrs = nbrs_map[x]
        if zero_defect and not minimize_defect:
            # sum e[v] - sum(p[x,v]+p[v,x]) + e[x] == 1
            terms: list[tuple[int, float]] = [(off_e + xi, 1.0)]
            for v in nbrs:
                vi = v_idx[v]
                terms.append((off_e + vi, 1.0))
                terms.append((off_p + arc_idx[(xi, vi)], -1.0))
                terms.append((off_p + arc_idx[(vi, xi)], -1.0))
            add_row(terms, 1.0, 1.0)
        else:
            u_col = undom_offset + wi
            d_col = delta_offset + wi
            # e[x] + m[x] + (D+1)*undom <= D+1
            t1 = [(off_e + xi, 1.0), (u_col, float(degree_d + 1))]
            t2 = [(off_e + xi, 1.0), (u_col, 1.0)]
            t3 = [(d_col, -1.0), (off_e + xi, 1.0), (u_col, float(degree_d - 1))]
            for v in nbrs:
                vi = v_idx[v]
                t1.append((off_e + vi, 1.0))
                t2.append((off_e + vi, 1.0))
                t3.append((off_e + vi, 1.0))
                t3.append((off_p + arc_idx[(xi, vi)], -1.0))
                t3.append((off_p + arc_idx[(vi, xi)], -1.0))
            add_row(t1, -np.inf, float(degree_d + 1))
            add_row(t2, 1.0, np.inf)
            add_row(t3, 1.0, 1.0)
            if zero_defect:
                add_row([(d_col, 1.0)], 0.0, 0.0)

    if extra_spec:
        for u in extra_spec.get("force_e1", []):
            add_row([(off_e + v_idx[u], 1.0)], 1.0, 1.0)
        if "degF_origin_ge" in extra_spec:
            o = extra_spec["origin"]
            oi = v_idx[o]
            terms = []
            for v in nbrs_map[o]:
                vi = v_idx[v]
                terms.append((off_p + arc_idx[(oi, vi)], 1.0))
                terms.append((off_p + arc_idx[(vi, oi)], 1.0))
            add_row(terms, float(extra_spec["degF_origin_ge"]), np.inf)
        if "degF_origin_eq" in extra_spec:
            o = extra_spec["origin"]
            oi = v_idx[o]
            terms = []
            for v in nbrs_map[o]:
                vi = v_idx[v]
                terms.append((off_p + arc_idx[(oi, vi)], 1.0))
                terms.append((off_p + arc_idx[(vi, oi)], 1.0))
            eqv = float(extra_spec["degF_origin_eq"])
            add_row(terms, eqv, eqv)
        if triples:
            sum_terms = []
            for idx, (u0, u1, u2) in enumerate(triples):
                zc = tri_offset + idx
                add_row([(zc, 1.0), (off_e + v_idx[u0], -1.0)], -np.inf, 0.0)
                add_row([(zc, 1.0), (off_e + v_idx[u1], -1.0)], -np.inf, 0.0)
                add_row([(zc, 1.0), (off_e + v_idx[u2], -1.0)], -np.inf, 0.0)
                sum_terms.append((zc, 1.0))
            add_row(sum_terms, 1.0, np.inf)

    A = csc_matrix((vals, (rows, cols)), shape=(len(row_lb), n_vars))
    res = milp(
        c=np.array(obj, dtype=float),
        integrality=np.array(integ, dtype=int),
        bounds=Bounds(np.array(lbs, dtype=float), np.array(ubs, dtype=float)),
        constraints=LinearConstraint(A, np.array(row_lb, dtype=float), np.array(row_ub, dtype=float)),
        options={"time_limit": float(timeout_s), "disp": False},
    )
    elapsed = time.perf_counter() - t0
    is_inf = int(res.status) == 2
    is_feas = int(res.status) in (0, 1) and res.x is not None
    out: dict[str, Any] = {
        "solver": "HiGHS MILP (scipy.optimize.milp)",
        "status_code": int(res.status),
        "message": str(res.message),
        "is_infeasible": is_inf,
        "is_feasible": is_feas,
        "elapsed_s": round(elapsed, 4),
    }
    if minimize_defect:
        out["fun"] = float(res.fun) if res.fun is not None else None
        mdb = getattr(res, "mip_dual_bound", None)
        out["mip_dual_bound"] = float(mdb) if mdb is not None and np.isfinite(mdb) else None
        out["best_bound_ceil"] = (
            int(math.ceil(mdb - 1e-6)) if mdb is not None and np.isfinite(mdb) else None
        )
    return out


# ---------------------------------------------------------------------------
# ÉTAPE 1: Z^4 Zero-Defect Rigidity Probe & Bifurcation
# ---------------------------------------------------------------------------

def build_z4_ball(r: int) -> list[tuple[int, int, int, int]]:
    """All z in Z^4 with |z1|+|z2|+|z3|+|z4| <= r."""
    pts: list[tuple[int, int, int, int]] = []
    for z1 in range(-r, r + 1):
        rem1 = r - abs(z1)
        for z2 in range(-rem1, rem1 + 1):
            rem2 = rem1 - abs(z2)
            for z3 in range(-rem2, rem2 + 1):
                rem3 = rem2 - abs(z3)
                for z4 in range(-rem3, rem3 + 1):
                    pts.append((z1, z2, z3, z4))
    return pts


def build_z4_patch(r: int) -> dict[str, Any]:
    W = build_z4_ball(r)
    V_all = build_z4_ball(r + 1)
    v_set = set(V_all)
    nbrs_map: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
    for u in W:
        nbrs_map[u] = [(u[0] + g[0], u[1] + g[1], u[2] + g[2], u[3] + g[3]) for g in Z4_S]
        for v in nbrs_map[u]:
            assert v in v_set
    return build_patch_structure(W, V_all, nbrs_map)


def build_leaper_graph_ball_patch(p: int, q: int, r: int) -> dict[str, Any]:
    """Graph ball B_r(Gamma_{p,q}) of radius r from (0,0) and W_plus = B_{r+1}."""
    S = make_leaper_generators(p, q)
    dist: dict[tuple[int, int], int] = {(0, 0): 0}
    dq: deque[tuple[int, int]] = deque([(0, 0)])
    while dq:
        u = dq.popleft()
        du = dist[u]
        if du >= r + 1:
            continue
        for dr, dc in S:
            v = (u[0] + dr, u[1] + dc)
            if v not in dist:
                dist[v] = du + 1
                dq.append(v)
    W = sorted([u for u, d in dist.items() if d <= r])
    V_all = sorted(dist.keys())
    nbrs_map = {u: [(u[0] + dr, u[1] + dc) for dr, dc in S] for u in W}
    return build_patch_structure(W, V_all, nbrs_map)


def verify_quotient_systole_z4(p_max: int = 12) -> dict[str, Any]:
    """Verify exact L1 systole 2(p+q) of Lambda_{p,q} = Z w_1 + Z w_2 for 1 <= p < q <= p_max."""
    rows = []
    all_match = True
    for p in range(1, p_max + 1):
        for q in range(p + 1, p_max + 1):
            w1 = (q, -p, -q, -p)
            w2 = (p, -q, p, q)
            # Check pi(w1) == (0,0) and pi(w2) == (0,0)
            g1, g2, g3, g4 = make_leaper_4gens(p, q)
            gens = (g1, g2, g3, g4)
            pi1 = (sum(w1[i] * gens[i][0] for i in range(4)), sum(w1[i] * gens[i][1] for i in range(4)))
            pi2 = (sum(w2[i] * gens[i][0] for i in range(4)), sum(w2[i] * gens[i][1] for i in range(4)))
            assert pi1 == (0, 0) and pi2 == (0, 0)

            # Exact minimum L1 norm over all (a, b) != (0, 0) in Z^2
            # Since w1 . w2 = 0 and ||w1||_2^2 = ||w2||_2^2 = 2(p^2+q^2),
            # ||a w1 + b w2||_1 >= sqrt(||a w1 + b w2||_2^2) = sqrt(2(a^2+b^2)(p^2+q^2)),
            # and ||w1||_1 = 2(p+q) <= 2*sqrt(2(p^2+q^2)). Checking |a|, |b| <= 3 is exhaustive.
            bound = int(math.ceil(2.0 * (p + q) / math.sqrt(2 * (p * p + q * q)))) + 2
            min_l1 = None
            for a in range(-bound, bound + 1):
                for b in range(-bound, bound + 1):
                    if a == 0 and b == 0:
                        continue
                    l1 = sum(abs(a * w1[i] + b * w2[i]) for i in range(4))
                    if min_l1 is None or l1 < min_l1:
                        min_l1 = l1
            expected = 2 * (p + q)
            if min_l1 != expected:
                all_match = False
            primitive_connected = math.gcd(p, q) == 1 and ((p + q) % 2 == 1)
            rows.append({
                "p": p,
                "q": q,
                "primitive_connected": primitive_connected,
                "systole_l1": min_l1,
                "expected_2_p_plus_q": expected,
                "match": min_l1 == expected,
            })
    return {"p_max": p_max, "all_systoles_exact": all_match, "count": len(rows), "rows": rows}


def shrink_knight_omega(smoke: bool = False) -> dict[str, Any]:
    """Fine shrinking of Knight 81-cell Omega* + 1-minimality IIS + dual CP-SAT/HiGHS check."""
    banner("ÉTAPE 1 (Branche B) — Rognage fin sous 81 cases sur le Cavalier (1,2)")
    W11 = [(r, c) for r in range(11) for c in range(11)]
    W_plus = [(r, c) for r in range(-2, 13) for c in range(-2, 13)]
    omega_star = sorted([(r, c) for r, c in W11 if abs(r - 5) + abs(c - 5) <= 6])
    assert len(omega_star) == 81

    def solve_omega(cells: list[tuple[int, int]], timeout_s: float, use_highs: bool = False, min_def: bool = False) -> dict[str, Any]:
        nbrs_map = {u: [(u[0] + dr, u[1] + dc) for dr, dc in KNIGHT_S] for u in cells}
        patch = build_patch_structure(cells, W_plus, nbrs_map)
        if use_highs:
            return solve_local_escape_highs(patch, degree_d=8, zero_defect=True, minimize_defect=False, timeout_s=timeout_s)
        return solve_local_escape_cpsat(
            patch, degree_d=8, zero_defect=not min_def, minimize_defect=min_def, timeout_s=timeout_s, num_workers=10
        )

    def d4_orbit(r: int, c: int) -> list[tuple[int, int]]:
        dr, dc = r - 5, c - 5
        pts = set()
        for sr in (-1, 1):
            for sc in (-1, 1):
                pts.add((5 + sr * dr, 5 + sc * dc))
                pts.add((5 + sr * dc, 5 + sc * dr))
        return sorted(pts)

    omega_set = set(omega_star)
    orbits = []
    seen = set()
    for r, c in omega_star:
        if (r, c) not in seen:
            orb = [u for u in d4_orbit(r, c) if u in omega_set]
            seen.update(orb)
            orbits.append(orb)
    orbits.sort(
        key=lambda orb: (abs(orb[0][0] - 5) + abs(orb[0][1] - 5), (orb[0][0] - 5) ** 2 + (orb[0][1] - 5) ** 2, len(orb)),
        reverse=True,
    )

    cur = set(omega_set)
    t_each = 3.0 if smoke else 10.0
    for orb in orbits:
        cand = cur - set(orb)
        res = solve_omega(sorted(cand), timeout_s=t_each)
        if res["is_infeasible"]:
            cur = cand

    cells_ordered = sorted(
        cur,
        key=lambda u: ((u[0] - 5) ** 2 + (u[1] - 5) ** 2, abs(u[0] - 5) + abs(u[1] - 5), u),
        reverse=True,
    )
    for u in cells_ordered:
        cand = cur - {u}
        res = solve_omega(sorted(cand), timeout_s=t_each)
        if res["is_infeasible"]:
            cur = cand

    cur_sorted = sorted(cur)
    iis_minimal = True
    non_minimal = []
    for u in cur_sorted:
        res_u = solve_omega(sorted(cur - {u}), timeout_s=t_each)
        if not res_u["is_feasible"]:
            iis_minimal = False
            non_minimal.append([u[0], u[1], res_u["status"]])

    cp_inf = solve_omega(cur_sorted, timeout_s=10.0 if smoke else 30.0)
    cp_min = solve_omega(cur_sorted, timeout_s=10.0 if smoke else 30.0, min_def=True)
    hi_inf = solve_omega(cur_sorted, timeout_s=8.0 if smoke else 120.0, use_highs=True)

    disagreement = (cp_inf["is_infeasible"] and hi_inf["is_feasible"]) or (cp_inf["is_feasible"] and hi_inf["is_infeasible"])
    s_min = len(cur_sorted)
    ub = Fraction(6, 7) - Fraction(1, 7 * s_min)
    print(
        f"  Knight Omega_min size = {s_min}, IIS={iis_minimal}, CP-SAT={cp_inf['status']} ({cp_inf['elapsed_s']}s), "
        f"HiGHS_inf={hi_inf['is_infeasible']} ({hi_inf['message']}, {hi_inf['elapsed_s']}s), UB={ub} (~{float(ub):.8f})",
        flush=True,
    )
    return {
        "initial_size": 81,
        "final_size": s_min,
        "omega_min_cells": [list(u) for u in cur_sorted],
        "is_1_minimal_iis": iis_minimal,
        "iis_non_minimal_cells": non_minimal,
        "cpsat_zero_defect": cp_inf,
        "cpsat_min_defect": {
            "status": cp_min["status"],
            "objective_value": cp_min.get("objective_value"),
            "best_bound_ceil": cp_min.get("best_bound_ceil"),
            "elapsed_s": cp_min["elapsed_s"],
        },
        "highs_zero_defect": hi_inf,
        "disagreement": disagreement,
        "certified_upper_bound": frac_dict(ub),
    }


def run_step_1(smoke: bool = False) -> dict[str, Any]:
    banner("ÉTAPE 1 — Sonde de rigidité à zéro défaut dans Z^4 et bifurcation")
    radii_1abc = [1, 2] if smoke else [1, 2, 3, 4]
    radii_1d = [3] if smoke else [3, 4]
    timeout_z4 = 5.0 if smoke else 60.0
    timeout_highs = 10.0 if smoke else 60.0

    origin = (0, 0, 0, 0)
    e1 = (1, 0, 0, 0)
    e2 = (0, 1, 0, 0)
    em1 = (-1, 0, 0, 0)
    em2 = (0, -1, 0, 0)
    b2_pts = build_z4_ball(2)
    triples_1d = [
        (u, (u[0] + e2[0], u[1] + e2[1], u[2] + e2[2], u[3] + e2[3]),
         (u[0] + em2[0], u[1] + em2[1], u[2] + em2[2], u[3] + em2[3]))
        for u in b2_pts
    ]

    configs = {
        "1a_turn_90": {
            "label": "Virage à 90° (e[0]=e[e1]=e[e2]=1)",
            "radii": radii_1abc,
            "extra": {"origin": origin, "force_e1": [origin, e1, e2]},
        },
        "1b_branching": {
            "label": "Branchement (e[0]=1, degF[0]>=3)",
            "radii": radii_1abc,
            "extra": {"origin": origin, "force_e1": [origin], "degF_origin_ge": 3},
        },
        "1c_leaf": {
            "label": "Feuille / demi-droite (e[0]=1, degF[0]==1)",
            "radii": radii_1abc,
            "extra": {"origin": origin, "force_e1": [origin], "degF_origin_eq": 1},
        },
        "1d_skew_lines": {
            "label": "Droites croisées/gauches (e1 et u+-e2 dans B_2)",
            "radii": radii_1d,
            "extra": {"origin": origin, "force_e1": [origin, e1, em1], "exists_triple": triples_1d},
        },
    }

    probes: dict[str, Any] = {}
    disagreement_alerts: list[dict[str, Any]] = []
    patches_cache: dict[int, dict[str, Any]] = {}

    def get_z4_patch(r: int) -> dict[str, Any]:
        if r not in patches_cache:
            patches_cache[r] = build_z4_patch(r)
        return patches_cache[r]

    for key, cfg in configs.items():
        rows = []
        infeasible_at_r = None
        last_witness = None
        for r in cfg["radii"]:
            if infeasible_at_r is not None:
                rows.append({
                    "r": r,
                    "status": "INFEASIBLE_BY_MONOTONICITY",
                    "inferred_from_r": infeasible_at_r,
                    "is_infeasible": True,
                })
                continue

            patch = get_z4_patch(r)
            res = solve_local_escape_cpsat(
                patch,
                degree_d=8,
                zero_defect=True,
                minimize_defect=False,
                extra_spec=cfg["extra"],
                timeout_s=timeout_z4,
                num_workers=10,
            )
            row: dict[str, Any] = {
                "r": r,
                "n_W": len(patch["W"]),
                "n_W_plus": len(patch["V_all"]),
                "status": res["status"],
                "is_infeasible": res["is_infeasible"],
                "is_feasible": res["is_feasible"],
                "elapsed_s": res["elapsed_s"],
            }
            if res["is_infeasible"]:
                infeasible_at_r = r
                if len(patch["V_all"]) <= 350:
                    hi = solve_local_escape_highs(
                        patch,
                        degree_d=8,
                        zero_defect=True,
                        minimize_defect=False,
                        extra_spec=cfg["extra"],
                        timeout_s=timeout_highs,
                    )
                    row["highs_crosscheck"] = hi
                    if hi["is_feasible"] or (not hi["is_infeasible"] and hi["status_code"] != 1):
                        alert = {
                            "stage": f"step1_{key}_r{r}",
                            "cpsat": res["status"],
                            "highs": hi,
                        }
                        disagreement_alerts.append(alert)
                        print(f"  [ALERTE DESACCORD] {alert}", flush=True)
            elif res["is_feasible"]:
                # Store witness compactly for last feasible radius
                last_witness = {
                    "r": r,
                    "V_all": [list(u) for u in patch["V_all"]],
                    "W_len": len(patch["W"]),
                    "e": res["witness"]["e"],
                    "p": res["witness"]["p"],
                    "d_topo": res["witness"]["d_topo"],
                    "delta_sum": res["witness"]["delta_sum"],
                }
            rows.append(row)
            print(
                f"  [{key}] r={r} (|W|={len(patch['W'])}, |W+|={len(patch['V_all'])}) -> "
                f"{res['status']} in {res['elapsed_s']}s"
                + (f" | HiGHS_inf={row['highs_crosscheck']['is_infeasible']}" if "highs_crosscheck" in row else ""),
                flush=True,
            )
        probes[key] = {
            "label": cfg["label"],
            "infeasible_at_r": infeasible_at_r,
            "rows": rows,
            "largest_feasible_witness": last_witness,
        }

    # Evaluate bifurcation condition
    all_infeasible = all(probes[k]["infeasible_at_r"] is not None for k in configs)
    r0 = max((probes[k]["infeasible_at_r"] for k in configs), default=None) if all_infeasible else None

    result: dict[str, Any] = {
        "smoke_test": smoke,
        "probes": probes,
        "disagreement_alerts": disagreement_alerts,
    }

    if all_infeasible and r0 is not None:
        print(f"\n  >>> BIFURCATION A activée (rigidité totale Z^4 à r_0 = {r0})", flush=True)
        systole_info = verify_quotient_systole_z4(12)
        small_tests = []
        for p in range(1, r0 + 1):
            for q in range(p + 1, r0 + 2):
                if p + q <= r0 + 1 and math.gcd(p, q) == 1 and ((p + q) % 2 == 1):
                    patch = build_leaper_graph_ball_patch(p, q, min(r0, 4))
                    cp = solve_local_escape_cpsat(patch, degree_d=8, zero_defect=True, timeout_s=timeout_z4, num_workers=10)
                    hi = None
                    if cp["is_infeasible"] and len(patch["W"]) <= 150 and len(patch["V_all"]) <= 350:
                        hi = solve_local_escape_highs(patch, degree_d=8, zero_defect=True, timeout_s=timeout_highs)
                    small_tests.append({
                        "p": p,
                        "q": q,
                        "r": min(r0, 4),
                        "n_W": len(patch["W"]),
                        "n_W_plus": len(patch["V_all"]),
                        "cpsat": {k: v for k, v in cp.items() if k != "witness"},
                        "highs": hi,
                    })
        result["branch"] = "A_z4_rigidity"
        result["r0"] = r0
        result["systole_verification"] = systole_info
        result["small_leaper_tests"] = small_tests
    else:
        print("\n  >>> BIFURCATION B activée ((1c) ou (1d) reste FEASIBLE dans Z^4)", flush=True)
        radii_leaper = [2, 3] if smoke else [3, 4, 5]
        timeout_leaper = 5.0 if smoke else 180.0
        direct_obstructions = {}
        for name, (lp, lq) in [("zebra_2_3", (2, 3)), ("giraffe_1_4", (1, 4))]:
            lrows = []
            stopped_inf = False
            for r in radii_leaper:
                if stopped_inf:
                    break
                patch = build_leaper_graph_ball_patch(lp, lq, r)
                cp = solve_local_escape_cpsat(
                    patch, degree_d=8, zero_defect=True, timeout_s=timeout_leaper, num_workers=10
                )
                lrow: dict[str, Any] = {
                    "r": r,
                    "n_W": len(patch["W"]),
                    "n_W_plus": len(patch["V_all"]),
                    "status": cp["status"],
                    "is_infeasible": cp["is_infeasible"],
                    "is_feasible": cp["is_feasible"],
                    "elapsed_s": cp["elapsed_s"],
                }
                if cp["is_infeasible"]:
                    stopped_inf = True
                    if len(patch["W"]) <= 150 and len(patch["V_all"]) <= 350:
                        hi = solve_local_escape_highs(
                            patch, degree_d=8, zero_defect=True, timeout_s=timeout_highs
                        )
                        lrow["highs_crosscheck"] = hi
                        if hi["is_feasible"]:
                            disagreement_alerts.append({
                                "stage": f"step1_branchB_{name}_r{r}",
                                "cpsat": cp["status"],
                                "highs": hi,
                            })
                lrows.append(lrow)
                print(
                    f"  [Branche B {name}] r={r} (|W|={len(patch['W'])}, |W+|={len(patch['V_all'])}) -> "
                    f"{cp['status']} in {cp['elapsed_s']}s",
                    flush=True,
                )
            direct_obstructions[name] = {
                "p": lp,
                "q": lq,
                "infeasible_at_r": next((x["r"] for x in lrows if x["is_infeasible"]), None),
                "rows": lrows,
            }

        knight_shrink = shrink_knight_omega(smoke=smoke)
        if knight_shrink["disagreement"]:
            disagreement_alerts.append({
                "stage": "step1_knight_omega_min",
                "cpsat": knight_shrink["cpsat_zero_defect"],
                "highs": knight_shrink["highs_zero_defect"],
            })

        result["branch"] = "B_direct_obstruction"
        result["direct_obstructions"] = direct_obstructions
        result["knight_shrink"] = knight_shrink

    return result


# ---------------------------------------------------------------------------
# ÉTAPE 2A: Periodic 2D HNF Counterexample Hunt on Z^2 / Lambda
# ---------------------------------------------------------------------------

def hnf_of_basis(v1: tuple[int, int], v2: tuple[int, int]) -> tuple[int, int, int]:
    """Compute canonical HNF (a, b, d) of lattice Z*v1 + Z*v2 with a*d > 0, 0 <= b < a."""
    x1, y1 = v1
    x2, y2 = v2
    det = abs(x1 * y2 - x2 * y1)
    assert det > 0
    # Extended GCD on (y1, y2) -> k1*y1 + k2*y2 = d > 0
    # Simple iterative extgcd
    def extgcd(a0: int, b0: int) -> tuple[int, int, int]:
        old_r, r = a0, b0
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r != 0:
            q = old_r // r
            old_r, r = r, old_r - q * r
            old_s, s = s, old_s - q * s
            old_t, t = t, old_t - q * t
        if old_r < 0:
            return -old_r, -old_s, -old_t
        return old_r, old_s, old_t

    d, k1, k2 = extgcd(y1, y2)
    a = det // d
    b = (k1 * x1 + k2 * x2) % a
    return (a, b, d)


def canonical_d4_hnf(a: int, b: int, d: int) -> tuple[int, int, int]:
    """D4 canonical representative among all 8 symmetries of Z^2."""
    d4_mats = [
        (s1, 0, 0, s2) for s1 in (-1, 1) for s2 in (-1, 1)
    ] + [
        (0, s1, s2, 0) for s1 in (-1, 1) for s2 in (-1, 1)
    ]
    best = (a, b, d)
    for m00, m01, m10, m11 in d4_mats:
        u1 = (m00 * a + m01 * 0, m10 * a + m11 * 0)
        u2 = (m00 * b + m01 * d, m10 * b + m11 * d)
        cand = hnf_of_basis(u1, u2)
        if cand < best:
            best = cand
    return best


def enumerate_unique_hnf(n_min: int, n_max: int) -> list[tuple[int, int, int, int]]:
    """Return sorted unique D4-deduplicated (N, a, b, d) lattices for N in [n_min, n_max]."""
    seen: set[tuple[int, int, int]] = set()
    out: list[tuple[int, int, int, int]] = []
    for N in range(n_min, n_max + 1):
        for d in range(1, N + 1):
            if N % d != 0:
                continue
            a = N // d
            for b in range(a):
                canon = canonical_d4_hnf(a, b, d)
                if canon not in seen:
                    seen.add(canon)
                    out.append((N, canon[0], canon[1], canon[2]))
    out.sort()
    return out


def reduce_mod_hnf(x: int, y: int, a: int, b: int, d: int) -> tuple[int, tuple[int, int]]:
    """Return vertex index in {0..a*d-1} and integer shift (qx, qy) in lattice basis."""
    qy, c = divmod(y, d)
    qx, r = divmod(x - qy * b, a)
    return r * d + c, (qx, qy)


def find_finite_lifted_components(
    selected: set[int],
    moves: list[list[tuple[int, tuple[int, int]]]],
) -> list[tuple[set[int], set[int]]]:
    """
    Use voltage-BFS to detect any component of `selected` whose lift to Z^2 is finite.
    Returns list of (C, boundary_in_T_minus_C) for all finite lifted components.
    """
    visited: set[int] = set()
    finite_comps: list[tuple[set[int], set[int]]] = []
    for start in sorted(selected):
        if start in visited:
            continue
        comp: set[int] = {start}
        pot: dict[int, tuple[int, int]] = {start: (0, 0)}
        dq: deque[int] = deque([start])
        has_nonzero_cycle = False
        while dq:
            u = dq.popleft()
            pu = pot[u]
            for v, sh in moves[u]:
                if v not in selected:
                    continue
                cand_p = (pu[0] + sh[0], pu[1] + sh[1])
                if v not in pot:
                    pot[v] = cand_p
                    comp.add(v)
                    dq.append(v)
                elif pot[v] != cand_p:
                    has_nonzero_cycle = True
        visited.update(comp)
        if not has_nonzero_cycle:
            boundary = {
                v for u in comp for v, _ in moves[u] if v not in comp
            }
            finite_comps.append((comp, boundary))
    return finite_comps


def solve_hnf_lattice(
    N: int,
    a: int,
    b: int,
    d: int,
    timeout_s: float = 12.0,
    highs_crosscheck_s: float = 3.0,
    num_workers: int = 10,
) -> dict[str, Any]:
    """Test if Z^2 / Lambda(a,b,d) has an infinite-component dominating set E* with |E*| < ceil(N/6)."""
    t0 = time.perf_counter()
    k_max = (N - 1) // 6
    if k_max == 0:
        return {
            "N": N, "a": a, "b": b, "d": d, "k_max": 0,
            "status": "TRIVIAL_INFEASIBLE", "is_infeasible": True, "is_feasible": False,
            "lazy_cuts": 0, "elapsed_s": 0.0, "witness_e": None,
            "highs_crosscheck": None, "disagreement": False,
        }

    moves: list[list[tuple[int, tuple[int, int]]]] = [[] for _ in range(N)]
    distinct_nbrs: list[set[int]] = [set() for _ in range(N)]
    has_self_loop = [False] * N
    for r in range(a):
        for c in range(d):
            u = r * d + c
            for dr, dc in KNIGHT_S:
                v, sh = reduce_mod_hnf(r + dr, c + dc, a, b, d)
                moves[u].append((v, sh))
                distinct_nbrs[u].add(v)
                if v == u:
                    has_self_loop[u] = True

    model = cp_model.CpModel()
    e = [model.new_bool_var(f"e_{i}") for i in range(N)]
    model.add(e[0] == 1)  # Vertex-transitivity symmetry breaking
    model.add(sum(e) <= k_max)
    for u in range(N):
        nbrs_incl = sorted(distinct_nbrs[u] | {u})
        model.add(sum(e[v] for v in nbrs_incl) >= 1)
        if not has_self_loop[u]:
            nbrs_excl = sorted(distinct_nbrs[u] - {u})
            model.add(sum(e[v] for v in nbrs_excl) >= e[u])

    cuts: list[tuple[list[int], list[int]]] = []
    status_final = "UNKNOWN"
    witness_e: list[int] | None = None

    while True:
        rem = timeout_s - (time.perf_counter() - t0)
        if rem <= 0.05:
            status_final = "TIMEOUT"
            break
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = rem
        solver.parameters.num_workers = int(num_workers)
        st = solver.solve(model)
        if st == cp_model.INFEASIBLE:
            status_final = "INFEASIBLE"
            break
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            status_final = solver.status_name(st)
            break

        e_vals = [int(solver.value(var)) for var in e]
        selected = {i for i, val in enumerate(e_vals) if val == 1}
        finite_comps = find_finite_lifted_components(selected, moves)
        if not finite_comps:
            status_final = "FEASIBLE_COUNTEREXAMPLE"
            witness_e = e_vals
            break

        for comp, boundary in finite_comps:
            comp_list = sorted(comp)
            bnd_list = sorted(boundary)
            model.add(sum(e[w] for w in bnd_list) - sum(e[u] for u in comp_list) >= 1 - len(comp_list))
            cuts.append((comp_list, bnd_list))

    elapsed = time.perf_counter() - t0
    hi_res = None
    disagreement = False
    if status_final == "INFEASIBLE" and N <= 150:
        # Independent HiGHS MILP cross-check with static constraints + accumulated cuts
        rows: list[int] = []
        cols: list[int] = []
        vals: list[float] = []
        rlb: list[float] = []
        rub: list[float] = []

        def add_r(terms: list[tuple[int, float]], lb: float, ub: float) -> None:
            ri = len(rlb)
            for c_i, v_i in terms:
                rows.append(ri)
                cols.append(c_i)
                vals.append(v_i)
            rlb.append(lb)
            rub.append(ub)

        add_r([(0, 1.0)], 1.0, 1.0)
        add_r([(i, 1.0) for i in range(N)], -np.inf, float(k_max))
        for u in range(N):
            nbrs_incl = sorted(distinct_nbrs[u] | {u})
            add_r([(v, 1.0) for v in nbrs_incl], 1.0, np.inf)
            if not has_self_loop[u]:
                nbrs_excl = sorted(distinct_nbrs[u] - {u})
                add_r([(v, 1.0) for v in nbrs_excl] + [(u, -1.0)], 0.0, np.inf)
        for comp_list, bnd_list in cuts:
            add_r([(w, 1.0) for w in bnd_list] + [(u, -1.0) for u in comp_list], float(1 - len(comp_list)), np.inf)

        A = csc_matrix((vals, (rows, cols)), shape=(len(rlb), N))
        res_h = milp(
            c=np.zeros(N),
            integrality=np.ones(N, dtype=int),
            bounds=Bounds(np.zeros(N), np.ones(N)),
            constraints=LinearConstraint(A, np.array(rlb), np.array(rub)),
            options={"time_limit": float(highs_crosscheck_s), "disp": False},
        )
        hi_res = {
            "status_code": int(res_h.status),
            "is_infeasible": int(res_h.status) == 2,
            "is_feasible": int(res_h.status) in (0, 1) and res_h.x is not None,
        }
        if hi_res["is_feasible"]:
            disagreement = True

    return {
        "N": N,
        "a": a,
        "b": b,
        "d": d,
        "k_max": k_max,
        "status": status_final,
        "is_infeasible": status_final == "INFEASIBLE",
        "is_feasible": status_final == "FEASIBLE_COUNTEREXAMPLE",
        "lazy_cuts": len(cuts),
        "elapsed_s": round(elapsed, 4),
        "witness_e": witness_e,
        "highs_crosscheck": hi_res,
        "disagreement": disagreement,
    }


def verify_periodic_board_bfs(
    S: tuple[tuple[int, int], ...],
    N_board: int,
    is_empty_fn: Any,
) -> dict[str, Any]:
    """Independent BFS verification of 100% evacuation on an N_board x N_board finite board."""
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

    density = Fraction(n_knights, total)
    return {
        "board_size": N_board,
        "total_squares": total,
        "empty_count": len(E_board),
        "empty_escaping": len(esc_E),
        "knights_count": n_knights,
        "knights_escaped": escaped_knights,
        "all_escaped_100pct": escaped_knights == n_knights,
        "effective_density": frac_dict(density),
    }


def run_step_2a(smoke: bool = False) -> dict[str, Any]:
    banner("ÉTAPE 2A — Chasse au contre-exemple périodique HNF sur le Cavalier (1,2)")
    n_max = 18 if smoke else 72
    timeout_lat = 2.0 if smoke else 12.0
    lattices = enumerate_unique_hnf(6, n_max)
    print(f"  Réseaux HNF uniques (symétrie D4) pour N=6..{n_max}: {len(lattices)}", flush=True)

    per_n_summary: dict[int, dict[str, int]] = {}
    counterexample = None
    disagreements = []
    timeouts = []
    t0 = time.perf_counter()

    for idx, (N, a, b, d) in enumerate(lattices):
        res = solve_hnf_lattice(
            N, a, b, d, timeout_s=timeout_lat, highs_crosscheck_s=1.0 if smoke else 3.0, num_workers=10
        )
        entry = per_n_summary.setdefault(N, {"total": 0, "infeasible": 0, "timeout": 0, "counterexample": 0})
        entry["total"] += 1
        if res["disagreement"]:
            disagreements.append({"N": N, "a": a, "b": b, "d": d, "res": res})
        if res["is_feasible"]:
            entry["counterexample"] += 1
            witness_e = res["witness_e"]
            assert witness_e is not None
            e_set = set(i for i, v in enumerate(witness_e) if v == 1)

            def is_empty(r: int, c: int, a_=a, b_=b, d_=d, es=e_set) -> bool:
                idx_v, _ = reduce_mod_hnf(r, c, a_, b_, d_)
                return idx_v in es

            bfs150 = verify_periodic_board_bfs(KNIGHT_S, 150, is_empty)
            counterexample = {
                "N": N, "a": a, "b": b, "d": d,
                "k_empty": len(e_set),
                "torus_density": frac_dict(Fraction(N - len(e_set), N)),
                "witness_e": witness_e,
                "board_150x150_bfs": bfs150,
            }
            print(f"  [CONTRE-EXEMPLE TROUVÉ] N={N} HNF=({a},{b},{d}), density={counterexample['torus_density']['str']}", flush=True)
            break
        elif res["is_infeasible"]:
            entry["infeasible"] += 1
        else:
            entry["timeout"] += 1
            timeouts.append({"N": N, "a": a, "b": b, "d": d, "status": res["status"], "elapsed_s": res["elapsed_s"]})

        if (idx + 1) % 100 == 0 or N == n_max and entry["total"] == 1:
            print(f"  ... {idx+1}/{len(lattices)} réseaux traités (N={N}, elapsed={time.perf_counter()-t0:.1f}s)", flush=True)

    # Compute largest N_max with 100% certified INFEASIBLE up to N_max
    n_max_certified = 5
    for N in range(6, n_max + 1):
        s = per_n_summary.get(N)
        if not s or s["infeasible"] != s["total"] or s["counterexample"] > 0:
            break
        n_max_certified = N

    print(
        f"  Résultat 2A: counterexample={'OUI' if counterexample else 'AUCUN'}, "
        f"N_max_certified={n_max_certified}/{n_max}, timeouts={len(timeouts)}, elapsed={time.perf_counter()-t0:.2f}s",
        flush=True,
    )
    return {
        "n_min": 6,
        "n_max": n_max,
        "unique_lattices_count": len(lattices),
        "counterexample_found": counterexample is not None,
        "counterexample": counterexample,
        "n_max_certified": n_max_certified,
        "timeouts_count": len(timeouts),
        "timeouts": timeouts[:50],
        "disagreements": disagreements,
        "per_n_summary": {str(k): v for k, v in sorted(per_n_summary.items())},
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# ÉTAPE 2B: Automated Discharging (HiGHS Master LP + CP-SAT Oracle)
# ---------------------------------------------------------------------------

def build_knight_window_geom(k: int) -> dict[str, Any]:
    """Build W_k = {0..k-1}^2 inside W_plus = {-2..k+1}^2 with all Knight arcs incident to W_k."""
    W_k = [(r, c) for r in range(k) for c in range(k)]
    W_plus = [(r, c) for r in range(-2, k + 2) for c in range(-2, k + 2)]
    nbrs_map = {x: [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S] for x in W_plus}
    patch = build_patch_structure(W_k, W_plus, nbrs_map)
    patch["k"] = k
    return patch


def d4_transform_pt(r: int, c: int, k: int, sym_id: int) -> tuple[int, int]:
    """Apply symmetry sym_id in 0..7 preserving W_k = {0..k-1}^2 and W_plus = {-2..k+1}^2."""
    # Map (r, c) -> (k-1-r, c) etc.
    rr, cc = r, c
    if sym_id & 4:
        rr, cc = cc, rr
    if sym_id & 1:
        rr = k - 1 - rr
    if sym_id & 2:
        cc = k - 1 - cc
    return (rr, cc)


def enumerate_flux_defs(k: int, include_order2: bool) -> list[dict[str, Any]]:
    """Define Order-1 (32) and optional Order-2 (40) telescoping fluxes on W_k."""
    fluxes: list[dict[str, Any]] = []
    # 8 arc fluxes
    for j in KNIGHT_S:
        fluxes.append({"kind": "arc", "j": j, "name": f"Phi_p_{j[0]}_{j[1]}"})
    # 24 vertex fluxes
    for dr in range(-2, 3):
        for dc in range(-2, 3):
            if dr == 0 and dc == 0:
                continue
            fluxes.append({"kind": "vtx", "v": (dr, dc), "name": f"Phi_e_{dr}_{dc}"})
    if include_order2:
        cand_shifts = sorted(
            ({(sr, sc) for sr in (-1, 0, 1) for sc in (-1, 0, 1) if (sr, sc) != (0, 0)}
             | {(-j[0], -j[1]) for j in KNIGHT_S})
        )
        # Keep deterministic subset of small shifts where j + s in {-2..2}^2 -> gives ~40-64 clean fluxes
        for j in KNIGHT_S:
            cnt_j = 0
            for s in cand_shifts:
                if s == (0, 0):
                    continue
                sj = (j[0] + s[0], j[1] + s[1])
                if -2 <= sj[0] <= 2 and -2 <= sj[1] <= 2:
                    # Keep 5 clean shifts per j (4 orthogonal unit shifts + -j -> 40 fluxes total)
                    if abs(s[0]) + abs(s[1]) == 1 or s == (-j[0], -j[1]):
                        fluxes.append({"kind": "quad", "j": j, "s": s, "name": f"Phi_q_{j}_{s}"})
                        cnt_j += 1
    return fluxes


def eval_fluxes_on_witness(
    geom: dict[str, Any],
    fluxes: list[dict[str, Any]],
    e_vals: list[int],
    p_vals: list[int],
) -> list[int]:
    """Evaluate exact integer flux vector Phi on a window witness."""
    k = geom["k"]
    v_idx = geom["v_idx"]
    arc_idx = geom["arc_idx"]
    W_k = geom["W"]
    out = []
    for f in fluxes:
        kind = f["kind"]
        val = 0
        if kind == "arc":
            jr, jc = f["j"]
            for xr, xc in W_k:
                xi = v_idx[(xr, xc)]
                xp = v_idx[(xr + jr, xc + jc)]
                xm = v_idx[(xr - jr, xc - jc)]
                val += p_vals[arc_idx[(xi, xp)]] - p_vals[arc_idx[(xm, xi)]]
        elif kind == "vtx":
            vr, vc = f["v"]
            for xr, xc in W_k:
                val += e_vals[v_idx[(xr + vr, xc + vc)]] - e_vals[v_idx[(xr, xc)]]
        elif kind == "quad":
            jr, jc = f["j"]
            sr, sc = f["s"]
            for xr, xc in W_k:
                e_x = e_vals[v_idx[(xr, xc)]]
                e_xj = e_vals[v_idx[(xr + jr, xc + jc)]]
                e_xs = e_vals[v_idx[(xr + sr, xc + sc)]]
                e_xsj = e_vals[v_idx[(xr + sr + jr, xc + sc + jc)]]
                val += e_x * e_xj - e_xs * e_xsj
        out.append(val)
    return out


def generate_56_tiling_witnesses(geom: dict[str, Any], fluxes: list[dict[str, Any]]) -> list[tuple[int, list[int]]]:
    """Generate all 4 orientations x 6 translations of the periodic 5/6 Knight tiling on W_k."""
    k = geom["k"]
    V_all = geom["V_all"]
    v_idx = geom["v_idx"]
    arcs = geom["arcs"]
    arc_idx = geom["arc_idx"]

    # 4 orientations: (a, b, parent_step) where a*r + b*c == s (mod 6)
    orientations = [
        (1, 2, (2, -1)),
        (1, -2, (2, 1)),
        (2, 1, (-1, 2)),
        (2, -1, (1, 2)),
    ]
    cuts: list[tuple[int, list[int]]] = []
    for a_c, b_c, p_step in orientations:
        phi_sum = [0] * len(fluxes)
        for s in range(6):
            e_vals = [1 if ((a_c * r + b_c * c) % 6 == s) else 0 for (r, c) in V_all]
            p_vals = [0] * len(arcs)
            dt_vals = [0] * len(V_all)
            # Parent arc along p_step
            for ui, (r, c) in enumerate(V_all):
                if e_vals[ui] == 1:
                    nr, nc = r + p_step[0], c + p_step[1]
                    if (nr, nc) in v_idx:
                        vi = v_idx[(nr, nc)]
                        if (ui, vi) in arc_idx and e_vals[vi] == 1:
                            p_vals[arc_idx[(ui, vi)]] = 1
            # Topological order along p_step: dot product with -p_step
            projs = [-(r * p_step[0] + c * p_step[1]) for (r, c) in V_all]
            mn = min(projs)
            dt_vals = [pr - mn for pr in projs]
            val = validate_local_escape_witness(geom, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=False)
            assert val["valid"], f"5/6 tiling invalid: {val['errors']}"
            phi = eval_fluxes_on_witness(geom, fluxes, e_vals, p_vals)
            for i in range(len(fluxes)):
                phi_sum[i] += phi[i]
            cuts.append((val["delta_sum"], phi))
        assert all(x == 0 for x in phi_sum), f"5/6 tiling flux sum not identically 0: {phi_sum}"
    return cuts


def d4_orbit_witness(
    geom: dict[str, Any],
    fluxes: list[dict[str, Any]],
    delta_sum: int,
    e_vals: list[int],
    p_vals: list[int],
) -> list[tuple[int, list[int]]]:
    """Generate all D4 images of a window witness and evaluate their fluxes."""
    k = geom["k"]
    V_all = geom["V_all"]
    v_idx = geom["v_idx"]
    arcs = geom["arcs"]
    arc_idx = geom["arc_idx"]

    results = []
    seen_phi: set[tuple[int, ...]] = set()
    for sym in range(8):
        e_new = [0] * len(V_all)
        for ui, (r, c) in enumerate(V_all):
            nr, nc = d4_transform_pt(r, c, k, sym)
            e_new[v_idx[(nr, nc)]] = e_vals[ui]
        p_new = [0] * len(arcs)
        for aid, val in enumerate(p_vals):
            if val == 1:
                ui, vi = arcs[aid]
                ur, uc = V_all[ui]
                vr, vc = V_all[vi]
                nur, nuc = d4_transform_pt(ur, uc, k, sym)
                nvr, nvc = d4_transform_pt(vr, vc, k, sym)
                p_new[arc_idx[(v_idx[(nur, nuc)], v_idx[(nvr, nvc)])]] = 1
        phi = eval_fluxes_on_witness(geom, fluxes, e_new, p_new)
        t_phi = tuple(phi)
        if t_phi not in seen_phi:
            seen_phi.add(t_phi)
            results.append((delta_sum, phi))
    return results


def solve_weighted_window_cpsat(
    geom: dict[str, Any],
    fluxes: list[dict[str, Any]],
    D: int,
    w_int: list[int],
    timeout_s: float,
    num_workers: int = 10,
) -> dict[str, Any]:
    """Solve min D*sum(delta) + sum_i w_int[i]*Phi_i over W_k via CP-SAT."""
    t0 = time.perf_counter()
    V_all = geom["V_all"]
    W_k = geom["W"]
    W_set = geom["W_set"]
    v_idx = geom["v_idx"]
    arcs = geom["arcs"]
    arc_idx = geom["arc_idx"]
    out_arcs = geom["out_arcs"]
    nbrs_map = geom["nbrs_map"]
    n_v = len(V_all)

    model = cp_model.CpModel()
    e = [model.new_bool_var(f"e_{i}") for i in range(n_v)]
    p = [model.new_bool_var(f"p_{a}") for a in range(len(arcs))]
    dt = [model.new_int_var(0, n_v - 1, f"dt_{i}") for i in range(n_v)]

    for aid, (ui, vi) in enumerate(arcs):
        model.add(p[aid] <= e[ui])
        model.add(p[aid] <= e[vi])
        model.add(dt[ui] >= dt[vi] + 1).only_enforce_if(p[aid])
        if ui < vi and (vi, ui) in arc_idx:
            model.add(p[aid] + p[arc_idx[(vi, ui)]] <= 1)

    for ui, u in enumerate(V_all):
        outs = [p[aid] for aid in out_arcs[ui]]
        if u in W_set:
            model.add(sum(outs) == e[ui])
        elif outs:
            model.add(sum(outs) <= e[ui])

    deltas = []
    for x in W_k:
        xi = v_idx[x]
        nbrs = nbrs_map[x]
        mx = sum(e[v_idx[v]] for v in nbrs)
        deg_f = sum(p[arc_idx[(xi, v_idx[v])]] + p[arc_idx[(v_idx[v], xi)]] for v in nbrs)
        undom = model.new_bool_var(f"u_{xi}")
        delta = model.new_int_var(0, 8, f"d_{xi}")
        model.add(e[xi] + mx <= 9 * (1 - undom))
        model.add(e[xi] + mx + undom >= 1)
        model.add(delta == mx - deg_f - (1 - e[xi]) + 7 * undom)
        deltas.append(delta)

    # Order-2 product variables y[{u,v}] = e[u] * e[v] on demand
    pair_vars: dict[tuple[int, int], Any] = {}

    def get_pair(ui: int, vi: int) -> Any:
        key = (ui, vi) if ui <= vi else (vi, ui)
        if key not in pair_vars:
            y = model.new_bool_var(f"y_{key[0]}_{key[1]}")
            model.add(y <= e[key[0]])
            model.add(y <= e[key[1]])
            model.add(y >= e[key[0]] + e[key[1]] - 1)
            pair_vars[key] = y
        return pair_vars[key]

    obj_expr = D * sum(deltas)
    for fi, f in enumerate(fluxes):
        wi = w_int[fi]
        if wi == 0:
            continue
        kind = f["kind"]
        if kind == "arc":
            jr, jc = f["j"]
            term = sum(
                p[arc_idx[(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])]]
                - p[arc_idx[(v_idx[(xr - jr, xc - jc)], v_idx[(xr, xc)])]]
                for xr, xc in W_k
            )
            obj_expr += wi * term
        elif kind == "vtx":
            vr, vc = f["v"]
            term = sum(
                e[v_idx[(xr + vr, xc + vc)]] - e[v_idx[(xr, xc)]]
                for xr, xc in W_k
            )
            obj_expr += wi * term
        elif kind == "quad":
            jr, jc = f["j"]
            sr, sc = f["s"]
            term = sum(
                get_pair(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])
                - get_pair(v_idx[(xr + sr, xc + sc)], v_idx[(xr + sr + jr, xc + sc + jc)])
                for xr, xc in W_k
            )
            obj_expr += wi * term

    model.minimize(obj_expr)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = int(num_workers)
    status = solver.solve(model)
    elapsed = time.perf_counter() - t0
    status_name = solver.status_name(status)

    lb_int = None
    try:
        lb_int = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
    except Exception:
        lb_int = None

    out: dict[str, Any] = {
        "status": status_name,
        "elapsed_s": round(elapsed, 4),
        "best_bound_ceil": lb_int,
    }
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        e_vals = [int(solver.value(v)) for v in e]
        p_vals = [int(solver.value(v)) for v in p]
        dt_vals = [int(solver.value(v)) for v in dt]
        val = validate_local_escape_witness(geom, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=False)
        assert val["valid"], f"Oracle CP-SAT invalid witness: {val['errors']}"
        phi_vals = eval_fluxes_on_witness(geom, fluxes, e_vals, p_vals)
        inc_obj = D * val["delta_sum"] + sum(w_int[i] * phi_vals[i] for i in range(len(fluxes)))
        out["objective_value"] = int(round(solver.objective_value))
        out["recomputed_obj"] = inc_obj
        out["delta_sum"] = val["delta_sum"]
        out["phi"] = phi_vals
        out["e"] = e_vals
        out["p"] = p_vals
        out["d_topo"] = dt_vals
    return out


def solve_weighted_window_highs(
    geom: dict[str, Any],
    fluxes: list[dict[str, Any]],
    D: int,
    w_int: list[int],
    timeout_s: float,
) -> dict[str, Any]:
    """Independent HiGHS MILP certification of min D*sum(delta) + sum_i w_int[i]*Phi_i on W_k."""
    t0 = time.perf_counter()
    V_all = geom["V_all"]
    W_k = geom["W"]
    W_set = geom["W_set"]
    v_idx = geom["v_idx"]
    arcs = geom["arcs"]
    arc_idx = geom["arc_idx"]
    out_arcs = geom["out_arcs"]
    nbrs_map = geom["nbrs_map"]
    n_v = len(V_all)
    n_a = len(arcs)
    n_w = len(W_k)

    off_e = 0
    off_p = n_v
    off_dt = n_v + n_a
    off_u = 2 * n_v + n_a
    off_d = off_u + n_w

    # Collect Order-2 pairs needed
    pair_map: dict[tuple[int, int], int] = {}
    quad_terms: list[tuple[int, int, int]] = []  # (wi, pair1_col, pair2_col)
    next_col = off_d + n_w

    def get_pair_col(ui: int, vi: int) -> int:
        nonlocal next_col
        key = (ui, vi) if ui <= vi else (vi, ui)
        if key not in pair_map:
            pair_map[key] = next_col
            next_col += 1
        return pair_map[key]

    obj = [0.0] * (off_d + n_w)
    for wi in range(n_w):
        obj[off_d + wi] = float(D)

    for fi, f in enumerate(fluxes):
        wi = w_int[fi]
        if wi == 0:
            continue
        kind = f["kind"]
        if kind == "arc":
            jr, jc = f["j"]
            for xr, xc in W_k:
                obj[off_p + arc_idx[(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])]] += float(wi)
                obj[off_p + arc_idx[(v_idx[(xr - jr, xc - jc)], v_idx[(xr, xc)])]] -= float(wi)
        elif kind == "vtx":
            vr, vc = f["v"]
            for xr, xc in W_k:
                obj[off_e + v_idx[(xr + vr, xc + vc)]] += float(wi)
                obj[off_e + v_idx[(xr, xc)]] -= float(wi)
        elif kind == "quad":
            jr, jc = f["j"]
            sr, sc = f["s"]
            for xr, xc in W_k:
                c1 = get_pair_col(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])
                c2 = get_pair_col(v_idx[(xr + sr, xc + sc)], v_idx[(xr + sr + jr, xc + sc + jc)])
                quad_terms.append((wi, c1, c2))

    n_pairs = len(pair_map)
    obj.extend([0.0] * n_pairs)
    for wi, c1, c2 in quad_terms:
        obj[c1] += float(wi)
        obj[c2] -= float(wi)

    n_vars = len(obj)
    lbs = [0.0] * n_vars
    ubs = (
        [1.0] * (n_v + n_a)
        + [float(max(1, n_v - 1))] * n_v
        + [1.0] * n_w
        + [8.0] * n_w
        + [1.0] * n_pairs
    )
    integ = [1] * (n_v + n_a) + [0] * n_v + [1] * n_w + [0] * n_w + [0] * n_pairs

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rlb: list[float] = []
    rub: list[float] = []

    def add_r(terms: list[tuple[int, float]], lb: float, ub: float) -> None:
        ri = len(rlb)
        for c_i, v_i in terms:
            if v_i != 0.0:
                rows.append(ri)
                cols.append(c_i)
                vals.append(float(v_i))
        rlb.append(float(lb))
        rub.append(float(ub))

    big_m = float(n_v)
    for aid, (ui, vi) in enumerate(arcs):
        add_r([(off_p + aid, 1.0), (off_e + ui, -1.0)], -np.inf, 0.0)
        add_r([(off_p + aid, 1.0), (off_e + vi, -1.0)], -np.inf, 0.0)
        add_r([(off_dt + ui, 1.0), (off_dt + vi, -1.0), (off_p + aid, -big_m)], 1.0 - big_m, np.inf)
        if ui < vi and (vi, ui) in arc_idx:
            add_r([(off_p + aid, 1.0), (off_p + arc_idx[(vi, ui)], 1.0)], -np.inf, 1.0)

    for ui, u in enumerate(V_all):
        outs = out_arcs[ui]
        if u in W_set:
            add_r([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], 0.0, 0.0)
        elif outs:
            add_r([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], -np.inf, 0.0)

    for wi_idx, x in enumerate(W_k):
        xi = v_idx[x]
        nbrs = nbrs_map[x]
        u_col = off_u + wi_idx
        d_col = off_d + wi_idx
        t1 = [(off_e + xi, 1.0), (u_col, 9.0)]
        t2 = [(off_e + xi, 1.0), (u_col, 1.0)]
        t3 = [(d_col, -1.0), (off_e + xi, 1.0), (u_col, 7.0)]
        for v in nbrs:
            vi = v_idx[v]
            t1.append((off_e + vi, 1.0))
            t2.append((off_e + vi, 1.0))
            t3.append((off_e + vi, 1.0))
            t3.append((off_p + arc_idx[(xi, vi)], -1.0))
            t3.append((off_p + arc_idx[(vi, xi)], -1.0))
        add_r(t1, -np.inf, 9.0)
        add_r(t2, 1.0, np.inf)
        add_r(t3, 1.0, 1.0)

    for (ui, vi), ycol in pair_map.items():
        add_r([(ycol, 1.0), (off_e + ui, -1.0)], -np.inf, 0.0)
        add_r([(ycol, 1.0), (off_e + vi, -1.0)], -np.inf, 0.0)
        add_r([(ycol, 1.0), (off_e + ui, -1.0), (off_e + vi, -1.0)], -1.0, np.inf)

    A = csc_matrix((vals, (rows, cols)), shape=(len(rlb), n_vars))
    res = milp(
        c=np.array(obj, dtype=float),
        integrality=np.array(integ, dtype=int),
        bounds=Bounds(np.array(lbs, dtype=float), np.array(ubs, dtype=float)),
        constraints=LinearConstraint(A, np.array(rlb, dtype=float), np.array(rub, dtype=float)),
        options={"time_limit": float(timeout_s), "disp": False},
    )
    elapsed = time.perf_counter() - t0
    mdb = getattr(res, "mip_dual_bound", None)
    lb_int = int(math.ceil(mdb - 1e-6)) if mdb is not None and np.isfinite(mdb) else None
    return {
        "solver": "HiGHS MILP (scipy.optimize.milp)",
        "status_code": int(res.status),
        "message": str(res.message),
        "fun": float(res.fun) if res.fun is not None else None,
        "mip_dual_bound": float(mdb) if mdb is not None and np.isfinite(mdb) else None,
        "best_bound_ceil": lb_int,
        "elapsed_s": round(elapsed, 4),
    }


def solve_master_lp(cuts: list[tuple[int, list[int]]], n_flux: int, w_bound: float = 5.0) -> tuple[float, list[float]]:
    """
    Solve Master LP via HiGHS linprog:
      maximize z
      s.t. z - sum_i phi_i * w_i <= delta_sum   for each (delta_sum, phi) in cuts
           -w_bound <= w_i <= w_bound
    """
    # Variables: [z, w_0, ..., w_{n_flux-1}]
    c = np.zeros(1 + n_flux, dtype=float)
    c[0] = -1.0  # minimize -z

    n_cuts = len(cuts)
    A_ub = np.zeros((n_cuts, 1 + n_flux), dtype=float)
    b_ub = np.zeros(n_cuts, dtype=float)
    for row_i, (delta_sum, phi) in enumerate(cuts):
        A_ub[row_i, 0] = 1.0
        A_ub[row_i, 1:] = -np.array(phi, dtype=float)
        b_ub[row_i] = float(delta_sum)

    bounds = [(None, None)] + [(-w_bound, w_bound)] * n_flux
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Master LP failed: {res.message}"
    z_lp = float(res.x[0])
    w_lp = [float(x) for x in res.x[1:]]
    return z_lp, w_lp


def run_cutting_plane_stage(
    k: int,
    order: int,
    D: int = 1000,
    max_iters: int = 45,
    max_wall_s: float = 300.0,
    oracle_timeout_s: float = 15.0,
) -> dict[str, Any]:
    """Run Master LP + CP-SAT Oracle cutting-plane discharging on W_k."""
    banner(f"ÉTAPE 2B — Déchargement W_{k} (Ordre {order}, max_iters={max_iters}, wall={max_wall_s}s)")
    t0 = time.perf_counter()
    geom = build_knight_window_geom(k)
    fluxes = enumerate_flux_defs(k, include_order2=(order == 2))
    cuts = generate_56_tiling_witnesses(geom, fluxes)
    seen_cuts = {(d, tuple(phi)) for d, phi in cuts}

    best_lb_int = -10**18
    best_w_int: list[int] = [0] * len(fluxes)
    best_ub: Fraction | None = None
    best_witness: dict[str, Any] | None = None
    history = []

    for it in range(1, max_iters + 1):
        if time.perf_counter() - t0 >= max_wall_s:
            print(f"  [Wall budget {max_wall_s}s reached at iter {it}]", flush=True)
            break
        z_lp, w_lp = solve_master_lp(cuts, len(fluxes), w_bound=5.0)
        w_int = [int(round(w * D)) for w in w_lp]

        rem = max(1.0, min(oracle_timeout_s, max_wall_s - (time.perf_counter() - t0)))
        oracle = solve_weighted_window_cpsat(geom, fluxes, D, w_int, timeout_s=rem, num_workers=10)
        lb_int = oracle.get("best_bound_ceil")
        inc_obj = oracle.get("recomputed_obj")

        ub_frac = None
        if lb_int is not None:
            ub_frac = Fraction(6, 7) - Fraction(lb_int, 7 * D * k * k)
            if lb_int > best_lb_int:
                best_lb_int = lb_int
                best_w_int = list(w_int)
                best_ub = ub_frac
                if "e" in oracle:
                    best_witness = {
                        "delta_sum": oracle["delta_sum"],
                        "phi": oracle["phi"],
                        "e": oracle["e"],
                        "p": oracle["p"],
                        "d_topo": oracle["d_topo"],
                    }

        added = 0
        if "e" in oracle:
            new_cuts = d4_orbit_witness(geom, fluxes, oracle["delta_sum"], oracle["e"], oracle["p"])
            for d_c, phi_c in new_cuts:
                key = (d_c, tuple(phi_c))
                if key not in seen_cuts:
                    seen_cuts.add(key)
                    cuts.append((d_c, phi_c))
                    added += 1

        history.append({
            "iter": it,
            "z_lp": round(z_lp, 6),
            "lb_int": lb_int,
            "inc_obj": inc_obj,
            "oracle_status": oracle["status"],
            "oracle_s": oracle["elapsed_s"],
            "cuts_added": added,
            "total_cuts": len(cuts),
            "ub_approx": float(ub_frac) if ub_frac is not None else None,
        })
        print(
            f"  it={it:2d} | z_LP={z_lp:8.5f} | lb_int={str(lb_int):>8s} | inc={str(inc_obj):>8s} | "
            f"{oracle['status']:<8s} ({oracle['elapsed_s']:4.1f}s) | cuts={len(cuts)} (+{added})"
            + (f" | ub={float(ub_frac):.7f}" if ub_frac is not None else ""),
            flush=True,
        )
        if inc_obj is not None and inc_obj >= D * z_lp - 1:
            print("  [Converged: oracle incumbent >= D * z_LP - 1]", flush=True)
            break

    return {
        "k": k,
        "order": order,
        "D": D,
        "n_fluxes": len(fluxes),
        "flux_names": [f["name"] for f in fluxes],
        "best_lb_int": best_lb_int,
        "best_w_int": best_w_int,
        "best_ub": frac_dict(best_ub) if best_ub is not None else None,
        "best_witness": best_witness,
        "iterations": len(history),
        "history": history,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def run_step_2b(smoke: bool = False) -> dict[str, Any]:
    D = 1000
    zebra_density = Fraction(16, 19)
    stages: list[dict[str, Any]] = []

    if smoke:
        s5_o1 = run_cutting_plane_stage(k=5, order=1, D=D, max_iters=4, max_wall_s=20.0, oracle_timeout_s=3.0)
        stages.append(s5_o1)
        # Also test Order-2 path in smoke test
        s5_o2 = run_cutting_plane_stage(k=5, order=2, D=D, max_iters=3, max_wall_s=20.0, oracle_timeout_s=3.0)
        stages.append(s5_o2)
        cert_t_cp = 5.0
        cert_t_hi = 5.0
    else:
        s6_o1 = run_cutting_plane_stage(k=6, order=1, D=D, max_iters=45, max_wall_s=300.0, oracle_timeout_s=15.0)
        stages.append(s6_o1)
        s7_o1 = run_cutting_plane_stage(k=7, order=1, D=D, max_iters=45, max_wall_s=300.0, oracle_timeout_s=20.0)
        stages.append(s7_o1)

        best_o1_ub = min(
            Fraction(st["best_ub"]["num"], st["best_ub"]["den"])
            for st in stages if st["best_ub"] is not None
        )
        if best_o1_ub > zebra_density:
            print(
                f"\n  >>> ESCALADE ORDRE 2 sur W_6: meilleure borne ordre 1 ({float(best_o1_ub):.7f}) > 16/19 ({float(zebra_density):.7f})",
                flush=True,
            )
            s6_o2 = run_cutting_plane_stage(k=6, order=2, D=D, max_iters=45, max_wall_s=300.0, oracle_timeout_s=20.0)
            stages.append(s6_o2)
        cert_t_cp = 180.0
        cert_t_hi = 120.0

    # Pick stage achieving lowest upper bound
    valid_stages = [st for st in stages if st["best_ub"] is not None]
    best_stage = min(valid_stages, key=lambda st: Fraction(st["best_ub"]["num"], st["best_ub"]["den"]))

    # Clean final CP-SAT certification run on best_stage
    banner(f"ÉTAPE 2B — Certification propre finale sur W_{best_stage['k']} (Ordre {best_stage['order']})")
    geom_best = build_knight_window_geom(best_stage["k"])
    fluxes_best = enumerate_flux_defs(best_stage["k"], include_order2=(best_stage["order"] == 2))
    cp_clean = solve_weighted_window_cpsat(
        geom_best, fluxes_best, D, best_stage["best_w_int"], timeout_s=cert_t_cp, num_workers=10
    )
    cp_lb = cp_clean["best_bound_ceil"]
    cp_ub = Fraction(6, 7) - Fraction(cp_lb, 7 * D * best_stage["k"] * best_stage["k"])

    # Independent HiGHS MILP certification on k=6 (or k=5 in smoke)
    k6_stages = [st for st in stages if st["k"] == (5 if smoke else 6)]
    best_k6 = min(k6_stages, key=lambda st: Fraction(st["best_ub"]["num"], st["best_ub"]["den"]))
    geom_k6 = build_knight_window_geom(best_k6["k"])
    fluxes_k6 = enumerate_flux_defs(best_k6["k"], include_order2=(best_k6["order"] == 2))
    hi_clean = solve_weighted_window_highs(
        geom_k6, fluxes_k6, D, best_k6["best_w_int"], timeout_s=cert_t_hi
    )
    hi_lb = hi_clean["best_bound_ceil"]
    hi_ub = (
        Fraction(6, 7) - Fraction(hi_lb, 7 * D * best_k6["k"] * best_k6["k"])
        if hi_lb is not None else None
    )

    # Check disagreement on k6: HiGHS dual bound cannot exceed CP-SAT incumbent (if CP-SAT ran on k6)
    disagreement = False
    if best_stage["k"] == best_k6["k"] and best_stage["order"] == best_k6["order"]:
        inc_cp = cp_clean.get("recomputed_obj")
        if hi_lb is not None and inc_cp is not None and hi_lb > inc_cp:
            disagreement = True
        if hi_clean.get("fun") is not None and cp_lb is not None and cp_lb > math.ceil(hi_clean["fun"] + 1e-6):
            disagreement = True

    print(
        f"  Clean CP-SAT (k={best_stage['k']}, ord={best_stage['order']}): {cp_clean['status']} ({cp_clean['elapsed_s']}s), "
        f"B_int={cp_lb}, UB={cp_ub} (~{float(cp_ub):.8f})",
        flush=True,
    )
    print(
        f"  Clean HiGHS  (k={best_k6['k']}, ord={best_k6['order']}): {hi_clean['message']} ({hi_clean['elapsed_s']}s), "
        f"B_int={hi_lb}, UB={str(hi_ub) if hi_ub else 'N/A'}",
        flush=True,
    )

    return {
        "stages": stages,
        "best_stage_summary": {
            "k": best_stage["k"],
            "order": best_stage["order"],
            "D": D,
            "w_int": best_stage["best_w_int"],
            "flux_names": best_stage["flux_names"],
        },
        "clean_cpsat_cert": {
            "k": best_stage["k"],
            "order": best_stage["order"],
            "D": D,
            "status": cp_clean["status"],
            "elapsed_s": cp_clean["elapsed_s"],
            "best_bound_int": cp_lb,
            "recomputed_obj": cp_clean.get("recomputed_obj"),
            "certified_ub": frac_dict(cp_ub),
            "witness": {
                "delta_sum": cp_clean.get("delta_sum"),
                "phi": cp_clean.get("phi"),
                "e": cp_clean.get("e"),
                "p": cp_clean.get("p"),
                "d_topo": cp_clean.get("d_topo"),
            } if "e" in cp_clean else None,
        },
        "clean_highs_cert": {
            "k": best_k6["k"],
            "order": best_k6["order"],
            "D": D,
            "w_int": best_k6["best_w_int"],
            "flux_names": best_k6["flux_names"],
            "status_code": hi_clean["status_code"],
            "message": hi_clean["message"],
            "elapsed_s": hi_clean["elapsed_s"],
            "best_bound_int": hi_lb,
            "mip_dual_bound": hi_clean["mip_dual_bound"],
            "fun": hi_clean["fun"],
            "certified_ub": frac_dict(hi_ub) if hi_ub is not None else None,
        },
        "disagreement": disagreement,
    }


# ---------------------------------------------------------------------------
# ÉTAPE 3: Family (7t, 7t+1) + Cut-and-Project Z^4 -> Z^2
# ---------------------------------------------------------------------------

def find_z4_right_inverse(p: int, q: int) -> tuple[tuple[int, int, int, int], tuple[int, int, int, int]]:
    """Find L_x, L_y in Z^4 with pi(L_x) = (1, 0) and pi(L_y) = (0, 1) via BFS on small Z^2."""
    gens = make_leaper_4gens(p, q)
    # Minimal norm BFS in Z^2 starting from (0,0)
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
    raise RuntimeError(f"Failed to find Z^4 right-inverse for ({p}, {q})")


def voronoi_cut_and_project_empty(
    p: int, q: int, N_board: int, k_seam: int
) -> tuple[set[tuple[int, int]], dict[str, Any]]:
    """Construct Voronoi Cut-and-Project spine E_board on [0, N_board)^2."""
    Lx, Ly = find_z4_right_inverse(p, q)
    gens = make_leaper_4gens(p, q)
    assert tuple(sum(Lx[i] * gens[i][j] for i in range(4)) for j in range(2)) == (1, 0)
    assert tuple(sum(Ly[i] * gens[i][j] for i in range(4)) for j in range(2)) == (0, 1)

    w1 = (q, -p, -q, -p)
    w2 = (p, -q, p, q)
    r2 = 2 * (p * p + q * q)
    half_r2 = p * p + q * q
    threshold = k_seam * q

    E_board: set[tuple[int, int]] = set()
    code_only_count = 0
    seam_only_count = 0

    for r in range(N_board):
        for c in range(N_board):
            z0 = r * Lx[0] + c * Ly[0]
            z1 = r * Lx[1] + c * Ly[1]
            z2 = r * Lx[2] + c * Ly[2]
            z3 = r * Lx[3] + c * Ly[3]
            u1_raw = z0 * w1[0] + z1 * w1[1] + z2 * w1[2] + z3 * w1[3]
            u2_raw = z0 * w2[0] + z1 * w2[1] + z2 * w2[2] + z3 * w2[3]
            # Exact nearest integer rounding: floor((2*u + R2) / (2*R2))
            k1 = (2 * u1_raw + r2) // (2 * r2)
            k2 = (2 * u2_raw + r2) // (2 * r2)
            z0 -= k1 * w1[0] + k2 * w2[0]
            z1 -= k1 * w1[1] + k2 * w2[1]
            z2 -= k1 * w1[2] + k2 * w2[2]
            z3 -= k1 * w1[3] + k2 * w2[3]
            u1 = u1_raw - k1 * r2
            u2 = u2_raw - k2 * r2

            in_code = ((z0 + 2 * z1 + 3 * z2) % 7) == 0
            in_seam = min(half_r2 - abs(u1), half_r2 - abs(u2)) <= threshold
            if in_code or in_seam:
                E_board.add((r, c))
                if in_code and not in_seam:
                    code_only_count += 1
                elif in_seam and not in_code:
                    seam_only_count += 1

    return E_board, {
        "Lx": list(Lx),
        "Ly": list(Ly),
        "r2": r2,
        "threshold": threshold,
        "code_only_count": code_only_count,
        "seam_only_count": seam_only_count,
    }


def run_step_3(best_knight_ub: Fraction, smoke: bool = False) -> dict[str, Any]:
    banner("ÉTAPE 3 — Famille (7t, 7t+1) et Coupe-et-Projection Z^4 -> Z^2")
    t_max = 5 if smoke else 25
    rows_7t = []
    first_t_above = None

    # Verify closed-form family for t = 1..t_max (and continue if needed to find t*!)
    t = 1
    while t <= t_max or (not smoke and first_t_above is None and t <= 60):
        p = 7 * t
        q = 7 * t + 1
        assert math.gcd(p, q) == 1
        assert (p + q) % 2 == 1
        a = q * q - p * p
        b = 2 * p * q
        c = q * q + p * p
        m = c + a + 1
        assert m == 98 * t * t + 28 * t + 3
        A = {0, a % m, (-a) % m, b % m, (-b) % m, c % m, (-c) % m}
        D_set = (
            {7 * j for j in range(14 * t * t + 4 * t + 1)}
            | {7 * j + 4 for j in range(2 * t)}
            | {m - 14 * t + 7 * j for j in range(2 * t)}
        )
        assert len(D_set) == 14 * t * t + 8 * t + 1
        covered = {(d + x) % m for d in D_set for x in A}
        assert covered == set(range(m))
        dens = Fraction(m - len(D_set), m)
        if first_t_above is None and dens > best_knight_ub:
            first_t_above = {
                "t": t,
                "p": p,
                "q": q,
                "density": frac_dict(dens),
                "margin": frac_dict(dens - best_knight_ub),
            }
        if t <= t_max:
            rows_7t.append({
                "t": t, "p": p, "q": q, "m": m, "len_D": len(D_set),
                "density": frac_dict(dens),
                "gap_to_6_7": frac_dict(Fraction(6, 7) - dens),
                "cover_100pct": True,
            })
        t += 1

    # 80x80 board BFS check for t=1
    m1 = 129
    D1 = {7 * j for j in range(19)} | {4, 11} | {115, 122}
    S78 = make_leaper_generators(7, 8)
    bfs_78 = verify_periodic_board_bfs(S78, 80, lambda r, c: ((8 * r - 7 * c) % m1) in D1)
    assert bfs_78["all_escaped_100pct"] and bfs_78["empty_escaping"] == bfs_78["empty_count"]

    print(
        f"  Famille (7t,7t+1) t=1..{t_max} certifiée 100%; meilleur UB Cavalier={best_knight_ub} "
        f"-> t*={first_t_above['t'] if first_t_above else 'None (>60)'}",
        flush=True,
    )

    # 3B: Cut-and-Project on 5 primitive leapers
    N_board = 40 if smoke else 120
    leapers = [(2, 3), (1, 4), (3, 8), (5, 12), (8, 15)]
    cut_proj_rows = []
    for lp, lq in leapers:
        S = make_leaper_generators(lp, lq)
        chosen = None
        attempts = []
        for k_seam in (1, 2, 3):
            E_board, meta = voronoi_cut_and_project_empty(lp, lq, N_board, k_seam)
            bfs = verify_periodic_board_bfs(S, N_board, lambda r, c, eb=E_board: (r, c) in eb)
            dens = Fraction(bfs["knights_count"], bfs["total_squares"])
            gap = Fraction(6, 7) - dens
            norm = math.sqrt(lp * lp + lq * lq)
            c_emp = float(gap) * norm
            att = {
                "k_seam": k_seam,
                "all_knights_escaped": bfs["all_escaped_100pct"],
                "knights_escaped": bfs["knights_escaped"],
                "knights_count": bfs["knights_count"],
                "empty_escaping": bfs["empty_escaping"],
                "empty_count": bfs["empty_count"],
                "density": frac_dict(dens),
                "gap_to_6_7": float(gap),
                "empirical_C": round(c_emp, 6),
                "meta": meta,
            }
            attempts.append(att)
            if bfs["all_escaped_100pct"] and chosen is None:
                chosen = att
                break
        row = {
            "p": lp,
            "q": lq,
            "board_N": N_board,
            "norm_pq": round(math.sqrt(lp * lp + lq * lq), 6),
            "succeeded": chosen is not None,
            "chosen": chosen,
            "attempts": attempts,
        }
        cut_proj_rows.append(row)
        print(
            f"  [Cut-and-Project ({lp:2d},{lq:2d}) on {N_board}x{N_board}] "
            + (
                f"OK at k_seam={chosen['k_seam']}: dens={chosen['density']['approx']:.6f}, C={chosen['empirical_C']:.4f}"
                if chosen else "FAILED 100% escape up to k_seam=3"
            ),
            flush=True,
        )

    return {
        "t_max_table": t_max,
        "rows_7t": rows_7t,
        "best_knight_ub_used": frac_dict(best_knight_ub),
        "first_t_above_knight_ub": first_t_above,
        "board_80x80_7_8": bfs_78,
        "cut_and_project": {
            "board_N": N_board,
            "leapers": cut_proj_rows,
        },
    }


# ---------------------------------------------------------------------------
# Report Generation (5 Strict Sections, Zero Hype)
# ---------------------------------------------------------------------------

def render_final_report(state: dict[str, Any]) -> str:
    """Render honest 5-section FINAL_REPORT.md from current state."""
    s1 = state.get("step_1")
    s2a = state.get("step_2a")
    s2b = state.get("step_2b")
    s3 = state.get("step_3")
    meta = state.get("meta", {})

    refuted = bool(s2a and s2a.get("counterexample_found"))
    mode_lbl = "SMOKE TEST" if meta.get("smoke") else "EXÉCUTION COMPLÈTE"

    lines: list[str] = []
    lines.append(f"# Rapport de Recherche Autonome — Domination Connectée sur Graphes de Cayley ({mode_lbl})")
    lines.append("")
    lines.append(f"- Généré (UTC) : `{utc_now()}`")
    lines.append(f"- Dernier jalon achevé : `{meta.get('last_completed_stage', 'init')}`")
    lines.append("")

    # Section 1
    lines.append("## 1. Synthèse exécutive en français clair")
    lines.append("")
    if refuted:
        ce = s2a["counterexample"]
        lines.append(
            f"> **RÉFUTATION DE LA CONJECTURE 5/6 POUR LE CAVALIER (1,2)** : "
            f"un pavage périodique HNF de covolume `N = {ce['N']}` (`a={ce['a']}, b={ce['b']}, d={ce['d']}`) "
            f"atteint la densité `{ce['torus_density']['str']}` (`{ce['torus_density']['approx']:.6f} > 5/6`), "
            f"avec 100 % d'évasion vérifiée par BFS sur un échiquier `150x150`."
        )
        lines.append("")

    if s1:
        br = s1["branch"]
        if br == "A_z4_rigidity":
            lines.append(
                f"- **Étape 1 (Rigidité dans Z^4 -> Branche A)** : les 4 configurations locales `(1a)–(1d)` ont toutes été "
                f"certifiées `INFEASIBLE` à partir du rayon `r_0 = {s1['r0']}`. La systole L1 `2(p+q)` du quotient `Z^4 / Lambda_{{p,q}}` "
                f"a été vérifiée algébriquement pour `1 <= p < q <= 12`, forçant toute forêt à zéro défaut avec `p+q > {s1['r0']}` "
                f"à suivre une direction unique (impossible modulo 7)."
            )
        else:
            z_obs = s1["direct_obstructions"]["zebra_2_3"]["infeasible_at_r"]
            g_obs = s1["direct_obstructions"]["giraffe_1_4"]["infeasible_at_r"]
            ks = s1["knight_shrink"]
            lines.append(
                f"- **Étape 1 (Sonde Z^4 -> Branche B)** : dans `Z^4`, un témoin exact à zéro défaut subsiste pour `(1c)`/`(1d)` "
                f"(la rigidité totale dans `Z^4` jusqu'à `r=4` n'a pas eu lieu). Le pipeline a basculé automatiquement vers l'obstruction "
                f"directe sur les boules de graphe : Zèbre `(2,3)` `infeasible_at_r={z_obs}`, Girafe `(1,4)` `infeasible_at_r={g_obs}`, "
                f"et rognage fin du Cavalier `(1,2)` ramenant la fenêtre d'obstruction de 81 cases à `{ks['final_size']}` cases "
                f"(borne certifiée `{ks['certified_upper_bound']['str']}` ~ `{ks['certified_upper_bound']['approx']:.8f}`)."
            )
    if s2a and not refuted:
        lines.append(
            f"- **Étape 2A (Chasse périodique HNF sur le Cavalier)** : sur `{s2a['unique_lattices_count']}` réseaux uniques D4 pour `N=6..{s2a['n_max']}`, "
            f"aucun contre-exemple dépassant `5/6` n'a été trouvé ; `N_max` certifié à 100 % = `{s2a['n_max_certified']}` (timeouts : `{s2a['timeouts_count']}`)."
        )
    if s2b:
        cp_c = s2b["clean_cpsat_cert"]
        hi_c = s2b["clean_highs_cert"]
        lines.append(
            f"- **Étape 2B (Déchargement automatisé Master LP + Oracle)** : meilleure borne obtenue sur `W_{cp_c['k']}` (ordre `{cp_c['order']}`) : "
            f"`c(1,2) <= {cp_c['certified_ub']['str']}` (`{cp_c['certified_ub']['approx']:.8f}`), statut CP-SAT `{cp_c['status']}`. "
            f"Contre-vérification HiGHS MILP sur `W_{hi_c['k']}` (ordre `{hi_c['order']}`) : "
            + (f"`{hi_c['certified_ub']['str']}` (`{hi_c['certified_ub']['approx']:.8f}`)" if hi_c["certified_ub"] else "aucune borne duale finie dans le budget")
            + f" (`{hi_c['message']}`)."
        )
    if s3:
        tstar = s3["first_t_above_knight_ub"]
        cp_rows = s3["cut_and_project"]["leapers"]
        ok_cnt = sum(1 for r in cp_rows if r["succeeded"])
        lines.append(
            f"- **Étape 3 (Approche universelle vers 6/7)** : formule fermée `(7t, 7t+1)` vérifiée à 100 % jusqu'à `t={s3['t_max_table']}` ; "
            f"nouveau plus petit seuil séparateur `t* = {tstar['t'] if tstar else 'N/A'}` "
            + (f"(sauteur `({tstar['p']}, {tstar['q']})`, densité `{tstar['density']['str']}` > `{s3['best_knight_ub_used']['str']}`)." if tstar else ".")
            + f" Coupe-et-projection Voronoï `Z^4 -> Z^2` sur `{s3['cut_and_project']['board_N']}x{s3['cut_and_project']['board_N']}` : "
            f"`{ok_cnt}/{len(cp_rows)}` sauteurs ont atteint 100 % d'évasion vérifiée par BFS."
        )
    lines.append("")

    # Section 2
    lines.append("## 2. Tableau récapitulatif des bornes exactes certifiées")
    lines.append("")
    lines.append("| Sujet / Graphe | Type | Borne exacte (Fraction) | Valeur décimale | Certification solveur(s) | Statut |")
    lines.append("| :--- | :--- | :---: | :---: | :--- | :--- |")
    if s1 and s1.get("knight_shrink"):
        ks = s1["knight_shrink"]
        ub = ks["certified_upper_bound"]
        lines.append(
            f"| Cavalier `(1,2)` fenêtre `Omega_min` ({ks['final_size']} cases) | Borne sup. | `<= {ub['str']}` | `{ub['approx']:.8f}` | "
            f"CP-SAT ({ks['cpsat_zero_defect']['status']}) + HiGHS MILP (`{ks['highs_zero_defect']['is_infeasible']}`) | Certifié (100 %) |"
        )
    if s1 and s1.get("direct_obstructions"):
        for nm, info in s1["direct_obstructions"].items():
            ir = info["infeasible_at_r"]
            if ir is not None:
                row = next(x for x in info["rows"] if x["r"] == ir)
                ub_l = Fraction(6, 7) - Fraction(1, 7 * row["n_W"])
                hi_txt = f" + HiGHS ({row['highs_crosscheck']['is_infeasible']})" if "highs_crosscheck" in row else ""
                lines.append(
                    f"| Sauteur `({info['p']},{info['q']})` boule `B_{ir}` ({row['n_W']} sommets) | Borne sup. | "
                    f"`<= {ub_l}` | `{float(ub_l):.8f}` | CP-SAT (`{row['status']}`){hi_txt} | Certifié |"
                )
            else:
                lines.append(f"| Sauteur `({info['p']},{info['q']})` | Obstruction `delta=0` | `—` | `—` | CP-SAT (FEASIBLE/TIMEOUT) | Ouvert |")
    if s2b:
        cp_c = s2b["clean_cpsat_cert"]
        ub = cp_c["certified_ub"]
        lines.append(
            f"| Cavalier `(1,2)` déchargement `W_{cp_c['k']}` (ord. {cp_c['order']}) | Borne sup. | "
            f"`<= {ub['str']}` | `{ub['approx']:.8f}` | CP-SAT (`{cp_c['status']}`, `B_int={cp_c['best_bound_int']}/{cp_c['D']}`) | "
            f"{'Certifié OPTIMAL' if cp_c['status']=='OPTIMAL' else 'Borne duale valide ('+cp_c['status']+')'} |"
        )
        hi_c = s2b["clean_highs_cert"]
        if hi_c["certified_ub"]:
            ubh = hi_c["certified_ub"]
            lines.append(
                f"| Cavalier `(1,2)` déchargement `W_{hi_c['k']}` (ord. {hi_c['order']}) | Borne sup. | "
                f"`<= {ubh['str']}` | `{ubh['approx']:.8f}` | HiGHS MILP (`B_int={hi_c['best_bound_int']}/{hi_c['D']}`) | "
                f"Contre-vérif HiGHS |"
            )
    if s2a and s2a.get("counterexample"):
        ce = s2a["counterexample"]
        lines.append(
            f"| Cavalier `(1,2)` réseau HNF `N={ce['N']}` | Borne inf. | `>= {ce['torus_density']['str']}` | "
            f"`{ce['torus_density']['approx']:.8f}` | CP-SAT + BFS `150x150` | Réfutation 5/6 |"
        )
    if s3 and s3.get("first_t_above_knight_ub"):
        ts = s3["first_t_above_knight_ub"]
        lines.append(
            f"| Famille `(7t,7t+1)` seuil `t*={ts['t']}` (`({ts['p']},{ts['q']})`) | Borne inf. (Thm. B) | "
            f"`>= {ts['density']['str']}` | `{ts['density']['approx']:.8f}` | Vérification mod `m` exacte | Certifié |"
        )
    lines.append("")

    # Section 3
    lines.append("## 3. Détail mathématique des résultats par étape")
    lines.append("")
    lines.append("### 3.1 Étape 1 — Rigidité Z^4 et bifurcation")
    if s1:
        lines.append("")
        lines.append("| Configuration | Rayons testés | Rayon `INFEASIBLE` | Contre-vérif HiGHS (`|W+|<=350`) |")
        lines.append("| :--- | :--- | :---: | :--- |")
        for k, pinfo in s1["probes"].items():
            rs = [str(r["r"]) + ":" + r["status"] for r in pinfo["rows"]]
            hi_msgs = [
                f"r={r['r']}:inf={r['highs_crosscheck']['is_infeasible']}"
                for r in pinfo["rows"] if "highs_crosscheck" in r
            ]
            lines.append(
                f"| `{k}` ({pinfo['label']}) | {', '.join(rs)} | `{pinfo['infeasible_at_r']}` | "
                f"{', '.join(hi_msgs) if hi_msgs else '—'} |"
            )
        lines.append("")
        if s1.get("disagreement_alerts"):
            lines.append(f"> **ALERTE DÉSACCORD** : `{len(s1['disagreement_alerts'])}` désaccord(s) détecté(s) entre CP-SAT et HiGHS !")
            lines.append("")
        if s1["branch"] == "B_direct_obstruction":
            ks = s1["knight_shrink"]
            lines.append(
                f"- Rognage du Cavalier `(1,2)` : `{ks['initial_size']}` -> `{ks['final_size']}` cases, "
                f"1-minimalité (IIS) = `{ks['is_1_minimal_iis']}`, défaut minimal sur `Omega_min` = `{ks['cpsat_min_defect']['objective_value']}`."
            )
            lines.append("")

    lines.append("### 3.2 Étape 2 — Tenaille sur le Cavalier (1,2)")
    if s2a:
        lines.append(
            f"- **2A (Réseaux HNF `N=6..{s2a['n_max']}`)** : `{s2a['unique_lattices_count']}` réseaux uniques ; "
            f"`N_max_certified = {s2a['n_max_certified']}` ; timeouts = `{s2a['timeouts_count']}` ; désaccords HiGHS = `{len(s2a['disagreements'])}`."
        )
    if s2b:
        for st in s2b["stages"]:
            ub_s = st["best_ub"]["str"] if st["best_ub"] else "N/A"
            ub_a = f"{st['best_ub']['approx']:.8f}" if st["best_ub"] else "N/A"
            lines.append(
                f"- **2B (`W_{st['k']}`, Ordre {st['order']})** : `{st['iterations']}` itérations en `{st['elapsed_s']}s`, "
                f"`best_lb_int={st['best_lb_int']}` (`D={st['D']}`), borne = `{ub_s}` (`{ub_a}`)."
            )
        if s2b["disagreement"]:
            lines.append("> **ALERTE DÉSACCORD (Étape 2B)** : conflit détecté entre CP-SAT et HiGHS MILP !")
    lines.append("")

    lines.append("### 3.3 Étape 3 — Sauteurs généraux, seuil `t*` et Coupe-et-Projection")
    if s3:
        lines.append(
            f"- Formule `(7t, 7t+1)` vérifiée exactement modulo `m = 98t^2 + 28t + 3` pour `t = 1..{s3['t_max_table']}`, "
            f"plus vérification BFS sur `80x80` pour `(7,8)` (`{s3['board_80x80_7_8']['knights_escaped']}/{s3['board_80x80_7_8']['knights_count']}`)."
        )
        if s3.get("first_t_above_knight_ub"):
            ts = s3["first_t_above_knight_ub"]
            lines.append(
                f"- Seuil séparateur vs meilleure borne Cavalier (`{s3['best_knight_ub_used']['str']}`) : "
                f"`t* = {ts['t']}`, sauteur `({ts['p']}, {ts['q']})`, densité `{ts['density']['str']}` (`{ts['density']['approx']:.8f}`)."
            )
        lines.append("")
        lines.append("| Sauteur `(p, q)` | `k_seam` | Évasion BFS | Densité effective | `6/7 - dens` | Constante `C = (6/7 - dens)*sqrt(p^2+q^2)` |")
        lines.append("| :---: | :---: | :---: | :---: | :---: | :---: |")
        for row in s3["cut_and_project"]["leapers"]:
            ch = row["chosen"]
            if ch:
                lines.append(
                    f"| `({row['p']},{row['q']})` | `{ch['k_seam']}` | `{ch['knights_escaped']}/{ch['knights_count']}` (100 %) | "
                    f"`{ch['density']['str']}` (`{ch['density']['approx']:.6f}`) | `{ch['gap_to_6_7']:.6f}` | `{ch['empirical_C']:.4f}` |"
                )
            else:
                lines.append(f"| `({row['p']},{row['q']})` | `>3` | Échec (<100 %) | `—` | `—` | `—` |")
    lines.append("")

    # Section 4
    lines.append("## 4. Limites honnêtes & Points restant à vérifier dans la littérature")
    lines.append("")
    lines.append("- **Bornes finies vs théorèmes asymptotiques** : les vérifications BFS sur plateaux `80x80` ou `120x120` valident des patchs finis avec bord ; pour les constructions périodiques (`(7t,7t+1)`), la couverture mod `m` est algébriquement exacte sur `Z^2` infini, tandis que les constructions coupe-et-projection avec couture de Voronoï méritent une preuve analytique de connectivité infinie hors du domaine fini testé.")
    lines.append("- **Timeouts éventuels** : toute instance marquée `TIMEOUT` ou `FEASIBLE` (non `OPTIMAL`) donne uniquement une borne duale valide (ou aucune obstruction) et ne constitue pas une preuve d'optimalité primale.")
    lines.append("- **Littérature à consulter** : vérifier dans la littérature combinatoire (domination connectée / *escape problem* / *knight domination* sur graphes de Cayley de `Z^2` et codes parfaits de Lee dans `Z^4`) si les constantes d'approche `O(1/sqrt(p^2+q^2))` ou les bornes obtenues sur le Cavalier `(1,2)` recoupent des bornes déjà publiées.")
    lines.append("")

    # Section 5
    lines.append("## 5. Commande de reproductibilité")
    lines.append("")
    lines.append("```bash")
    lines.append("python verify_autopilot.py")
    lines.append("```")
    lines.append("")

    text = "\n".join(lines)
    low = text.lower()
    for bad in FORBIDDEN_WORDS:
        assert bad not in low, f"Forbidden word '{bad}' found in FINAL_REPORT.md!"
    return text


def save_progress(state: dict[str, Any], stage_name: str) -> None:
    state.setdefault("meta", {})["last_completed_stage"] = stage_name
    state["meta"]["updated_at_utc"] = utc_now()
    with STATE_PATH.open("w", encoding="utf-8") as f:
        json.dump(state, f, indent=2)
    report_txt = render_final_report(state)
    with REPORT_PATH.open("w", encoding="utf-8") as f:
        f.write(report_txt)
    print(f"  [Sauvegarde] {STATE_PATH.name} & {REPORT_PATH.name} mis à jour ({stage_name})", flush=True)


# ---------------------------------------------------------------------------
# Main Orchestrator
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Autonomous adaptive Cayley domination research pipeline.")
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--smoke-test", action="store_true", help="Fast end-to-end verification (<30s).")
    grp.add_argument("--full", action="store_true", help="Full autonomous research execution.")
    args = parser.parse_args()
    smoke = bool(args.smoke_test)

    # Path sanity check: never run inside a nested Cayley_Domination_Lab/Cayley_Domination_Lab
    assert ROOT.name == "Cayley_Domination_Lab", f"Unexpected root dir: {ROOT}"
    assert ROOT.parent.name != "Cayley_Domination_Lab", f"Nested Cayley_Domination_Lab detected: {ROOT}"

    t_start = time.perf_counter()
    state: dict[str, Any] = {
        "meta": {
            "smoke": smoke,
            "started_at_utc": utc_now(),
            "root": str(ROOT),
        }
    }

    # ÉTAPE 1
    state["step_1"] = run_step_1(smoke=smoke)
    save_progress(state, "step_1")

    # ÉTAPE 2A
    state["step_2a"] = run_step_2a(smoke=smoke)
    save_progress(state, "step_2a")

    # ÉTAPE 2B (skipped if 2A refuted 5/6)
    if state["step_2a"]["counterexample_found"]:
        print("\n  [BIFURCATION 2A] Conjecture 5/6 réfutée : saut automatique de l'Étape 2B.", flush=True)
        state["step_2b"] = None
    else:
        state["step_2b"] = run_step_2b(smoke=smoke)
    save_progress(state, "step_2b")

    # Determine best certified Knight upper bound across Étape 1 and Étape 2B
    candidate_ubs: list[Fraction] = [Fraction(485, 567)]
    ks = state["step_1"].get("knight_shrink")
    if ks:
        ub1 = ks["certified_upper_bound"]
        candidate_ubs.append(Fraction(ub1["num"], ub1["den"]))
    s2b = state.get("step_2b")
    if s2b and s2b.get("clean_cpsat_cert") and s2b["clean_cpsat_cert"].get("certified_ub"):
        ub2 = s2b["clean_cpsat_cert"]["certified_ub"]
        candidate_ubs.append(Fraction(ub2["num"], ub2["den"]))
    best_knight_ub = min(candidate_ubs)

    # ÉTAPE 3
    state["step_3"] = run_step_3(best_knight_ub=best_knight_ub, smoke=smoke)
    state["meta"]["total_elapsed_s"] = round(time.perf_counter() - t_start, 3)
    save_progress(state, "step_3_complete")

    banner(f"PIPELINE TERMINÉ ({'SMOKE' if smoke else 'FULL'}) en {state['meta']['total_elapsed_s']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
