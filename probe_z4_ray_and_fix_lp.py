"""Follow-up probes: Test A (Z^4 half-line on cylinders & orthogonal F-edges) and Test B (stabilized Order-1 Knight discharging)."""

from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

import autopilot_research as ar

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent
STATE_PATH = ROOT / "autopilot_state.json"
OUT_JSON = ROOT / "results_probe_followup.json"


# ---------------------------------------------------------------------------
# Extended Local Escape Solvers (supports force_e0 & min_f_edges_along_axis)
# ---------------------------------------------------------------------------

def solve_patch_extended_cpsat(
    patch: dict[str, Any],
    force_e1: list[Any] | None = None,
    force_e0: list[Any] | None = None,
    min_f_edges_along_axis: list[tuple[int, int]] | None = None,
    zero_defect: bool = True,
    minimize_defect: bool = False,
    timeout_s: float = 120.0,
    num_workers: int = 10,
) -> dict[str, Any]:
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
            delta = model.new_int_var(0, 8, f"d_{xi}")
            model.add(e[xi] + mx <= 9 * (1 - undom))
            model.add(e[xi] + mx + undom >= 1)
            model.add(delta == mx - deg_f - (1 - e[xi]) + 7 * undom)
            if zero_defect:
                model.add(delta == 0)
            deltas.append(delta)

    for u in force_e1 or []:
        model.add(e[v_idx[u]] == 1)
    for u in force_e0 or []:
        model.add(e[v_idx[u]] == 0)

    for axis, min_cnt in min_f_edges_along_axis or []:
        axis_arcs = [
            p[aid]
            for aid, (ui, vi) in enumerate(arcs)
            if V_all[ui] in W_set
            and V_all[vi] in W_set
            and abs(V_all[ui][axis] - V_all[vi][axis]) == 1
        ]
        model.add(sum(axis_arcs) >= min_cnt)

    if minimize_defect:
        model.minimize(sum(deltas))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = int(num_workers)
    status = solver.solve(model)
    elapsed = time.perf_counter() - t0

    out: dict[str, Any] = {
        "solver": "OR-Tools CP-SAT",
        "status": solver.status_name(status),
        "is_infeasible": status == cp_model.INFEASIBLE,
        "is_feasible": status in (cp_model.OPTIMAL, cp_model.FEASIBLE),
        "elapsed_s": round(elapsed, 4),
        "n_W": len(W),
        "n_W_plus": n_v,
    }
    if minimize_defect:
        try:
            out["best_bound_ceil"] = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
        except Exception:
            out["best_bound_ceil"] = None
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            out["objective_value"] = int(round(solver.objective_value))

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        e_vals = [int(solver.value(v)) for v in e]
        p_vals = [int(solver.value(v)) for v in p]
        dt_vals = [int(solver.value(v)) for v in dt]
        val = ar.validate_local_escape_witness(
            patch, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=zero_defect
        )
        assert val["valid"], f"CP-SAT witness validation failed: {val['errors'][:5]}"
        out["witness"] = {"e": e_vals, "p": p_vals, "d_topo": dt_vals, "delta_sum": val["delta_sum"]}
    return out


def solve_patch_extended_highs(
    patch: dict[str, Any],
    force_e1: list[Any] | None = None,
    force_e0: list[Any] | None = None,
    min_f_edges_along_axis: list[tuple[int, int]] | None = None,
    timeout_s: float = 120.0,
) -> dict[str, Any]:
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

    off_e = 0
    off_p = n_v
    off_dt = n_v + n_a
    n_vars = 2 * n_v + n_a

    lbs = [0.0] * n_vars
    ubs = [1.0] * (n_v + n_a) + [float(max(1, n_v - 1))] * n_v
    integ = [1] * (n_v + n_a) + [0] * n_v

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rlb: list[float] = []
    rub: list[float] = []

    def add_row(terms: list[tuple[int, float]], lb: float, ub: float) -> None:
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
        add_row([(off_p + aid, 1.0), (off_e + ui, -1.0)], -np.inf, 0.0)
        add_row([(off_p + aid, 1.0), (off_e + vi, -1.0)], -np.inf, 0.0)
        add_row([(off_dt + ui, 1.0), (off_dt + vi, -1.0), (off_p + aid, -big_m)], 1.0 - big_m, np.inf)
        if ui < vi and (vi, ui) in arc_idx:
            add_row([(off_p + aid, 1.0), (off_p + arc_idx[(vi, ui)], 1.0)], -np.inf, 1.0)

    for ui, u in enumerate(V_all):
        outs = out_arcs[ui]
        if u in W_set:
            add_row([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], 0.0, 0.0)
        elif outs:
            add_row([(off_p + aid, 1.0) for aid in outs] + [(off_e + ui, -1.0)], -np.inf, 0.0)

    for x in W:
        xi = v_idx[x]
        terms: list[tuple[int, float]] = [(off_e + xi, 1.0)]
        for v in nbrs_map[x]:
            vi = v_idx[v]
            terms.append((off_e + vi, 1.0))
            terms.append((off_p + arc_idx[(xi, vi)], -1.0))
            terms.append((off_p + arc_idx[(vi, xi)], -1.0))
        add_row(terms, 1.0, 1.0)

    for u in force_e1 or []:
        add_row([(off_e + v_idx[u], 1.0)], 1.0, 1.0)
    for u in force_e0 or []:
        add_row([(off_e + v_idx[u], 1.0)], 0.0, 0.0)
    for axis, min_cnt in min_f_edges_along_axis or []:
        terms = [
            (off_p + aid, 1.0)
            for aid, (ui, vi) in enumerate(arcs)
            if V_all[ui] in W_set
            and V_all[vi] in W_set
            and abs(V_all[ui][axis] - V_all[vi][axis]) == 1
        ]
        add_row(terms, float(min_cnt), np.inf)

    A = csc_matrix((vals, (rows, cols)), shape=(len(rlb), n_vars))
    res = milp(
        c=np.zeros(n_vars, dtype=float),
        integrality=np.array(integ, dtype=int),
        bounds=Bounds(np.array(lbs, dtype=float), np.array(ubs, dtype=float)),
        constraints=LinearConstraint(A, np.array(rlb, dtype=float), np.array(rub, dtype=float)),
        options={"time_limit": float(timeout_s), "disp": False},
    )
    elapsed = time.perf_counter() - t0
    return {
        "solver": "HiGHS MILP (scipy.optimize.milp)",
        "status_code": int(res.status),
        "message": str(res.message),
        "is_infeasible": int(res.status) == 2,
        "is_feasible": int(res.status) in (0, 1) and res.x is not None,
        "elapsed_s": round(elapsed, 4),
    }


# ---------------------------------------------------------------------------
# TEST A — Inspection 1c_leaf, Cylinders, and Skew/Orthogonal Edges in Z^4
# ---------------------------------------------------------------------------

def inspect_1c_witness() -> dict[str, Any]:
    ar.banner("TEST A.1 — Inspection du témoin (1c_leaf) à r=4 dans autopilot_state.json")
    state = json.loads(STATE_PATH.read_text(encoding="utf-8"))
    w = state["step_1"]["probes"]["1c_leaf"]["largest_feasible_witness"]
    r = int(w["r"])
    assert r == 4
    W = ar.build_z4_ball(r)
    V_all = [tuple(u) for u in w["V_all"]]
    nbrs_map = {u: [tuple(u[i] + g[i] for i in range(4)) for g in ar.Z4_S] for u in W}
    patch = ar.build_patch_structure(W, V_all, nbrs_map)
    val = ar.validate_local_escape_witness(
        patch, w["e"], w["p"], w["d_topo"], degree_d=8, zero_defect_required=True
    )
    assert val["valid"]

    v_idx = patch["v_idx"]
    arc_idx = patch["arc_idx"]
    e_vals = w["e"]
    p_vals = w["p"]

    def f_neighbors(u: tuple[int, int, int, int]) -> list[tuple[int, int, int, int]]:
        ui = v_idx[u]
        out = []
        for g in ar.Z4_S:
            v = tuple(u[i] + g[i] for i in range(4))
            if v in v_idx:
                vi = v_idx[v]
                if ((ui, vi) in arc_idx and p_vals[arc_idx[(ui, vi)]] == 1) or (
                    (vi, ui) in arc_idx and p_vals[arc_idx[(vi, ui)]] == 1
                ):
                    out.append(v)
        return out

    origin = (0, 0, 0, 0)
    f0 = f_neighbors(origin)
    assert len(f0) == 1
    g_dir = f0[0]
    active_axis = next(i for i in range(4) if g_dir[i] != 0)
    active_sgn = g_dir[active_axis]
    other_axes = [i for i in range(4) if i != active_axis]

    def rot_to_raw(pt: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        # pt = (c1, c2, c3, c4) in rotated frame where e1' = g_dir
        raw = [0, 0, 0, 0]
        raw[active_axis] = active_sgn * pt[0]
        for idx, ax in enumerate(other_axes, start=1):
            raw[ax] = pt[idx]
        return tuple(raw)

    print(f"  Origine 0 -> unique voisin dans F : g_raw = {g_dir} (aligné sur +e1')", flush=True)
    # Also trace ray along +e1'
    ray_e = [(k, e_vals[v_idx[rot_to_raw((k, 0, 0, 0))]]) for k in range(-2, 5)]
    print(f"  Valeurs e[k * e1'] pour k=-2..4 : {ray_e}", flush=True)

    targets_rot = [
        ("-2*e1'", (-2, 0, 0, 0)),
        ("-e1'+e2'", (-1, 1, 0, 0)),
        ("-e1'-e2'", (-1, -1, 0, 0)),
        ("-e1'+e3'", (-1, 0, 1, 0)),
        ("-e1'-e3'", (-1, 0, -1, 0)),
        ("-e1'+e4'", (-1, 0, 0, 1)),
        ("-e1'-e4'", (-1, 0, 0, -1)),
    ]

    target_reports = []
    for label, pt_rot in targets_rot:
        pt_raw = rot_to_raw(pt_rot)
        e_pt = e_vals[v_idx[pt_raw]]
        doms = []
        for g in ar.Z4_S:
            nb = tuple(pt_raw[i] + g[i] for i in range(4))
            if nb in v_idx and e_vals[v_idx[nb]] == 1:
                fn = f_neighbors(nb) if nb in patch["W_set"] else []
                nb_l1 = sum(abs(c) for c in nb)
                doms.append({
                    "dom_raw": list(nb),
                    "dom_l1": nb_l1,
                    "dom_degF": len(fn) if nb in patch["W_set"] else None,
                    "dom_F_nbrs_raw": [list(x) for x in fn],
                })
        print(
            f"  {label:8s} raw={str(pt_raw):16s} | e={e_pt} | dominateurs E: "
            + ", ".join(f"{tuple(d['dom_raw'])}(L1={d['dom_l1']}, degF={d['dom_degF']}, F->{d['dom_F_nbrs_raw']})" for d in doms),
            flush=True,
        )
        target_reports.append({
            "label_rot": label,
            "pt_rot": list(pt_rot),
            "pt_raw": list(pt_raw),
            "e": e_pt,
            "dominators": doms,
        })

    # Count leaves inside B_3(Z^4)
    leaves_b3 = []
    for u in ar.build_z4_ball(3):
        if e_vals[v_idx[u]] == 1 and len(f_neighbors(u)) == 1:
            leaves_b3.append(list(u))
    print(f"  Nombre de feuilles (degF==1) dans B_3(Z^4) : {len(leaves_b3)} (ex: {leaves_b3[:6]})", flush=True)

    return {
        "r": r,
        "g_raw": list(g_dir),
        "ray_e_k_minus2_to_4": ray_e,
        "targets": target_reports,
        "leaves_in_B3_count": len(leaves_b3),
        "leaves_in_B3_sample": leaves_b3[:12],
    }


def build_z4_cylinder(L: int, r_perp: int) -> dict[str, Any]:
    W = [
        (x1, x2, x3, x4)
        for x1 in range(-L, L + 1)
        for x2 in range(-r_perp, r_perp + 1)
        for x3 in range(-(r_perp - abs(x2)), r_perp - abs(x2) + 1)
        for x4 in range(-(r_perp - abs(x2) - abs(x3)), r_perp - abs(x2) - abs(x3) + 1)
    ]
    v_set = set(W)
    nbrs_map: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
    for u in W:
        nbrs = [tuple(u[i] + g[i] for i in range(4)) for g in ar.Z4_S]
        nbrs_map[u] = nbrs
        v_set.update(nbrs)
    return ar.build_patch_structure(W, sorted(v_set), nbrs_map)


def build_z4_box(half_side: int) -> dict[str, Any]:
    rng = range(-half_side, half_side + 1)
    W = [(a, b, c, d) for a in rng for b in rng for c in rng for d in rng]
    v_set = set(W)
    nbrs_map: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
    for u in W:
        nbrs = [tuple(u[i] + g[i] for i in range(4)) for g in ar.Z4_S]
        nbrs_map[u] = nbrs
        v_set.update(nbrs)
    return ar.build_patch_structure(W, sorted(v_set), nbrs_map)


def run_test_a() -> dict[str, Any]:
    inspect_res = inspect_1c_witness()

    ar.banner("TEST A.2 — Demi-droite sur cylindres allongés dans Z^4")
    cyl_specs = [(4, 3), (6, 3), (8, 3), (6, 4)]
    cyl_results = []
    disagreements = []

    for L, rp in cyl_specs:
        patch = build_z4_cylinder(L, rp)
        res = solve_patch_extended_cpsat(
            patch,
            force_e1=[(0, 0, 0, 0), (1, 0, 0, 0)],
            force_e0=[(-1, 0, 0, 0)],
            zero_defect=True,
            timeout_s=120.0,
            num_workers=10,
        )
        row: dict[str, Any] = {
            "L": L,
            "R_perp": rp,
            "n_W": res["n_W"],
            "n_W_plus": res["n_W_plus"],
            "status": res["status"],
            "is_infeasible": res["is_infeasible"],
            "is_feasible": res["is_feasible"],
            "elapsed_s": res["elapsed_s"],
        }
        if res["is_infeasible"]:
            hi = solve_patch_extended_highs(
                patch,
                force_e1=[(0, 0, 0, 0), (1, 0, 0, 0)],
                force_e0=[(-1, 0, 0, 0)],
                timeout_s=120.0,
            )
            row["highs_crosscheck"] = hi
            if hi["is_feasible"]:
                disagreements.append({"stage": f"cyl_{L}_{rp}", "cpsat": res["status"], "highs": hi})
        elif res["is_feasible"]:
            w = res["witness"]
            v_idx = patch["v_idx"]
            e_vals = w["e"]
            row["sum_e"] = sum(e_vals)
            row["ray_e"] = [[k, e_vals[v_idx[(k, 0, 0, 0)]]] for k in range(-2, L + 1)]
        cyl_results.append(row)
        print(
            f"  [Cylindre L={L}, R_perp={rp}] |W|={row['n_W']}, |W+|={row['n_W_plus']} -> "
            f"{row['status']} ({row['elapsed_s']}s)"
            + (f" | ray_e={row['ray_e']}" if "ray_e" in row else "")
            + (f" | HiGHS_inf={row['highs_crosscheck']['is_infeasible']} ({row['highs_crosscheck']['elapsed_s']}s)" if "highs_crosscheck" in row else ""),
            flush=True,
        )

    ar.banner("TEST A.3 — Coexistence d'arêtes parallèles à e_1 et e_2 dans [-2..2]^4 et [-3..3]^4")
    box_results = []
    for hs, tout in [(2, 60.0), (3, 180.0)]:
        patch = build_z4_box(hs)
        res = solve_patch_extended_cpsat(
            patch,
            min_f_edges_along_axis=[(0, 1), (1, 1)],
            zero_defect=True,
            timeout_s=tout,
            num_workers=10,
        )
        brow: dict[str, Any] = {
            "half_side": hs,
            "n_W": res["n_W"],
            "n_W_plus": res["n_W_plus"],
            "status": res["status"],
            "is_infeasible": res["is_infeasible"],
            "is_feasible": res["is_feasible"],
            "elapsed_s": res["elapsed_s"],
        }
        if res["is_infeasible"]:
            hi = solve_patch_extended_highs(
                patch,
                min_f_edges_along_axis=[(0, 1), (1, 1)],
                timeout_s=120.0,
            )
            brow["highs_crosscheck"] = hi
            if hi["is_feasible"]:
                disagreements.append({"stage": f"box_{hs}", "cpsat": res["status"], "highs": hi})
        elif res["is_feasible"]:
            w = res["witness"]
            V_all = patch["V_all"]
            W_set = patch["W_set"]
            arcs = patch["arcs"]
            e1_edges = []
            e2_edges = []
            for aid, pv in enumerate(w["p"]):
                if pv == 1:
                    u, v = V_all[arcs[aid][0]], V_all[arcs[aid][1]]
                    if u in W_set and v in W_set:
                        if abs(u[0] - v[0]) == 1:
                            e1_edges.append([list(u), list(v)])
                        elif abs(u[1] - v[1]) == 1:
                            e2_edges.append([list(u), list(v)])
            min_l1 = min(
                sum(abs(a[i] - b[i]) for i in range(4))
                for ea in e1_edges for eb in e2_edges for a in ea for b in eb
            )
            brow["e1_edges_count"] = len(e1_edges)
            brow["e2_edges_count"] = len(e2_edges)
            brow["min_l1_dist_between_e1_and_e2_edges"] = min_l1
            brow["e1_edges_sample"] = e1_edges[:6]
            brow["e2_edges_sample"] = e2_edges[:6]
        box_results.append(brow)
        print(
            f"  [Boîte [-{hs}..{hs}]^4] |W|={brow['n_W']}, |W+|={brow['n_W_plus']} -> "
            f"{brow['status']} ({brow['elapsed_s']}s)"
            + (f" | e1={brow['e1_edges_count']}, e2={brow['e2_edges_count']}, min_L1={brow['min_l1_dist_between_e1_and_e2_edges']}" if "e1_edges_count" in brow else "")
            + (f" | HiGHS_inf={brow['highs_crosscheck']['is_infeasible']}" if "highs_crosscheck" in brow else ""),
            flush=True,
        )

    return {
        "A1_1c_inspection": inspect_res,
        "A2_cylinders": cyl_results,
        "A3_boxes_e1_e2": box_results,
        "disagreements": disagreements,
    }


# ---------------------------------------------------------------------------
# TEST B — Stabilized Order-1 Discharging (D4-Orbit Symmetrized, Box [-0.8, 0.8])
# ---------------------------------------------------------------------------

def enumerate_d4_orbit_fluxes() -> list[dict[str, Any]]:
    """6 exact D4-orbit sums of the 32 Order-1 Knight telescoping fluxes."""
    return [
        {"name": "Psi_p", "kind": "arc_list", "vecs": list(ar.KNIGHT_S)},
        {"name": "Psi_e1", "kind": "vtx_list", "vecs": [(1, 0), (-1, 0), (0, 1), (0, -1)]},
        {"name": "Psi_e11", "kind": "vtx_list", "vecs": [(1, 1), (1, -1), (-1, 1), (-1, -1)]},
        {"name": "Psi_e2", "kind": "vtx_list", "vecs": [(2, 0), (-2, 0), (0, 2), (0, -2)]},
        {"name": "Psi_e12", "kind": "vtx_list", "vecs": list(ar.KNIGHT_S)},
        {"name": "Psi_e22", "kind": "vtx_list", "vecs": [(2, 2), (2, -2), (-2, 2), (-2, -2)]},
    ]


def eval_orbit_fluxes(
    patch: dict[str, Any],
    orbit_fluxes: list[dict[str, Any]],
    e_vals: list[int],
    p_vals: list[int],
) -> list[int]:
    W = patch["W"]
    v_idx = patch["v_idx"]
    arc_idx = patch["arc_idx"]
    out = []
    for f in orbit_fluxes:
        val = 0
        if f["kind"] == "arc_list":
            for jr, jc in f["vecs"]:
                for xr, xc in W:
                    xi = v_idx[(xr, xc)]
                    val += p_vals[arc_idx[(xi, v_idx[(xr + jr, xc + jc)])]] - p_vals[arc_idx[(v_idx[(xr - jr, xc - jc)], xi)]]
        else:
            for vr, vc in f["vecs"]:
                for xr, xc in W:
                    val += e_vals[v_idx[(xr + vr, xc + vc)]] - e_vals[v_idx[(xr, xc)]]
        out.append(val)
    return out


def seed_56_tiling_orbit_cuts(
    patch: dict[str, Any], orbit_fluxes: list[dict[str, Any]]
) -> list[tuple[int, list[int]]]:
    V_all = patch["V_all"]
    v_idx = patch["v_idx"]
    arcs = patch["arcs"]
    arc_idx = patch["arc_idx"]
    orientations = [(1, 2, (2, -1)), (1, -2, (2, 1)), (2, 1, (-1, 2)), (2, -1, (1, 2))]
    cuts = []
    for a_c, b_c, p_step in orientations:
        phi_sum = [0] * len(orbit_fluxes)
        for s in range(6):
            e_vals = [1 if ((a_c * r + b_c * c) % 6 == s) else 0 for (r, c) in V_all]
            p_vals = [0] * len(arcs)
            for ui, (r, c) in enumerate(V_all):
                if e_vals[ui] == 1:
                    nr, nc = r + p_step[0], c + p_step[1]
                    if (nr, nc) in v_idx and (ui, v_idx[(nr, nc)]) in arc_idx and e_vals[v_idx[(nr, nc)]] == 1:
                        p_vals[arc_idx[(ui, v_idx[(nr, nc)])]] = 1
            projs = [-(r * p_step[0] + c * p_step[1]) for (r, c) in V_all]
            mn = min(projs)
            dt_vals = [pr - mn for pr in projs]
            val = ar.validate_local_escape_witness(patch, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=False)
            assert val["valid"]
            phi = eval_orbit_fluxes(patch, orbit_fluxes, e_vals, p_vals)
            for i in range(len(orbit_fluxes)):
                phi_sum[i] += phi[i]
            cuts.append((val["delta_sum"], phi))
        assert all(x == 0 for x in phi_sum), f"5/6 tiling orbit flux sum != 0: {phi_sum}"
    return cuts


def solve_orbit_weighted_cpsat(
    patch: dict[str, Any],
    orbit_fluxes: list[dict[str, Any]],
    D: int,
    u_int: list[int],
    timeout_s: float,
    num_workers: int = 10,
) -> dict[str, Any]:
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
        undom = model.new_bool_var(f"u_{xi}")
        delta = model.new_int_var(0, 8, f"d_{xi}")
        model.add(e[xi] + mx <= 9 * (1 - undom))
        model.add(e[xi] + mx + undom >= 1)
        model.add(delta == mx - deg_f - (1 - e[xi]) + 7 * undom)
        deltas.append(delta)

    obj_expr = D * sum(deltas)
    for fi, f in enumerate(orbit_fluxes):
        wi = u_int[fi]
        if wi == 0:
            continue
        if f["kind"] == "arc_list":
            term = sum(
                p[arc_idx[(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])]]
                - p[arc_idx[(v_idx[(xr - jr, xc - jc)], v_idx[(xr, xc)])]]
                for jr, jc in f["vecs"] for xr, xc in W
            )
            obj_expr += wi * term
        else:
            term = sum(
                e[v_idx[(xr + vr, xc + vc)]] - e[v_idx[(xr, xc)]]
                for vr, vc in f["vecs"] for xr, xc in W
            )
            obj_expr += wi * term

    model.minimize(obj_expr)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(timeout_s)
    solver.parameters.num_workers = int(num_workers)
    status = solver.solve(model)
    elapsed = time.perf_counter() - t0

    lb_int = None
    try:
        lb_int = int(math.ceil(solver.BestObjectiveBound() - 1e-6))
    except Exception:
        lb_int = None

    out: dict[str, Any] = {
        "status": solver.status_name(status),
        "elapsed_s": round(elapsed, 4),
        "best_bound_ceil": lb_int,
    }
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        e_vals = [int(solver.value(v)) for v in e]
        p_vals = [int(solver.value(v)) for v in p]
        dt_vals = [int(solver.value(v)) for v in dt]
        val = ar.validate_local_escape_witness(patch, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=False)
        assert val["valid"]
        phi = eval_orbit_fluxes(patch, orbit_fluxes, e_vals, p_vals)
        inc_obj = D * val["delta_sum"] + sum(u_int[i] * phi[i] for i in range(len(orbit_fluxes)))
        out["delta_sum"] = val["delta_sum"]
        out["phi"] = phi
        out["recomputed_obj"] = inc_obj
    return out


def solve_orbit_weighted_highs(
    patch: dict[str, Any],
    orbit_fluxes: list[dict[str, Any]],
    D: int,
    u_int: list[int],
    timeout_s: float = 60.0,
) -> dict[str, Any]:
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
    n_w = len(W)

    off_e = 0
    off_p = n_v
    off_dt = n_v + n_a
    off_u = 2 * n_v + n_a
    off_d = off_u + n_w
    n_vars = off_d + n_w

    obj = [0.0] * n_vars
    for wi in range(n_w):
        obj[off_d + wi] = float(D)
    for fi, f in enumerate(orbit_fluxes):
        wi = u_int[fi]
        if wi == 0:
            continue
        if f["kind"] == "arc_list":
            for jr, jc in f["vecs"]:
                for xr, xc in W:
                    obj[off_p + arc_idx[(v_idx[(xr, xc)], v_idx[(xr + jr, xc + jc)])]] += float(wi)
                    obj[off_p + arc_idx[(v_idx[(xr - jr, xc - jc)], v_idx[(xr, xc)])]] -= float(wi)
        else:
            for vr, vc in f["vecs"]:
                for xr, xc in W:
                    obj[off_e + v_idx[(xr + vr, xc + vc)]] += float(wi)
                    obj[off_e + v_idx[(xr, xc)]] -= float(wi)

    lbs = [0.0] * n_vars
    ubs = [1.0] * (n_v + n_a) + [float(max(1, n_v - 1))] * n_v + [1.0] * n_w + [8.0] * n_w
    integ = [1] * (n_v + n_a) + [0] * n_v + [1] * n_w + [0] * n_w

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

    for wi_idx, x in enumerate(W):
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
        "solver": "HiGHS MILP",
        "status_code": int(res.status),
        "message": str(res.message),
        "fun": float(res.fun) if res.fun is not None else None,
        "mip_dual_bound": float(mdb) if mdb is not None and np.isfinite(mdb) else None,
        "best_bound_ceil": lb_int,
        "elapsed_s": round(elapsed, 4),
    }


def solve_stabilized_master_lp(
    cuts: list[tuple[int, list[int]]],
    n_orb: int,
    box: float = 0.8,
    l1_reg: float = 0.02,
) -> tuple[float, float, list[float]]:
    """
    Maximize z - l1_reg * sum(u_pos + u_neg)
    s.t. z - sum_m phi_m * (u_pos_m - u_neg_m) <= delta_sum
         0 <= u_pos_m, u_neg_m <= box
    Returns (z_val, obj_reg, u_vals).
    """
    # Variables: [z, u_pos_0..m-1, u_neg_0..m-1]
    c = np.zeros(1 + 2 * n_orb, dtype=float)
    c[0] = -1.0
    c[1:] = l1_reg

    n_cuts = len(cuts)
    A_ub = np.zeros((n_cuts, 1 + 2 * n_orb), dtype=float)
    b_ub = np.zeros(n_cuts, dtype=float)
    for r, (dsum, phi) in enumerate(cuts):
        phi_arr = np.array(phi, dtype=float)
        A_ub[r, 0] = 1.0
        A_ub[r, 1 : 1 + n_orb] = -phi_arr
        A_ub[r, 1 + n_orb :] = phi_arr
        b_ub[r] = float(dsum)

    bounds = [(None, None)] + [(0.0, box)] * (2 * n_orb)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"Stabilized Master LP failed: {res.message}"
    z_val = float(res.x[0])
    u_pos = res.x[1 : 1 + n_orb]
    u_neg = res.x[1 + n_orb :]
    u_vals = [float(u_pos[i] - u_neg[i]) for i in range(n_orb)]
    return z_val, float(-res.fun), u_vals


def run_stabilized_discharging(
    name: str,
    W: list[tuple[int, int]],
    W_plus: list[tuple[int, int]],
    max_iters: int = 60,
    oracle_timeout_s: float = 15.0,
    D: int = 1000,
) -> dict[str, Any]:
    ar.banner(f"TEST B — Déchargement stabilisé sur {name} (|W|={len(W)}, |W+|={len(W_plus)})")
    t0 = time.perf_counter()
    nbrs_map = {u: [(u[0] + dr, u[1] + dc) for dr, dc in ar.KNIGHT_S] for u in W}
    patch = ar.build_patch_structure(W, W_plus, nbrs_map)
    orbit_fluxes = enumerate_d4_orbit_fluxes()

    cuts = seed_56_tiling_orbit_cuts(patch, orbit_fluxes)
    seen_cuts = {(d, tuple(phi)) for d, phi in cuts}

    # Explicit w=0 baseline floor
    res0 = solve_orbit_weighted_cpsat(patch, orbit_fluxes, D, [0] * len(orbit_fluxes), timeout_s=30.0, num_workers=10)
    lb_w0_int = res0["best_bound_ceil"]
    assert lb_w0_int is not None
    if "phi" in res0:
        key0 = (res0["delta_sum"], tuple(res0["phi"]))
        if key0 not in seen_cuts:
            seen_cuts.add(key0)
            cuts.append(key0)

    best_lb_int = lb_w0_int
    best_u_int = [0] * len(orbit_fluxes)
    best_ub = Fraction(6, 7) - Fraction(best_lb_int, 7 * D * len(W))
    print(f"  Plancher w=0 : LB(w=0) = {lb_w0_int}/{D} ({res0['status']}, {res0['elapsed_s']}s) -> UB = {best_ub} (~{float(best_ub):.8f})", flush=True)

    l1_reg = 0.02
    history = []
    for it in range(1, max_iters + 1):
        z_lp, _, u_lp = solve_stabilized_master_lp(cuts, len(orbit_fluxes), box=0.8, l1_reg=l1_reg)
        u_int = [int(round(u * D)) for u in u_lp]

        # If regularization l1_reg=0.02 collapses to u==0, probe with light reg 0.001
        if all(x == 0 for x in u_int):
            z_probe, _, u_probe = solve_stabilized_master_lp(cuts, len(orbit_fluxes), box=0.8, l1_reg=0.001)
            if z_probe > best_lb_int / D + 0.005:
                l1_reg = 0.001
                z_lp, u_lp = z_probe, u_probe
                u_int = [int(round(u * D)) for u in u_lp]
                print(f"  [Info] Abaissement régularisation L1 -> 0.001 à it={it} (z_probe={z_probe:.5f})", flush=True)
            else:
                print(f"  [Convergence LP stabilisé] u==0 et z_probe={z_probe:.5f} <= plancher {best_lb_int/D:.5f}", flush=True)
                break

        oracle = solve_orbit_weighted_cpsat(patch, orbit_fluxes, D, u_int, timeout_s=oracle_timeout_s, num_workers=10)
        lb_int = oracle["best_bound_ceil"]
        inc_obj = oracle.get("recomputed_obj")

        if lb_int is not None and lb_int > best_lb_int:
            best_lb_int = lb_int
            best_u_int = list(u_int)
            best_ub = Fraction(6, 7) - Fraction(best_lb_int, 7 * D * len(W))

        added = 0
        if "phi" in oracle:
            key = (oracle["delta_sum"], tuple(oracle["phi"]))
            if key not in seen_cuts:
                seen_cuts.add(key)
                cuts.append(key)
                added = 1

        history.append({
            "iter": it,
            "l1_reg": l1_reg,
            "z_lp": round(z_lp, 6),
            "u_int": u_int,
            "lb_int": lb_int,
            "inc_obj": inc_obj,
            "oracle_status": oracle["status"],
            "oracle_s": oracle["elapsed_s"],
            "added": added,
            "best_ub_approx": float(best_ub),
        })
        print(
            f"  it={it:2d} | reg={l1_reg:.3f} | z_LP={z_lp:7.4f} | lb_int={str(lb_int):>6s} | inc={str(inc_obj):>6s} | "
            f"{oracle['status']:<8s} ({oracle['elapsed_s']:4.1f}s) | best_LB={best_lb_int}/{D} | best_UB={float(best_ub):.8f}",
            flush=True,
        )
        if inc_obj is not None and inc_obj >= D * z_lp - 1:
            print("  [Convergé : inc_obj >= D * z_LP - 1]", flush=True)
            break

    return {
        "name": name,
        "n_W": len(W),
        "n_W_plus": len(W_plus),
        "D": D,
        "lb_w0_int": lb_w0_int,
        "best_lb_int": best_lb_int,
        "best_u_int": best_u_int,
        "orbit_flux_names": [f["name"] for f in orbit_fluxes],
        "improved_over_w0": best_lb_int > lb_w0_int,
        "best_ub": ar.frac_dict(best_ub),
        "iterations": len(history),
        "history": history,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "_patch": patch,
        "_orbit_fluxes": orbit_fluxes,
    }


def run_test_b() -> dict[str, Any]:
    W8 = [(r, c) for r in range(8) for c in range(8)]
    Wp8 = [(r, c) for r in range(-2, 10) for c in range(-2, 10)]

    W11_p = [(r, c) for r in range(-2, 13) for c in range(-2, 13)]
    Omega6 = [(r, c) for r in range(11) for c in range(11) if abs(r - 5) + abs(c - 5) <= 6]
    Omega7 = [(r, c) for r in range(11) for c in range(11) if abs(r - 5) + abs(c - 5) <= 7]

    # Quick diagnostic of LB(w=0) on Omega7 (97 cells)
    nbrs7 = {u: [(u[0] + dr, u[1] + dc) for dr, dc in ar.KNIGHT_S] for u in Omega7}
    p7 = ar.build_patch_structure(Omega7, W11_p, nbrs7)
    r7_w0 = solve_patch_extended_cpsat(p7, zero_defect=False, minimize_defect=True, timeout_s=30.0, num_workers=10)
    print(f"\n  [Diag Omega_7 (L1<=7, 97 cases)] w=0 min_defect: {r7_w0['status']}, obj={r7_w0.get('objective_value')}, lb={r7_w0.get('best_bound_ceil')}", flush=True)

    res_w8 = run_stabilized_discharging("W_8 (8x8 = 64 cases)", W8, Wp8, max_iters=60, oracle_timeout_s=15.0, D=1000)
    res_om6 = run_stabilized_discharging("Omega_6 (losange L1<=6 = 81 cases)", Omega6, W11_p, max_iters=60, oracle_timeout_s=15.0, D=1000)

    # Pick domain with best certified UB (preferring one that improved over w=0)
    candidates = [res_w8, res_om6]
    best_dom = min(candidates, key=lambda d: Fraction(d["best_ub"]["num"], d["best_ub"]["den"]))

    ar.banner(f"TEST B — Certification finale 180s CP-SAT + HiGHS sur {best_dom['name']}")
    patch_b = best_dom["_patch"]
    oflux_b = best_dom["_orbit_fluxes"]
    u_int_b = best_dom["best_u_int"]
    D = best_dom["D"]

    cp_cert = solve_orbit_weighted_cpsat(patch_b, oflux_b, D, u_int_b, timeout_s=180.0, num_workers=10)
    hi_cert = solve_orbit_weighted_highs(patch_b, oflux_b, D, u_int_b, timeout_s=60.0)

    cp_lb = cp_cert["best_bound_ceil"]
    cp_ub = Fraction(6, 7) - Fraction(cp_lb, 7 * D * best_dom["n_W"])
    hi_lb = hi_cert["best_bound_ceil"]
    hi_ub = Fraction(6, 7) - Fraction(hi_lb, 7 * D * best_dom["n_W"]) if hi_lb is not None else None

    disagreement = False
    if hi_lb is not None and cp_cert.get("recomputed_obj") is not None and hi_lb > cp_cert["recomputed_obj"]:
        disagreement = True
    if hi_cert.get("fun") is not None and cp_lb is not None and cp_lb > math.ceil(hi_cert["fun"] + 1e-6):
        disagreement = True

    print(
        f"  Final CP-SAT ({best_dom['name']}): {cp_cert['status']} ({cp_cert['elapsed_s']}s), "
        f"B_cert={cp_lb}/{D}, UB={cp_ub} (~{float(cp_ub):.8f})",
        flush=True,
    )
    print(
        f"  Final HiGHS  ({best_dom['name']}): {hi_cert['message']} ({hi_cert['elapsed_s']}s), "
        f"B_highs={hi_lb}/{D}, UB={str(hi_ub) if hi_ub else 'N/A'}",
        flush=True,
    )

    for d in (res_w8, res_om6):
        d.pop("_patch", None)
        d.pop("_orbit_fluxes", None)

    return {
        "omega7_w0_diag": {
            "status": r7_w0["status"],
            "objective_value": r7_w0.get("objective_value"),
            "best_bound_ceil": r7_w0.get("best_bound_ceil"),
            "elapsed_s": r7_w0["elapsed_s"],
        },
        "W_8": res_w8,
        "Omega_6": res_om6,
        "selected_domain": best_dom["name"],
        "final_cpsat_cert": {
            "domain": best_dom["name"],
            "n_W": best_dom["n_W"],
            "D": D,
            "u_int": u_int_b,
            "status": cp_cert["status"],
            "elapsed_s": cp_cert["elapsed_s"],
            "best_bound_int": cp_lb,
            "recomputed_obj": cp_cert.get("recomputed_obj"),
            "certified_ub": ar.frac_dict(cp_ub),
        },
        "final_highs_cert": {
            "status_code": hi_cert["status_code"],
            "message": hi_cert["message"],
            "elapsed_s": hi_cert["elapsed_s"],
            "best_bound_int": hi_lb,
            "mip_dual_bound": hi_cert["mip_dual_bound"],
            "fun": hi_cert["fun"],
            "certified_ub": ar.frac_dict(hi_ub) if hi_ub is not None else None,
        },
        "disagreement": disagreement,
    }


def main() -> int:
    t0 = time.perf_counter()
    test_a = run_test_a()
    test_b = run_test_b()
    payload = {
        "generated_at_utc": ar.utc_now(),
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
        "test_a": test_a,
        "test_b": test_b,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    ar.banner(f"SONDES COMPLÉMENTAIRES TERMINÉES en {payload['total_elapsed_s']}s -> {OUT_JSON.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
