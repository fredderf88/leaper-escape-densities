"""Independent stdlib-only verifier for autopilot_state.json and FINAL_REPORT.md."""

from __future__ import annotations

import json
import math
import sys
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Any

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = Path(__file__).resolve().parent
STATE_PATH = ROOT / "autopilot_state.json"
REPORT_PATH = ROOT / "FINAL_REPORT.md"

KNIGHT_S: tuple[tuple[int, int], ...] = (
    (-2, -1), (-2, 1), (-1, -2), (-1, 2),
    (1, -2), (1, 2), (2, -1), (2, 1),
)
Z4_S: tuple[tuple[int, int, int, int], ...] = (
    (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
    (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0), (0, 0, 0, -1),
)
FORBIDDEN_WORDS = ("révolutionnaire", "classe mondiale", "historique")


def banner(msg: str) -> None:
    print(f"\n{'=' * 78}\n{msg}\n{'=' * 78}", flush=True)


def make_leaper_generators(p: int, q: int) -> tuple[tuple[int, int], ...]:
    pts = {(sp * p, sq * q) for sp in (-1, 1) for sq in (-1, 1)} | {
        (sq * q, sp * p) for sp in (-1, 1) for sq in (-1, 1)
    }
    pts.discard((0, 0))
    return tuple(sorted(pts))


def make_leaper_4gens(p: int, q: int) -> tuple[tuple[int, int], ...]:
    return ((p, q), (q, p), (-p, q), (q, -p))


def build_patch(interior: list[Any], v_all: list[Any], nbrs_map: dict[Any, list[Any]]) -> dict[str, Any]:
    v_set = set(v_all)
    w_set = set(interior)
    v_idx = {u: i for i, u in enumerate(v_all)}
    arcs: list[tuple[int, int]] = []
    arc_idx: dict[tuple[int, int], int] = {}
    out_arcs: list[list[int]] = [[] for _ in v_all]
    def _add_arc(ui: int, vi: int) -> None:
        if (ui, vi) not in arc_idx:
            aid = len(arcs)
            arcs.append((ui, vi))
            arc_idx[(ui, vi)] = aid
            out_arcs[ui].append(aid)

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
    }


def validate_witness(
    patch: dict[str, Any],
    e_vals: list[int],
    p_vals: list[int],
    d_topo_vals: list[int],
    degree_d: int = 8,
    zero_defect_required: bool = False,
) -> int:
    V_all = patch["V_all"]
    W_set = patch["W_set"]
    v_idx = patch["v_idx"]
    arcs = patch["arcs"]
    arc_idx = patch["arc_idx"]
    nbrs_map = patch["nbrs_map"]

    assert len(e_vals) == len(V_all)
    assert len(p_vals) == len(arcs)
    assert len(d_topo_vals) == len(V_all)
    assert all(ev in (0, 1) for ev in e_vals)
    assert all(pv in (0, 1) for pv in p_vals)

    out_deg = [0] * len(V_all)
    adj: list[list[int]] = [[] for _ in V_all]
    for aid, pv in enumerate(p_vals):
        if pv == 1:
            ui, vi = arcs[aid]
            assert e_vals[ui] == 1 and e_vals[vi] == 1
            assert d_topo_vals[ui] >= d_topo_vals[vi] + 1
            out_deg[ui] += 1
            adj[ui].append(vi)

    for ui, u in enumerate(V_all):
        if u in W_set:
            assert out_deg[ui] == e_vals[ui]
        else:
            assert out_deg[ui] <= e_vals[ui]

    # DFS cycle check
    color = [0] * len(V_all)
    for start in range(len(V_all)):
        if color[start] != 0:
            continue
        stack = [(start, 0)]
        color[start] = 1
        while stack:
            node, pos = stack[-1]
            nbrs = adj[node]
            if pos < len(nbrs):
                stack[-1] = (node, pos + 1)
                nxt = nbrs[pos]
                assert color[nxt] != 1, "Directed cycle detected in witness!"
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
        deg_f = sum(p_vals[arc_idx[(xi, v_idx[v])]] + p_vals[arc_idx[(v_idx[v], xi)]] for v in nbrs)
        if ex == 1:
            delta = m - deg_f
        elif m >= 1:
            delta = m - 1
        else:
            delta = degree_d - 2
        assert delta >= 0
        if zero_defect_required:
            assert delta == 0, f"Non-zero delta={delta} at {x}"
        delta_sum += delta
    return delta_sum


def build_z4_ball(r: int) -> list[tuple[int, int, int, int]]:
    pts = []
    for z1 in range(-r, r + 1):
        rem1 = r - abs(z1)
        for z2 in range(-rem1, rem1 + 1):
            rem2 = rem1 - abs(z2)
            for z3 in range(-rem2, rem2 + 1):
                rem3 = rem2 - abs(z3)
                for z4 in range(-rem3, rem3 + 1):
                    pts.append((z1, z2, z3, z4))
    return pts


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
            if (r, c) not in E_board:
                if any(
                    (not (0 <= r + dr < N_board and 0 <= c + dc < N_board)) or ((r + dr, c + dc) in esc_E)
                    for dr, dc in S
                ):
                    escaped_knights += 1
    return {
        "total": total,
        "empty_count": len(E_board),
        "empty_escaping": len(esc_E),
        "knights_count": n_knights,
        "knights_escaped": escaped_knights,
        "all_escaped": escaped_knights == n_knights,
    }


def verify_step_1(s1: dict[str, Any]) -> None:
    banner("VÉRIF ÉTAPE 1 — Témoins Z^4, Systoles & Borne Cavalier")
    assert not s1.get("disagreement_alerts"), f"Disagreement alerts present: {s1['disagreement_alerts']}"

    checked_witnesses = 0
    for key, pinfo in s1["probes"].items():
        w = pinfo.get("largest_feasible_witness")
        if w is not None:
            r = w["r"]
            W = build_z4_ball(r)
            V_all = [tuple(u) for u in w["V_all"]]
            assert len(W) == w["W_len"]
            nbrs_map = {u: [tuple(u[i] + g[i] for i in range(4)) for g in Z4_S] for u in W}
            patch = build_patch(W, V_all, nbrs_map)
            delta_sum = validate_witness(patch, w["e"], w["p"], w["d_topo"], degree_d=8, zero_defect_required=True)
            assert delta_sum == 0
            # Verify local constraint
            v_idx = patch["v_idx"]
            e_vals = w["e"]
            p_vals = w["p"]
            arc_idx = patch["arc_idx"]
            origin = (0, 0, 0, 0)
            assert e_vals[v_idx[origin]] == 1
            if key == "1a_turn_90":
                assert e_vals[v_idx[(1, 0, 0, 0)]] == 1 and e_vals[v_idx[(0, 1, 0, 0)]] == 1
            elif key == "1b_branching":
                deg_f0 = sum(
                    p_vals[arc_idx[(v_idx[origin], v_idx[v])]] + p_vals[arc_idx[(v_idx[v], v_idx[origin])]]
                    for v in nbrs_map[origin]
                )
                assert deg_f0 >= 3
            elif key == "1c_leaf":
                deg_f0 = sum(
                    p_vals[arc_idx[(v_idx[origin], v_idx[v])]] + p_vals[arc_idx[(v_idx[v], v_idx[origin])]]
                    for v in nbrs_map[origin]
                )
                assert deg_f0 == 1
            elif key == "1d_skew_lines":
                assert e_vals[v_idx[(1, 0, 0, 0)]] == 1 and e_vals[v_idx[(-1, 0, 0, 0)]] == 1
                b2 = build_z4_ball(2)
                assert any(
                    e_vals[v_idx[u]] == 1
                    and e_vals[v_idx[(u[0], u[1] + 1, u[2], u[3])]] == 1
                    and e_vals[v_idx[(u[0], u[1] - 1, u[2], u[3])]] == 1
                    for u in b2
                )
            checked_witnesses += 1
            print(f"  [OK] Témoin Z^4 '{key}' vérifié à r={r} (delta_sum=0, acyclique)", flush=True)

    if s1["branch"] == "A_z4_rigidity":
        assert s1["systole_verification"]["all_systoles_exact"]
        print(f"  [OK] Branche A: systoles 2(p+q) vérifiées jusqu'à p_max={s1['systole_verification']['p_max']}", flush=True)
    else:
        ks = s1["knight_shrink"]
        assert not ks["disagreement"]
        assert ks["cpsat_zero_defect"]["is_infeasible"]
        if not s1.get("smoke_test", False):
            assert ks["highs_zero_defect"]["is_infeasible"], f"Full mode expected HiGHS INFEASIBLE: {ks['highs_zero_defect']}"
        else:
            assert not ks["highs_zero_defect"]["is_feasible"]
        s_min = ks["final_size"]
        ub_exp = Fraction(6, 7) - Fraction(1, 7 * s_min)
        ub_rep = Fraction(ks["certified_upper_bound"]["num"], ks["certified_upper_bound"]["den"])
        assert ub_exp == ub_rep
        print(f"  [OK] Branche B: Omega_min={s_min} cases, borne exacte={ub_exp}, témoins Z^4={checked_witnesses}", flush=True)


def verify_step_2a(s2a: dict[str, Any]) -> None:
    banner("VÉRIF ÉTAPE 2A — Réseaux HNF sur le Cavalier (1,2)")
    assert not s2a.get("disagreements"), f"Disagreements in Step 2A: {s2a['disagreements']}"
    if s2a["counterexample_found"]:
        ce = s2a["counterexample"]
        a, b, d = ce["a"], ce["b"], ce["d"]
        e_set = {i for i, v in enumerate(ce["witness_e"]) if v == 1}

        def is_empty(r: int, c: int) -> bool:
            qy, cc = divmod(c, d)
            _, rr = divmod(r - qy * b, a)
            return (rr * d + cc) in e_set

        bfs = verify_board_bfs(KNIGHT_S, 150, is_empty)
        assert bfs["all_escaped"], "150x150 refutation BFS failed!"
        print(f"  [OK] Contre-exemple N={ce['N']} revérifié sur 150x150 ({bfs['knights_escaped']}/{bfs['knights_count']})", flush=True)
    else:
        print(f"  [OK] Aucun contre-exemple HNF (N_max_certified={s2a['n_max_certified']}/{s2a['n_max']}, 0 désaccord)", flush=True)


def enumerate_flux_defs(k: int, include_order2: bool) -> list[dict[str, Any]]:
    fluxes: list[dict[str, Any]] = []
    for j in KNIGHT_S:
        fluxes.append({"kind": "arc", "j": j, "name": f"Phi_p_{j[0]}_{j[1]}"})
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
        for j in KNIGHT_S:
            for s in cand_shifts:
                if s == (0, 0):
                    continue
                sj = (j[0] + s[0], j[1] + s[1])
                if -2 <= sj[0] <= 2 and -2 <= sj[1] <= 2:
                    if abs(s[0]) + abs(s[1]) == 1 or s == (-j[0], -j[1]):
                        fluxes.append({"kind": "quad", "j": j, "s": s, "name": f"Phi_q_{j}_{s}"})
    return fluxes


def eval_fluxes(geom: dict[str, Any], fluxes: list[dict[str, Any]], e_vals: list[int], p_vals: list[int]) -> list[int]:
    v_idx = geom["v_idx"]
    arc_idx = geom["arc_idx"]
    W_k = geom["W"]
    out = []
    for f in fluxes:
        val = 0
        if f["kind"] == "arc":
            jr, jc = f["j"]
            for xr, xc in W_k:
                xi = v_idx[(xr, xc)]
                val += p_vals[arc_idx[(xi, v_idx[(xr + jr, xc + jc)])]] - p_vals[arc_idx[(v_idx[(xr - jr, xc - jc)], xi)]]
        elif f["kind"] == "vtx":
            vr, vc = f["v"]
            for xr, xc in W_k:
                val += e_vals[v_idx[(xr + vr, xc + vc)]] - e_vals[v_idx[(xr, xc)]]
        elif f["kind"] == "quad":
            jr, jc = f["j"]
            sr, sc = f["s"]
            for xr, xc in W_k:
                val += (
                    e_vals[v_idx[(xr, xc)]] * e_vals[v_idx[(xr + jr, xc + jc)]]
                    - e_vals[v_idx[(xr + sr, xc + sc)]] * e_vals[v_idx[(xr + sr + jr, xc + sc + jc)]]
                )
        out.append(val)
    return out


def verify_step_2b(s2b: dict[str, Any] | None) -> None:
    banner("VÉRIF ÉTAPE 2B — Identités télescopiques, Fractions & Témoin final")
    if s2b is None:
        print("  [SKIP] Étape 2B non exécutée (conjecture 5/6 réfutée en 2A)", flush=True)
        return
    assert not s2b.get("disagreement"), "Disagreement flagged in Step 2B!"

    # Verify zero-sum telescoping on all 4 orientations x 6 translations for every stage used
    for st in s2b["stages"]:
        k = st["k"]
        order = st["order"]
        W_k = [(r, c) for r in range(k) for c in range(k)]
        W_plus = [(r, c) for r in range(-2, k + 2) for c in range(-2, k + 2)]
        nbrs_map = {x: [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S] for x in W_plus}
        geom = build_patch(W_k, W_plus, nbrs_map)
        fluxes = enumerate_flux_defs(k, include_order2=(order == 2))
        assert [f["name"] for f in fluxes] == st["flux_names"]
        v_idx = geom["v_idx"]
        arcs = geom["arcs"]
        arc_idx = geom["arc_idx"]

        for a_c, b_c, p_step in [(1, 2, (2, -1)), (1, -2, (2, 1)), (2, 1, (-1, 2)), (2, -1, (1, 2))]:
            phi_sum = [0] * len(fluxes)
            for s in range(6):
                e_vals = [1 if ((a_c * r + b_c * c) % 6 == s) else 0 for (r, c) in W_plus]
                p_vals = [0] * len(arcs)
                for ui, (r, c) in enumerate(W_plus):
                    if e_vals[ui] == 1:
                        nr, nc = r + p_step[0], c + p_step[1]
                        if (nr, nc) in v_idx:
                            vi = v_idx[(nr, nc)]
                            if (ui, vi) in arc_idx and e_vals[vi] == 1:
                                p_vals[arc_idx[(ui, vi)]] = 1
                projs = [-(r * p_step[0] + c * p_step[1]) for (r, c) in W_plus]
                mn = min(projs)
                dt_vals = [pr - mn for pr in projs]
                dsum = validate_witness(geom, e_vals, p_vals, dt_vals, degree_d=8, zero_defect_required=False)
                assert dsum >= 0
                phi = eval_fluxes(geom, fluxes, e_vals, p_vals)
                for i in range(len(fluxes)):
                    phi_sum[i] += phi[i]
            assert all(x == 0 for x in phi_sum), f"Telescoping zero-sum failed on k={k}, ord={order}!"

        if st["best_ub"] is not None:
            ub_exp = Fraction(6, 7) - Fraction(st["best_lb_int"], 7 * st["D"] * k * k)
            ub_rep = Fraction(st["best_ub"]["num"], st["best_ub"]["den"])
            assert ub_exp == ub_rep
        print(f"  [OK] W_{k} Ordre {order}: 4x6 pavages 5/6 -> somme nulle sur {len(fluxes)} flux; fraction exacte OK", flush=True)

    # Verify clean certification witness and fraction
    cp_c = s2b["clean_cpsat_cert"]
    k = cp_c["k"]
    order = cp_c["order"]
    D = cp_c["D"]
    ub_exp = Fraction(6, 7) - Fraction(cp_c["best_bound_int"], 7 * D * k * k)
    ub_rep = Fraction(cp_c["certified_ub"]["num"], cp_c["certified_ub"]["den"])
    assert ub_exp == ub_rep

    if cp_c.get("witness"):
        w = cp_c["witness"]
        W_k = [(r, c) for r in range(k) for c in range(k)]
        W_plus = [(r, c) for r in range(-2, k + 2) for c in range(-2, k + 2)]
        nbrs_map = {x: [(x[0] + dr, x[1] + dc) for dr, dc in KNIGHT_S] for x in W_plus}
        geom = build_patch(W_k, W_plus, nbrs_map)
        fluxes = enumerate_flux_defs(k, include_order2=(order == 2))
        dsum = validate_witness(geom, w["e"], w["p"], w["d_topo"], degree_d=8, zero_defect_required=False)
        assert dsum == w["delta_sum"]
        phi = eval_fluxes(geom, fluxes, w["e"], w["p"])
        assert phi == w["phi"]
        w_int = s2b["best_stage_summary"]["w_int"]
        recomp = D * dsum + sum(w_int[i] * phi[i] for i in range(len(fluxes)))
        assert recomp == cp_c["recomputed_obj"]
        assert cp_c["best_bound_int"] <= recomp
        print(f"  [OK] Témoin final W_{k} (ord={order}): delta={dsum}, B_int={cp_c['best_bound_int']} <= inc={recomp}, UB={ub_exp}", flush=True)


def verify_step_3(s3: dict[str, Any]) -> None:
    banner("VÉRIF ÉTAPE 3 — Famille (7t,7t+1), Seuil t* & Coupe-et-Projection")
    best_ub = Fraction(s3["best_knight_ub_used"]["num"], s3["best_knight_ub_used"]["den"])
    found_t = None
    for row in s3["rows_7t"]:
        t = row["t"]
        p, q = 7 * t, 7 * t + 1
        assert math.gcd(p, q) == 1 and (p + q) % 2 == 1
        a, b, c = q * q - p * p, 2 * p * q, q * q + p * p
        m = c + a + 1
        assert m == row["m"]
        A = {0, a % m, (-a) % m, b % m, (-b) % m, c % m, (-c) % m}
        D_set = (
            {7 * j for j in range(14 * t * t + 4 * t + 1)}
            | {7 * j + 4 for j in range(2 * t)}
            | {m - 14 * t + 7 * j for j in range(2 * t)}
        )
        assert len(D_set) == row["len_D"]
        assert {(d + x) % m for d in D_set for x in A} == set(range(m))
        dens = Fraction(m - len(D_set), m)
        assert dens == Fraction(row["density"]["num"], row["density"]["den"])
        if found_t is None and dens > best_ub:
            found_t = t

    ts = s3.get("first_t_above_knight_ub")
    if found_t is not None:
        assert ts is not None and ts["t"] == found_t

    # 80x80 check for (7,8)
    D1 = {7 * j for j in range(19)} | {4, 11} | {115, 122}
    bfs78 = verify_board_bfs(make_leaper_generators(7, 8), 80, lambda r, c: ((8 * r - 7 * c) % 129) in D1)
    assert bfs78["all_escaped"] and bfs78["empty_escaping"] == bfs78["empty_count"]
    print(f"  [OK] Famille (7t,7t+1) 1..{s3['t_max_table']} + 80x80 (7,8) vérifiés; t*={ts['t'] if ts else None}", flush=True)

    # Re-verify Cut-and-Project BFS independently
    N_board = s3["cut_and_project"]["board_N"]
    for row in s3["cut_and_project"]["leapers"]:
        ch = row["chosen"]
        if not ch:
            continue
        p, q = row["p"], row["q"]
        Lx = ch["meta"]["Lx"]
        Ly = ch["meta"]["Ly"]
        gens = make_leaper_4gens(p, q)
        assert tuple(sum(Lx[i] * gens[i][j] for i in range(4)) for j in range(2)) == (1, 0)
        assert tuple(sum(Ly[i] * gens[i][j] for i in range(4)) for j in range(2)) == (0, 1)
        w1 = (q, -p, -q, -p)
        w2 = (p, -q, p, q)
        r2 = 2 * (p * p + q * q)
        half_r2 = p * p + q * q
        thr = ch["k_seam"] * q

        def is_empty_cp(r: int, c: int, lx=Lx, ly=Ly, w1_=w1, w2_=w2, r2_=r2, hr2=half_r2, thr_=thr) -> bool:
            z0 = r * lx[0] + c * ly[0]
            z1 = r * lx[1] + c * ly[1]
            z2 = r * lx[2] + c * ly[2]
            z3 = r * lx[3] + c * ly[3]
            u1_raw = z0 * w1_[0] + z1 * w1_[1] + z2 * w1_[2] + z3 * w1_[3]
            u2_raw = z0 * w2_[0] + z1 * w2_[1] + z2 * w2_[2] + z3 * w2_[3]
            k1 = (2 * u1_raw + r2_) // (2 * r2_)
            k2 = (2 * u2_raw + r2_) // (2 * r2_)
            z0 -= k1 * w1_[0] + k2 * w2_[0]
            z1 -= k1 * w1_[1] + k2 * w2_[1]
            z2 -= k1 * w1_[2] + k2 * w2_[2]
            u1 = u1_raw - k1 * r2_
            u2 = u2_raw - k2 * r2_
            return ((z0 + 2 * z1 + 3 * z2) % 7) == 0 or min(hr2 - abs(u1), hr2 - abs(u2)) <= thr_

        bfs = verify_board_bfs(make_leaper_generators(p, q), N_board, is_empty_cp)
        assert bfs["all_escaped"]
        assert bfs["knights_count"] == ch["knights_count"]
        dens = Fraction(bfs["knights_count"], bfs["total"])
        assert dens == Fraction(ch["density"]["num"], ch["density"]["den"])
        print(f"  [OK] Cut-and-Project ({p},{q}) sur {N_board}x{N_board}: k_seam={ch['k_seam']}, dens={dens} (100% BFS)", flush=True)


def verify_report() -> None:
    banner("VÉRIF FINAL_REPORT.md — Structure & Zéro Surgonflage")
    assert REPORT_PATH.exists(), "FINAL_REPORT.md missing!"
    txt = REPORT_PATH.read_text(encoding="utf-8")
    low = txt.lower()
    for bad in FORBIDDEN_WORDS:
        assert bad not in low, f"Forbidden word '{bad}' found in FINAL_REPORT.md!"
    for sec in (
        "## 1. Synthèse exécutive",
        "## 2. Tableau récapitulatif",
        "## 3. Détail mathématique",
        "## 4. Limites honnêtes",
        "## 5. Commande de reproductibilité",
    ):
        assert sec in txt, f"Missing required section: {sec}"
    print("  [OK] 5 sections présentes, zéro mot interdit.", flush=True)


def main() -> int:
    assert STATE_PATH.exists(), f"Missing {STATE_PATH}"
    state = json.loads(STATE_PATH.read_text(encoding="utf-8"))
    verify_step_1(state["step_1"])
    verify_step_2a(state["step_2a"])
    verify_step_2b(state.get("step_2b"))
    verify_step_3(state["step_3"])
    verify_report()
    banner("TOUTES LES VÉRIFICATIONS INDÉPENDANTES ONT RÉUSSI (EXIT 0)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
