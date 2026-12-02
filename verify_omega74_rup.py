"""Standalone pure-stdlib RUP proof checker for certificates/omega74.cnf + .drat (<80 lines)."""
from __future__ import annotations
import lzma, time
from collections import defaultdict, deque
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "certificates"


def verify_drat(cnf_lines: list[str], drat_lines: list[str]) -> int:
    watches: dict[int, list[int]] = defaultdict(list)
    db, active, units = [], [], []
    by_sig: dict[tuple[int, ...], list[int]] = defaultdict(list)

    def add_cl(lits: list[int]) -> bool:
        cid = len(db)
        db.append(lits); active.append(True); by_sig[tuple(sorted(lits))].append(cid)
        if not lits: return True
        if len(lits) == 1: units.append(cid)
        else: watches[lits[0]].append(cid); watches[lits[1]].append(cid)
        return False

    def is_rup(lits: list[int]) -> bool:
        val, q = {}, deque()
        for x in lits:
            if val.get(-x) is True: return True
            if -x not in val: val[-x] = True; val[x] = False; q.append(-x)
        for cid in units:
            if active[cid]:
                u = db[cid][0]
                if val.get(u) is False: return True
                if u not in val: val[u] = True; val[-u] = False; q.append(u)
        while q:
            lit = q.popleft()
            wlist, i = watches[-lit], 0
            while i < len(wlist):
                cid = wlist[i]
                if not active[cid]: wlist[i] = wlist[-1]; wlist.pop(); continue
                cl = db[cid]
                if cl[0] == -lit: cl[0], cl[1] = cl[1], cl[0]
                if val.get(cl[0]) is True: i += 1; continue
                for k in range(2, len(cl)):
                    if val.get(cl[k]) is not False:
                        cl[1], cl[k] = cl[k], cl[1]; watches[cl[1]].append(cid); wlist[i] = wlist[-1]; wlist.pop(); break
                else:
                    if val.get(cl[0]) is False: return True
                    if cl[0] not in val: val[cl[0]] = True; val[-cl[0]] = False; q.append(cl[0])
                    i += 1
        return False

    for line in cnf_lines:
        if line and line[0] not in ("c", "p") and add_cl([int(x) for x in line.split()[:-1]]): return 0
    steps = 0
    for raw in drat_lines:
        s = raw.strip()
        if not s: continue
        if s.startswith("d "):
            sig = tuple(sorted(int(x) for x in s[2:].split()[:-1]))
            if by_sig[sig]: active[by_sig[sig].pop()] = False
            continue
        lits = [int(x) for x in s.split()[:-1]]
        steps += 1
        if not is_rup(lits): raise AssertionError(f"Lemma at step {steps} is NOT RUP: {lits}")
        if add_cl(lits): return steps
    raise AssertionError("Empty clause never derived!")


if __name__ == "__main__":
    t0 = time.perf_counter()
    dp = ROOT / "omega74.drat"
    dl = dp.read_text("ascii").splitlines() if dp.exists() else lzma.open(ROOT / "omega74.drat.xz", "rt", encoding="ascii").read().splitlines()
    n = verify_drat((ROOT / "omega74.cnf").read_text("ascii").splitlines(), dl)
    print(f"s VERIFIED (pure-Python RUP checker: {n} lemmas in {time.perf_counter() - t0:.2f}s)")
