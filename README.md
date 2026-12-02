# Escape Densities in Leaper Graphs (`Cayley_Domination_Lab`)

**EN — Escape Densities in Leaper Graphs: Local Obstructions and Asymptotic Constructions**  
**FR — Densités d'évasion dans les graphes de sauteurs : Obstructions locales et constructions asymptotiques**

Author / Auteur : **Matthieu Paoli** (*Lycée Professionnel Jules Antonini, Ajaccio, France*)  
Repository / Dépôt : `https://github.com/fredderf88/leaper-escape-densities`

---

## Papers (A4 PDFs & LaTeX Sources) / Articles (PDF A4 & Sources LaTeX)

- **English (15 pp. A4):** [`Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf`](Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf)  
  LaTeX source: [`papers/escape_densities_leaper_graphs_en.tex`](papers/escape_densities_leaper_graphs_en.tex)
- **Français (15 p. A4) :** [`Densites_Evasion_Graphes_Sauteurs_FR_Paoli_2026.pdf`](Densites_Evasion_Graphes_Sauteurs_FR_Paoli_2026.pdf)  
  Source LaTeX : [`papers/densites_evasion_graphes_sauteurs_fr.tex`](papers/densites_evasion_graphes_sauteurs_fr.tex)

---

## Main Results (5 Theorems) / Principaux résultats (5 théorèmes)

| Result / Résultat | Claim / Énoncé | Method & Verification / Méthode et vérification | Epistemic Status / Statut |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | Knight $(1,2)$: $\frac{5}{6} \le c(1,2) \le \frac{443}{518}$ | $5/6$ parallel-line foliation; $\Omega_{74}$ UNSAT via `CaDiCaL 1.9.5` + `74/74` SAT subpatches | DRAT/RUP certificate (`drat-trim`) + explicit construction |
| **HNF Remark** | No $(1,2)$ lattice counterexample $> 5/6$ ($N \le 39$ complete; $109$ timeouts in $40 \le N \le 72$) | `1,277` $D_4$-distinct lattices in CP-SAT + HiGHS | Solver check, no formal certificate |
| **Theorem 2** | No zero-defect parallel-line foliation reaches $6/7$ | Reduction to Newman (1977) + quadratic residues $Q_7=\{1,2,4\}$ | Algebraic proof + 40 leapers checked |
| **Theorem 3** | Zebra $c(2,3) \ge \frac{16}{19}$; $c(147,148) \ge \frac{37466}{43809} > \frac{443}{518}$ ($t=21$) | Periodic coverings $E=\{(r,c):(qr-pc)\bmod m\in D_t\}$ | Explicit construction ($t=1\dots 30$) + $120^2$ BFS |
| **Theorem 4 & Cor. 1** | $c(p,q) \ge \frac{6}{7}\bigl(1-\frac{q}{p^2+q^2}\bigr)^2$; $\sup c(p,q) = \frac{6}{7}$ | Orthogonal lift $\mathbb{Z}^4 \to \mathbb{Z}^2$ with width-$q$ empty seam | Explicit construction + $7L^2 \times 7L^2$ counts + $120^2$ BFS |
| **Theorem 5** | Strictly $c(p,q) < \frac{6}{7}$ for all $(p,q) \in \mathcal{P}$ (supremum never attained) | Compactness + finite differences + cyclotomic Fourier $\bmod\ 7^k$ | Algebraic proof (non-constructive) + `427,200` cyclotomic checks |

---

## Formal Certificate & Deterministic Verification / Certificat formel et vérification

1. **Generate the pure DIMACS CNF formula (`26,945` vars, `198,837` clauses) / Générer le CNF :**
   ```bash
   python encode_omega74_cnf.py
   ```
   Outputs [`certificates/omega74.cnf`](certificates/omega74.cnf). Generated DRAT proof: [`certificates/omega74.drat`](certificates/omega74.drat) (`CaDiCaL 1.9.5` via `python-sat 1.9.dev25`, `135,398` bytes, pure RUP).

2. **Verify with official `drat-trim` (external C verifier) / Vérifier avec `drat-trim` :**
   ```bash
   drat-trim certificates/omega74.cnf certificates/omega74.drat
   ```
   Expected result: `s VERIFIED` (`0` RAT lemmas in core, `2,171` lemmas checked).

3. **Verify with the standalone pure-Python RUP checker / Vérifier avec le script Python autonome :**
   ```bash
   python verify_omega74_rup.py
   ```

4. **Verify inclusion-minimality (`74/74` 73-cell subpatches SAT & graph-checked) / Vérifier la minimalité par inclusion :**
   ```bash
   python check_74_subpatches.py
   ```
   Exports [`certificates/omega74_73cell_witnesses.json`](certificates/omega74_73cell_witnesses.json).

5. **Run the complete verification suite for Theorems 1–5 / Lancer la suite complète de vérification :**
   ```bash
   python verify_all_4_theorems.py
   ```
   Requires Python 3.11+ with `ortools` (and optionally `scipy`, `numpy`); re-verifies Theorems 1–5 (`Check 1`–`Check 5`, including `427,200` exact cyclotomic non-vanishing checks for $q < 30$ over $\mathbb{Z}/7\mathbb{Z}$ and $\mathbb{Z}/49\mathbb{Z}$) and writes [`papers/verified_metrics.json`](papers/verified_metrics.json).

---

## Methodological & AI Disclosure / Transparence méthodologique

- **EN:** The constructions and proofs in Sections 2–7 of the papers were developed with substantial assistance from generative AI tools (Google Gemini, OpenAI ChatGPT, Anthropic Claude), used both to propose arguments and to audit them adversarially; all computational claims were re-verified by the deterministic scripts above, and the author takes responsibility for the content.
- **FR :** Les constructions et démonstrations des Sections 2 à 7 des articles ont été élaborées avec une assistance substantielle d'outils d'intelligence artificielle générative (Google Gemini, OpenAI ChatGPT, Anthropic Claude), utilisés à la fois pour proposer des arguments et pour les auditer de façon contradictoire ; toutes les affirmations calculatoires ont été revérifiées par les scripts déterministes ci-dessus, et l'auteur assume la responsabilité du contenu.
