# CHANGELOG_V2 — Corrections Applied in `Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf`

Document source: [`papers/escape_densities_leaper_graphs_en.tex`](papers/escape_densities_leaper_graphs_en.tex)  
Compiled PDF: [`Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf`](Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf) (11 pages, A4, `595.276 x 841.89 pts`)  
Repository URL: `https://github.com/fredderf88/leaper-escape-densities`

---

### 1. Exact Definition & Cautious OEIS Link (**Pages 1–2**)
- **Page 1** (`Definition 1 (Escape-dominating set and escape density)`):
  > *"A subset $E \subseteq \mathbb{Z}^2$ is an escape-dominating set in $\Gamma_{p,q}$ (with piece complement $K = \mathbb{Z}^2 \setminus E$) if: (i) every piece $x \in K$ has at least one neighbor in $E$, i.e., $(x + S_{p,q}) \cap E \neq \emptyset$; (ii) every connected component of the induced subgraph $\Gamma_{p,q}[E]$ is infinite ($E$ may consist of multiple disjoint infinite components)."*
  > *"$c(p,q) = \sup_E \limsup_{N \to \infty} \frac{|K \cap [0,N)^2|}{N^2}$"*
- **Page 2** (Section 1, top paragraph):
  > *"On finite $n \times n$ chessboards, related finite-board problems (such as placing a maximum number of knights so that each can escape off the board or move along free paths) appear in the OEIS [4] under sequences A337722 (Nicholas Tran), A375762 (Walter Robinson), and A382047 (Eric W. Weisstein). The infinite-grid formulation studied here is distinct from those finite-board problems and avoids boundary escape shortcuts."* ("in duality" removed completely.)

### 2. Exact `8/9` vs `7/8` vs `6/7` Contrast & Authentic 4-Reference Bibliography (**Pages 2 & 11**)
- **Page 2** (`Hierarchy of ceilings: 8/9 vs. 7/8 vs. 6/7`):
  > *"In an $8$-regular graph, an isolated empty vertex $u \in E$ dominates at most its $8$ neighbors in $K$, which yields the naive domination ceiling $8/9 \approx 0.888889$ (dominating-set density $\ge 1/9$). In the setting of perfect domination (where every vertex outside the dominating set has a unique neighbor inside it, without requiring infinite components), Todd Fenstermacher, Soumendra Ganguly, and Renu Laskar [1] establish a minimum dominating-set density of $1/8$ on the Knight graph $\Gamma_{1,2}$, corresponding to a complement density of $7/8 = 0.875$ realized by isolated finite $K_2$ pairs in $E$. Imposing condition (ii)—that every component of $\Gamma_{p,q}[E]$ be infinite—forces every empty vertex to maintain average internal degree at least $2$ in an oriented spanning forest, leaving at most $6$ neighbors available to dominate $K$ and lowering the universal ceiling to $\frac{6}{7} \approx 0.857143$."*
- **Page 11** (`References` — strictly the 4 verified entries only):
  > `[1] T. Fenstermacher, S. Ganguly, and R. Laskar, Perfect domination in knights graphs, arXiv preprint arXiv:1805.03335 (2018).`
  > `[2] D. E. Knuth, Leaper graphs, The Mathematical Gazette 78 (1994), 274–297.`
  > `[3] D. J. Newman, Tesselation of integers, Journal of Number Theory 9 (1977), 107–111.`
  > `[4] OEIS Foundation Inc., The On-Line Encyclopedia of Integer Sequences, https://oeis.org, sequences A337722, A375762, and A382047.`

### 3. Exact Equality in Lemma 2 (Window Defect Lemma) (**Page 3**)
- **Page 3** (`Lemma 2 (Window Defect Lemma)`):
  > *"For every escape-dominating set $E \subseteq \mathbb{Z}^2$ with complement $K = \mathbb{Z}^2 \setminus E$, orienting $F$ on $E \cap B_N$ toward $E \setminus B_N$ by shortest paths in $\Gamma_{p,q}[E]$ yields $\mathrm{undom}(x) = 0$ everywhere and the exact identity $\sum_{x \in B_N} \delta_F(x) = 6|E \cap B_N| - |K \cap B_N| + O(Nq) = 6N^2 - 7|K \cap B_N| + O(Nq)$, where $B_N = [0,N)^2$. Moreover, restricting $(E,F)$ to any translate $t + W^+ \subseteq B_N$ preserves $\deg_F(x)$ on $t + W$, so $\sum_{x \in t+W} \delta_F(x) \ge \mathrm{LB}_W$, which yields $c(p,q) \le \frac{6}{7} - \frac{\mathrm{LB}_W}{7|W|}$."*

### 4. Compactness Characterization (König's Lemma / Tychonoff) (**Page 4**)
- **Page 4** (`Proposition 1 (Compactness characterization of c(p,q) = 6/7)`):
  > *"The absence of any finite zero-defect obstruction ($\mathrm{LB}_W = 0$ for every finite $W \subset \mathbb{Z}^2$, equivalently $c(p,q) = \frac{6}{7}$ when attained without defect) is equivalent to the existence of a global zero-defect escape-dominating configuration $(E, F)$ on all of $\mathbb{Z}^2$ ($\delta_F(x) = 0$ for every $x \in \mathbb{Z}^2$)."*
  > *"Let $\mathcal{X} = \{0,1\}^{\mathbb{Z}^2} \times \{0,1\}^{\vec{E}(\Gamma_{p,q})}$ equipped with the product topology (compact by Tychonoff's theorem, as a countable product of finite discrete spaces; equivalently by König's infinity lemma)."*

### 5. Theorem 1 ($\Omega_{74}$ Certified by `drat-trim` with Exact Step 1 Numbers) (**Pages 4–5**)
- **Pages 4–5** (`Theorem 1` & proof):
  > *"whose halo $W^+ = \Omega_{74} \cup N(\Omega_{74})$ has $|W^+| = 161$ vertices. The standalone encoder `encode_omega74_cnf.py` (100 lines) translates the zero-defect condition $\delta_F(x) = 0$ on $\Omega_{74}$ with unary strict topological ordering ($d_{\mathrm{topo}}(v) \ge d_{\mathrm{topo}}(u) + 1$) into a pure DIMACS formula `certificates/omega74.cnf` with 26,945 variables and 198,837 clauses."*
  > *"Solving `omega74.cnf` with CaDiCaL 1.9.5 produces an unsatisfiability proof `certificates/omega74.drat` of size 135,398 bytes (2,171 lemmas accounted by `drat-trim`, 0 RAT lemmas in the core—a pure RUP proof). Running the official C checker `drat-trim` (`drat-trim.c` SHA-256 `d834b649f437e091597f5347f259b9f681087f89ca0844d0cee250a1a1a0c2ee`) outputs `s VERIFIED` in 0.371 s; this is independently confirmed in 1.40 s (`s VERIFIED`) by the 73-line standard-library Python checker `verify_omega74_rup.py`. As a secondary cross-validation, OR-Tools CP-SAT (0.50 s) and HiGHS MILP (4.85 s via `math_opt`, 48.11 s via `scipy`; note that HiGHS operates in floating-point arithmetic with tolerances) also report `INFEASIBLE`."*
  > *"To rule out encoding bugs and prove inclusion-minimality, `check_74_subpatches.py` deletes each of the 74 cells $x_0 \in \Omega_{74}$ in turn: all 74/74 subpatches of 73 cells are `SAT`, and their decoded graphs pass direct graph-level DFS acyclicity and three-case $\delta = 0$ checks."*

### 6. Theorem 2 (Parallelogram Lemma + $D_4$ Symmetry Reduction) (**Pages 5–6**)
- **Page 5** (`Lemma 3 (Parallelogram Lemma)`):
  > *"Let $(p,q) \in \mathcal{P}$ and let $(E, F)$ be a global zero-defect configuration on $\Gamma_{p,q}$ ($\delta_F(x) = 0$ for all $x \in \mathbb{Z}^2$). Then no vertex $u \in E$ has two neighbors $u + s_1, u + s_2 \in E$ with $s_1, s_2 \in S_{p,q}$, $s_1 \neq s_2$, and $s_2 \neq -s_1$. Consequently, every vertex in $E$ has degree 2 in $F$ along a unique opposite pair $\pm s$, so every connected component of $\Gamma_{p,q}[E]$ is a bi-infinite straight line $u_0 + \mathbb{Z}s$."*
- **Page 6** (`Proof` of `Theorem 2`):
  > *"Because the dihedral group $D_4$ of symmetries of $\mathbb{Z}^2$ acts transitively on $S_{p,q} = \{(\pm p,\pm q), (\pm q,\pm p)\}$, up to a $D_4$ symmetry we may assume $s = (p,q)$. Up to a nonzero scalar factor, the unique linear projection annihilating $(p,q)$ with coprime coefficients is $\phi(r,c) = qr - pc$."*

### 7. Theorem 3 (*Periodic covering*, Never *tiling*) (**Pages 6–7**)
- **Page 6** (`Theorem 3 (Zebra 16/19 and the (7t, 7t + 1) family)`):
  > *"forms an escape-dominating set via a periodic covering of $\mathbb{Z}_{19}$, proving $c(2,3) \ge \frac{16}{19}$"* and *"admits an explicit periodic covering of $\mathbb{Z}_m$ with $m = 98t^2 + 28t + 3$"*.
- **Page 7** (`Proof` of `Theorem 3`):
  > *"Their union covers $\mathbb{Z}_{19}$ (note this is a periodic covering rather than a tiling, as $3 \times 7 = 21 > 19$ and residues 13, 14 are covered twice)."*
  > *"giving a periodic covering with $7|D_t| > m$"* and *"Thus $D_t + A(7t, 7t+1)$ covers $\mathbb{Z}_m$ for every $t \ge 1$"*.

### 8. Theorem 4 & Corollary 1 (Complete Proof, Zero Gaps) (**Pages 8–10**)
- **Page 8** (`Corollary 1 (Asymptotic saturation of the 6/7 ceiling)`):
  > *"Across all primitive connected leaper graphs $\Gamma_{p,q}$ ($(p,q) \in \mathcal{P}$), $\sup_{(p,q) \in \mathcal{P}} c(p,q) = \lim_{p^2 + q^2 \to \infty} c(p,q) = \frac{6}{7}$."* (`\to 0` and `q = o(p^2+q^2)` completely eliminated.)
- **Page 8** (`Proof of Theorem 4`, Step 1):
  > *"Its six $2 \times 2$ minors are $\pm(q^2 - p^2)$, $\pm 2pq$, and $\pm(p^2 + q^2)$. As shown in Theorem 2, $\gcd(q^2 - p^2, 2pq, p^2 + q^2) = 1$, so the Smith Normal Form of $\Pi$ is $(1,1)$ and $\pi(\mathbb{Z}^4) = \mathbb{Z}^2$."*
  > *"Therefore $[K_0 : \Lambda_{p,q}] = 1$, i.e., $\ker(\pi) \cap \mathbb{Z}^4 = \Lambda_{p,q}$."*
  > *"Furthermore, the map $\psi : \{0,\dots,L^2-1\}^2 \to \{0,\dots,L^2-1\}^2$ sending $(r,c) \mapsto (\sigma(r,c)\cdot w_1,\ \sigma(r,c)\cdot w_2)$ is a bijection."* (Followed by the explicit coordinate sum/difference & parity proof.)
- **Page 9** (`Proof of Theorem 4`, Step 2.2):
  > *"Because $u_2$ strictly increases by $q$ and $u_1$ strictly decreases by $p$ at each step, the trajectory exits $C$ in finitely many steps either by crossing into the vertical seam $0 \le u_1 < q$ first or into the horizontal seam $L^2 - q \le u_2 < L^2$ first; in both cases it lands in $F \setminus C \subset E$."*

### 9. Open Questions & Sober Closing Disclosure (**Pages 10–11**)
- **Page 10** (Section 7):
  > *"our probes on finite cylinders of $\mathbb{Z}^4$ (up to $3,261$ vertices at $(L, R_\perp) = (6,4)$) show the absence of a local obstruction to zero-defect half-lines (leaves), and boxes up to $[-3,3]^4$ (5,145 active vertices) permit coexisting $F$-edges parallel to $e_1$ and $e_2$ at $L_1$ distance 3. Hence the zero-defect obstruction on $\Gamma_{1,2}$ is not purely local in $\mathbb{Z}^4$, but stems from short relations in the kernel lattice $\Lambda_{p,q}$—specifically, for $(1,2)$, the $L_1$ systole of $\mathbb{Z}^4 / \Lambda_{1,2}$ is only $2(p+q) = 6$."*
  > *"Open problems. ... (iii) Can the $O(q/(p^2 + q^2))$ seam loss in Theorem 4 be reduced to $O(1/(p^2 + q^2))$?"*
- **Page 11** (`Code Availability, Formal Verification, and Methodological Disclosure`; zero "home mini-PC" on Page 1):
  > *"All source code, CNF/DRAT certificates, and verification scripts are openly available in the repository: `https://github.com/fredderf88/leaper-escape-densities`."*
  > *"Generative AI tools were used as drafting and adversarial-auditing assistants during proof structuring and exposition; all mathematical claims, formal proofs, and verification artifacts remain the sole responsibility of the author."*

### 10. Honest Table 1 Labeling (**Page 2**)
- **Page 2** (`Table 1`):
  - `Knight (1,2)` | `HNF (N <= 39)` | `<= 5/6` | `CP-SAT + HiGHS scan` | **`solver check, no formal certificate`**
  - `Knight (1,2)` | `Upper (Omega_74)` | `443/518` | `Omega_74 UNSAT + 74 SAT witnesses` | **`DRAT/RUP certificate (drat-trim)`**
  - Explicit constructions (`5/6`, `16/19`, `(147,148)`, $\mathbb{Z}^4$ box) labeled **`explicit construction`**; universal ceiling `6/7` labeled **`algebraic proof`**.


---

## Step 2b — Targeted Mathematical & Editorial Fixes (`Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf`, 11 pages, A4)

Recompiled twice with `pdflatex` (`0 ??`, `0` undefined/fatal warnings, `0 Overfull \hbox > 3pt`; sole overfull box is `1.85153pt` in a math display line).

1. **Lemma 3 (`Parallelogram Lemma`, Page 6)**:
   - Concludes only that every connected component of $\Gamma_{p,q}[E]$ is either a bi-infinite straight line $u_0 + \mathbb{Z}s$ or a ray (half-line) $u_0 + \mathbb{N}s$ along a single jump vector $s \in S_{p,q}$. Removed the false deduction that $\mathrm{outdeg}_F(u)=1$ + acyclicity implies degree $2$ / bi-infinite lines.

2. **Theorem 1 Statement, Computational Remark & Inclusion-Minimality Wording (Pages 4–5)**:
   - **Page 4 (`Theorem 1`)**: Retains only $\frac{5}{6} \le c(1,2) \le \frac{443}{518}$ (proved via the $5/6$ parallel-line foliation and the $\Omega_{74}$ pure-RUP DRAT certificate verified by `drat-trim`).
   - **Page 5 (`Theorem 1` proof)**: Explicitly states that the $74$ SAT witnesses obtained by `check_74_subpatches.py` establish inclusion-minimality of the CNF and provide strong positive consistency checks on the encoding (explicitly noting they are not a formal proof of encoding soundness).
   - **Page 5 (`Computational Remark`)**: Moved the HNF periodic lattice scan out of Theorem 1 into a dedicated `Computational Remark` right after the proof: all $1,277$ $D_4$-distinct HNF sublattices for $6 \le N \le 72$ were tested (`exhaustive without timeouts for N <= 39`; for $40 \le N \le 72$, `109` of the `1,277` $D_4$-distinct lattices hit the $12\,$s time limit and none of the solved instances exceeded $5/6$; solver check, no formal certificate). Removed `"unbeatably"`.

3. **Theorem 3 (`(7t, 7t+1)` Family, Pages 7–8)**:
   - Explicitly defines the two-dimensional escape-dominating set in both the theorem statement (Page 7) and proof (Page 8) as $E = \{(r,c) \in \mathbb{Z}^2 : (qr - pc) \bmod m \in D_t\}$, a union of parallel lines along $(p,q)$.

4. **Theorem 2 Statement & Proof (`Modulo-7 Obstruction`, Pages 5–6)**:
   - **Pages 1, 5, 6**: Stated for any zero-defect parallel-line foliation (any union $E \subseteq \mathbb{Z}^2$ of bi-infinite lines all parallel to a common nonzero vector $v$).
   - **Page 6 (`Proof`)**: Replaced `"kernel of \ell"` with the exact Lemma 3 deduction ($v \parallel s \in S_{p,q}$, invariance under $\pm s$, $D_4$ reduction to $s=(p,q)$ and $E = \phi^{-1}(D')$ for $\phi(r,c) = qr - pc$), and noted explicitly in one sentence that modulo-$7$ periodicity along $s$ rules out one-sided rays since $-1 \equiv 6 \pmod 7$, reducing to the same case.
   - **Page 6 (`Proof`)**: Stated Newman's Theorem (1977) precisely: a finite set $A \subset \mathbb{Z}$ of prime size $|A|=7$ with $0 \in A$ and $\gcd(A)=1$ tiles $\mathbb{Z}$ by translation only if $A$ forms a complete residue system modulo $7$ (without claiming periodicity of the tiling complement).

5. **Proposition 1 (`Compactness characterization`, Page 4)**:
   - Stated cleanly as a three-way equivalence between **(a)** $c(p,q) = \frac{6}{7}$, **(b)** $\mathrm{LB}_W = 0$ for every finite $W \subset \mathbb{Z}^2$, and **(c)** existence of a global zero-defect configuration $(E, F)$ on $\mathbb{Z}^2$, explicitly noting **(a) $\Rightarrow$ (b)** by the contrapositive of Lemma 2 and **(c) $\Rightarrow$ (a)** by applying the Lemma 2 counting identity on $B_N$ with $\delta_F \equiv 0$.

6. **Theorem 4 Wording Fixes (Pages 1, 8, 10)**:
   - **Pages 1, 8, 10**: Explicitly attributes $\frac{6}{7}\bigl(1 - \frac{q}{p^2+q^2}\bigr)^2$ to the occupied complement $K = \mathbb{Z}^2 \setminus E$ (rather than $E$).
   - **Page 10 (`Step 2.3`, vertical seam escape)**: Replaced `"alternating"` with `"taking -e_2 = (-q,-p) (\Delta u_1 = +p) when \tilde{u}_1 < 0 and +e_4 = (q,-p) (\Delta u_1 = -p) when \tilde{u}_1 \ge 0"`.

7. **Section 7 Cleanup (`Open Problems`, Page 11)**:
   - Removed the LP-discharging paragraph and $\mathbb{Z}^4$ finite-cylinder probe details (keeping them documented in the repository). Section 7 concisely states the three open problems `(i)` $c(1,2) = 5/6$?, `(ii)` $c(p,q) < 6/7$ for all $(p,q) \in \mathcal{P}$?, and `(iii)` improving $O(q/(p^2+q^2))$ to $O(1/(p^2+q^2))$, with one cautious heuristic sentence noting that the shortest nonzero vector of $\Lambda_{1,2}$ has $L_1$-norm $6$.

8. **AI & Methodological Disclosure (Page 11)**:
   - Replaced verbatim by: *"The constructions and proofs in Sections 2--6 were developed with substantial assistance from generative AI tools (Google Gemini, Anthropic Claude), used both to propose arguments and to audit them adversarially; all computational claims were re-verified by the scripts above, and the author takes responsibility for the content."*

9. **Exact SAT Solver & Version (Page 5)**:
   - Specified explicitly in Section 3: **CaDiCaL 1.9.5** (via `python-sat 1.9.dev25`, class `Cadical195`).


---

## Step 2c — Integration of Theorem 5 ($c(p,q) < 6/7$ for all $(p,q) \in \mathcal{P}$) (`Escape_Densities_Leaper_Graphs_EN_Paoli_2026.pdf`, 15 pages, A4)

Recompiled twice with `pdflatex` (`0 ??`, `0` undefined/fatal warnings, `0 Overfull \hbox > 3pt`; sole remaining overfull box is `1.85153pt` in the math display of Theorem 2 on p. 6; file size `555,333` bytes).

1. **Abstract, Introduction, Table 1, Theorem 2 & Corollary 1 Updates (Pages 1–2, 5, 8)**:
   - **Page 1 (`Abstract`)**: Updated `"four results"` $\to$ `"five results"` and added Theorem 5's unconditional strict inequality $c(p,q) < \frac{6}{7}$ for every $(p,q) \in \mathcal{P}$ (supremum $\frac{6}{7}$ is approached as $p^2+q^2 \to \infty$ but never attained as a maximum by any finite leaper).
   - **Page 2 (`Table 1`)**: Added `Strict upper` row (`< 6/7`, `Compactness + finite diff. + cyclotomic Fourier`, `algebraic proof (non-constructive)`).
   - **Page 5 (`Section 4`)**: Explicitly frames Theorem 2 as an elementary warm-up for parallel-line foliations whose modulo-$7$ quadratic-residue obstruction also underpins Step~D of Theorem 5.
   - **Page 8 (`Corollary 1`)**: Notes that by Theorem 5 (Section 7), the supremum $\frac{6}{7}$ is never attained as a maximum by any finite leaper $(p,q) \in \mathcal{P}$.

2. **New Section 7 — `Theorem 5 (Strict Universal Non-Saturation)` (Pages 11–14)**:
   - **Page 11 (`Theorem 5`)**: Proves strictly $c(p,q) < \frac{6}{7}$ for all $(p,q) \in \mathcal{P}$.
   - **Step 0 (Page 11)**: Compactness reduction via Proposition 1 to a global zero-defect $(E,F)$ on $\mathbb{Z}^2$; Lemma 3 gives lines or rays (at most one degree-$1$ vertex per component).
   - **Step A (Pages 11–12)**: Eliminates rays via boundary-strip injection $|U \cap [0,N)^2| \le 4qN$, square-partition avoidance (`M = 4q(2R+1)+1`, `N = M(2R+1)`), and sequential compactness to a ray-free limit $E^* = E_1 \sqcup E_2 \sqcup E_3 \sqcup E_4$ of bi-infinite lines parallel to $s_1, s_2, s_3, s_4$.
   - **Step B (Pages 12–13)**: Establishes exact linear relation $\sum_{i=1}^4 g_i(\phi_i(x)) = 1$, difference equation $(T_a - I)(T_b - I)(T_c - I) g_i = 0$ $\implies$ $L$-periodicity of $g_i$ via $(T_L - I)^3 g_i = 0$, invertible deterministic window maps $W_k \in \{0,1\}^{2c}$ with pigeonhole recurrence and forward/backward 1-step induction to $M_i$-periodicity of $f_i$, yielding a doubly periodic set $e^* = \mathbf{1}_{E^*}$ of period $T = \operatorname{lcm}(M_1,M_2,M_3,M_4)$.
   - **Step C (Page 13)**: Exact torus sum $7|E^*_G| = T^2$, giving $T = 7^k m$ ($k \ge 1, 7 \nmid m$) and $|E^*_G| = 7^{2k-1} m^2$.
   - **Step D (Pages 13–14)**: Cyclotomic divisibility $\Phi_{7^j}(X) \mid P(X)$ for characters of order $7^j$ on $H = (\mathbb{Z}/7^k\mathbb{Z})^2$ excludes $j \ge 2$ by surjectivity of $\ell$ and reduces $j=1$ directly to $\ell(x) \equiv \mu \det(s_i, x) \pmod 7$ (no $D_4$ symmetry required), contradicting $a^2+b^2=c^2$ via $Q_7 = \{1,2,4\}$ as in Theorem 2.
   - **Step E (Page 14)**: Fourier inversion on $H$ gives constant fiber sums $N(y) = m^2 / 7 \in \mathbb{Z}$, forcing $7 \mid m$, contradiction.
   - **Page 14 (`Remark (Non-constructiveness and exact cyclotomic check)`)**: Explicitly notes non-constructiveness (compactness + pigeonhole) and cites Check 5.

3. **Section 8 (`Open Problems`), Methodological Disclosure & `Check 5` in `verify_all_4_theorems.py` (Pages 14–15)**:
   - **Page 14 (`Section 8`)**: Removed the resolved $c(p,q) < 6/7$? question; states the three remaining open problems: `(i)` $c(1,2) = 5/6$?, `(ii)` effective/constructive upper bound $c(p,q) \le \frac{6}{7} - \varepsilon(p,q)$, and `(iii)` improving $O(q/(p^2+q^2))$ to $O(1/(p^2+q^2))$ in Theorem 4.
   - **Page 14 (`Methodological Disclosure`)**: Updated verbatim covering Sections 2–7 and the AI tools (Google Gemini, OpenAI ChatGPT, Anthropic Claude).
   - **Deterministic Verification (`verify_all_4_theorems.py` Check 5)**: Added `verify_theorem_5_cyclotomic()` and ran full verification (`EXIT 0` in `45.621s` $\to$ `papers/verified_metrics.json`): verified all **178** primitive connected leapers with $q < 30$ across **48** surjective homomorphisms mod $7$ and **2,352** surjective homomorphisms mod $49$ (**427,200** exact integer cyclotomic checks, zero vanishings).
