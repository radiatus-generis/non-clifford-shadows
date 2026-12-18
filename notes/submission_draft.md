# Partial-Result Submission Draft: PC-090162 (Extending #1833 / #2067 / #2157)

> **Scope Notice**: This note reports **verified partial results** for **PC-090162** (`OpenRSI-Foundation/physics-commons` issues `#1833`, `#2067`, `#2157`; building on Nie, Zhang, Wu, and Chen, [arXiv:2610.04621v2](https://arxiv.org/pdf/2610.04621v2)). It does **not** claim a global resolution of PC-090162 for arbitrary $U \in U(2^k)$ ($k \ge 8$).

### Field

Quantum information / randomized measurements, classical shadows, and non-Clifford middle unitaries

### Statement

Let $S_k(U) = \sum_{P \in \mathcal{F}_k} \sum_{Q \in \mathcal{P}_k} 3^{k - \mathrm{wt}(Q)} R_U(Q, P)^2$, where $R_U(Q, P) = 2^{-k}\operatorname{Tr}(QUPU^\dagger)$, $\mathcal{F}_k = \{X, Y, Z\}^{\otimes k}$, and $s_k$ is the Clifford benchmark attained by $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$. Define $D_f = \mathrm{diag}(f(t))_{t \in \{0,1\}^k}$, $f_{\mathrm{CZ}}(t) = (-1)^{\binom{|t|}{2}}$, $D_{\mathrm{CZ}} = D_{f_{\mathrm{CZ}}}$, and $U_{\mathrm{CZH}} := D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$.

*(Note: The L0–L3 ladder / `instances.json` / `cmp -s` baseline-vs-challenger fields are N/A here because PC-090162 is an open conjecture `#1833` and this note reports verified partial results rather than an L0–L3 benchmark instance.)*

**Open Question:**
Does $S_k(U) \le s_k$ hold for arbitrary $U \in U(2^k)$ for all $k \ge 8$—and in particular, does the two-sided diagonal-Hadamard-diagonal bound $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ (Remark 4) hold analytically for all $k \ge 8$? Note that the Clifford reference $U_*$ (equivalently $U_{\mathrm{CZH}}$) is strictly locally optimal modulo local unitaries for all $k \ge 5$, so local perturbations cannot produce a counterexample.

### Best known result

#### 1. Lemma 0 — Exact Local-Clifford Orbit of $U_{\mathrm{CZH}}$
For every $k \ge 1$, $U_{\mathrm{CZH}} = D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$ lies in the symmetric single-qubit Clifford orbit of $U_*$:
$$U_{\mathrm{CZH}} = e^{i\phi_k} L_k^{\otimes k} U_* R_k^{\otimes k}$$
for explicit single-qubit Cliffords $L_k, R_k$ ($L_k = S$, $R_k: (X,Y,Z)\mapsto(-Y,-Z,+X)$ for even $k$; $L_k = I$, $R_k: (X,Y,Z)\mapsto(\pm X, \mp Z, +Y)$ for odd $k$). Hence $S_k(U_{\mathrm{CZH}}) = S_k(U_*) = s_k$ for all $k \ge 1$.

#### 2. Theorem 1 — One-Sided Middle-Hadamard Bound & Sharp Small-$k$ Rigidity
For every $k \ge 1$ and every diagonal phase unitary $D_{f_1} = \mathrm{diag}(f_1(t))$ ($|f_1(t)| = 1$),
$$S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \le s_k,$$
with equality at $f_1 = f_{\mathrm{CZ}}$. Writing $f_1 = f_{\mathrm{CZ}} g$ and using the Walsh-Hadamard character-mean $H_f(a, u)$, the complete small-$k$ rigidity and charging profile is:
- **$k \in \{1, 2\}$ (identically constant / non-rigid)**: $S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \equiv s_k$ identically ($s_1 = 3$, $s_2 = 17$).
- **$k = 3$ (strictly rigid)**: Equality holds iff $D_{f_1}$ equals $D_{\mathrm{CZ}}$ up to 1-qubit $Z$-phases and a global phase (termwise non-positivity, charging price $0$).
- **$k = 4$ (bound holds, tight charging price $1$, non-rigid)**: $S_4 \le 449 = s_4$ holds with tight charging price $1$ (the residual budget factor vanishes at $|u| = 1$), and equality is also attained by non-product $g$ (e.g., dropping any single $\mathrm{CZ}_{ij}$ gate yields $S_4 = 449$).
- **All $k \ge 5$ (strictly rigid, charging price $\le 1/2$)**: Equality holds iff $f_1(t) = c_0\, f_{\mathrm{CZ}}(t) \prod_{j=1}^k a_j^{t_j}$ ($c_0, a_j \in U(1)$), with charging price $0$ for odd $k \ge 5$ and charging price $\le 1/2$ for all even $k \ge 6$.

#### 3. Theorem 2 — Exact Pauli Hessian & Local Optimality Sharpened to $k \ge 5$
At any $U$ in the local-Clifford orbit of $U_*$ (including $U_*$ and $U_{\mathrm{CZH}}$), the Riemannian Hessian $\left.\frac{d^2}{dt^2} S_k(e^{itH} U)\right|_{t=0} = \sum_{K \in \mathcal{P}_k} \lambda_K h_K^2$ is **strictly diagonal** in the Pauli basis, with $\lambda_K$ reducing at $U_*$ to a 52-monomial function of the count-tuple $(n_I, n_X, n_Y, n_Z)$:
- **Sharp $k \ge 5$ local optimality**: All $4^k - (6k+1)$ transverse Pauli directions satisfy $\lambda_K < 0$ strictly for every $k \ge 5$ (sharpening `#1833` / `arXiv:2610.04621v2`'s $k \ge 7$ analytic threshold down to the exact $k = 5$ rigidity boundary).
- **$k = 4$ sharpness**: Besides the $6k+1 = 25$ gauge zero modes, $k = 4$ has **exactly $18$ flat transverse modes** ($\lambda_K = 0$, count-types $(2,2,0,0), (2,0,0,2), (0,2,0,2)$) and $213$ strictly negative modes.
- **Unique softest mode for even $k \ge 8$**: $\lambda_{Y^{\otimes k}} = -8(3^k - 1)$ is the unique softest transverse mode for all even $k \ge 8$.
- **Hybrid proof/verification structure**: The bulk regime $M := \max(n_I, n_X, n_Y, n_Z) \le k - 4$, $k \ge 11$ is proved algebraically ($\lambda_K / 5^k \le -44/125 + \frac{5960}{81}(3/5)^{11} \approx -0.08505 < 0$); the $146$ non-gauge boundary families ($d = k - M \in \{0, 1, 2, 3\}$, $k \ge 5$) and the finite base $5 \le k \le 10$ ($M \le k - 4$) are certified in exact integer/rational arithmetic.

#### 4. Proposition 3 — Exact 1-Parameter Interpolation $U(\theta) = D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}$
Setting $u = \cos(2\theta) \in [-1, 1]$, $S_k(U(\theta)) = \frac{1}{4} P_k(u)$ is an exact degree-$k$ polynomial:
$$P_k(u) = \begin{cases}
2\cdot 5^k + 3^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - (1+4u)^k, & k \text{ even}, \\
2\cdot 5^k + 3^k - 4 + 2(2-u)^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - 2(1-2u)^k - (1+4u)^k, & k \text{ odd}.
\end{cases}$$
- For **$k = 1$**, $P_1(u) \equiv 12$, so $S_1(U(\theta)) \equiv 3 = s_1$ is identically constant.
- For **every $k \ge 2$**, $P_k'(u) < 0$ on $(-1, 1]$ (with $P_2'(-1) = 0$ at the endpoint $u = -1$, and $P_k'(u) < 0$ on all of $[-1, 1]$ for $k \ge 3$). Hence $S_k(U(\theta))$ attains its **unique global maximum $s_k$ at $\theta = \pi/2$** and minimum $3^k$ at $\theta \in \{0, \pi\}$.

#### 5. Remark 4 — Two-Sided Bilinear Reduction $D_{f_2} H^{\otimes k} D_{f_1}$ (Analytically Open)
- **Exact $O(k \cdot 4^k)$ evaluation & gradient**: $S_k(D_{f_2} H^{\otimes k} D_{f_1})$ and its exact phase gradient evaluate via $2^k$-batched Walsh-Hadamard transforms in $O(k \cdot 4^k)$ time (matching `eval_shadow` to $6.6 \times 10^{-15}$ relative error at $k = 8$).
- **Empirical screening**: Multi-start L-BFGS-B optimization over all $2 \cdot 2^k$ phases (`results/uczh_neon_analysis.json`) finds **0 violations** of $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ for $k \in \{4, 5, 6, 8\}$ (e.g., $16/18$ starts at $k = 8$ converge to $s_8 = 291329$).
- **Open analytic status & proof obstruction**: The joint two-sided bound $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ remains **open analytically**. Naive AM-GM ($S(f_1, f_2) \le \frac{1}{2}(S(f_1, f_1) + S(f_2, f_2))$) fails on $\sim 50\%$ of random phase pairs, and row-wise decoupling ignoring $H_{f_1}(a, u) = H_{f_1}(u, a)$ gives $5^k > s_k$ (a $\frac{4}{3}$ slack).

### Why it matters

Sharpening strict local optimality of $U_*$ from $k \ge 7$ down to the exact $k \ge 5$ rigidity boundary, resolving the one-sided $D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}$ slice globally, and isolating the exact $O(k \cdot 4^k)$ two-sided bilinear reduction and its decoupling obstruction narrow the search space for PC-090162 (`#1833`) and rule out local or one-sided diagonal-phase counterexamples.

### How an answer can be checked

All algebraic identities, boundary families, and finite-size regimes are independently verified in `src/verify_partial_theorems.py` (output in `results/verify_partial_theorems.json`):
- **Exact `Fraction` / integer arithmetic**:
  - $C_1(a, u)$ coefficient identity checked against full sums for $1 \le k \le 6$ ($0$ mismatches).
  - 52-monomial Hessian formula checked against stabilizer enumeration for $4 \le k \le 6$ ($0$ mismatches).
  - All $160$ symbolic boundary families ($14$ gauge zero modes + $146$ non-gauge families for $d \in \{0, 1, 2, 3\}$) certified for all $k \ge 5$ ($0$ failures).
  - Exhaustive Regime C check over all count-types for $4 \le k \le 10$ (confirming $18$ flat transverse modes at $k=4$ and strict local maximality for $5 \le k \le 10$).
  - Exact polynomial endpoints and strict monotonicity $P_k'(u) < 0$ certified for $2 \le k \le 30$.
- **50-digit `mpmath` arithmetic**:
  - Regime A ($M \le k - 4, k \ge 11$) convexity bound evaluated to 50 digits (`-830596/9765625 ≈ -0.0850530304 < 0`).

Run from a fresh copy of the pinned repository:

```bash
sha256sum -c SHA256SUMS
PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 src/verify_partial_theorems.py
```

Reports `ALL_PASSED = True` (`runtime=3.627s`, zero mismatches). Full proof draft: `notes/partial_theorem_draft.md`.

### Sources

1. X. Nie, T. Zhang, Y. Wu, and L. Chen, *Exact Clifford Optimality for Two-Sided Locally Randomized Classical Shadows*, [arXiv:2610.04621v2](https://arxiv.org/pdf/2610.04621v2) (2026), §§II–V, Eqs. (8), (27), (E1)–(E4), and Appendix E.4.
2. Y. Wu, C. Wang, J. Yao, H. Zhai, Y.-Z. You, and P. Zhang, *Contractive Unitary and Classical Shadow Tomography*, [arXiv:2412.01850v1](https://arxiv.org/pdf/2412.01850v1) (2024).
3. `OpenRSI-Foundation/physics-commons` issues `#1833`, `#2067`, and `#2157` (PC-090162 / PC-90162 problem specification and verification notes).

### Materials

https://github.com/<GITHUB_OWNER>/<REPO_NAME> (commit `<LATEST_PUSHED_COMMIT_SHA_MATCHING_ORIGIN_MAIN>`, verified by `SHA256SUMS`)

### Tools used

Gemini 4 via Antigravity CLI (agy) and Python (NumPy, SciPy, mpmath)

### AI trajectory

Not uploaded (`trajectory/redacted_trajectory.md` omitted from this partial-result repository).

### Contributors

Demetrio Belenky | Independent researcher | | radiatus-generis | prover, verifier

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
