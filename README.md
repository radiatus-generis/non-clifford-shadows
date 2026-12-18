# Non-Clifford Classical Shadows: Partial-Result Study for PC-090162

> **Scope Notice**: This repository reports **verified partial results** for **PC-090162** (`OpenRSI-Foundation/physics-commons` [issue #2593](https://github.com/OpenRSI-Foundation/physics-commons/issues/2593); extending `#1833`, `#2067`, and `#2157`; building on Nie, Zhang, Wu, and Chen, [arXiv:2610.04621v2](https://arxiv.org/pdf/2610.04621v2)).
>
> **Open Status**: Global resolution of PC-090162 ($S_k(U) \le s_k$ for arbitrary $U \in U(2^k)$) for $k \ge 8$ and the two-sided diagonal–Hadamard–diagonal bound $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ (**Remark 4**) remain **analytically open**.

## Headline Verified Results

1. **Lemma 0 — Exact Local-Clifford Orbit of $U_{\mathrm{CZH}}$**:
   For every $k \ge 1$, $U_{\mathrm{CZH}} = D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$ lies in the symmetric single-qubit Clifford orbit of $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$:
   $$U_{\mathrm{CZH}} = e^{i\phi_k} L_k^{\otimes k} U_* R_k^{\otimes k},$$
   hence $S_k(U_{\mathrm{CZH}}) = S_k(U_*) = s_k$ for all $k \ge 1$.

2. **Theorem 1 — One-Sided Middle-Hadamard Bound & Sharp Small-$k$ Rigidity**:
   For every $k \ge 1$ and every diagonal phase unitary $D_{f_1} = \mathrm{diag}(f_1(t))$ ($|f_1(t)| = 1$),
   $$S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \le s_k,$$
   with complete small-$k$ rigidity profile:
   - $k \in \{1, 2\}$: identically constant ($S_k \equiv s_k$).
   - $k = 3$: strictly rigid (up to 1-qubit $Z$-phases and a global phase).
   - $k = 4$: bound holds ($S_4 \le 449 = s_4$) with tight charging price $1$, but non-rigid (e.g., dropping any single $\mathrm{CZ}_{ij}$ gate attains $s_4$).
   - $k \ge 5$: strictly rigid with charging price $0$ (odd $k \ge 5$) and $\le 1/2$ (even $k \ge 6$).

3. **Theorem 2 — Local Optimality Sharpened to $k \ge 5$**:
   At $U_*$ (and any $U$ in its local-Clifford orbit), the Riemannian Hessian of $S_k$ is strictly diagonal in the Pauli basis and reduces to a 52-monomial function of $(n_I, n_X, n_Y, n_Z)$. All $4^k - (6k+1)$ transverse Pauli directions satisfy $\lambda_K < 0$ strictly for every $k \ge 5$ (sharpening the $k \ge 7$ threshold of `arXiv:2610.04621v2` down to the exact $k = 5$ rigidity boundary). At $k = 4$, there are $18$ flat transverse modes ($\lambda_K = 0$); for even $k \ge 8$, $\lambda_{Y^{\otimes k}} = -8(3^k - 1)$ is the unique softest transverse mode. Certified via an algebraic bulk bound ($M \le k - 4$, $k \ge 11$) combined with exact integer/rational verification of all $146$ non-gauge boundary families ($k \ge 5$) and finite base $5 \le k \le 10$.

4. **Proposition 3 — Exact $R_y(\theta)$ Interpolation Polynomial**:
   For $U(\theta) = D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}$ and $u = \cos(2\theta) \in [-1, 1]$, $S_k(U(\theta)) = \frac{1}{4} P_k(u)$ is an exact degree-$k$ polynomial. For $k = 1$, $P_1(u) \equiv 12$ ($S_1 \equiv 3$). For every $k \ge 2$, $P_k'(u) < 0$ on $(-1, 1]$ (and on $[-1, 1]$ for $k \ge 3$), attaining its unique global maximum $s_k$ at $\theta = \pi/2$.

5. **Remark 4 — Two-Sided Bilinear Reduction ($D_{f_2} H^{\otimes k} D_{f_1}$)**:
   $S_k(D_{f_2} H^{\otimes k} D_{f_1})$ and its exact phase gradient evaluate in $O(k \cdot 4^k)$ time via $2^k$-batched Walsh–Hadamard transforms. Multi-start L-BFGS-B optimization (`results/uczh_neon_analysis.json`) finds **0 violations** of $S_k \le s_k$ up to $k = 8$ ($k \in \{4, 5, 6, 8\}$), while the analytic two-sided bound remains open.

## Repository Layout

- `notes/` — Proof drafts, problem statements, source issue snapshots (`#1833`, `#2067`, `#2157`), and submission draft (`notes/partial_theorem_draft.md`, `notes/submission_draft.md`).
- `src/` — Exact verification and numerical analysis scripts (`src/verify_partial_theorems.py`, `src/uczh_neon_analysis.py`, `src/eval_shadow.py`, C kernel `src/_shadow_kernel.c`).
- `results/` — Machine-readable verification and optimization outputs (`results/verify_partial_theorems.json`, `results/uczh_neon_analysis.json`, etc.).
- `SHA256SUMS` — SHA-256 manifest covering all verified repository files.

## Reproduction

Run from the repository root with single-threaded BLAS/OpenMP settings:

```bash
sha256sum -c SHA256SUMS
PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 src/verify_partial_theorems.py
```

`verify_partial_theorems.py` outputs `ALL_PASSED = True` with zero mismatches across all exact `Fraction`/integer checks and 50-digit `mpmath` bounds.

## License

- **Code** (`src/`): `Apache-2.0`
- **Text & Data** (`notes/`, `results/`, `README.md`): `CC BY 4.0`

## Contributor

`Demetrio Belenky | Independent researcher | | radiatus-generis | prover, verifier`

## Tools Used

`Gemini 4 via Antigravity CLI (agy) and Python (NumPy, SciPy, mpmath)`
