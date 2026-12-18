# Mathematical & Numerical Analysis of $U_{\mathrm{CZH}} = D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$ and the Middle-Hadamard Family $D_{f_2} H^{\otimes k} D_{f_1}$ (PC-090162)

**Date**: 2026-12-18  
**Script & Data**: `src/uczh_neon_analysis.py`, `results/uczh_neon_analysis.json`

---

## 1. Issue Audit & Exact Orbit Identification ($U_{\mathrm{CZH}}$ vs. $U_*$)

- **Audit of `#1833`, `#2067`, `#2157`**:
  - `#1833` benchmarks $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$, states strict local optimality modulo left/right local unitaries for $k \ge 7$ (with sharp transverse quadratic loss), and proves global bounds for Cliffords + $\le 3$ Pauli rotations.
  - `#2067` (confirmed in `#2157`) solves two single-diagonal families: $C_\theta D_f = e^{i\theta X^{\otimes k}/2} D_f$ ($k \ge 5$) and $\Pi_L D_f$ (even $k \ge 6$), classifying maximizing diagonals as all-to-all CZ up to local phases. Neither `#1833` nor `#2067` explicitly writes the two-diagonal representation $D_{f_2} H^{\otimes k} D_{f_1}$ or $U_{\mathrm{CZH}} = D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$.
- **Exact local-Clifford equivalence (correcting earlier numerical overlap)**:
  - Our earlier 5-restart local-unitary overlap check (`0.500012` in `notes/ansatz2_notes.md`) was trapped in a local optimum. Exact algebraic search over the 24-element single-qubit Clifford group proves that **$U_{\mathrm{CZH}}$ IS strictly in the symmetric local-Clifford orbit of $U_*$ for every $k$**:
    $$U_{\mathrm{CZH}} = e^{i\phi_k}\, L_k^{\otimes k}\, U_*\, R_k^{\otimes k}, \qquad \frac{|\operatorname{Tr}(U_{\mathrm{CZH}}^\dagger L_k^{\otimes k} U_* R_k^{\otimes k})|}{2^k} = 1.000000000000 \quad (k = 3,4,5,6,7,8),$$
    with Pauli conjugation actions:
    - **Even $k$**: $L_k: (X,Y,Z)\mapsto(+Y,-X,+Z)$ ($S$ gate), $R_k: (X,Y,Z)\mapsto(-Y,-Z,+X)$.
    - **$k \equiv 1 \pmod 4$**: $L_k = I$, $R_k: (X,Y,Z)\mapsto(+X,-Z,+Y)$.
    - **$k \equiv 3 \pmod 4$**: $L_k = I$, $R_k: (X,Y,Z)\mapsto(-X,+Z,+Y)$.
  - **Consequence**: Because $S_k(U)$ is strictly invariant under $U \mapsto V_L U V_R$ ($V_L, V_R \in U(2)^{\otimes k}$), $U_{\mathrm{CZH}}$ is **not** a distinct Clifford maximizer orbit outside $V_L U_* V_R$: it inherits exact $S_k(U_{\mathrm{CZH}}) = s_k$, an identical Pauli-transfer weight distribution, and an identical Riemannian Hessian spectrum to $U_*$ (hence is automatically covered by `#1833`'s local-optimality analysis).
  - **Where genuine novelty lives**: The **non-Clifford two-diagonal family** $\{D_{f_2} H^{\otimes k} D_{f_1}\}$ ($2\cdot 2^k$ unrestricted phases) is genuinely **outside** `#2067`'s single-diagonal families $C_\theta D_f$ and $\Pi_L D_f$, because $R_k^{\otimes k}$ rotates computational-basis phases into $X$- or $Y$-basis diagonals on the right of $U_*$ while $D_{f_2}$ places an independent $2^k$-parameter $Z$-diagonal on the left.

---

## 2. Stabilizer Verification & Exact Riemannian Hessian Spectrum at $U_{\mathrm{CZH}}$

- **Exact stabilizer verification ($k = 4,5,6,7,8$)**: $S_k(U_{\mathrm{CZH}}) = S_k(U_*) = s_k$ (`449, 2403, 11537, 59139, 291329`) with identical per-weight Pauli-transfer counts. At $k = 6$:
  - Weight counts `{1: 12, 2: 30, 3: 160, 4: 120, 5: 192, 6: 215}` (sum $= 729 = 3^6$),
  - Per-weight contributions `{1: 2916, 2: 2430, 3: 4320, 4: 1080, 5: 576, 6: 215}` (sum $= 11537 = s_6$).
- **Exact analytic Riemannian Hessian**: Along $U(t) = e^{it\sum_{K \in \mathcal{P}_k} h_K K} U_{\mathrm{CZH}}$, all off-diagonal Pauli cross terms vanish identically by Clifford orthogonality, yielding a strictly diagonal Hessian in the Pauli basis:
  $$\left.\frac{d^2}{dt^2} S_k(e^{itH} U_{\mathrm{CZH}})\right|_{t=0} = \sum_{K \in \mathcal{P}_k} \lambda_K h_K^2, \qquad \lambda_K = 8 \sum_{\substack{P \in \mathcal{F}_k \\ \{K, Q_P\} = 0}} \Big(3^{k - \mathrm{wt}(K Q_P)} - 3^{k - \mathrm{wt}(Q_P)}\Big).$$
  Normalized by the Riemannian metric $\langle H, H\rangle = \operatorname{Tr}(H^2) = 2^k \sum_K h_K^2$, the Riemannian eigenvalues are $\mu_K = \lambda_K / 2^k$.

| $k$ | Total $\dim \mathfrak{u}(2^k)$ | Gauge Zero Modes ($6k+1$) | Transverse Neg / Zero / Pos | $\max_{\text{trans}} \lambda_K$ ($\mu_K$) | $\min_{\text{trans}} \lambda_K$ ($\mu_K$) | Verdict |
|---:|---:|---:|---|---:|---:|---|
| 4 | 256 | 25 | `213 / 18 / 0` | `0` (`0.0`) | `-1088` (`-68.0`) | Degenerate (18 flat modes) |
| 5 | 1024 | 31 | `993 / 0 / 0` | `-640` (`-20.0`) | `-5760` (`-180.0`) | **Strict local maximum** |
| 6 | 4096 | 37 | `4059 / 0 / 0` | `-3712` (`-58.0`, mult 30) | `-29504` (`-461.0`) | **Strict local maximum** |
| 7 | 16384 | 43 | `16341 / 0 / 0` | `-21184` (`-165.5`) | `-151872` (`-1186.5`) | **Strict local maximum** |

  Verified numerically at $k=6$ against 2nd-order central finite differences of `eval_shadow` (`K=(0,3),(0,5),(0,6)`: analytic `-6144` vs. FD `-6143.99`, error $O(\epsilon^2)$). Thus strict local optimality already holds at $k = 5, 6$ (sharpening `#1833`'s $k \ge 7$ analytic threshold down to the exact $k = 4 \to 5$ rigidity transition).

---

## 3. Exact Closed-Form Formula for $U(\theta) = D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}$

Because $D_{\mathrm{CZ}}$ is Clifford and $R_y(\theta)^{\otimes k}$ expands every Pauli into mutually orthogonal Pauli strings, **zero interference** occurs at the outer $D_{\mathrm{CZ}}$ layer. Writing $u = \cos(2\theta) = \cos^2\theta - \sin^2\theta \in [-1, 1]$:

- **Even $k$**:
  $$S_k\big(D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}\big) = \frac{2\cdot 5^k + 3^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - (1+4u)^k}{4}.$$
- **Odd $k$**:
  $$S_k\big(D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}\big) = \frac{2\cdot 5^k + 3^k - 4 + 2(2-u)^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - 2(1-2u)^k - (1+4u)^k}{4}.$$

Verified against `eval_shadow` across $k = 4,5,6,7,8$ to max relative error $\le 1.36 \times 10^{-14}$. Unlike `#2067`'s linear-in-$\cos^2\theta$ interpolation ($d_k \cos^2\theta + s_k \sin^2\theta$), this is a degree-$k$ polynomial in $\cos(2\theta)$ interpolating between $S_k(I) = 3^k$ at $\theta \in \{0, \pi\}$ ($u = 1$) and its unique maximum $s_k$ at $\theta = \pi/2$ ($u = -1$).

---

## 4. Analytical & Numerical Generalization to $D_{f_2} H^{\otimes k} D_{f_1}$

### Exact Zero-Interference Walsh-Hadamard Reduction
For arbitrary $f_1, f_2 : \{0,1\}^k \to U(1)$, let $h_{\ell, a}(t) = f_\ell(t)\overline{f_\ell(t\oplus a)}$, $p_\ell(a, r) = |\widehat{h}_{\ell, a}(r)|^2$, and $H_{f_\ell}(a, u) = \sum_r (-1)^{u\cdot r} p_\ell(a, r) \in [-1, 1]$. Because $H^{\otimes k}$ swaps $Z$- and $X$-labels while $D_{f_2}$ preserves $X$-labels, distinct frequency components do not interfere, giving the **exact factorized transfer law**:
$$R_{D_{f_2} H^{\otimes k} D_{f_1}}(Q, P)^2 = p_1(a, b \oplus x)\, p_2(x, a \oplus z)$$
for $P = i^{a\cdot b} X^a Z^b \in \mathcal{F}_k$, $Q = i^{x\cdot z} X^x Z^z \in \mathcal{P}_k$. Summing over $b, z$ reduces $S_k$ to an **$O(k\cdot 4^k)$ exact bilinear character-mean sum** (`0.058s` val / `0.115s` val+grad at $k=8$, verified to $6.6\times 10^{-15}$ rel. error vs. `eval_shadow`):
$$S_k(D_{f_2} H^{\otimes k} D_{f_1}) = \sum_{\substack{a \cap u = \emptyset \\ x \cap w = \emptyset}} 2^{|a| - |x| - |w|}(-1)^{|u| + u\cdot x + w\cdot a} H_{f_1}(a, u)\, H_{f_2}(x, w).$$

### Provability Assessment vs. `#2067`
1. **One-sided slice $D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}$ (fixed $f_2 = f_{\mathrm{CZ}}$, arbitrary $f_1$)**:
   - Linear in $H_{f_1}(a, u)$ with exact coefficients $C_1(a, u) = (-1)^{|u|} 2^{k-1-|u|}$ for nonempty $a, u$ with $a\cup u \subsetneq [k]$ and **$C_1(a, \bar{a}) = 0$** (verified to `0.000e+00` at $k=4,5$).
   - **Odd $k$ (clean 5-line termwise proof!)**: Grouping by $u \ne \emptyset$, even-$|u|$ sums satisfy $\sum_{\emptyset \ne a \subsetneq \bar{u}} H_{f_1}(a,u) \le 2^{k-|u|}-2$, and odd-$|u|$ sums rewrite as $2^{k-1-|u|}(1 + H_{f_1}(\bar{u},u) - 2^{k-|u|}\Pr_u[r|_{\bar{u}}=0]) \le 2^{k-|u|}$. Since $|\bar{u}|$ is even for odd $k$, $f_1 = f_{\mathrm{CZ}}$ saturates **every single term** with zero charging needed, proving $S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \le s_k$ for all odd $k \ge 1$.
   - **Even $k \ge 6$**: For odd $|u|$, $H_{f_{\mathrm{CZ}}}(\bar{u},u) = -1$, reproducing `#2067`'s exact complement-charging structure ($2^{-|u|}/(d-1) < 1/4$).
2. **Full two-sided family $D_{f_2} H^{\otimes k} D_{f_1}$ (both $f_1, f_2$ arbitrary)**:
   - **Numerical screening (exact analytic-gradient L-BFGS-B, `cz_perturb` + `asym_deg34` + `random`)**:
     - $k = 4$ (16 starts): `best = 449.000000`, `hit_sk = 13/16`, `above_sk = 0`.
     - $k = 5$ (16 starts): `best = 2403.000000`, `hit_sk = 11/16`, `above_sk = 0` (sub-optimal basin: `2291`).
     - $k = 6$ (16 starts): `best = 11537.000000`, `hit_sk = 13/16`, `above_sk = 0` (sub-optimal basins: `11113, 11009, 10481`).
     - $k = 8$ (18 starts, `55.65s`): `best = 291329.000000`, `hit_sk = 16/18`, **`above_sk = 0`** (sub-optimal basins: `279793, 279065` — explaining the `279064.80` plateau in the earlier general-evaluator run).
   - **Proof obstacle**: Unlike `#2067`'s linear functional in $H_f$, the two-sided objective is **bilinear** in $(H_{f_1}, H_{f_2})$ with an **indefinite** coupling kernel (naive AM-GM $S(f_1, f_2) \le \frac{1}{2}(S(f_1,f_1)+S(f_2,f_2))$ fails on ~50% of random pairs, and row-wise decoupling $\sum_a \max_y M_{f_{\mathrm{CZ}}}(a, y) = 5^k$ has $\frac{4}{3}$ slack). Thus $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ strongly appears **true** for all $k$ (zero counterexamples even at $k=8$), and the one-sided slices are directly provable as clean generalizations of `#2067`, while the joint two-sided bound will require a genuine bilinear charging or SDP argument over the $H_f$-polytope.
