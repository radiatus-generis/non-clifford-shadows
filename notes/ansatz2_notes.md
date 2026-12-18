# Ansatz 2 Structural Analysis & $k=6/k=8$ Convergence Notes (PC-090162)

**Date**: 2026-12-17  
**Data**: `results/ansatz2_structure.json`, `results/screen_converged.json`

## 1. $k = 6$ Ansatz 2 Maximizer ($S_6 = 11537.0000$)
- **Local unitaries $U_j = R_z(a_j) R_y(b_j) R_z(c_j)$**: Every site settles at $b_j = \pm \pi/2$ (`±0.50000π`), i.e. Hadamard-equivalent 1-qubit rotations modulo $Z$-phases absorbed into $D_{f_1}, D_{f_2}$.
- **Phase polynomials (ANF mod $2\pi$)**:
  - $f_1$: degree-1 terms $\approx 0$ ($\pm 0.006\pi$); **all 15 degree-2 pairwise terms are $-\pi$** (`-0.99998π`, exact all-to-all CZ), with 10 small residual degree 3–5 terms.
  - $f_2$: degree-1 terms $\approx \pi/2$ (`0.500π`); **all 15 degree-2 pairwise terms are $\pm \pi$** (`±1.00000π`, exact all-to-all CZ), with 20 residual degree 3–6 terms.
- **Exact Clifford identification**: Direct evaluation of the ideal Clifford unitary $D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$ (which lies inside Ansatz 2) yields:
  - $S_6(D_{\mathrm{CZ}} H^{\otimes 6} D_{\mathrm{CZ}}) = 11537.0000000000$ ($= s_6$),
  - $S_8(D_{\mathrm{CZ}} H^{\otimes 8} D_{\mathrm{CZ}}) = 291328.9999999999$ ($= s_8$).
- **Equivalence to $U_*$**:
  - Bipartite $(3+3)$ operator Schmidt spectrum of the `11537` solution has 4 dominant singular values `[4.000010, 4.000004, 3.999996, 3.999990]` matching $U_*$'s `[4, 4, 4, 4]` (with a $\le 3 \times 10^{-5}$ non-Clifford optimization tail, which also explains the spread in `nonzero_R2_histogram` near 1.0 vs. $U_*$'s exact `1.000000: 729`).
  - Maximum local-unitary overlap $\max_{V_L, V_R \in U(2)^{\otimes 6}} |\operatorname{Tr}(U^\dagger V_L U_* V_R)| / 2^6 = 0.500012$, showing $D_{\mathrm{CZ}} H^{\otimes 6} D_{\mathrm{CZ}}$ is a distinct Clifford maximizer not in the $V_L U_* V_R$ local-unitary orbit.

## 2. $k = 6$ Sub-Optimal Basin ($S_6 = 11009.0000$)
- Also has $b_j = \pm \pi/2$ on all 6 qubits.
- Incomplete quadratic CZ graph: $f_1$ has only 5/15 pairwise $\pm \pi$ terms (a star graph on qubit 3), and $f_2$ has 14/15 pairwise $\pm \pi$ terms (missing edge `(0, 2)`), trapping it at $11009 = s_6 - 528$.

## 3. $k = 6$ Unrestricted $U(64)$ Cayley-Retraction L-BFGS Diagnostic
- 3 Haar-random $U(64)$ seeds (`start_Sk` $\approx 8165$–$8179$) converged/plateaued at `9624.88`, `9619.90`, and `9617.53` (`-1912` to `-1919` below $s_6 = 11537$), finding no non-Ansatz-2 maximizer basins above $s_6$.

## 4. $k = 8$ Ansatz 2 Convergence Status
- In `results/screen_converged.json` (`nfev=66`), Ansatz 2 reached `291324.1072` (`-4.89` below $s_8 = 291329$).
- In the extended `maxfun=105` run (`results/ansatz2_structure.json`, `dt=913.83s`), a slightly different perturbation around the `k=6` motif climbed from `198416.75` to `279064.80` (`-12264.20` below $s_8$, `nfev=106`, `nit=92`, `conv=False`).
- Together with the exact check $S_8(D_{\mathrm{CZ}} H^{\otimes 8} D_{\mathrm{CZ}}) = 291329.0000$, this confirms Ansatz 2's global maximum is the Clifford $D_{\mathrm{CZ}} H^{\otimes 8} D_{\mathrm{CZ}}$ at $s_8 = 291329$, with no evidence of any non-Clifford excess above $s_8$.
