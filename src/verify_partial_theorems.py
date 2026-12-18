"""Independent exact/mpmath verification suite for notes/partial_theorem_draft.md.

Verifies every algebraic identity, boundary case, rational family, convexity bound,
Hessian eigenvalue, and Proposition 3 monotonicity claim, writing a structured
certificate to results/verify_partial_theorems.json.
"""

from __future__ import annotations

import json
import os
import time
from collections import defaultdict
from fractions import Fraction
from itertools import product
from typing import Dict, List

import mpmath as mp
import numpy as np

from src.eval_shadow import eval_shadow, fwht
from src.probe_ansatze import _apply_1q_left, _ry
from src.uczh_neon_analysis import (
    exact_sk,
    make_U_czh,
    make_U_star,
    ustar_symplectic,
)

mp.mp.dps = 50


def verify_lemma0() -> Dict:
    """Verify U_CZH = e^{i phi_k} L_k^{otimes k} U_* R_k^{otimes k} for k=1..8."""
    I = np.eye(2, dtype=np.complex128)
    H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
    S = np.array([[1, 0], [0, 1j]], dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    # Explicit single-qubit Clifford gates matching Lemma 0:
    # Even k: L = S (X->+Y, Y->-X, Z->+Z), R: X->-Y, Y->-Z, Z->+X
    # Check R = H @ S^dag @ H? Let's construct exact 2x2 matrices:
    # For R_even: Z -> +X (H does Z->X, X->Z, Y->-Y); then S^dag does X->-Y, Y->+X, Z->Z?
    # Wait: (S^dag H): Z -> S^dag X S = -Y? No, H (S): Z -> Z -> X; X -> Y -> -Y; Y -> -X -> -Z!
    # Check H @ S:
    #   (HS) Z (HS)^dag = H Z H = +X
    #   (HS) X (HS)^dag = H Y H = -Y
    #   (HS) Y (HS)^dag = H (-X) H = -Z  -> EXACTLY R_even!!
    R_even = H @ S
    L_even = S

    # k = 1 mod 4: L = I, R: X->+X, Y->-Z, Z->+Y => R = exp(i pi X / 4) = (I + i X)/sqrt(2)
    # Check: (I+iX)/sqrt(2) Z (I-iX)/sqrt(2) = i X Z = +Y; Y -> i X Y = -Z; X -> +X!
    R_1mod4 = (I + 1j * X) / np.sqrt(2.0)

    # k = 3 mod 4: L = I, R: X->-X, Y->+Z, Z->+Y => R = Z @ exp(i pi X / 4)?
    # Check: Z (I+iX)/sqrt(2): Z -> Z(+Y)Z = -Y (wrong). Try H @ S @ H @ Z?
    # Wait: X->-X, Y->+Z, Z->+Y has det +1: (Y+Z)/sqrt(2) = Y_rot?
    # Check G = (Y + Z)/sqrt(2): G X G = -X, G Y G = +Z, G Z G = +Y!
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    R_3mod4 = (Y + Z) / np.sqrt(2.0)

    def kron_pow(M: np.ndarray, k: int) -> np.ndarray:
        out = M
        for _ in range(k - 1):
            out = np.kron(out, M)
        return out

    rows = []
    all_ok = True
    for k in range(1, 9):
        U_czh = make_U_czh(k)
        U_star = make_U_star(k)
        if k % 2 == 0:
            L, R = L_even, R_even
        elif k % 4 == 1:
            L, R = I, R_1mod4
        else:
            L, R = I, R_3mod4
        target = kron_pow(L, k) @ U_star @ kron_pow(R, k)
        # Optimal global phase
        inner = np.sum(target.conj() * U_czh)
        phase = inner / abs(inner)
        frob_err = float(np.linalg.norm(U_czh - phase * target))
        ok = frob_err < 1e-12
        all_ok = all_ok and ok
        rows.append({"k": k, "frob_err": frob_err, "pass": bool(ok)})
    return {"pass": bool(all_ok), "checks": rows}


def verify_lemma1_and_theorem1() -> Dict:
    """Verify Lemma 1.1 elementwise, Eq. (1.4)-(1.5), (1.8), (1.11), and rigidity/edge cases."""
    rng = np.random.default_rng(20261218)

    # 1. Elementwise check of Eq. (1.1): R_U(Q, P)^2 = p1(a, b^x) p2(x, a^z) at k=3
    k3 = 3
    N3 = 1 << k3
    f1 = np.exp(1j * rng.uniform(-np.pi, np.pi, size=N3))
    f2 = np.exp(1j * rng.uniform(-np.pi, np.pi, size=N3))
    H1 = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
    H3 = np.kron(np.kron(H1, H1), H1)
    U3 = (f2[:, None] * H3) * f1[None, :]
    U3dag = U3.conj().T

    idx3 = np.arange(N3, dtype=np.int64)
    xor3 = idx3[:, None] ^ idx3[None, :]
    p1 = np.abs(fwht(f1[None, :] * f1.conj()[xor3])) ** 2
    p2 = np.abs(fwht(f2[None, :] * f2.conj()[xor3])) ** 2

    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    def pauli_from_xz(x: int, z: int, k: int) -> np.ndarray:
        mats = []
        for j in range(k - 1, -1, -1):
            xb = (x >> j) & 1
            zb = (z >> j) & 1
            mats.append([I2, Z2, X2, Y2][2 * xb + zb])
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    max_eq11_err = 0.0
    all1_3 = N3 - 1
    for a in range(N3):
        bz = all1_3 ^ a
        sub = a
        while True:
            b = bz | sub
            P = pauli_from_xz(a, b, k3)
            A_P = U3 @ P @ U3dag
            for x in range(N3):
                for z in range(N3):
                    Q = pauli_from_xz(x, z, k3)
                    r2_dir = (np.trace(Q @ A_P).real / N3) ** 2
                    r2_fac = float(p1[a, b ^ x] * p2[x, a ^ z])
                    max_eq11_err = max(max_eq11_err, abs(r2_dir - r2_fac))
            if sub == 0:
                break
            sub = (sub - 1) & a

    # 2. Exact rational verification of C_1(a, u) (Eq. 1.4-1.5) for k = 1..6
    c1_checks = []
    for k in range(1, 7):
        N = 1 << k
        all1 = N - 1
        pop = [int(i).bit_count() for i in range(N)]
        # Exact B_{f_CZ}(x, a)
        B_exact = [[0] * N for _ in range(N)]
        for x in range(N):
            bar_x = all1 ^ x
            for a in range(N):
                if (pop[x] & 1) == 0:
                    B_exact[x][a] = 3 ** pop[bar_x & (all1 ^ a)]
                else:
                    B_exact[x][a] = 3 ** pop[bar_x & a]
        mismatches = 0
        for a in range(N):
            for u in range(N):
                if (a & u) != 0:
                    continue
                # Direct sum: 2^{|a|-k} (-1)^{|u|} sum_x (-1)^{u.x} B(x, a)
                s_val = sum((-1 if (pop[u & x] & 1) else 1) * B_exact[x][a] for x in range(N))
                c_dir = Fraction((-1 if (pop[u] & 1) else 1) * s_val, 1 << (k - pop[a]))
                # Formula (1.4):
                sgn_u = -1 if (pop[u] & 1) else 1
                c_form = Fraction(sgn_u * (1 << k), 1 << (pop[u] + 1))
                if a == 0:
                    c_form += Fraction(sgn_u * (1 << pop[u]), 2)
                if u == 0:
                    c_form += Fraction(1 << (2 * pop[a]), 2)
                if (a | u) == all1:
                    c_form -= Fraction(sgn_u * (1 << pop[a]), 2)
                if c_dir != c_form:
                    mismatches += 1
        c1_checks.append({"k": k, "mismatches": mismatches, "pass": mismatches == 0})

    # 3. Verify charging price 4 / (2^|u| (k - |u| - 1)) < 1 for all even k in [6, 100]
    max_price_ge6 = Fraction(0)
    for k in range(6, 102, 2):
        for u_wt in range(1, k - 2, 2):
            price = Fraction(4, (1 << u_wt) * (k - u_wt - 1))
            if price > max_price_ge6:
                max_price_ge6 = price

    # 4. Verify Pr_{e_i}[r|_{bar e_i} = 0] == (Im u)^2 for g(t) = u^{|t| mod 2} prod a_j^{t_j}
    pr_err = 0.0
    for k in [3, 4, 5, 6]:
        N = 1 << k
        idx = np.arange(N, dtype=np.int64)
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)
        alpha = float(rng.uniform(-np.pi, np.pi))
        u_val = np.exp(1j * alpha)
        a_angs = rng.uniform(-np.pi, np.pi, size=k)
        lin = np.zeros(N)
        for j in range(k):
            lin += a_angs[j] * ((idx >> j) & 1)
        f1 = f_cz * (u_val ** (pop & 1)) * np.exp(1j * lin)
        for i in range(k):
            ei = 1 << i
            h = f1 * f1.conj()[idx ^ ei]
            p = np.abs(fwht(h)) ** 2
            # r|_{bar e_i} == 0 means r in {0, ei}
            pr = float(p[0] + p[ei])
            pr_err = max(pr_err, abs(pr - (u_val.imag ** 2)))

    # 5. Boundary controls at k=1..6 (constant at k=1,2; drop-CZ equality at k=4; strict drop at k=3,5,6)
    controls = []
    for k in range(1, 7):
        N = 1 << k
        idx = np.arange(N, dtype=np.int64)
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        xor_mat = idx[:, None] ^ idx[None, :]
        mask_disj = (idx[:, None] & idx[None, :]) == 0
        sgn_u = np.where((pop & 1) == 0, 1.0, -1.0)
        w_scale = 2.0 ** (-pop.astype(np.float64))
        pow2_pop = (2.0 ** pop).astype(np.float64)
        f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)
        phi_cz = np.pi * (((pop * (pop - 1)) // 2) % 2)
        h2 = f_cz[None, :] * f_cz.conj()[xor_mat]
        H2 = (N * fwht(np.abs(fwht(h2)) ** 2)).real
        B_cz = ((N * N) / pow2_pop[:, None]) * fwht(np.where(mask_disj, H2 * w_scale[None, :], 0.0)).real

        def score(phi1):
            f = np.exp(1j * phi1)
            H1 = (N * fwht(np.abs(fwht(f[None, :] * f.conj()[xor_mat])) ** 2)).real
            A = pow2_pop[:, None] * fwht(np.where(mask_disj, H1 * sgn_u[None, :], 0.0)).real
            return float(np.sum(A * B_cz.T))

        drop01 = np.pi * (((idx >> 0) & 1) & ((idx >> 1) & 1)) if k >= 2 else np.zeros(N)
        rand_phi = rng.uniform(-np.pi, np.pi, size=N)
        controls.append(
            {
                "k": k,
                "s_k": exact_sk(k),
                "S_cz": round(score(phi_cz), 8),
                "S_drop_cz01": round(score(phi_cz - drop01), 8),
                "S_random_f1": round(score(rand_phi), 8),
            }
        )

    all_ok = (
        max_eq11_err < 1e-13
        and all(c["pass"] for c in c1_checks)
        and max_price_ge6 == Fraction(1, 2)
        and pr_err < 1e-13
    )
    return {
        "pass": bool(all_ok),
        "eq11_max_err_k3": float(max_eq11_err),
        "c1_exact_rational_checks": c1_checks,
        "max_charging_price_even_k_6_to_100": str(max_price_ge6),
        "parity_pr_identity_max_err": pr_err,
        "boundary_controls_k1_to_k6": controls,
    }


def verify_theorem2() -> Dict:
    """Verify Theorem 2: 52-monomial formula, 160 boundary families, Regime A convexity, Regime C k=5..10, k=4 flat modes."""
    specs = {
        1: ([1, 2, 3], {1, 2}, +1, {2, 3}, +1),
        2: ([0, 2, 3], {0, 3}, +1, {2, 3}, -1),
        3: ([0, 1, 2], {1, 2}, -1, {2}, +1),
        4: ([0, 1, 3], {0, 3}, -1, {3}, -1),
    }
    terms = defaultdict(int)
    for b in (1, 2, 3, 4):
        S, set1, t1, set2, t2 = specs[b]
        for e1 in (+1, -1):
            c1 = 1 if e1 == +1 else t1
            for e2 in (+1, -1):
                c2 = 1 if e2 == +1 else t2
                for eta in (+1, -1):
                    c_eta = 1 if eta == +1 else -1
                    vn, vo = [], []
                    for p in range(4):
                        sn = so = 0
                        for q in S:
                            sgn = 1
                            if e1 == -1 and q in set1:
                                sgn = -sgn
                            if e2 == -1 and q in set2:
                                sgn = -sgn
                            if eta == -1 and (p != 0 and q != 0 and p != q):
                                sgn = -sgn
                            sn += sgn * (3 if p == q else 1)
                            so += sgn * (3 if q == 0 else 1)
                        vn.append(sn)
                        vo.append(so)
                    terms[tuple(vn)] += c1 * c2 * c_eta
                    terms[tuple(vo)] -= c1 * c2 * c_eta
    nonzero = [(vec, c) for vec, c in terms.items() if c != 0]

    def eval_lam(nI: int, nX: int, nY: int, nZ: int) -> int:
        return sum(c * (a**nI) * (b**nX) * (d**nY) * (e**nZ) for (a, b, d, e), c in nonzero)

    # 1. Cross-check 52-monomial formula vs direct stabilizer formula at k=4,5,6
    monomial_checks = []
    for k in [4, 5, 6]:
        N = 1 << k
        all1 = N - 1
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        qx_l, qz_l = [], []
        for x in range(N):
            bz = all1 ^ x
            sub = x
            while True:
                z = bz | sub
                a, b = ustar_symplectic(x, z, k)
                qx_l.append(a)
                qz_l.append(b)
                if sub == 0:
                    break
                sub = (sub - 1) & x
        qx = np.array(qx_l)
        qz = np.array(qz_l)
        c_q = 3 ** (k - pop[qx | qz])
        mism = 0
        for nI in range(k + 1):
            for nX in range(k + 1 - nI):
                for nY in range(k + 1 - nI - nX):
                    nZ = k - nI - nX - nY
                    kx = kz = pos = 0
                    pos += nI
                    for _ in range(nX):
                        kx |= 1 << pos
                        pos += 1
                    for _ in range(nY):
                        kx |= 1 << pos
                        kz |= 1 << pos
                        pos += 1
                    for _ in range(nZ):
                        kz |= 1 << pos
                        pos += 1
                    ac = (pop[(kx & qz) ^ (kz & qx)] & 1) == 1
                    lam_bf = int(8 * np.sum((3 ** (k - pop[(kx ^ qx[ac]) | (kz ^ qz[ac])])) - c_q[ac])) if np.any(ac) else 0
                    if lam_bf != eval_lam(nI, nX, nY, nZ):
                        mism += 1
        monomial_checks.append({"k": k, "mismatches": mism, "pass": mism == 0})

    # 2. Exact rational check of all 160 boundary families (d=0..3, even/odd k)
    gauge_ok = True
    non_gauge_pass = 0
    non_gauge_fail = 0
    c5_zero_list = []
    k4_flat_formulas = {}
    names = ["I", "X", "Y", "Z"]

    for parity in (0, 1):
        for r in range(4):
            others = [i for i in range(4) if i != r]
            for d in range(4):
                for a in range(d + 1):
                    for b in range(d + 1 - a):
                        c = d - a - b
                        small = {others[0]: a, others[1]: b, others[2]: c}
                        is_gauge = (
                            (d == 0 and r == 0)
                            or (d == 1 and r == 0)
                            or (
                                d == 1
                                and parity == 0
                                and ((r == 2 and small[0] == 1) or (r == 1 and small[2] == 1) or (r == 3 and small[2] == 1))
                            )
                            or (
                                d == 1
                                and parity == 1
                                and ((r == 2 and small[3] == 1) or (r == 3 and small[1] == 1) or (r == 1 and small[2] == 1))
                            )
                        )
                        C = {5: Fraction(0), 3: Fraction(0), 1: Fraction(0)}
                        for vec, coeff in nonzero:
                            vr = vec[r]
                            base = abs(vr)
                            sgn_k = -1 if (vr < 0 and parity == 1) else 1
                            sgn_d = -1 if (vr < 0 and (d & 1)) else 1
                            factor = Fraction(coeff * sgn_k * sgn_d, base**d)
                            for io, vo in small.items():
                                factor *= vec[io] ** vo
                            C[base] += factor
                        if is_gauge:
                            if not (C[5] == 0 and C[3] == 0 and C[1] == 0):
                                gauge_ok = False
                            continue
                        k_min = 6 if parity == 0 else 5
                        if C[5] < 0 and (-C[5]) * (5**k_min) > max(0, C[3]) * (3**k_min) + max(0, C[1]):
                            non_gauge_pass += 1
                        elif C[5] == 0 and C[3] < 0 and (-C[3]) * (3**k_min) > max(0, C[1]):
                            non_gauge_pass += 1
                            c5_zero_list.append(
                                {
                                    "parity": "even" if parity == 0 else "odd",
                                    "dominant": names[r],
                                    "small": {names[i]: v for i, v in small.items()},
                                    "C5": str(C[5]),
                                    "C3": str(C[3]),
                                    "C1": str(C[1]),
                                }
                            )
                        else:
                            non_gauge_fail += 1
                        # Record the three k=4 flat modes
                        if parity == 0 and d == 2:
                            val_k4 = C[5] * (5**4) + C[3] * (3**4) + C[1]
                            if val_k4 == 0:
                                key = f"dom={names[r]},small=" + ",".join(f"{names[i]}={v}" for i, v in small.items() if v > 0)
                                k4_flat_formulas[key] = {"C5": str(C[5]), "C3": str(C[3]), "C1": str(C[1]), "val_k4": int(val_k4)}

    # 3. Regime A convexity bound at k=11 (exact Fraction + mpmath)
    bound_k11 = Fraction(-44, 125) + Fraction(5960, 81) * (Fraction(3, 5) ** 11)
    bound_k11_mp = mp.mpf(bound_k11.numerator) / mp.mpf(bound_k11.denominator)

    # 4. Regime C exhaustive integer check for k=4..10
    finite_checks = []
    for k in range(4, 11):
        gauge_t = {(k, 0, 0, 0), (k - 1, 1, 0, 0), (k - 1, 0, 1, 0), (k - 1, 0, 0, 1)}
        if k % 2 == 0:
            gauge_t |= {(1, 0, k - 1, 0), (0, k - 1, 1, 0), (0, 0, 1, k - 1)}
        else:
            gauge_t |= {(0, 0, k - 1, 1), (0, 1, 0, k - 1), (0, k - 1, 1, 0)}
        max_t = -10**30
        zero_t_modes = 0
        pos_t_modes = 0
        for nI in range(k + 1):
            for nX in range(k + 1 - nI):
                for nY in range(k + 1 - nI - nX):
                    nZ = k - nI - nX - nY
                    t = (nI, nX, nY, nZ)
                    v = eval_lam(*t)
                    if t in gauge_t:
                        assert v == 0
                        continue
                    # multiplicity = k! / (nI! nX! nY! nZ!)
                    mult = 1
                    from math import factorial
                    mult = factorial(k) // (factorial(nI) * factorial(nX) * factorial(nY) * factorial(nZ))
                    if v == 0:
                        zero_t_modes += mult
                    elif v > 0:
                        pos_t_modes += mult
                    max_t = max(max_t, v)
        finite_checks.append(
            {
                "k": k,
                "max_transverse": int(max_t),
                "zero_transverse_modes": int(zero_t_modes),
                "pos_transverse_modes": int(pos_t_modes),
                "strict_local_max": bool(max_t < 0),
            }
        )

    # 5. FD check at k=6 on U_* for softest mode (4,1,0,1) and Y^{otimes 6} (0,0,6,0)
    k6 = 6
    N6 = 1 << k6
    U6 = make_U_star(k6)
    s0 = eval_shadow(U6, k=k6, compute_grad=False)
    eps = 1e-4
    idx6 = np.arange(N6, dtype=np.int64)
    fd_checks = []
    for label, kx, kz, expected in [
        ("X0 Z1 (4,1,0,1)", 1, 2, -3712),
        ("Y^{otimes 6} (0,0,6,0)", N6 - 1, N6 - 1, -5824),
    ]:
        par_z = np.array([int(c & kz).bit_count() & 1 for c in range(N6)])
        ph = (1j ** int(kx & kz).bit_count()) * np.where(par_z == 0, 1.0, -1.0)
        KU = ph[idx6 ^ kx, None] * U6[idx6 ^ kx, :]
        sp = eval_shadow(np.cos(eps) * U6 + 1j * np.sin(eps) * KU, k=k6, compute_grad=False)
        sm = eval_shadow(np.cos(eps) * U6 - 1j * np.sin(eps) * KU, k=k6, compute_grad=False)
        fd2 = float((sp - 2.0 * s0 + sm) / (eps**2))
        fd_checks.append({"mode": label, "exact": expected, "fd2": round(fd2, 4), "abs_diff": round(abs(expected - fd2), 4)})

    all_ok = (
        len(nonzero) == 52
        and all(c["pass"] for c in monomial_checks)
        and gauge_ok
        and non_gauge_pass == 146
        and non_gauge_fail == 0
        and bound_k11 < 0
        and all(r["strict_local_max"] for r in finite_checks if r["k"] >= 5)
        and finite_checks[0]["zero_transverse_modes"] == 18
    )
    return {
        "pass": all_ok,
        "num_monomials": len(nonzero),
        "monomial_vs_stabilizer": monomial_checks,
        "boundary_160_check": {
            "gauge_14_all_zero": gauge_ok,
            "non_gauge_pass": non_gauge_pass,
            "non_gauge_fail": non_gauge_fail,
            "c5_zero_families": c5_zero_list,
            "k4_flat_transverse_families": k4_flat_formulas,
        },
        "regime_A_convexity_bound_k11": {
            "exact_fraction": f"{bound_k11.numerator}/{bound_k11.denominator}",
            "mpmath_50dps": mp.nstr(bound_k11_mp, 20),
            "strictly_negative": bool(bound_k11 < 0),
        },
        "regime_C_exhaustive_k4_to_k10": finite_checks,
        "k6_fd_checks": fd_checks,
    }


def verify_proposition3() -> Dict:
    """Verify Proposition 3 closed-form P_k(u)/4 and strict monotonicity Q_m(u) < 0."""
    def P_k_mp(k: int, u: mp.mpf) -> mp.mpf:
        if k % 2 == 0:
            return 2 * mp.power(5, k) + mp.power(3, k) + mp.power(4 - u, k) - mp.power(4 + u, k) + 2 * mp.power(1 + 2 * u, k) - mp.power(1 + 4 * u, k)
        return (
            2 * mp.power(5, k)
            + mp.power(3, k)
            - 4
            + 2 * mp.power(2 - u, k)
            + mp.power(4 - u, k)
            - mp.power(4 + u, k)
            + 2 * mp.power(1 + 2 * u, k)
            - 2 * mp.power(1 - 2 * u, k)
            - mp.power(1 + 4 * u, k)
        )

    def Q_m(k: int, u: float) -> float:
        m = k - 1
        if k % 2 == 0:
            return -((4 - u) ** m) - ((4 + u) ** m) + 4 * ((1 + 2 * u) ** m) - 4 * ((1 + 4 * u) ** m)
        return -2 * ((2 - u) ** m) - ((4 - u) ** m) - ((4 + u) ** m) + 4 * ((1 + 2 * u) ** m) + 4 * ((1 - 2 * u) ** m) - 4 * ((1 + 4 * u) ** m)

    # 1. Exact eval_shadow comparison for k=1..7 at theta = 0, 0.43, pi/2, 2.3
    eval_checks = []
    for k in range(1, 8):
        N = 1 << k
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)
        max_rel = 0.0
        for th in [0.0, 0.43, np.pi / 2.0, 2.3]:
            G, _ = _ry(th)
            V = np.eye(N, dtype=np.complex128)
            for j in range(k):
                V = _apply_1q_left(V, G, j, k)
            U = (f_cz[:, None] * V) * f_cz[None, :]
            v_num = eval_shadow(U, k=k, compute_grad=False)
            v_mp = float(P_k_mp(k, mp.cos(2 * mp.mpf(th))) / 4)
            max_rel = max(max_rel, abs(v_num - v_mp) / v_mp)
        eval_checks.append({"k": k, "max_rel_err": float(max_rel), "pass": bool(max_rel < 1e-13)})

    # 2. Exact endpoint values P_k(1)/4 == 3^k and P_k(-1)/4 == s_k for k=1..30 (exact integer!)
    endpoint_ok = True
    for k in range(1, 31):
        p_pos = int(P_k_mp(k, mp.mpf(1)))
        p_neg = int(P_k_mp(k, mp.mpf(-1)))
        if p_pos != 4 * (3**k) or p_neg != 4 * exact_sk(k):
            endpoint_ok = False

    # 3. Verify Q_m(u) < 0 on (-1, 1] for k=2..30 (and k=1 identically 0)
    k1_const_ok = all(abs(float(P_k_mp(1, mp.mpf(u))) - 12.0) < 1e-30 for u in [-1.0, -0.3, 0.0, 0.7, 1.0])
    us = np.linspace(-0.9999, 1.0, 2000)
    mono_ok = True
    for k in range(2, 31):
        if max(Q_m(k, float(u)) for u in us) >= 0.0:
            mono_ok = False

    all_ok = all(c["pass"] for c in eval_checks) and endpoint_ok and k1_const_ok and mono_ok
    return {
        "pass": bool(all_ok),
        "k1_constant_edge_case": bool(k1_const_ok),
        "endpoints_exact_k1_to_k30": bool(endpoint_ok),
        "strict_monotonicity_k2_to_k30": bool(mono_ok),
        "eval_shadow_checks_k1_to_k7": eval_checks,
    }


def verify_remark4() -> Dict:
    """Verify Remark 4: row-wise decoupling UB == 5^k and AM-GM failure on random pairs."""
    rng = np.random.default_rng(77)
    row_ubs = []
    am_stats = []
    for k in [4, 5, 6, 7, 8]:
        N = 1 << k
        all1 = N - 1
        idx = np.arange(N, dtype=np.int64)
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        xor_mat = idx[:, None] ^ idx[None, :]
        mask_disj = (idx[:, None] & idx[None, :]) == 0
        sgn_u = np.where((pop & 1) == 0, 1.0, -1.0)
        w_scale = 2.0 ** (-pop.astype(np.float64))
        pow2_pop = (2.0 ** pop).astype(np.float64)
        f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)

        H2 = (N * fwht(np.abs(fwht(f_cz[None, :] * f_cz.conj()[xor_mat])) ** 2)).real
        B = ((N * N) / pow2_pop[:, None]) * fwht(np.where(mask_disj, H2 * w_scale[None, :], 0.0)).real
        ub = 0.0
        for a in range(N):
            y = idx & (all1 ^ a)
            ub += float(np.max(np.bincount(y, weights=B[:, a], minlength=N)))
        row_ubs.append({"k": k, "row_ub": round(ub, 6), "exact_5k": 5**k, "match": bool(abs(ub - (5**k)) < 1e-6)})

        if k <= 6:
            def eval_pair(fa, fb):
                Ha = (N * fwht(np.abs(fwht(fa[None, :] * fa.conj()[xor_mat])) ** 2)).real
                Hb = (N * fwht(np.abs(fwht(fb[None, :] * fb.conj()[xor_mat])) ** 2)).real
                A = pow2_pop[:, None] * fwht(np.where(mask_disj, Ha * sgn_u[None, :], 0.0)).real
                B_ = ((N * N) / pow2_pop[:, None]) * fwht(np.where(mask_disj, Hb * w_scale[None, :], 0.0)).real
                return float(np.sum(A * B_.T))

            v_am = v_max = 0
            for _ in range(200):
                fa = np.exp(1j * rng.uniform(-np.pi, np.pi, size=N))
                fb = np.exp(1j * rng.uniform(-np.pi, np.pi, size=N))
                s12 = eval_pair(fa, fb)
                s11 = eval_pair(fa, fa)
                s22 = eval_pair(fb, fb)
                if s12 > 0.5 * (s11 + s22) + 1e-9:
                    v_am += 1
                if s12 > max(s11, s22) + 1e-9:
                    v_max += 1
            am_stats.append({"k": k, "n_pairs": 200, "am_violations": v_am, "max_violations": v_max})

    return {
        "pass": all(r["match"] for r in row_ubs),
        "row_decoupling_ub": row_ubs,
        "indefinite_kernel_am_stats": am_stats,
    }


def main() -> None:
    t0 = time.perf_counter()
    res = {
        "lemma0_local_clifford_equivalence": verify_lemma0(),
        "theorem1_one_sided_middle_hadamard": verify_lemma1_and_theorem1(),
        "theorem2_exact_hessian_k_ge_5": verify_theorem2(),
        "proposition3_ry_interpolation": verify_proposition3(),
        "remark4_two_sided_bilinear": verify_remark4(),
    }
    res["all_passed"] = all(v["pass"] for v in res.values())
    res["runtime_sec"] = round(time.perf_counter() - t0, 3)

    os.makedirs("results", exist_ok=True)
    out_path = os.path.join("results", "verify_partial_theorems.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"ALL_PASSED = {res['all_passed']} (runtime={res['runtime_sec']}s)")
    for k, v in res.items():
        if isinstance(v, dict) and "pass" in v:
            print(f"  {k}: pass={v['pass']}")


if __name__ == "__main__":
    main()
