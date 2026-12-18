"""Deep mathematical & numerical analysis of U_CZH = D_CZ H^{otimes k} D_CZ
and the middle-Hadamard family D_{f2} H^{otimes k} D_{f1} for PC-090162.

Saves all structured outputs to results/uczh_neon_analysis.json.
"""

from __future__ import annotations

import json
import os
import time
from collections import Counter
from typing import Dict, List, Tuple

import numpy as np

from src.eval_shadow import eval_shadow, fwht, optimize_lbfgsb
from src.probe_ansatze import _apply_1q_left, _ry


def exact_sk(k: int) -> int:
    return (3 * (5**k) + (3**k) - 6) // 4 if k % 2 == 1 else (3 * (5**k) - (3**k) + 2) // 4


def exact_dk(k: int) -> int:
    return ((5**k) + (3**k)) // 2 - (k % 2)


def make_U_star(k: int) -> np.ndarray:
    N = 1 << k
    idx = np.arange(N, dtype=np.int64)
    pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
    diag_z = np.exp(1j * (np.pi / 4.0) * np.where(pop % 2 == 0, 1.0, -1.0))
    U = np.zeros((N, N), dtype=np.complex128)
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    U[idx, idx] = inv_sqrt2 * diag_z
    U[idx ^ (N - 1), idx] = 1j * inv_sqrt2 * diag_z
    return U


def make_U_czh(k: int) -> np.ndarray:
    N = 1 << k
    pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
    f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)
    H1 = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
    Hk = H1
    for _ in range(k - 1):
        Hk = np.kron(Hk, H1)
    return (f_cz[:, None] * Hk) * f_cz[None, :]


def uczh_symplectic(x: int, z: int, k: int) -> Tuple[int, int]:
    all1 = (1 << k) - 1
    par_x = x.bit_count() & 1
    z1 = z ^ ((all1 if par_x else 0) ^ x)
    x2, z2 = z1, x
    par_x2 = x2.bit_count() & 1
    z3 = z2 ^ ((all1 if par_x2 else 0) ^ x2)
    return x2, z3


def ustar_symplectic(x: int, z: int, k: int) -> Tuple[int, int]:
    all1 = (1 << k) - 1
    z1 = (z ^ all1) if (x.bit_count() & 1) else z
    x2 = (x ^ all1) if (z1.bit_count() & 1) else x
    return x2, z1


def check_local_clifford_equivalence() -> List[Dict]:
    I = np.eye(2, dtype=np.complex128)
    H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
    S = np.array([[1, 0], [0, 1j]], dtype=np.complex128)
    X = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z = np.array([[1, 0], [0, -1]], dtype=np.complex128)

    cliff1 = [I]
    for _ in range(10):
        new = list(cliff1)
        for g in cliff1:
            for gen in (H, S):
                cand = gen @ g
                if not any(abs(np.trace(cand.conj().T @ x)) > 1.9999 for x in new):
                    new.append(cand)
        cliff1 = new

    def kron_pow(M, k):
        out = M
        for _ in range(k - 1):
            out = np.kron(out, M)
        return out

    def pauli_act(G):
        res = {}
        for name, P in [("X", X), ("Y", Y), ("Z", Z)]:
            Q = G @ P @ G.conj().T
            for n2, P2 in [("X", X), ("Y", Y), ("Z", Z)]:
                c = np.trace(P2 @ Q) / 2.0
                if abs(c) > 0.5:
                    res[name] = ("+" if c.real > 0 else "-") + n2
        return res

    rows = []
    for k in [3, 4, 5, 6, 7, 8]:
        U_czh = make_U_czh(k)
        U_star = make_U_star(k)
        N = 1 << k
        found = None
        for iL, L in enumerate(cliff1):
            Lk = kron_pow(L, k)
            M = Lk @ U_star
            for iR, R in enumerate(cliff1):
                Rk = kron_pow(R, k)
                ov = abs(np.sum(U_czh.conj() * (M @ Rk))) / N
                if ov > 1.0 - 1e-10:
                    found = (L, R, float(ov))
                    break
            if found:
                break
        assert found is not None, f"Equivalence failed at k={k}"
        L, R, ov = found
        rows.append(
            {
                "k": k,
                "overlap": round(ov, 12),
                "L_action": pauli_act(L),
                "R_action": pauli_act(R),
            }
        )
    return rows


def exact_stabilizer_and_weights() -> Dict:
    out = {}
    for k in [4, 5, 6, 7, 8]:
        N = 1 << k
        all1 = N - 1
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        qx_c, qz_c, qx_u, qz_u = [], [], [], []
        for x in range(N):
            base_z = all1 ^ x
            sub = x
            while True:
                z = base_z | sub
                a, b = uczh_symplectic(x, z, k)
                qx_c.append(a)
                qz_c.append(b)
                c, d = ustar_symplectic(x, z, k)
                qx_u.append(c)
                qz_u.append(d)
                if sub == 0:
                    break
                sub = (sub - 1) & x
        wt_c = pop[np.array(qx_c) | np.array(qz_c)]
        wt_u = pop[np.array(qx_u) | np.array(qz_u)]
        s_c = int(np.sum(3 ** (k - wt_c)))
        s_u = int(np.sum(3 ** (k - wt_u)))
        dist_c = {int(w): int(cnt) for w, cnt in sorted(Counter(wt_c.tolist()).items())}
        dist_u = {int(w): int(cnt) for w, cnt in sorted(Counter(wt_u.tolist()).items())}
        out[str(k)] = {
            "exact_sk": exact_sk(k),
            "S_k_U_CZH": s_c,
            "S_k_U_star": s_u,
            "exact_match": bool(s_c == s_u == exact_sk(k)),
            "identical_weight_distribution": bool(dist_c == dist_u),
            "per_weight_counts": dist_c,
            "per_weight_contributions": {w: cnt * (3 ** (k - w)) for w, cnt in dist_c.items()},
        }
    return out


def hessian_analysis() -> Dict:
    out = {}
    for k in [4, 5, 6, 7]:
        N = 1 << k
        all1 = N - 1
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        qx_list, qz_list = [], []
        for x in range(N):
            base_z = all1 ^ x
            sub = x
            while True:
                z = base_z | sub
                a, b = uczh_symplectic(x, z, k)
                qx_list.append(a)
                qz_list.append(b)
                if sub == 0:
                    break
                sub = (sub - 1) & x
        qx = np.array(qx_list, dtype=np.int64)
        qz = np.array(qz_list, dtype=np.int64)
        c_q = (3 ** (k - pop[qx | qz])).astype(np.int64)

        gauge = {(0, 0)}
        for j in range(k):
            bit = 1 << j
            for px, pz in [(bit, 0), (0, bit), (bit, bit)]:
                gauge.add((px, pz))
                gauge.add(uczh_symplectic(px, pz, k))

        g_eigs, t_eigs, samples = [], [], []
        for kx in range(N):
            for kz in range(N):
                ac = (pop[(kx & qz) ^ (kz & qx)] & 1) == 1
                if not np.any(ac):
                    lam = 0
                else:
                    nx = kx ^ qx[ac]
                    nz = kz ^ qz[ac]
                    lam = int(8 * np.sum((3 ** (k - pop[nx | nz])) - c_q[ac]))
                if (kx, kz) in gauge:
                    g_eigs.append(lam)
                else:
                    t_eigs.append(lam)
                    if k == 6 and len(samples) < 3 and lam != 0:
                        samples.append((kx, kz, lam))

        entry = {
            "total_dim": len(g_eigs) + len(t_eigs),
            "gauge_dim": len(g_eigs),
            "gauge_all_zero": bool(all(v == 0 for v in g_eigs)),
            "transverse_dim": len(t_eigs),
            "transverse_neg": int(sum(1 for v in t_eigs if v < 0)),
            "transverse_zero": int(sum(1 for v in t_eigs if v == 0)),
            "transverse_pos": int(sum(1 for v in t_eigs if v > 0)),
            "max_transverse_pauli_basis": int(max(t_eigs)),
            "min_transverse_pauli_basis": int(min(t_eigs)),
            "max_transverse_riemannian_TrH2": float(max(t_eigs) / N),
            "min_transverse_riemannian_TrH2": float(min(t_eigs) / N),
            "strict_local_max": bool(max(t_eigs) < 0),
        }
        if k == 6:
            entry["top10_distinct_transverse_pauli_basis"] = [
                {"eig": int(val), "riemannian_TrH2": float(val / N), "mult": int(cnt)}
                for val, cnt in sorted(Counter(t_eigs).items(), reverse=True)[:10]
            ]
            # FD check on eval_shadow
            U = make_U_czh(k)
            s0 = eval_shadow(U, k=k, compute_grad=False)
            eps = 1e-4
            idx = np.arange(N, dtype=np.int64)
            fd_checks = []
            for kx, kz, lam in samples:
                par_z = np.array([int(c & kz).bit_count() & 1 for c in range(N)])
                ph = (1j ** int(kx & kz).bit_count()) * np.where(par_z == 0, 1.0, -1.0)
                KU = ph[idx ^ kx, None] * U[idx ^ kx, :]
                sp = eval_shadow(np.cos(eps) * U + 1j * np.sin(eps) * KU, k=k, compute_grad=False)
                sm = eval_shadow(np.cos(eps) * U - 1j * np.sin(eps) * KU, k=k, compute_grad=False)
                fd2 = float((sp - 2.0 * s0 + sm) / (eps**2))
                fd_checks.append(
                    {"kx": kx, "kz": kz, "analytic": lam, "fd2": round(fd2, 6), "abs_diff": round(abs(lam - fd2), 6)}
                )
            entry["fd_verification_k6"] = fd_checks
        out[str(k)] = entry
    return out


def S_ry_closed_form(k: int, theta: float) -> float:
    u = float(np.cos(2.0 * theta))
    if k % 2 == 0:
        return (2 * (5**k) + (3**k) + (4 - u) ** k - (4 + u) ** k + 2 * ((1 + 2 * u) ** k) - (1 + 4 * u) ** k) / 4.0
    return (
        2 * (5**k)
        + (3**k)
        - 4
        + 2 * ((2 - u) ** k)
        + (4 - u) ** k
        - (4 + u) ** k
        + 2 * ((1 + 2 * u) ** k)
        - 2 * ((1 - 2 * u) ** k)
        - (1 + 4 * u) ** k
    ) / 4.0


def verify_ry_interpolation() -> Dict:
    out = {}
    for k in [4, 5, 6, 7, 8]:
        N = 1 << k
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        f_cz = np.where(((pop * (pop - 1)) // 2) % 2 == 0, 1.0, -1.0).astype(np.complex128)
        thetas = [0.0, 0.37, np.pi / 4.0, np.pi / 2.0, 2.1, np.pi] if k <= 7 else [0.0, 0.73, np.pi / 2.0]
        checks = []
        max_rel = 0.0
        for th in thetas:
            G, _ = _ry(th)
            V = np.eye(N, dtype=np.complex128)
            for j in range(k):
                V = _apply_1q_left(V, G, j, k)
            U = (f_cz[:, None] * V) * f_cz[None, :]
            v_num = eval_shadow(U, k=k, compute_grad=False)
            v_ana = S_ry_closed_form(k, th)
            rel = abs(v_num - v_ana) / v_ana
            max_rel = max(max_rel, rel)
            checks.append({"theta": round(th, 6), "numeric": round(v_num, 8), "formula": round(v_ana, 8), "rel_err": rel})
        # Dense grid max on [0, pi]
        grid = np.linspace(0.0, np.pi, 10001)
        gvals = [S_ry_closed_form(k, float(t)) for t in grid]
        out[str(k)] = {
            "max_rel_err_vs_eval_shadow": max_rel,
            "grid_max": round(float(max(gvals)), 6),
            "exact_sk": exact_sk(k),
            "samples": checks,
        }
    return out


def make_df2_H_df1_evaluator(k: int):
    N = 1 << k
    idx = np.arange(N, dtype=np.int64)
    pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
    xor_mat = idx[:, None] ^ idx[None, :]
    mask_disjoint = (idx[:, None] & idx[None, :]) == 0
    sgn_u = np.where((pop & 1) == 0, 1.0, -1.0)
    w_scale = 2.0 ** (-pop.astype(np.float64))
    pow2_pop = (2.0 ** pop).astype(np.float64)
    inv_pow2_N2 = (N * N) / pow2_pop[:, None]

    def fn(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        phi1 = theta[:N]
        phi2 = theta[N:]
        f1 = np.exp(1j * phi1)
        f2 = np.exp(1j * phi2)
        h1 = f1[None, :] * f1.conj()[xor_mat]
        h2 = f2[None, :] * f2.conj()[xor_mat]
        gh1 = fwht(h1)
        gh2 = fwht(h2)
        p1 = gh1.real**2 + gh1.imag**2
        p2 = gh2.real**2 + gh2.imag**2
        H1 = (N * fwht(p1)).real
        H2 = (N * fwht(p2)).real
        A = pow2_pop[:, None] * fwht(np.where(mask_disjoint, H1 * sgn_u[None, :], 0.0)).real
        B = inv_pow2_N2 * fwht(np.where(mask_disjoint, H2 * w_scale[None, :], 0.0)).real
        val = float(np.sum(A * B.T))

        bar_H1 = np.where(mask_disjoint, fwht(pow2_pop[:, None] * B.T).real * sgn_u[None, :], 0.0)
        bar_p1 = N * fwht(bar_H1).real
        bar_h1 = fwht(2.0 * bar_p1 * gh1)
        W1 = -(bar_h1.conj() * h1).imag
        g1 = np.sum(W1 - W1[idx[:, None], xor_mat], axis=0)

        bar_H2 = np.where(mask_disjoint, fwht(inv_pow2_N2 * A.T).real * w_scale[None, :], 0.0)
        bar_p2 = N * fwht(bar_H2).real
        bar_h2 = fwht(2.0 * bar_p2 * gh2)
        W2 = -(bar_h2.conj() * h2).imag
        g2 = np.sum(W2 - W2[idx[:, None], xor_mat], axis=0)
        return val, np.concatenate([g1, g2])

    return fn


def run_df2_H_df1_screening() -> Dict:
    rng = np.random.default_rng(2026121709)
    out = {}
    for k, n_rand, n_deg3, n_cz_p in [(4, 8, 4, 4), (5, 8, 4, 4), (6, 8, 4, 4), (8, 8, 6, 4)]:
        N = 1 << k
        sk = exact_sk(k)
        pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
        phi_cz = np.pi * (((pop * (pop - 1)) // 2) % 2)
        phi_ccz = np.pi * (((pop * (pop - 1) * (pop - 2)) // 6) % 2)
        phi_c3z = np.pi * (((pop * (pop - 1) * (pop - 2) * (pop - 3)) // 24) % 2)
        fn = make_df2_H_df1_evaluator(k)

        seeds = []
        for i in range(n_cz_p):
            th = np.concatenate([phi_cz, phi_cz]) + rng.normal(0.0, 0.2 * (i + 1) / n_cz_p, size=2 * N)
            seeds.append((f"cz_perturb_{i}", th))
        for i in range(n_deg3):
            c1 = rng.uniform(-np.pi, np.pi)
            c2 = rng.uniform(-np.pi, np.pi)
            th1 = phi_cz + c1 * phi_ccz + rng.normal(0.0, 0.3, size=N)
            th2 = phi_cz + c2 * phi_c3z + rng.normal(0.0, 0.3, size=N)
            seeds.append((f"asym_deg34_{i}", np.concatenate([th1, th2])))
        for i in range(n_rand):
            seeds.append((f"random_{i}", rng.uniform(-np.pi, np.pi, size=2 * N)))

        runs = []
        t0 = time.perf_counter()
        for name, th0 in seeds:
            res = optimize_lbfgsb(fn, th0, maxiter=250)
            v = float(-res.fun)
            runs.append(
                {
                    "seed": name,
                    "final_Sk": round(v, 6),
                    "delta_vs_sk": round(v - sk, 6),
                    "nfev": int(res.nfev),
                    "converged": bool(res.success),
                }
            )
        dt = time.perf_counter() - t0
        runs.sort(key=lambda r: r["final_Sk"], reverse=True)
        out[str(k)] = {
            "exact_sk": sk,
            "n_starts": len(runs),
            "runtime_sec": round(dt, 3),
            "best_Sk": runs[0]["final_Sk"],
            "max_delta_vs_sk": runs[0]["delta_vs_sk"],
            "n_hit_sk": int(sum(1 for r in runs if abs(r["final_Sk"] - sk) < 1e-3)),
            "n_above_sk": int(sum(1 for r in runs if r["final_Sk"] > sk + 1e-6)),
            "distinct_basins_rounded": sorted({round(r["final_Sk"], 2) for r in runs}, reverse=True),
            "runs": runs,
        }
        print(
            f"[D_f2 H^{k} D_f1] best={runs[0]['final_Sk']:.6f} (delta={runs[0]['delta_vs_sk']:+.6f}), "
            f"hit_sk={out[str(k)]['n_hit_sk']}/{len(runs)}, above_sk={out[str(k)]['n_above_sk']}, "
            f"basins={out[str(k)]['distinct_basins_rounded'][:5]}, dt={dt:.2f}s",
            flush=True,
        )
    return out


def main() -> None:
    t0 = time.perf_counter()
    data = {
        "local_clifford_equivalence": check_local_clifford_equivalence(),
        "stabilizer_and_pauli_weights": exact_stabilizer_and_weights(),
        "hessian_spectrum": hessian_analysis(),
        "ry_interpolation": verify_ry_interpolation(),
        "df2_H_df1_screening": run_df2_H_df1_screening(),
    }
    data["total_runtime_sec"] = round(time.perf_counter() - t0, 3)
    os.makedirs("results", exist_ok=True)
    out_path = os.path.join("results", "uczh_neon_analysis.json")
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {out_path} in {data['total_runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
