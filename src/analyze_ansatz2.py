"""Analyze Ansatz 2 maximizer structure (k=6), run U(64) Cayley L-BFGS diagnostic,
and run extended k=8 Ansatz 2 convergence.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from itertools import product
from typing import Dict, List, Tuple

import numpy as np

from src.eval_shadow import eval_shadow, fwht, optimize_lbfgsb
from src.probe_ansatze import (
    _apply_1q_left,
    _ry,
    _rz,
    ansatz2_param_count,
    ansatz2_unitary_and_grad,
)

EXACT_SK = {6: 11537, 8: 291329}
EXACT_DK = {6: 8177, 8: 198593}


def build_ansatz2_U(theta: np.ndarray, k: int) -> np.ndarray:
    N = 1 << k
    phi1 = theta[:N]
    local_angles = theta[N : N + 3 * k].reshape(k, 3)
    phi2 = theta[N + 3 * k :]
    f1 = np.exp(1j * phi1)
    f2 = np.exp(1j * phi2)
    V = np.eye(N, dtype=np.complex128)
    for j in range(k):
        a, b, c = local_angles[j]
        G1, _ = _rz(c)
        G2, _ = _ry(b)
        G3, _ = _rz(a)
        Uj = G3 @ G2 @ G1
        V = _apply_1q_left(V, Uj, j, k)
    return (f2[:, None] * V) * f1[None, :]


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


def anf_transform(vals: np.ndarray, k: int) -> np.ndarray:
    """Mobius / ANF transform over GF(2)^k (in R, mod 2pi)."""
    c = vals.copy()
    for j in range(k):
        step = 1 << j
        for i in range(0, 1 << k, 2 * step):
            for t in range(i, i + step):
                c[t + step] -= c[t]
    return c


def wrap_pi(x: np.ndarray) -> np.ndarray:
    return (x + np.pi) % (2.0 * np.pi) - np.pi


def analyze_phase_anf(phi: np.ndarray, k: int) -> Dict:
    """Compute ANF coefficients of phi(t) (after subtracting global phase phi[0])."""
    phi0 = wrap_pi(phi - phi[0])
    anf = anf_transform(phi0, k)
    # Wrap to (-pi, pi]
    anf_w = wrap_pi(anf)
    by_deg: Dict[int, List[Tuple[str, float]]] = {d: [] for d in range(k + 1)}
    max_deg = 0
    for mask in range(1 << k):
        deg = int(mask).bit_count()
        val = float(anf_w[mask])
        if abs(val) > 1e-4:
            max_deg = max(max_deg, deg)
            bits = "".join(str((mask >> (k - 1 - j)) & 1) for j in range(k))
            by_deg[deg].append((bits, round(val / np.pi, 6)))
    return {
        "max_nonzero_degree": max_deg,
        "counts_by_degree": {d: len(v) for d, v in by_deg.items() if len(v) > 0},
        "deg1_pi_units": by_deg[1],
        "deg2_pi_units": by_deg[2],
        "deg3_plus_count": sum(len(by_deg[d]) for d in range(3, k + 1)),
    }


def pauli_transfer_summary(U: np.ndarray, k: int) -> Dict:
    """Compute R_U(Q, P)^2 distribution and bipartite Schmidt spectrum (3+3)."""
    N = 1 << k
    # Bipartite operator Schmidt spectrum of U (reshape as (2^3 * 2^3, 2^3 * 2^3))
    half = k // 2
    Nh = 1 << half
    U_t = U.reshape(Nh, Nh, Nh, Nh).transpose(0, 2, 1, 3).reshape(Nh * Nh, Nh * Nh)
    sv = np.linalg.svd(U_t, compute_uv=False)
    sv_nz = sv[sv > 1e-8]

    # Pauli transfer R_U(Q, P)^2 for P in F_k, Q in P_k
    I2 = np.array([[1, 0], [0, 1]], dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    p1 = [I2, X2, Y2, Z2]

    def kron_all(mats):
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out

    Qs = [kron_all([p1[i] for i in idx]) for idx in product(range(4), repeat=k)]
    Q_mat = np.stack([Q.ravel() for Q in Qs], axis=0)  # (4^k, 4^k) = (4096, 4096) at k=6!
    # Wait: 4096 x 4096 complex128 is 268 MB — fine for k=6, OR do it via FWHT/loop!
    # Even lighter: loop over P in F_k (729) and dot with Qs?
    # Let's just loop over P in F_k and compute A_P = U P U^dag, then Q_mat @ A_P.conj().ravel()
    Udag = U.conj().T
    hist: Dict[str, int] = {}
    for pidx in product([1, 2, 3], repeat=k):
        P = kron_all([p1[i] for i in pidx])
        A = U @ P @ Udag
        r2 = ((Q_mat @ A.ravel()).real / N) ** 2
        for val in r2:
            if val > 1e-8:
                key = f"{val:.6f}"
                hist[key] = hist.get(key, 0) + 1
    return {
        "bipartite_3_3_schmidt_count": int(len(sv_nz)),
        "bipartite_3_3_schmidt_top8": [round(float(x), 6) for x in sv_nz[:8]],
        "nonzero_R2_histogram": dict(sorted(hist.items(), key=lambda kv: float(kv[0]), reverse=True)),
    }


def check_local_equivalence_to_ustar(U: np.ndarray, k: int, restarts: int = 5) -> float:
    """Maximize |Tr(U^dag (⊗_j L_j) U_* (⊗_j R_j))| / 2^k over L_j, R_j in U(2)."""
    Ustar = make_U_star(k)
    N = 1 << k
    rng = np.random.default_rng(777)

    def build_local(params: np.ndarray) -> np.ndarray:
        V = np.eye(N, dtype=np.complex128)
        angs = params.reshape(k, 3)
        for j in range(k):
            a, b, c = angs[j]
            G1, _ = _rz(c)
            G2, _ = _ry(b)
            G3, _ = _rz(a)
            V = _apply_1q_left(V, G3 @ G2 @ G1, j, k)
        return V

    from scipy.optimize import minimize

    best = 0.0
    for _ in range(restarts):
        x0 = rng.uniform(-np.pi, np.pi, size=6 * k)
        def obj(x):
            VL = build_local(x[: 3 * k])
            VR = build_local(x[3 * k :])
            ov = abs(np.sum(U.conj() * (VL @ Ustar @ VR))) / N
            return -float(ov)
        res = minimize(obj, x0, method="L-BFGS-B", options={"maxiter": 80})
        best = max(best, float(-res.fun))
    return best


def run_u64_cayley_diagnostic(k: int = 6, n_seeds: int = 3) -> List[Dict]:
    """Unrestricted U(2^k) optimization via Cayley retraction + L-BFGS-style / Riemannian GD."""
    N = 1 << k
    rng = np.random.default_rng(2026121703)
    results = []

    for s in range(n_seeds):
        A = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
        U = np.linalg.qr(A)[0]
        start_val = float(eval_shadow(U, k=k, compute_grad=False))
        t0 = time.perf_counter()

        # Riemannian L-BFGS / Barzilai-Borwein with Cayley retraction on U(N)
        # Skew-Hermitian Riemannian gradient: G_skew = grad_U @ U^dag - U @ grad_U^dag
        # Tangent vector at U: Z = -G_skew @ U (Wait: dS = Re Tr(grad_U^dag dU),
        # for dU = X U with X^dag = -X: dS = Re Tr(grad_U^dag X U) = Re Tr(U grad_U^dag X)
        # = Re Tr(0.5*(U grad_U^dag - grad_U U^dag) X) -> ascent direction X = grad_U U^dag - U grad_U^dag!)
        val, grad_U = eval_shadow(U, k=k, compute_grad=True)
        X = grad_U @ U.conj().T - U @ grad_U.conj().T
        # Scale initial step
        alpha = 1.0 / (np.linalg.norm(X) + 1e-12)
        I_N = np.eye(N, dtype=np.complex128)
        nfev = 1
        converged = False

        for it in range(120):
            grad_norm = float(np.linalg.norm(X))
            if grad_norm < 1e-5:
                converged = True
                break
            # Armijo backtracking line search with Cayley retraction
            step = alpha
            accepted = False
            for _ in range(15):
                # Cayley transform: U_new = (I - 0.5*step*X)^{-1} (I + 0.5*step*X) U
                U_try = np.linalg.solve(I_N - 0.5 * step * X, (I_N + 0.5 * step * X) @ U)
                val_try = float(eval_shadow(U_try, k=k, compute_grad=False))
                nfev += 1
                if val_try > val + 1e-4 * step * (grad_norm ** 2) * 0.5:
                    accepted = True
                    break
                step *= 0.5
            if not accepted:
                converged = (grad_norm < 1e-3)
                break
            val_new, grad_U_new = eval_shadow(U_try, k=k, compute_grad=True)
            nfev += 1
            X_new = grad_U_new @ U_try.conj().T - U_try @ grad_U_new.conj().T
            # Barzilai-Borwein step size
            s_vec = step * X
            y_vec = X_new - X
            sy = float(np.sum(s_vec.conj() * y_vec).real)
            if abs(sy) > 1e-12:
                alpha = min(1.0, max(1e-6, float(np.sum(s_vec.conj() * s_vec).real) / abs(sy)))
            U, val, X = U_try, val_new, X_new

        dt = time.perf_counter() - t0
        entry = {
            "seed": f"haar_{s}",
            "k": k,
            "start_Sk": round(start_val, 6),
            "final_Sk": round(float(val), 6),
            "delta_vs_dk": round(float(val) - EXACT_DK[k], 6),
            "delta_vs_sk": round(float(val) - EXACT_SK[k], 6),
            "nfev": nfev,
            "converged": converged,
            "runtime_sec": round(dt, 3),
        }
        results.append(entry)
        print(
            f"[U(64) Cayley haar_{s}] start={start_val:.2f} -> final={val:.4f} "
            f"(vs s_6: {val - EXACT_SK[k]:+.4f}), nfev={nfev}, dt={dt:.2f}s",
            flush=True,
        )
    return results


def run_k6_analysis() -> Dict:
    k = 6
    N6 = 1 << k
    rng = np.random.default_rng(2026121702)
    pop6 = np.array([int(i).bit_count() for i in range(N6)], dtype=np.int64)
    phi6_cz = np.pi * (((pop6 * (pop6 - 1)) // 2) % 2)
    n_a2_6 = ansatz2_param_count(k)

    # Reconstruct cz_rand1q_0 (hits 11537) and random_0 (hits 11009)
    # Advance rng identically to screen_converged.py:
    th_cz0 = np.zeros(n_a2_6)
    th_cz0[:N6] = phi6_cz + rng.normal(0.0, 0.05, size=N6)
    th_cz0[N6 : N6 + 3 * k] = rng.uniform(-np.pi, np.pi, size=3 * k)
    th_cz0[N6 + 3 * k :] = rng.normal(0.0, 0.05, size=N6)

    res_11537 = optimize_lbfgsb(lambda x: ansatz2_unitary_and_grad(x, k=k), th_cz0, maxiter=150)
    print(f"Replayed cz_rand1q_0: S_6 = {-res_11537.fun:.6f}", flush=True)

    # Also find 11009 basin via random seed
    res_11009 = None
    for s in range(10):
        th_r = np.random.default_rng(100 + s).uniform(-np.pi, np.pi, size=n_a2_6)
        r = optimize_lbfgsb(lambda x: ansatz2_unitary_and_grad(x, k=k), th_r, maxiter=150)
        if abs(-r.fun - 11009.0) < 1.0:
            res_11009 = r
            print(f"Found 11009 basin at seed {100+s}: S_6 = {-r.fun:.6f}", flush=True)
            break

    out: Dict = {"k6_maximizer_11537": {}, "k6_basin_11009": {}, "k6_u64_cayley": []}

    for label, res_obj in [("k6_maximizer_11537", res_11537), ("k6_basin_11009", res_11009)]:
        if res_obj is None:
            continue
        th = res_obj.x
        U = build_ansatz2_U(th, k)
        local_angs = th[N6 : N6 + 3 * k].reshape(k, 3)
        pt = pauli_transfer_summary(U, k)
        ov_ustar = check_local_equivalence_to_ustar(U, k, restarts=5)
        out[label] = {
            "S6": round(float(-res_obj.fun), 6),
            "local_angles_pi_units": [[round(float(a / np.pi), 6) for a in row] for row in local_angs],
            "f1_anf": analyze_phase_anf(th[:N6], k),
            "f2_anf": analyze_phase_anf(th[N6 + 3 * k :], k),
            "pauli_transfer": pt,
            "max_local_overlap_with_Ustar": round(ov_ustar, 6),
            "best_theta": [float(x) for x in th],
        }

    # U_* reference Pauli transfer
    Ustar6 = make_U_star(k)
    out["k6_ustar_reference"] = pauli_transfer_summary(Ustar6, k)

    # U(64) Cayley diagnostic
    out["k6_u64_cayley"] = run_u64_cayley_diagnostic(k=6, n_seeds=3)
    return out


def run_k8_extended(maxfun: int = 105) -> Dict:
    """Run extended k=8 Ansatz 2 convergence seeded from best k=6 local motif + CZ."""
    k8 = 8
    N8 = 1 << k8
    rng = np.random.default_rng(2026121702)
    # Get best k=6 local motif from cz_rand1q_0
    k6 = 6
    N6 = 1 << k6
    pop6 = np.array([int(i).bit_count() for i in range(N6)], dtype=np.int64)
    phi6_cz = np.pi * (((pop6 * (pop6 - 1)) // 2) % 2)
    n_a2_6 = ansatz2_param_count(k6)
    th6 = np.zeros(n_a2_6)
    th6[:N6] = phi6_cz + rng.normal(0.0, 0.05, size=N6)
    th6[N6 : N6 + 3 * k6] = rng.uniform(-np.pi, np.pi, size=3 * k6)
    th6[N6 + 3 * k6 :] = rng.normal(0.0, 0.05, size=N6)
    res6 = optimize_lbfgsb(lambda x: ansatz2_unitary_and_grad(x, k=k6), th6, maxiter=150)
    local6 = res6.x[N6 : N6 + 3 * k6].reshape(k6, 3)

    pop8 = np.array([int(i).bit_count() for i in range(N8)], dtype=np.int64)
    phi8_cz = np.pi * (((pop8 * (pop8 - 1)) // 2) % 2)
    n_a2_8 = ansatz2_param_count(k8)
    th8 = np.zeros(n_a2_8)
    th8[:N8] = phi8_cz + rng.normal(0.0, 0.03, size=N8)
    for j in range(k8):
        th8[N8 + 3 * j : N8 + 3 * (j + 1)] = local6[j % k6] + rng.normal(0.0, 0.02, size=3)
    th8[N8 + 3 * k8 :] = rng.normal(0.0, 0.03, size=N8)

    start_val, _ = ansatz2_unitary_and_grad(th8, k=k8)
    t0 = time.perf_counter()
    res8 = optimize_lbfgsb(
        lambda x: ansatz2_unitary_and_grad(x, k=k8),
        th8,
        maxiter=maxfun,
        maxfun=maxfun,
    )
    dt = time.perf_counter() - t0
    final_val = float(-res8.fun)
    print(
        f"[Ansatz2 k=8 extended] start={start_val:.4f} -> final={final_val:.6f} "
        f"(vs s_8: {final_val - EXACT_SK[8]:+.6f}), nfev={res8.nfev}, nit={res8.nit}, "
        f"conv={res8.success}, dt={dt:.2f}s",
        flush=True,
    )
    return {
        "k": k8,
        "start_S8": round(start_val, 6),
        "final_S8": round(final_val, 6),
        "delta_vs_d8": round(final_val - EXACT_DK[8], 6),
        "delta_vs_s8": round(final_val - EXACT_SK[8], 6),
        "nfev": int(res8.nfev),
        "nit": int(res8.nit),
        "converged": bool(res8.success),
        "status": int(res8.status),
        "message": str(res8.message),
        "runtime_sec": round(dt, 3),
        "best_theta": [float(x) for x in res8.x],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["k6", "k8", "all"], default="all")
    parser.add_argument("--maxfun-k8", type=int, default=105)
    args = parser.parse_args()

    out_path = os.path.join("results", "ansatz2_structure.json")
    data = {}
    if os.path.exists(out_path):
        with open(out_path) as f:
            data = json.load(f)

    if args.mode in ("k6", "all"):
        data.update(run_k6_analysis())
    if args.mode in ("k8", "all"):
        data["k8_ansatz2_extended"] = run_k8_extended(maxfun=args.maxfun_k8)

    os.makedirs("results", exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"Saved {out_path}", flush=True)
