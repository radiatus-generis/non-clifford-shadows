"""Exact low-RAM single-threaded S_k(U) evaluator and gradient helpers for PC-090162.

Implements:
- eval_shadow_numpy: pure NumPy float64/complex128 evaluator + analytic gradient
  using factorized single-qubit contractions E^{otimes k} (never forming U⊗U
  or 4^k x 4^k superoperators).
- eval_shadow: fast C-accelerated evaluator (via src/_shadow_kernel.so) with
  automatic fallback to eval_shadow_numpy.
- eval_shadow_diagonal_wh: exact Walsh-Hadamard butterfly evaluator for
  diagonal unitaries D_f = diag(f(t)).
- finite_diff_grad & optimize_lbfgsb: torch-free optimization helpers for
  scipy.optimize.minimize(method="L-BFGS-B").
"""

from __future__ import annotations

import ctypes
import os
import subprocess
from typing import Callable, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

_DIR = os.path.dirname(os.path.abspath(__file__))
_C_PATH = os.path.join(_DIR, "_shadow_kernel.c")
_SO_PATH = os.path.join(_DIR, "_shadow_kernel.so")
_LIB: Optional[ctypes.CDLL] = None


def _load_c_lib() -> Optional[ctypes.CDLL]:
    global _LIB
    if _LIB is not None:
        return _LIB
    if not os.path.exists(_SO_PATH) and os.path.exists(_C_PATH):
        try:
            subprocess.check_call(
                ["gcc", "-O3", "-march=native", "-shared", "-fPIC", _C_PATH, "-o", _SO_PATH, "-lm"]
            )
        except Exception:
            return None
    if os.path.exists(_SO_PATH):
        try:
            lib = ctypes.CDLL(_SO_PATH)
            lib.eval_shadow_and_grad.argtypes = [
                ctypes.c_int,
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
                ctypes.POINTER(ctypes.c_double),
                ctypes.c_int,
            ]
            lib.eval_shadow_and_grad.restype = None
            _LIB = lib
            return _LIB
        except Exception:
            return None
    return None


def _infer_k(U: np.ndarray, k: Optional[int]) -> int:
    if U.ndim != 2 or U.shape[0] != U.shape[1]:
        raise ValueError(f"U must be square, got shape {U.shape}")
    N = U.shape[0]
    if k is None:
        k = int(round(np.log2(N)))
    if (1 << k) != N:
        raise ValueError(f"Matrix dimension {N} is not 2^{k}")
    return k


def apply_E_tensor(M: np.ndarray, k: int) -> np.ndarray:
    """Apply factorized single-qubit channel E^{otimes k} to N x N matrix M.

    E_j(X) = 0.5 * (X + Tr_j(X) ⊗ I_j).
    """
    out = np.array(M, dtype=np.complex128, copy=True)
    for j in range(k):
        L = 1 << j
        R = 1 << (k - 1 - j)
        v = out.reshape(L, 2, R, L, 2, R)
        tr = v[:, 0, :, :, 0, :] + v[:, 1, :, :, 1, :]
        v *= 0.5
        v[:, 0, :, :, 0, :] += 0.5 * tr
        v[:, 1, :, :, 1, :] += 0.5 * tr
    return out


def eval_shadow_numpy(
    U: np.ndarray, k: Optional[int] = None, compute_grad: bool = False
) -> float | Tuple[float, np.ndarray]:
    """Pure NumPy exact evaluator for S_k(U) and optional Euclidean gradient.

    Uses the exact reduction over F_k = {X, Y, Z}^{otimes k}:
        S_k(U) = sum_{a in {0,1}^k} 2^{|S_a|} sum_{c_S} Tr(M_{a,c_S}^dag E^{otimes k}(M_{a,c_S}))
    where M_{a,c_S} = sum_{c_{Sc}} (-1)^{|c_{Sc}|} u_{c ^ a} u_c^dag.
    Gradient satisfies dS_k = Re Tr(grad^dag dU).
    """
    k = _infer_k(U, k)
    N = 1 << k
    U = np.asarray(U, dtype=np.complex128)
    total = 0.0
    grad = np.zeros_like(U) if compute_grad else None

    for a in range(N):
        S = [j for j in range(k) if (a >> j) & 1]
        Sc = [j for j in range(k) if not ((a >> j) & 1)]
        m = len(S)
        n_cS = 1 if a == 0 else (1 << (m - 1))
        weight = 1.0 if a == 0 else float(1 << (m + 1))

        for cs in range(n_cS):
            base_c = 0
            for i, bit in enumerate(S):
                if (cs >> i) & 1:
                    base_c |= 1 << bit
            M = np.zeros((N, N), dtype=np.complex128)
            terms = []
            for csc in range(1 << (k - m)):
                c = base_c
                for i, bit in enumerate(Sc):
                    if (csc >> i) & 1:
                        c |= 1 << bit
                sgn = -1.0 if (csc.bit_count() & 1) else 1.0
                ca = c ^ a
                M += sgn * np.outer(U[:, ca], U[:, c].conj())
                if compute_grad:
                    terms.append((c, ca, sgn))

            G = apply_E_tensor(M, k)
            total += weight * float(np.sum(M.conj() * G).real)

            if compute_grad:
                gw = 2.0 * weight
                Gdag = G.conj().T
                for c, ca, sgn in terms:
                    grad[:, c] += (gw * sgn) * (Gdag @ U[:, ca])
                    grad[:, ca] += (gw * sgn) * (G @ U[:, c])

    if compute_grad:
        return float(total), grad
    return float(total)


def eval_shadow(
    U: np.ndarray, k: Optional[int] = None, compute_grad: bool = False, use_c: bool = True
) -> float | Tuple[float, np.ndarray]:
    """Exact S_k(U) evaluator (C-accelerated when available, else pure NumPy)."""
    k = _infer_k(U, k)
    if use_c:
        lib = _load_c_lib()
        if lib is not None:
            U = np.asarray(U, dtype=np.complex128)
            Ur_T = np.ascontiguousarray(U.T.real, dtype=np.float64)
            Ui_T = np.ascontiguousarray(U.T.imag, dtype=np.float64)
            if compute_grad:
                gr_T = np.zeros_like(Ur_T)
                gi_T = np.zeros_like(Ui_T)
            else:
                gr_T = Ur_T
                gi_T = Ui_T
            val = ctypes.c_double()
            lib.eval_shadow_and_grad(
                k,
                Ur_T.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                Ui_T.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(val),
                gr_T.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                gi_T.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                1 if compute_grad else 0,
            )
            if compute_grad:
                grad = np.ascontiguousarray(gr_T.T + 1j * gi_T.T, dtype=np.complex128)
                return float(val.value), grad
            return float(val.value)
    return eval_shadow_numpy(U, k=k, compute_grad=compute_grad)


def fwht(vec: np.ndarray) -> np.ndarray:
    """Normalized (2^{-k}) Walsh-Hadamard transform butterfly along last axis."""
    out = np.array(vec, dtype=np.complex128, copy=True)
    n = out.shape[-1]
    h = 1
    while h < n:
        out = out.reshape(*out.shape[:-1], n // (2 * h), 2, h)
        a = out[..., 0, :]
        b = out[..., 1, :]
        x = a + b
        y = a - b
        out = np.stack([x, y], axis=-2).reshape(*vec.shape[:-1], n)
        h *= 2
    return out / n


def eval_shadow_diagonal_wh(f: np.ndarray, k: Optional[int] = None) -> float:
    """Exact Walsh-Hadamard butterfly evaluator for diagonal unitary D_f = diag(f)."""
    f = np.asarray(f, dtype=np.complex128)
    N = f.shape[0]
    if k is None:
        k = int(round(np.log2(N)))
    if (1 << k) != N:
        raise ValueError(f"Length {N} is not 2^{k}")

    idx = np.arange(N, dtype=np.int64)
    popcount = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
    f_conj = f.conj()
    total = 0.0

    for a in range(N):
        g_a = f * f_conj[idx ^ a]
        ghat = fwht(g_a)
        m = int(a).bit_count()
        # z & (~a)
        z_masked = idx & (N - 1 - a)
        weights = 3.0 ** popcount[z_masked]
        total += (2.0 ** m) * float(np.sum(weights * (ghat.real ** 2 + ghat.imag ** 2)))
    return float(total)


def finite_diff_grad(
    fn: Callable[[np.ndarray], float], theta: np.ndarray, eps: float = 1e-7
) -> np.ndarray:
    """Central finite-difference gradient helper (torch-free)."""
    theta = np.asarray(theta, dtype=np.float64)
    grad = np.zeros_like(theta)
    for i in range(theta.size):
        tp = theta.copy()
        tn = theta.copy()
        tp.flat[i] += eps
        tn.flat[i] -= eps
        grad.flat[i] = (fn(tp) - fn(tn)) / (2.0 * eps)
    return grad


def optimize_lbfgsb(
    fn_and_grad: Callable[[np.ndarray], Tuple[float, np.ndarray]],
    theta0: np.ndarray,
    bounds: Optional[list] = None,
    maxiter: int = 50,
    maxfun: Optional[int] = None,
    ftol: float = 1e-10,
    gtol: float = 1e-7,
):
    """Maximize S_k via scipy.optimize.minimize(method='L-BFGS-B').

    fn_and_grad(theta) must return (S_k, grad_S_k).
    """
    def neg_obj(x: np.ndarray) -> Tuple[float, np.ndarray]:
        val, g = fn_and_grad(x)
        return -float(val), -np.asarray(g, dtype=np.float64)

    options = {"maxiter": maxiter, "ftol": ftol, "gtol": gtol}
    if maxfun is not None:
        options["maxfun"] = maxfun
    res = minimize(
        neg_obj,
        np.asarray(theta0, dtype=np.float64),
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options=options,
    )
    return res
