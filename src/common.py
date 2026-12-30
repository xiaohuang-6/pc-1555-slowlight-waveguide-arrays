"""Shared utilities for PC-1555 slow-light waveguide-QED proofs."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

import flint
import mpmath

ARB_DPS = 80


def enforce_no_optimize() -> None:
    """Refuse execution under Python -O or PYTHONOPTIMIZE!=0 with literal exit 2."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or (opt_env not in ("", "0")):
        sys.stderr.write(
            "REFUSED: optimized Python mode (-O or PYTHONOPTIMIZE) is disallowed (exit 2).\n"
        )
        sys.exit(2)


enforce_no_optimize()


def setup_precision(dps: int = ARB_DPS) -> None:
    flint.ctx.dps = dps
    mpmath.mp.dps = dps


def repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def load_primary_sources() -> dict[str, Any]:
    with (repo_root() / "data" / "primary_sources.json").open("r", encoding="utf-8") as fh:
        return json.load(fh)


def arb_from_str(s: str) -> flint.arb:
    """Convert decimal or integer string into an exact certified Arb ball without float rounding."""
    s = s.strip()
    if "e" in s.lower():
        mant, exp_s = s.lower().split("e")
        exp = int(exp_s)
    else:
        mant, exp = s, 0
    neg = False
    if mant.startswith("-"):
        neg = True
        mant = mant[1:]
    elif mant.startswith("+"):
        mant = mant[1:]
    if "." in mant:
        int_p, frac_p = mant.split(".")
        digits = (int_p + frac_p) or "0"
        exp -= len(frac_p)
    else:
        digits = mant or "0"
    num = int(digits)
    if neg:
        num = -num
    if exp >= 0:
        return flint.arb(num) * (flint.arb(10) ** exp)
    return flint.arb(num) / (flint.arb(10) ** (-exp))


def arb_to_dict(x: flint.arb, digits: int = 24) -> dict[str, str]:
    mid = x.mid()
    rad = x.rad()
    return {
        "mid": mid.str(digits, radius=False),
        "rad": f"{float(rad):.3e}",
        "ball_80": x.str(40, radius=True),
        "float": f"{float(mid):.16g}",
    }


def arb_mid_float(x: flint.arb) -> float:
    return float(x.mid())


def arb_solve_lyapunov_complex(A: flint.acb_mat, Q: flint.acb_mat) -> flint.acb_mat:
    """Solve A^H P + P A = -Q exactly in Arb via Kronecker linear system (N <= 16)."""
    n = A.nrows()
    assert A.ncols() == n and Q.nrows() == n and Q.ncols() == n
    nn = n * n
    # Column-major vec(P): P_{r,c} -> idx = c * n + r
    # (A^H P)_{r,c} = sum_k conj(A_{k,r}) P_{k,c}
    # (P A)_{r,c}   = sum_k P_{r,k} A_{k,c}
    M = flint.acb_mat(nn, nn)
    rhs = flint.acb_mat(nn, 1)
    for r in range(n):
        for c in range(n):
            row = c * n + r
            rhs[row, 0] = -Q[r, c]
            for k in range(n):
                M[row, c * n + k] = M[row, c * n + k] + A[k, r].conjugate()
                M[row, k * n + r] = M[row, k * n + r] + A[k, c]
    sol = M.solve(rhs)
    P = flint.acb_mat(n, n)
    for r in range(n):
        for c in range(n):
            P[r, c] = sol[c * n + r, 0]
    return P


def write_json_deterministic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.write("\n")


def acb_eye(n: int) -> flint.acb_mat:
    I = flint.acb_mat(n, n)
    one = flint.acb(1)
    for i in range(n):
        I[i, i] = one
    return I


def arb_max_norm_err(M: flint.acb_mat) -> flint.arb:
    best = flint.arb(0)
    for r in range(M.nrows()):
        for c in range(M.ncols()):
            v = abs(M[r, c])
            if float(v.upper()) > float(best.upper()):
                best = v
    return best
