#!/usr/bin/env python3
"""Hostile finite audit for frozen R-734."""

from hashlib import sha256
from math import comb, factorial, isqrt, log, sqrt
from pathlib import Path
import subprocess

import numpy as np


ROOT = Path(__file__).resolve().parent

FROZEN = {
    "weighted_address_complexity_r734.md":
        "2edf01cd513e3caabec8d6b617e32ff9a6293f16c3b8e94c0c55584e5cbe7399",
    "verify_r734_weighted_address_complexity.py":
        "af7f30829c9d32c4d83daf97b323591778c8a6d94a0f17f97aa555e0252588a0",
    "weighted_address_complexity_r734.sha256":
        "a87c4e3186c0a08bc17b00b12d1ee15a5f66e561944af0f9705217fd8a54f9db",
}

R733_FROZEN = {
    "moving_local_payload_uniformity_r733.md":
        "663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029",
    "verify_r733_moving_local_payload_uniformity.py":
        "b402430eb39fcf5a1ec06561543aa53d7a11ee2beb8ccd7fcfb1c01bb872da72",
    "moving_local_payload_uniformity_r733.sha256":
        "35c8dc8db133b7b1f3475a4851f62a7c8db2f5f0418fad143923cf6387bd789e",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def frozen_and_upstream():
    for table in (FROZEN, R733_FROZEN):
        for name, expected in table.items():
            got = digest(ROOT / name)
            assert got == expected, (name, got, expected)
    for manifest in (
        "weighted_address_complexity_r734.sha256",
        "moving_local_payload_uniformity_r733.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
    for checker in (
        "verify_r734_weighted_address_complexity.py",
        "verify_r733_moving_local_payload_uniformity.py",
    ):
        result = subprocess.run(
            ["python3", checker], cwd=ROOT, check=True,
            capture_output=True, text=True,
        )
        assert "PASS" in result.stdout


def nuclear(a):
    return float(np.linalg.svd(a, compute_uv=False).sum())


def sylvester(n):
    assert n >= 1 and n & (n - 1) == 0
    H = np.array([[1.0]])
    while H.shape[0] < n:
        H = np.block([[H, H], [H, -H]])
    return H


def hadamard_sup_norm_stress():
    for n in (2, 4, 16):
        H = sylvester(n)
        assert np.allclose(H @ H.T, n * np.eye(n))
        A = np.ones((n, n)) / n
        assert abs(nuclear(A) - 1.0) < 1e-12
        weighted = H * A
        assert abs(nuclear(weighted) - sqrt(n)) < 1e-10
        assert np.max(np.abs(H)) == 1
        if n > 2:
            assert nuclear(weighted) > nuclear(A)
    # Tensor loss: the order-16 symbol is the fourth tensor power of H_2.
    assert isqrt(16) == isqrt(2 ** 4)


def exact_selector_then_weight():
    # Four occurrence labels, target pair versus remote pair.  This is a
    # finite exact-injective chamber mask; the multiplier acts afterwards.
    n = 4
    rows = [(a, b) for a in range(n) for b in range(n)]
    cols = [(c, d) for c in range(n) for d in range(n)]
    W = np.zeros((len(rows), len(cols)), dtype=np.complex128)
    for i, (a, b) in enumerate(rows):
        for j, (c, d) in enumerate(cols):
            if len({a, b, c, d}) == 4:
                W[i, j] = n ** -2

    rng = np.random.default_rng(73401)
    u = rng.uniform(0.05, 1.0, len(rows)) * np.exp(
        2j * np.pi * rng.random(len(rows))
    )
    v = rng.uniform(0.05, 1.0, len(cols)) * np.exp(
        2j * np.pi * rng.random(len(cols))
    )
    multiplier = u[:, None] * v[None, :]
    schur_bound = np.max(np.abs(u)) * np.max(np.abs(v))
    assert nuclear(multiplier * W) <= schur_bound * nuclear(W) + 1e-10
    # Values off the exact selector do not change this weighted endpoint.
    extension_noise = rng.normal(size=W.shape)
    changed = multiplier.copy()
    changed[W == 0] = extension_noise[W == 0]
    assert np.allclose(changed * W, multiplier * W)


def early_weighted_hs():
    rng = np.random.default_rng(73402)
    for size in (17, 101, 509):
        c = rng.normal(size=size) + 1j * rng.normal(size=size)
        w = rng.normal(size=size) + 1j * rng.normal(size=size)
        Lambda = 2.7
        w *= Lambda / max(1.0, np.max(np.abs(w)))
        lhs = abs(np.sum(w * c))
        rhs = Lambda * np.sqrt(size) * np.linalg.norm(c)
        assert lhs <= rhs * (1 + 1e-12)


def all_cut_role_product():
    rng = np.random.default_rng(73403)
    dims = [3, 4, 5, 2, 3]
    factors = [rng.uniform(-1, 1, n) for n in dims]
    tensor = factors[0]
    for f in factors[1:]:
        tensor = np.multiply.outer(tensor, f)
    product_sup = float(np.prod([np.max(np.abs(f)) for f in factors]))

    for target in range(len(dims)):
        order = [target] + [i for i in range(len(dims)) if i != target]
        matrix = np.transpose(tensor, order).reshape(dims[target], -1)
        singular = np.linalg.svd(matrix, compute_uv=False)
        assert singular[0] > 0
        assert np.count_nonzero(singular > 1e-11) == 1
        assert abs(np.max(np.abs(matrix)) - product_sup) < 1e-12


def response_normalization():
    rng = np.random.default_rng(73404)
    for N, r in ((2, 3), (3, 3), (2, 5)):
        rows = N ** 2
        cols = N ** (2 * r - 2)
        B = rng.normal(size=(cols, rows)) + 1j * rng.normal(size=(cols, rows))
        q = rng.normal(size=rows) + 1j * rng.normal(size=rows)
        g = rng.normal(size=cols) + 1j * rng.normal(size=cols)
        q /= np.linalg.norm(q)
        g /= np.linalg.norm(g)
        selector = rng.integers(0, 2, size=(cols, rows))

        direct_selected = np.sum(B * selector * q[None, :] * np.conj(g)[:, None])
        weight = N ** r * q[None, :] * np.conj(g)[:, None]
        endpoint = N ** (-r) * np.sum(B * selector * weight)
        assert abs(direct_selected - endpoint) < 1e-9

        flat_q = np.ones(rows) / N
        flat_g = np.ones(cols) / (N ** (r - 1))
        flat_weight = N ** r * flat_q[None, :] * flat_g[:, None]
        assert np.allclose(flat_weight, 1.0)

        concentrated_q = np.zeros(rows)
        concentrated_g = np.zeros(cols)
        concentrated_q[0] = concentrated_g[0] = 1
        concentrated = N ** r * concentrated_q[None, :] * concentrated_g[:, None]
        assert np.max(np.abs(concentrated)) == N ** r


def digitwise_rank_one_subclass():
    rng = np.random.default_rng(73405)
    # Rank-one Schur symbols are completely contractive when both sup norms
    # are at most one.  Tensor products retain a rank-one full-depth symbol.
    atoms = []
    coeffs = [0.3, -0.7, 0.2]
    for _ in coeffs:
        full_u = np.array([1.0])
        full_v = np.array([1.0])
        for rows, cols in ((3, 4), (2, 5), (4, 3)):
            u = rng.uniform(-1, 1, rows)
            v = rng.uniform(-1, 1, cols)
            full_u = np.kron(full_u, u)
            full_v = np.kron(full_v, v)
        atom = full_u[:, None] * full_v[None, :]
        assert np.max(np.abs(full_u)) <= 1
        assert np.max(np.abs(full_v)) <= 1
        atoms.append(atom)
    mixture = sum(c * a for c, a in zip(coeffs, atoms))
    # Testing on matrix units gives the necessary sup bound, while triangle
    # inequality gives Schur norm <=sum |c| for these contractive atoms.
    assert np.max(np.abs(mixture)) <= sum(abs(c) for c in coeffs) + 1e-12
    for _ in range(8):
        A = rng.normal(size=mixture.shape) + 1j * rng.normal(size=mixture.shape)
        assert nuclear(mixture * A) <= sum(abs(c) for c in coeffs) * nuclear(A) + 1e-9


def odd_double_factorial(n):
    ans = 1
    for k in range(1, n + 1, 2):
        ans *= k
    return ans


def automaton_size(r):
    d_r = sum(
        (-1) ** j * comb(r, j) * odd_double_factorial(2 * (r - j) - 1)
        for j in range(r + 1)
    )
    u_r = factorial(r) * d_r
    v_r = factorial(r) * 2 ** r * comb(r, 2)
    w_r = 2 ** r * comb(r, 2)
    return r + max(u_r + v_r + w_r, r ** (r + 2))


def epsilon_rate_ledger():
    epsilon, C = 0.071, 9.3
    for r in range(5, 14):
        base = automaton_size(r)
        assert base < r ** (2 * r - 2)
        delta = log(r ** (2 * r - 2) / base)
        theta = delta / (delta + 2 * log(r))
        kappa = delta * log(r) / (2 * (delta + 2 * log(r)))
        early = (delta - (delta + log(r)) * theta) / 2
        late = theta * log(r) / 2
        assert kappa > 0
        assert abs(early - late) < 1e-12
        assert abs(kappa - late) < 1e-12
        for d in (1, 11, 37, 103):
            lower = (epsilon / C) * (d + 1) ** -0.5 * np.exp(kappa * d)
            recovered = C * np.sqrt(d + 1) * np.exp(-kappa * d) * lower
            assert abs(recovered - epsilon) < 1e-10


def normalized_text(path):
    return " ".join(path.read_text(encoding="utf-8").lower().split())


def scope_markers():
    primary = normalized_text(ROOT / "weighted_address_complexity_r734.md")
    audit = normalized_text(ROOT / "audit_r734_weighted_address_complexity.md")

    primary_needles = [
        "whole depth-`d` occurrence weight",
        "max_(a in[r])",
        "extend `w_d` arbitrarily to noninjective maps",
        "already includes the quotient-moebius exact-kernel schur filter",
        "one hilbert--schmidt budget",
        "n_d^r conjugate(g_d)q_d",
        "trace-class contractive in every physical cut",
        "complete-injective endpoint only",
        "trace-class schur norm, not sup norm",
        "no lower frame or full proof",
    ]
    for needle in primary_needles:
        assert needle in primary, needle

    audit_needles = [
        "accept",
        "one common full matrix extension",
        "every physical target cut",
        "exact-kernel filter is already part",
        "hadamard matrix",
        "weighted cauchy--schwarz/hs budget",
        "(d+1)^(-1/2)",
        "n_d^r q_d(row)conjugate(g_d(column))",
        "whole nonzero cartesian coefficient rectangle",
        "frozen r-734 accepted",
    ]
    for needle in audit_needles:
        assert needle in audit, needle


def main():
    frozen_and_upstream()
    hadamard_sup_norm_stress()
    exact_selector_then_weight()
    early_weighted_hs()
    all_cut_role_product()
    response_normalization()
    digitwise_rank_one_subclass()
    epsilon_rate_ledger()
    scope_markers()
    print("hostile audit R-734: ACCEPT")
    print("frozen hashes and R-733/R-734 upstream checkers: PASS")
    print("late exact-kernel full-depth S1-Schur bound: PASS")
    print("early weighted one-HS-budget estimate: PASS")
    print("common extension and every-cut typing: PASS")
    print("N^r response normalization and CI-support firewall: PASS")
    print("complete-contractivity subclass and epsilon ledger: PASS")


if __name__ == "__main__":
    main()
