#!/usr/bin/env python3
"""Exploratory search over GF(256)-linear [6,4] transport codes for R-705.

This is a working search script, not a registered checker.  A slope tuple
``s_x`` defines the two syndrome equations

    sum_x y_x = 0,        sum_x s_x y_x = 0

over GF(256).  Distinct adjacent slopes make every adjacent-pair deletion
uniform.  We quotient the 168^2 honest r=3 history characters by the code
annihilator and report the collision energy ``sum_q n_q^2``.
"""

from __future__ import annotations

import argparse
import itertools
import random

import numpy as np


MOD = 0x11B


def gf_mul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & 0x100:
            a ^= MOD
    return out


def gf_pow(a: int, n: int) -> int:
    out = 1
    while n:
        if n & 1:
            out = gf_mul(out, a)
        a = gf_mul(a, a)
        n >>= 1
    return out


def gf_inv(a: int) -> int:
    if not a:
        raise ZeroDivisionError
    return gf_pow(a, 254)


def build_adjoint_table() -> np.ndarray:
    """adj[c,xi] is the transpose action of multiplication by c."""
    adj = np.empty((256, 256), dtype=np.uint8)
    parity = np.array([i.bit_count() & 1 for i in range(256)], dtype=np.uint8)
    for c in range(256):
        columns = [gf_mul(c, 1 << j) for j in range(8)]
        for xi in range(256):
            z = 0
            for j, col in enumerate(columns):
                z |= int(parity[xi & col]) << j
            adj[c, xi] = z
    return adj


def history_maps(matching: tuple[tuple[int, int], ...]) -> np.ndarray:
    rows = []
    for theta in itertools.product(range(3), repeat=6):
        if any(theta[x] == theta[y] for x, y in matching):
            continue
        counts = tuple(theta.count(a) for a in range(3))
        if counts == (2, 2, 2):
            continue
        rows.append(theta)
    out = np.asarray(rows, dtype=np.uint8)
    assert out.shape == (168, 6)
    return out


def history_characters() -> np.ndarray:
    p = ((0, 1), (2, 3), (4, 5))
    q = ((1, 2), (3, 4), (5, 0))
    hp = history_maps(p)
    hq = history_maps(q)
    theta = np.repeat(hp, len(hq), axis=0)
    eta = np.tile(hq, (len(hp), 1))
    label = np.zeros((3, 3), dtype=np.uint8)
    bit = 0
    for a in range(3):
        for b in range(3):
            if (a, b) != (0, 0):
                label[a, b] = 1 << bit
                bit += 1
    xi = label[theta, eta]
    assert xi.shape == (28224, 6)
    return xi


def quotient_counts(
    slopes: tuple[int, ...], xi: np.ndarray, adj: np.ndarray
) -> tuple[int, int, int]:
    """Use sites 0,1 as solved variables and return classes/max/M2."""
    assert len(slopes) == 6 and len(set(slopes)) == 6
    den_inv = gf_inv(slopes[0] ^ slopes[1])
    keys = np.zeros(len(xi), dtype=np.uint32)
    for offset, j in enumerate(range(2, 6)):
        c0 = gf_mul(slopes[j] ^ slopes[1], den_inv)
        c1 = c0 ^ 1
        part = xi[:, j] ^ adj[c0, xi[:, 0]] ^ adj[c1, xi[:, 1]]
        keys |= part.astype(np.uint32) << (8 * offset)
    _, counts = np.unique(keys, return_counts=True)
    return len(counts), int(counts.max()), int(counts @ counts)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=708705)
    args = parser.parse_args()

    adj = build_adjoint_table()
    xi = history_characters()
    rng = random.Random(args.seed)

    best = None
    fixed = (0, 1)
    for trial in range(args.trials):
        rest = tuple(rng.sample(range(2, 256), 4))
        slopes = fixed + rest
        stats = quotient_counts(slopes, xi, adj)
        key = (stats[2], stats[1], -stats[0])
        if best is None or key > best[0]:
            best = (key, slopes, stats, trial)
            print(
                f"trial={trial} slopes={slopes} classes={stats[0]} "
                f"max={stats[1]} M2={stats[2]} sqrt={stats[2] ** 0.5:.6f}",
                flush=True,
            )

    assert best is not None


if __name__ == "__main__":
    main()
