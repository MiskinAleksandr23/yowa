#!/usr/bin/env python3
"""Finite ledgers for R-566's homogeneous and Fourier-square reductions."""

from __future__ import annotations

from itertools import product


def parity(xs):
    out = 1
    for x in xs:
        out *= x
    return out


def pure_top_law(r: int, rho: float):
    return {
        x: (1.0 + rho * parity(x)) / (2**r)
        for x in product((-1, 1), repeat=r)
    }


def marginal(law, keep):
    out = {}
    for x, probability in law.items():
        key = tuple(x[i] for i in keep)
        out[key] = out.get(key, 0.0) + probability
    return out


def check_pure_top() -> None:
    for r in range(3, 9):
        for rho in (-0.8, -0.2, 0.3, 0.9):
            law = pure_top_law(r, rho)
            assert abs(sum(law.values()) - 1.0) < 1e-12
            for mask in range(1, (1 << r) - 1):
                keep = [i for i in range(r) if (mask >> i) & 1]
                marg = marginal(law, keep)
                assert all(abs(p - 2 ** (-len(keep))) < 1e-12 for p in marg.values())
            moment = sum(probability * parity(x) for x, probability in law.items())
            assert abs(moment - rho) < 1e-12


def moment(law, subset):
    return sum(probability * parity(x[i] for i in subset) for x, probability in law.items())


def check_coordinate_product_square() -> None:
    law = pure_top_law(5, -0.37)
    # The coordinatewise product of two iid vectors squares every Walsh moment.
    product_law = {}
    for x, px in law.items():
        for y, py in law.items():
            z = tuple(a * b for a, b in zip(x, y))
            product_law[z] = product_law.get(z, 0.0) + px * py
    for mask in range(1 << 5):
        subset = [i for i in range(5) if (mask >> i) & 1]
        lhs = moment(product_law, subset)
        rhs = moment(law, subset) ** 2
        assert abs(lhs - rhs) < 1e-12
        assert lhs >= -1e-12


def cyclic_sites(times, q):
    r = len(times)
    return tuple(
        times[i] + q[i] * (times[(i + 1) % r] - times[i]) for i in range(r)
    )


def check_homogeneous_internal_cloud() -> None:
    times = (0, 100, 10_000)
    sets = {}
    for q in product(range(4), repeat=3):
        sites = cyclic_sites(times, q)
        if len(set(sites)) == 3:
            sets.setdefault(tuple(sorted(sites)), []).append(q)
    assert tuple(sorted(times)) in sets
    assert (0, 0, 0) in sets[tuple(sorted(times))]
    assert (1, 1, 1) in sets[tuple(sorted(times))]
    # Internal shifts produce many genuinely new unordered top sets even
    # after all role labels have been removed.
    assert len(sets) > 20


def main() -> None:
    check_pure_top()
    check_coordinate_product_square()
    check_homogeneous_internal_cloud()
    print("R-566 homogeneous/Fourier-square ledgers: PASS")


if __name__ == "__main__":
    main()
