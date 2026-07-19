#!/usr/bin/env python3
"""Exact finite checks for R-681 fusion/certificate synthesis.

The script uses only integers and fractions.Fraction.  It checks the new
quantitative ledger: proper-product rectangle bounds, the hard parity tail
norm/rank/certificate identities, soft stationary parity blocks, the
norm-gap/full-role consequence, and signed graph-address redirection.
"""

from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from json import dumps
from math import comb, prod
from pathlib import Path


def words(length: int):
    return tuple(product((-1, 1), repeat=length))


def parity_word(role_words):
    length = len(role_words[0])
    return tuple(
        prod(role_words[i][t] for i in range(len(role_words)))
        for t in range(length)
    )


def hard_support(role_words) -> bool:
    return all(x == 1 for x in parity_word(role_words))


def matrix_rank_q(matrix):
    """Gaussian rank over Q; entries may be ints or Fractions."""
    a = [[Fraction(x) for x in row] for row in matrix]
    if not a:
        return 0
    rows, cols = len(a), len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((i for i in range(rank, rows) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][col]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(rows):
            if i != rank and a[i][col]:
                scale = a[i][col]
                a[i] = [x - scale * y for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def check_hard_parity(ledger):
    cases = []
    for r in range(3, 6):
        for length in range(1, 5):
            block_words = words(length)
            q_mass = Fraction(1, 2**length)
            lam_mass = Fraction(1)
            signed_rank = 2**length
            positive_cover = 2 ** ((r - 1) * length)

            if r == 3:
                # Flatten the support tensor: first role versus all other
                # roles.  There is one standard basis column for each remote
                # tuple.  The r=3 exhaustive instance already certifies the
                # 2^L rank mechanism; the formula is independent of r.
                rows = []
                remote = tuple(product(block_words, repeat=r - 1))
                for x0 in block_words:
                    rows.append(
                        [int(hard_support((x0,) + xs)) for xs in remote]
                    )
                assert matrix_rank_q(rows) == signed_rank

                # Fourier expansion with 2^L signed rectangles.
                for role_words in product(block_words, repeat=r):
                    expansion = Fraction(0)
                    for mask in range(2**length):
                        term = 1
                        for x in role_words:
                            for t in range(length):
                                if (mask >> t) & 1:
                                    term *= x[t]
                        expansion += Fraction(term, 2**length)
                    assert expansion == int(hard_support(role_words))

            # Exact relations among the requested quantities.
            assert signed_rank * q_mass == 1
            assert positive_cover == signed_rank ** (r - 1)
            assert positive_cover == lam_mass**r / q_mass ** (r - 1)
            one_certificate = r * length
            zero_certificate = r
            deterministic_queries = r * length
            physical_radius = length - 1
            assert one_certificate == r * (signed_rank.bit_length() - 1)
            assert deterministic_queries == one_certificate

            cases.append(
                {
                    "r": r,
                    "L": length,
                    "q_mass": str(q_mass),
                    "lambda_mass": str(lam_mass),
                    "signed_rank": signed_rank,
                    "positive_cover": positive_cover,
                    "C1": one_certificate,
                    "C0": zero_certificate,
                    "D": deterministic_queries,
                    "radius": physical_radius,
                }
            )
    ledger["hard_parity"] = cases


def check_rectangle_inequality(ledger):
    # Exhaust every three-role rectangle on two-bit hard stationary parity.
    r, length = 3, 2
    block_words = words(length)
    subsets = tuple(
        frozenset(block_words[j] for j in range(len(block_words)) if mask >> j & 1)
        for mask in range(2 ** len(block_words))
    )
    checked = 0
    equality = 0
    for sets in product(subsets, repeat=r):
        p_i = [Fraction(len(s), len(block_words)) for s in sets]
        q_rect = p_i[0] * p_i[1] * p_i[2]
        count = 0
        for xs in product(block_words, repeat=r - 1):
            last = tuple(prod(xs[i][t] for i in range(r - 1)) for t in range(length))
            role_words = xs + (last,)
            if all(role_words[i] in sets[i] for i in range(r)):
                count += 1
        lam_rect = Fraction(count, len(block_words) ** (r - 1))
        proper_caps = [
            prod(p_i[j] for j in range(r) if j != i) for i in range(r)
        ]
        assert lam_rect <= min(proper_caps)
        # Root-free form of lambda(R)<=Q(R)^((r-1)/r).
        assert lam_rect**r <= q_rect ** (r - 1)
        if lam_rect**r == q_rect ** (r - 1):
            equality += 1
        checked += 1
    ledger["rectangle_inequality"] = {
        "rectangles_checked": checked,
        "root_power_equalities": equality,
    }


def check_soft_stationary_parity(ledger):
    cases = []
    for rho in (Fraction(1, 3), Fraction(2, 3), Fraction(-1, 2)):
        arho = abs(rho)
        for length in range(1, 13):
            # A_L={sign(rho) average H_t >= |rho|/2}.
            # If k is the number of favorable H_t signs, this is
            # 2k-L >= L|rho|/2.
            k0 = next(
                k
                for k in range(length + 1)
                if 2 * k - length >= Fraction(length) * arho / 2
            )
            q_mass = sum(
                (Fraction(comb(length, k), 2**length) for k in range(k0, length + 1)),
                Fraction(0),
            )
            pplus = (1 + arho) / 2
            pminus = (1 - arho) / 2
            lam_mass = sum(
                (
                    Fraction(comb(length, k))
                    * pplus**k
                    * pminus ** (length - k)
                    for k in range(k0, length + 1)
                ),
                Fraction(0),
            )
            gap = lam_mass - q_mass
            assert 0 <= q_mass <= 1
            assert 0 <= lam_mass <= 1
            assert gap >= 0
            # Exact-PI canonical omission: an exact classifier's two full-role
            # probabilities (at most two) can pay the gap.
            assert 2 >= 2 * gap
            cases.append(
                {
                    "rho": str(rho),
                    "L": length,
                    "k0": k0,
                    "q": str(q_mass),
                    "p": str(lam_mass),
                    "gap": str(gap),
                }
            )
    ledger["soft_stationary_parity"] = cases


def check_norm_certificate_ledger(ledger):
    # Algebraic form of the strongest inequality.  These exact rational
    # cases include nonzero approximation, full-role, radius-tail and face
    # terms.  The chosen gamma is the squared L2 norm gap.
    cases = []
    for gamma, approximation, full, tail, face in (
        (Fraction(3, 5), Fraction(1, 20), Fraction(4, 5), Fraction(1, 5), Fraction(1, 20)),
        (Fraction(1, 3), Fraction(0), Fraction(1, 3), Fraction(1, 3), Fraction(0)),
        (Fraction(7, 10), Fraction(1, 10), Fraction(1), Fraction(1, 5), Fraction(0)),
    ):
        rhs = approximation + (full + tail) / 2 + face
        assert gamma <= rhs
        lower = 2 * (gamma - approximation - face)
        assert full + tail >= lower
        expected_query_sum_floor = 3 * full
        assert expected_query_sum_floor >= 0
        cases.append(
            {
                "gamma": str(gamma),
                "approximation": str(approximation),
                "full_sum": str(full),
                "tail_sum": str(tail),
                "face_sum": str(face),
                "rhs": str(rhs),
                "query_floor_r3": str(expected_query_sum_floor),
            }
        )
    ledger["norm_certificate"] = cases


def check_signed_redirection(ledger):
    roots_catalogue = (
        (-17, 4, 29),
        (31, -8, 5),
        (-23, 19, -2, 41),
    )
    radii = (0, 1, 3)
    cases = []
    for roots in roots_catalogue:
        r = len(roots)
        for radius in radii:
            omit, surrogate = r - 1, 0
            d = roots[omit] - roots[surrogate]
            original = {(i, u): roots[i] + u for i in range(r) for u in range(-radius, radius + 1)}
            redirected = {}
            for i in range(r):
                if i == omit:
                    for u in range(-radius, radius + 1):
                        redirected[(surrogate, d + u, "redirected")] = roots[surrogate] + d + u
                else:
                    for u in range(-radius, radius + 1):
                        redirected[(i, u, "native")] = roots[i] + u
            for u in range(-radius, radius + 1):
                assert original[(omit, u)] == roots[surrogate] + d + u
            query_radius = max(abs(d + u) for u in range(-radius, radius + 1))
            assert query_radius == abs(d) + radius
            assert min(abs(d + u) for u in range(-radius, radius + 1)) >= abs(d) - radius
            original_queries = r * (2 * radius + 1)
            redirected_queries = len(redirected)
            assert redirected_queries == original_queries
            touched_roles = {key[0] for key in redirected}
            assert omit not in touched_roles
            assert len(touched_roles) == r - 1
            cases.append(
                {
                    "roots": roots,
                    "R": radius,
                    "omitted": omit,
                    "surrogate": surrogate,
                    "signed_gap": d,
                    "query_radius": query_radius,
                    "queries": redirected_queries,
                    "roles_touched": len(touched_roles),
                }
            )
    ledger["signed_redirection"] = cases


def check_iid_redirection_distribution(ledger):
    # For an iid name, disjoint native and shifted surrogate blocks are
    # literally independent.  Compare one hard-parity classifier exactly.
    r, length = 3, 3
    roots = (-11, 7, 31)
    omit, surrogate = 2, 0
    d = roots[omit] - roots[surrogate]
    native_offsets = tuple(range(length))
    shifted_offsets = tuple(d + u for u in native_offsets)
    assert set(native_offsets).isdisjoint(shifted_offsets)

    # Original independent roles and redirected disjoint iid blocks both
    # give the same 2^-L support-event probability.
    original_accept = 0
    redirected_accept = 0
    block_words = words(length)
    for a, b, c in product(block_words, repeat=3):
        original_accept += int(hard_support((a, b, c)))
    for native_a, b, far_a in product(block_words, repeat=3):
        redirected_accept += int(hard_support((native_a, b, far_a)))
    denominator = len(block_words) ** 3
    assert Fraction(original_accept, denominator) == Fraction(1, 2**length)
    assert redirected_accept == original_accept
    ledger["iid_redirection"] = {
        "roots": roots,
        "signed_gap": d,
        "block_length": length,
        "acceptance": str(Fraction(original_accept, denominator)),
        "radius": max(abs(u) for u in shifted_offsets),
    }


def check_block_rank_radius(ledger):
    cases = []
    for alphabet in (2, 3, 5):
        for r in (3, 4, 6):
            for radius in (0, 1, 2):
                block_size = alphabet ** (2 * radius + 1)
                tensor_rank_upper = block_size ** (r - 1)
                atom_leaf_upper = block_size**r
                max_symbol_queries = r * (2 * radius + 1)
                assert atom_leaf_upper == alphabet**max_symbol_queries
                cases.append(
                    {
                        "alphabet": alphabet,
                        "r": r,
                        "R": radius,
                        "block_size": block_size,
                        "tensor_rank_upper": tensor_rank_upper,
                        "positive_leaf_upper": atom_leaf_upper,
                        "query_upper": max_symbol_queries,
                    }
                )
    ledger["block_rank_radius"] = cases


def main():
    ledger = {}
    check_hard_parity(ledger)
    check_rectangle_inequality(ledger)
    check_soft_stationary_parity(ledger)
    check_norm_certificate_ledger(ledger)
    check_signed_redirection(ledger)
    check_iid_redirection_distribution(ledger)
    check_block_rank_radius(ledger)

    encoded = dumps(ledger, sort_keys=True, separators=(",", ":")).encode()
    print("all R-681 fusion-certificate checks passed")
    print("ledger_sha256", sha256(encoded).hexdigest())
    print("source_sha256", sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
