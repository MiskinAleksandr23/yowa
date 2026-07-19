#!/usr/bin/env python3
"""Finite exact checks for the R673 Ramsey--de Finetti WIP."""

from itertools import combinations, product
from math import prod


def parity_directing_test(r: int, branches: int = 2) -> None:
    """Enumerate the latent-parity law and its <=r-1 moments."""
    d = r - 1
    variables = [("A", 0, 0)] + [
        ("Y", b, i) for b in range(branches) for i in range(d)
    ]
    atoms = []
    # A and the first d-1 signs in every branch are independent fair;
    # the final sign is fixed by parity=A.
    for raw in product((-1, 1), repeat=1 + branches * (d - 1)):
        A = raw[0]
        pos = 1
        ys = []
        for _ in range(branches):
            head = list(raw[pos : pos + d - 1])
            pos += d - 1
            tail = A
            for z in head:
                tail *= z
            ys.append(head + [tail])
        atoms.append((A, ys))

    def value(atom, var):
        A, ys = atom
        return A if var[0] == "A" else ys[var[1]][var[2]]

    # Fair signs are jointly independent iff every nonempty Walsh
    # moment vanishes.
    for size in range(1, d + 1):
        for subset in combinations(variables, size):
            moment = sum(
                prod(value(atom, var) for var in subset) for atom in atoms
            )
            assert moment == 0, (r, subset, moment)

    for b in range(branches):
        defect = sum(
            A * prod(ys[b]) for A, ys in atoms
        ) / len(atoms)
        assert defect == 1


def xor_sum(sets):
    out = set()
    for s in sets:
        out.symmetric_difference_update(s)
    return out


def shifted(s, n):
    return {x + n for x in s}


def lane_supports(target, seeds):
    """Walsh supports with one prescribed full-role relation."""
    r = len(target)
    d = r - 1
    supports = [{seeds[i] - target[i]} for i in range(d)]
    supports.append({seeds[i] - target[d] for i in range(d)})
    return supports


def support_is_clean(supports, rows, lane_index):
    r = len(supports)
    roles = range(r)
    for k, row in enumerate(rows):
        for size in range(1, r + 1):
            for subset in combinations(roles, size):
                relation = not xor_sum(
                    shifted(supports[i], row[i]) for i in subset
                )
                wanted = k == lane_index and size == r
                if relation != wanted:
                    return False
    return True


def find_lane_supports(rows, lane_index):
    # A deterministic search is enough because only finitely many affine
    # collision equations are forbidden.
    d = len(rows[0]) - 1
    for scale in range(11, 500):
        seeds = [
            (i + 1) * scale * scale + (i * i + 3) * scale + 7 * i
            for i in range(d)
        ]
        supports = lane_supports(rows[lane_index], seeds)
        if support_is_clean(supports, rows, lane_index):
            return supports
    raise AssertionError(("support search failed", lane_index))


def finite_bernoulli_catalogue_test() -> None:
    rows = [
        (0, 17, -31, 52),
        (0, -43, 71, 19),
        (0, 101, -66, 137),
    ]
    K = len(rows)
    r = len(rows[0])
    lanes = [find_lane_supports(rows, ell) for ell in range(K)]

    # Expand the product of averaged lane readers.  Independence of the
    # Bernoulli lanes says a term survives precisely when every lane has
    # empty XOR support.
    for k, row in enumerate(rows):
        survivors = []
        for assignment in product(range(K), repeat=r):
            ok = True
            for ell in range(K):
                role_set = [i for i, a in enumerate(assignment) if a == ell]
                if role_set and xor_sum(
                    shifted(lanes[ell][i], row[i]) for i in role_set
                ):
                    ok = False
                    break
            if ok:
                survivors.append(assignment)
        assert survivors == [(k,) * r], (k, survivors)
        assert len(survivors) / (K**r) == K ** (-r)


def process_parity_transport_test() -> None:
    """Check (7.3) on a finite time window by exact enumeration."""
    d = 3
    times = (-7, 0, 5)
    # Conditional on a fixed anchor word, the first d-1 role signs are
    # independent at every time and the last one closes the parity cell.
    for anchor_word in product((-1, 1), repeat=len(times)):
        A = dict(zip(times, anchor_word))
        atoms = []
        for raw in product((-1, 1), repeat=(d - 1) * len(times)):
            pos = 0
            y = [[None for _ in times] for _ in range(d)]
            for ti, t in enumerate(times):
                for i in range(d - 1):
                    y[i][ti] = raw[pos]
                    pos += 1
                y[d - 1][ti] = A[t] * prod(y[i][ti] for i in range(d - 1))
            atoms.append(y)

        def top_at(role_times):
            time_index = {t: i for i, t in enumerate(times)}
            return sum(
                prod(y[i][time_index[role_times[i]]] for i in range(d))
                for y in atoms
            ) / len(atoms)

        assert top_at((0, 0, 0)) == A[0]
        assert top_at((-7, 5, 0)) == 0
        assert top_at((5, 5, -7)) == 0


def main() -> None:
    for r in range(3, 7):
        parity_directing_test(r)
    finite_bernoulli_catalogue_test()
    process_parity_transport_test()
    print("R673 finite checks: PASS")


if __name__ == "__main__":
    main()
