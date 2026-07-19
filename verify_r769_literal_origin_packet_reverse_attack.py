#!/usr/bin/env python3
"""Exact checks for R-769C literal-origin packet reverse reduction."""

from __future__ import annotations

import hashlib
import itertools
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r769_literal_origin_packet_reverse_attack.md"
FROZEN = {
    "r766_graph_origin_reverse_ha_attack.md":
        "4c33ac3f80b22ae2d271fb980bd7a1c795da11c005bb636d14b917a25ddd3b27",
    "verify_r766_graph_origin_reverse_ha_attack.py":
        "8464e6e7499241b9ebc38e29637b41698284a31f9c104d7047abfb49ad95d8e5",
    "graph_origin_reverse_ha_attack_r766.sha256":
        "799c4dc664bbaa093361c569696646eed5626610754faf2960828f89af6683cd",
    "r767_corner_defect_root_cycle_attack.md":
        "843a46fa410a8082d9892155606d7ed46dd54563be9d192a8f8aee714ab83553",
    "verify_r767_corner_defect_root_cycle_attack.py":
        "233e8b52d51cc4a0bc666b7811476ce4095fec8b646bb0ced65ee117e6567d8f",
    "corner_defect_root_cycle_attack_r767.sha256":
        "59e39f65f95dc06fca0718f02e5fc3a6d5a0d5864b1216ef0b0f479faf587a35",
    "r767_two_order_hard_atom_transfer_attack.md":
        "1daca177c307ff5965e1f3cabdcaf77b07c4b166b8db2155977d5f3a516cb7f8",
    "verify_r767_two_order_hard_atom_transfer_attack.py":
        "baa888c1a1430ab6c388e63b7e4a557b99b048f29c9f6349cd0f5b53af9b1bd7",
    "two_order_hard_atom_transfer_attack_r767.sha256":
        "e3f687ad14fa03188c018bccde044e7d18a4ecf3844beaaea087f95d2f1c5f17",
    "r768_averaged_outer_scale_dirichlet_attack.md":
        "b2b4ea74e26e1d7711cc002894a29ca98cdcb0958a4ba0f718b88807cb9f7bbc",
    "verify_r768_averaged_outer_scale_dirichlet_attack.py":
        "6c47ffc2fdcdfb5ead90bfb9c2fe69a092ed72813cb4b165ef8b63486960e8c1",
    "averaged_outer_scale_dirichlet_attack_r768.sha256":
        "8aa1146980a565fefda42799cdb3a17c234fcd9391816a51b8a440a78bd77eb8",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_frozen_dependencies() -> None:
    for filename, expected in FROZEN.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "graph_origin_reverse_ha_attack_r766.sha256",
        "corner_defect_root_cycle_attack_r767.sha256",
        "two_order_hard_atom_transfer_attack_r767.sha256",
        "averaged_outer_scale_dirichlet_attack_r768.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest],
            cwd=ROOT,
            check=True,
            text=True,
            capture_output=True,
        )
    proc = subprocess.run(
        [sys.executable,
         str(ROOT / "verify_r768_averaged_outer_scale_dirichlet_attack.py")],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "PASS" in proc.stdout


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)]
                 for index in range(len(vector)))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def sub(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def check_cotranslation_identity_finite_cyclic() -> None:
    f = tuple(Fraction(value) for value in
              (3, -1, 4, -2, 6, 0, -5, 2, 7, -3, 1, 5, -4))
    z = tuple(Fraction(value) for value in
              (-2, 5, 1, -4, 3, 7, 0, -1, 6, -5, 2, 4, -3))
    phi = sub(shift(f, 2), shift(f, 7))
    target = inner(phi, z)
    for amount in (-100, -17, -1, 0, 8, 31, 205):
        assert inner(shift(phi, amount), shift(z, amount)) == target

    # Adding one common time to every occurrence leaves an invariant source
    # moment and all pairwise time gaps unchanged.
    colors = (
        tuple(Fraction(value) for value in (1, -1, 2, 0, 3, -2, 4, -3, 5, -4, 6, -5, 7)),
        tuple(Fraction(value) for value in (2, 1, -3, 4, 0, -2, 5, -1, 3, -4, 6, -5, 7)),
        tuple(Fraction(value) for value in (-1, 3, 0, -2, 4, 1, -4, 5, 2, -3, 6, -5, 7)),
    )
    times = (1, 4, 9)
    base_product = tuple(
        colors[0][(index + times[0]) % len(f)]
        * colors[1][(index + times[1]) % len(f)]
        * colors[2][(index + times[2]) % len(f)]
        for index in range(len(f))
    )
    base_moment = sum(base_product, Fraction(0)) / len(base_product)
    base_gaps = tuple(times[i] - times[j]
                      for i in range(len(times)) for j in range(len(times)))
    for amount in (-23, 6, 51):
        shifted_times = tuple(time + amount for time in times)
        shifted_product = tuple(
            colors[0][(index + shifted_times[0]) % len(f)]
            * colors[1][(index + shifted_times[1]) % len(f)]
            * colors[2][(index + shifted_times[2]) % len(f)]
            for index in range(len(f))
        )
        assert sum(shifted_product, Fraction(0)) / len(shifted_product) == base_moment
        shifted_gaps = tuple(shifted_times[i] - shifted_times[j]
                             for i in range(len(times)) for j in range(len(times)))
        assert shifted_gaps == base_gaps


Support = frozenset[int]
WalshVector = dict[Support, Fraction]


def translate_support(support: Support, amount: int) -> Support:
    return frozenset(value + amount for value in support)


def translate_walsh(vector: WalshVector, amount: int) -> WalshVector:
    return {translate_support(support, amount): coefficient
            for support, coefficient in vector.items()}


def walsh_vector_inner(left: WalshVector, right: WalshVector) -> Fraction:
    return sum(
        coefficient * right.get(support, Fraction(0))
        for support, coefficient in left.items()
    )


def check_packet_reverse_equivalence_and_full_rank() -> None:
    leaf: WalshVector = {
        frozenset((0,)): Fraction(1),
        frozenset((7,)): Fraction(-1),
    }
    tail: WalshVector = {frozenset((0,)): Fraction(1)}
    target = walsh_vector_inner(leaf, tail)
    assert target == 1

    for packet_size in (1, 2, 5, 19, 61):
        shifts = tuple(100 * index for index in range(packet_size))
        leaves = tuple(translate_walsh(leaf, amount) for amount in shifts)
        tails = tuple(translate_walsh(tail, amount) for amount in shifts)
        coefficients = tuple(walsh_vector_inner(left, right)
                             for left, right in zip(leaves, tails))
        assert coefficients == (target,) * packet_size
        assert sum((value * value for value in coefficients), Fraction(0)) == packet_size
        assert sum((value * value for value in coefficients), Fraction(0)) / packet_size == target * target

        # The tail family is exactly orthonormal, hence has rank M despite
        # coming from one common Bernoulli source/gauge orbit.
        gram = tuple(
            tuple(walsh_vector_inner(left, right) for right in tails)
            for left in tails
        )
        assert gram == tuple(
            tuple(Fraction(int(i == j)) for j in range(packet_size))
            for i in range(packet_size)
        )

        # Pulling every branch back to the common frame makes both the tail
        # and the leaf identical, not an orthogonal leaf packet.
        pulled_leaves = tuple(translate_walsh(vector, -amount)
                              for vector, amount in zip(leaves, shifts))
        pulled_tails = tuple(translate_walsh(vector, -amount)
                             for vector, amount in zip(tails, shifts))
        assert all(vector == leaf for vector in pulled_leaves)
        assert all(vector == tail for vector in pulled_tails)


def xor_all(supports: tuple[Support, ...]) -> Support:
    result: Support = frozenset()
    for support in supports:
        result ^= support
    return result


def base_character_sets(arity: int) -> tuple[Support, ...]:
    if arity % 2 == 0:
        return tuple(frozenset((0,)) for _ in range(arity))
    return (
        frozenset((0,)),
        frozenset((1,)),
        frozenset((0, 1)),
    ) + tuple(frozenset((2,)) for _ in range(arity - 3))


def check_literal_graph_moving_packet() -> None:
    for arity in range(5, 11):
        base = base_character_sets(arity)
        assert all(base)
        assert xor_all(base) == frozenset()
        n = 37
        for branch_shift in (0, 100, 1000, 10_000):
            diagonal = tuple(
                translate_support(base[axis], branch_shift - axis * n + axis * n)
                for axis in range(arity)
            )
            assert xor_all(diagonal) == frozenset()

            far_m = n + 10_000
            far = tuple(
                translate_support(base[axis],
                                  branch_shift - axis * n + axis * far_m)
                for axis in range(arity)
            )
            assert all(far[left].isdisjoint(far[right])
                       for left, right in itertools.combinations(range(arity), 2))
            assert xor_all(far)


def character(mask: int, value: int) -> int:
    return -1 if ((mask & value).bit_count() % 2) else 1


def function_from_fourier(coefficients: dict[int, Fraction], dimension: int) -> Vector:
    return tuple(
        sum((coefficient * character(mask, value)
             for mask, coefficient in coefficients.items()), Fraction(0))
        for value in range(1 << dimension)
    )


def check_parity_conditional_fourier_formula() -> None:
    dimension = 3
    group_size = 1 << dimension
    remote_count = 4
    coefficient_lists = (
        {1: Fraction(1, 2), 3: Fraction(-2, 3), 6: Fraction(1, 5)},
        {1: Fraction(-3, 7), 2: Fraction(4, 9), 6: Fraction(2, 5)},
        {1: Fraction(5, 8), 4: Fraction(-1, 3), 6: Fraction(3, 10)},
        {1: Fraction(-2, 11), 5: Fraction(7, 12), 6: Fraction(-4, 13)},
    )
    functions = tuple(function_from_fourier(coefficients, dimension)
                      for coefficients in coefficient_lists)
    for root in range(group_size):
        total = Fraction(0)
        count = 0
        for prefix in itertools.product(range(group_size),
                                        repeat=remote_count - 1):
            last = root
            for value in prefix:
                last ^= value
            remote = prefix + (last,)
            total += product_fraction(
                functions[index][value]
                for index, value in enumerate(remote)
            )
            count += 1
        direct = total / count
        predicted = sum(
            (product_fraction(coefficients.get(mask, Fraction(0))
                              for coefficients in coefficient_lists)
             * character(mask, root)
             for mask in range(group_size)),
            Fraction(0),
        )
        assert direct == predicted


def product_fraction(values) -> Fraction:
    result = Fraction(1)
    for value in values:
        result *= value
    return result


def edge_spectrum(left_window: tuple[int, ...],
                  right_window: tuple[int, ...]) -> set[Support]:
    left_supports = tuple(
        frozenset(value for index, value in enumerate(left_window)
                  if mask & (1 << index))
        for mask in range(1, 1 << len(left_window))
    )
    right_supports = tuple(
        frozenset(value for index, value in enumerate(right_window)
                  if mask & (1 << index))
        for mask in range(1, 1 << len(right_window))
    )
    return {left | right for left in left_supports for right in right_supports}


def check_typed_root_cycle_kills_parity() -> None:
    # Exhaust all derangements through arity seven.  After identifying the
    # first Q matching with the identity, a second matching is a derangement
    # pi and P-edge i has Q endpoints {i,pi(i)}.  Every Q degree is two.
    for arity in range(5, 8):
        labels = tuple(range(arity))
        for permutation in itertools.permutations(labels):
            if any(permutation[index] == index for index in labels):
                continue
            edges = tuple(frozenset((index, permutation[index]))
                          for index in labels)
            degrees = Counter(label for edge in edges for label in edge)
            assert set(degrees.values()) == {2}
            for distinguished in labels:
                remote_edges = tuple(edge for index, edge in enumerate(edges)
                                     if index != distinguished)
                common_labels = set(remote_edges[0])
                for edge in remote_edges[1:]:
                    common_labels.intersection_update(edge)
                assert not common_labels

    for arity in range(5, 13):
        windows = {
            label: (100 * label + 1, 100 * label + 2)
            for label in range(arity)
        }
        # Connected transverse root cycle: edge i joins i and i-1.
        edges = tuple((index, (index - 1) % arity)
                      for index in range(arity))
        remote_edges = edges[1:]
        spectra = tuple(edge_spectrum(windows[left], windows[right])
                        for left, right in remote_edges)
        common_supports = set(spectra[0])
        for spectrum in spectra[1:]:
            common_supports.intersection_update(spectrum)
        assert not common_supports
        assert all(frozenset() not in spectrum for spectrum in spectra)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "literal-origin packet reverse reduction and typed-parity audit",
        "finite simultaneous graph spatialization",
        "r766_graph_origin_reverse_ha_attack.md:80",
        "Proposition 2.1 (packet estimate reverse equivalence)",
        "M|D_n|^2",
        "separated leaves + adaptive tails",
        "span therefore has dimension `M`",
        "One literal graph row still has moving-packet nonuniformity",
        "Typed parity joining kills the physical root-cycle tail",
        "V_par h_n=0",
        "not generated by one transverse root-cycle chart",
        "`G_anchored-origin-frame-retention`",
        "No nonproduct graph cluster, graph-origin counterexample, or proof of multiple mixing",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker

    forbidden = (
        "literal origin proves the packet bound",
        "the parity joining is a physical root-cycle counterexample",
        "g_anchored-origin-frame-retention is proved",
        "a nonproduct literal graph cluster is constructed",
        "multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_frozen_dependencies()
    check_cotranslation_identity_finite_cyclic()
    check_packet_reverse_equivalence_and_full_rank()
    check_literal_graph_moving_packet()
    check_parity_conditional_fourier_formula()
    check_typed_root_cycle_kills_parity()
    check_scope_text()
    print("R-769C literal-origin packet reverse attack: PASS")
    print("unanchored packet energy: EXACTLY EQUIVALENT TO ORIGINAL DEFECT")
    print("one literal row -> rank/correlation/variation gain: NO")
    print("typed Bernoulli parity root-cycle coefficient: DECAYS")
    print("anchored origin frame retention: OPEN")


if __name__ == "__main__":
    main()
