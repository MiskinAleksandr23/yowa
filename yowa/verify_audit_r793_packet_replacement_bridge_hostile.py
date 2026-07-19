#!/usr/bin/env python3
"""Independent hostile checks for the frozen R-793 bundle.

The checker rederives arbitrary-parity complement recursion, tests the
functional and marked identities on multi-term projective payloads, checks
all six endpoint gaps and exceptional-pair counts, verifies the formal
matching ledger, and exercises the odd/even quantifier firewall.  It does
not certify packet persistence, reader transport, the physical-diagonal
gate, or a multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r793_packet_replacement_bridge_audit.md"
AUDIT = ROOT / "audit_r793_packet_replacement_bridge_hostile.md"

PINNED = {
    "r793_packet_replacement_bridge_audit.md":
        "6d0a696f923a28ff1a6a56d7dba7fe71e3249a183809a442ca5aa8d822416785",
    "verify_r793_packet_replacement_bridge_audit.py":
        "fe92bcce53026fa99afc1ec316600439a31361687fbe448d63f9a741ea6ed251",
    "packet_replacement_bridge_r793.sha256":
        "2d7df23e7faed0026e5f4a341d85bbcafc62e5c2ba350303e3103a92a576e108",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def choose_sequence(parities: tuple[int, ...], strong: bool) -> tuple[int, ...]:
    sequence: list[int] = []
    for index, desired in enumerate(parities):
        multiplier = 4 if strong else 1
        threshold = multiplier * sum(sequence)
        candidate = threshold + 1 + (index % 3)
        while candidate <= threshold or candidate % 2 != desired:
            candidate += 1
        sequence.append(candidate)
    return tuple(sequence)


def total(sequence: tuple[int, ...], depth: int) -> int:
    return sum(sequence[:depth])


def parity(sequence: tuple[int, ...], depth: int) -> int:
    return total(sequence, depth) % 2


def middle(sequence: tuple[int, ...], depth: int) -> int:
    value = total(sequence, depth)
    return (value - value % 2) // 2


def address_table(sequence: tuple[int, ...], digits: int) -> dict[tuple[int, ...], int]:
    return {
        bits: sum(bit * scale for bit, scale in zip(bits, sequence[:digits]))
        for bits in product((0, 1), repeat=digits)
    }


def packet(sequence: tuple[int, ...], depth: int) -> tuple[int, ...]:
    midpoint = middle(sequence, depth)
    return tuple(sorted(midpoint - x for x in address_table(sequence, depth - 1).values()))


def child_shifts(sequence: tuple[int, ...], depth: int) -> tuple[int, int]:
    a = (
        sequence[depth]
        + parity(sequence, depth)
        - parity(sequence, depth + 1)
    ) // 2
    return a, a - sequence[depth - 1]


def check_arbitrary_parity_recursion() -> tuple[tuple[int, ...], ...]:
    parity_patterns = tuple(product((0, 1), repeat=6))
    weak_sequences = tuple(choose_sequence(pattern, False) for pattern in parity_patterns)
    strong_sequences = tuple(choose_sequence(pattern, True) for pattern in parity_patterns)

    for sequence in weak_sequences + strong_sequences:
        multiplier = 4 if sequence in strong_sequences else 1
        assert all(
            value > multiplier * sum(sequence[:index])
            for index, value in enumerate(sequence)
        )
        for depth in range(1, len(sequence)):
            eps = parity(sequence, depth)
            eps_next = parity(sequence, depth + 1)
            a, b = child_shifts(sequence, depth)
            assert 2 * a + eps_next - eps == sequence[depth]
            assert 2 * b + eps_next - eps == sequence[depth] - 2 * sequence[depth - 1]
            assert a - b == sequence[depth - 1]

            predicted = tuple(sorted(
                tuple(k + a for k in packet(sequence, depth))
                + tuple(k + b for k in packet(sequence, depth))
            ))
            assert predicted == packet(sequence, depth + 1)
            assert len(predicted) == len(set(predicted)) == 2**depth

            old_total = total(sequence, depth)
            new_total = total(sequence, depth + 1)
            for x in address_table(sequence, depth - 1).values():
                parent = (x, old_total - x)
                zero = (x, new_total - x)
                one = (
                    x + sequence[depth - 1],
                    new_total - sequence[depth - 1] - x,
                )
                assert zero[0] == parent[0]
                assert zero[1] - parent[1] == sequence[depth]
                assert one[0] - parent[0] == sequence[depth - 1]
                assert one[1] - parent[1] == sequence[depth] - sequence[depth - 1]

    for sequence in strong_sequences:
        for depth in range(1, len(sequence)):
            assert sequence[depth] - 2 * sequence[depth - 1] > 2 * sequence[depth - 1]
    return strong_sequences[:4]


Vector = tuple[Fraction, ...]
Term = tuple[Vector, Vector]
Payload = tuple[Term, ...]


def move(vector: Vector, exponent: int) -> Vector:
    size = len(vector)
    return tuple(vector[(index + exponent) % size] for index in range(size))


def amplitude(payload: Payload, k: int, offset: int) -> Vector:
    size = len(payload[0][0])
    answer = [Fraction(0) for _ in range(size)]
    for first, second in payload:
        left = move(first, -k)
        right = move(second, k + offset)
        for index in range(size):
            answer[index] += left[index] * right[index]
    return tuple(answer)


def translate_second(payload: Payload, exponent: int) -> Payload:
    return tuple((first, move(second, exponent)) for first, second in payload)


def centered_square(vector: Vector) -> Vector:
    squared = tuple(value * value for value in vector)
    mean = sum(squared, Fraction(0)) / len(squared)
    return tuple(value - mean for value in squared)


def response(payload: Payload, k: int, offset: int) -> Vector:
    return centered_square(amplitude(payload, k, offset))


def vector_average(vectors: tuple[Vector, ...]) -> Vector:
    return tuple(
        sum((value[index] for value in vectors), Fraction(0)) / len(vectors)
        for index in range(len(vectors[0]))
    )


def h_value(sequence: tuple[int, ...], depth: int, payload: Payload) -> Vector:
    return vector_average(tuple(
        response(payload, k, parity(sequence, depth))
        for k in packet(sequence, depth)
    ))


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def check_multiterm_functional_marked_recursion(
    sequences: tuple[tuple[int, ...], ...]
) -> None:
    size = 29
    payload: Payload = (
        (
            tuple(Fraction((3 * i + 2) % 11 - 5) for i in range(size)),
            tuple(Fraction((5 * i * i + 1) % 13 - 6) for i in range(size)),
        ),
        (
            tuple(Fraction((7 * i + 4) % 17 - 8) for i in range(size)),
            tuple(Fraction((2 * i * i + 9 * i + 3) % 19 - 9) for i in range(size)),
        ),
    )
    mark = tuple(Fraction((11 * i + 1) % 23 - 11) for i in range(size))

    for sequence in sequences:
        for depth in range(1, len(sequence)):
            eps = parity(sequence, depth)
            eps_next = parity(sequence, depth + 1)
            a, b = child_shifts(sequence, depth)
            q_zero = sequence[depth]
            q_one = sequence[depth] - 2 * sequence[depth - 1]

            for k in packet(sequence, depth):
                direct_zero = amplitude(payload, k + a, eps_next)
                rhs_zero = move(amplitude(translate_second(payload, q_zero), k, eps), -a)
                assert direct_zero == rhs_zero
                direct_one = amplitude(payload, k + b, eps_next)
                rhs_one = move(amplitude(translate_second(payload, q_one), k, eps), -b)
                assert direct_one == rhs_one

            lhs = h_value(sequence, depth + 1, payload)
            zero = move(h_value(sequence, depth, translate_second(payload, q_zero)), -a)
            one = move(h_value(sequence, depth, translate_second(payload, q_one)), -b)
            rhs = tuple((x + y) / 2 for x, y in zip(zero, one))
            assert lhs == rhs

            old_mid = middle(sequence, depth)
            new_mid = middle(sequence, depth + 1)
            scalar_lhs = inner(move(mark, -new_mid), lhs)
            scalar_rhs = (
                inner(move(mark, -old_mid), h_value(sequence, depth, translate_second(payload, q_zero)))
                + inner(
                    move(mark, -(old_mid + sequence[depth - 1])),
                    h_value(sequence, depth, translate_second(payload, q_one)),
                )
            ) / 2
            assert scalar_lhs == scalar_rhs


def check_separation_and_matching(sequences: tuple[tuple[int, ...], ...]) -> None:
    for sequence in sequences:
        for depth in range(2, len(sequence) + 1):
            table = address_table(sequence, depth - 1)
            c = total(sequence, depth)
            top_margin = sequence[depth - 1] - sum(sequence[:depth - 1])
            assert top_margin > 0
            gaps = tuple(c - 2 * x for x in table.values())
            assert len(gaps) == len(set(gaps)) == 2 ** (depth - 1)
            assert min(gaps) >= top_margin

            entries = tuple(table.items())
            for bits_x, x in entries:
                for bits_y, y in entries:
                    assert c - x - y >= top_margin
                    if bits_x == bits_y:
                        continue
                    newest = max(
                        index for index, (left, right) in enumerate(zip(bits_x, bits_y))
                        if left != right
                    )
                    same_margin = sequence[newest] - sum(sequence[:newest])
                    assert abs(x - y) >= same_margin
                    four = (x, c - x, y, c - y)
                    six = [abs(four[i] - four[j]) for i in range(4) for j in range(i)]
                    assert len(six) == 6
                    assert min(six) >= min(top_margin, same_margin)

            # Exact O_L(2^{-(d-1)}) near-pair count.
            radius = 100
            digits = depth - 1
            cutoff = next(
                (index for index in range(digits)
                 if sequence[index] - sum(sequence[:index]) > radius),
                digits,
            )
            near = sum(
                abs(x - y) <= radius
                for x in table.values() for y in table.values()
            )
            assert near <= 2 ** (digits + cutoff)

            full_size = 2**depth
            matching_size = len(gaps)
            pair_count = full_size * (full_size - 1) // 2
            assert matching_size == full_size // 2
            assert Fraction(matching_size**2, pair_count) == Fraction(
                full_size, 2 * (full_size - 1)
            )


def check_parity_quantifier_firewall() -> None:
    for threshold in (0, 17, 10**4):
        candidates = range(threshold + 1, threshold + 1001)
        riesz_good = {value for value in candidates if value % 2}
        formal_persist = {value for value in candidates if value % 2 == 0}
        assert riesz_good and formal_persist
        assert riesz_good.isdisjoint(formal_persist)
        assert all(Fraction(1 + (-1) ** value, 2) == 0 for value in riesz_good)
        assert all(Fraction(1 + (-1) ** value, 2) == 1 for value in formal_persist)

    odd_sequence = choose_sequence((1,) * 8, True)
    even_sequence = choose_sequence((0,) * 8, True)
    assert all(value % 2 for value in odd_sequence)
    assert all(value % 2 == 0 for value in even_sequence)


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "s_d-2s_(d-1)",
        "There is no registered assertion",
        "A_d intersect G_d !=empty",
        "quantifier interchange",
        "not a dynamical counterexample",
        "packet replacement still",
        "OPEN",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "PASS without repair",
        "all six pairwise gaps",
        "in-probability same-role escape",
        "multi-term projective",
        "logical quantifier",
        "No proof or counterexample",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "adaptive replacement of the inherited packet;                 PROVED",
        "uniform physical-diagonal/invariant-tail transfer;             PROVED",
        "R-793 proves the Rokhlin theorem",
        "odd/even continuation example is a dynamical counterexample",
    )
    for phrase in forbidden:
        assert phrase not in primary
        assert phrase not in audit


def main() -> None:
    check_pins()
    sequences = check_arbitrary_parity_recursion()
    check_multiterm_functional_marked_recursion(sequences)
    check_separation_and_matching(sequences)
    check_parity_quantifier_firewall()
    check_scope_contract()
    print("Hostile audit R793 packet-replacement bridge: PASS")
    print("Scope: recursion survives; persistence transport and diagonal release remain OPEN")


if __name__ == "__main__":
    main()
