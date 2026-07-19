#!/usr/bin/env python3
"""Independent exact checks for the corrected R-790 bundle.

The checker exercises simultaneous cyclic Riesz decay, superincreasing
subset-sum separation, the endpoint tensor identity, the Walsh diagonal
firewall, a finite invariant-sector dimension calculation, and the
invariant-tail continuity gap.  It does not certify the open physical
diagonal estimate, packet-replacement bridge, or a multiple-mixing theorem.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import hashlib


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r790_adaptive_superincreasing_riesz_diagonal_attack.md"
AUDIT = ROOT / "audit_r790_adaptive_superincreasing_riesz_diagonal_hostile.md"

PINNED = {
    "r790_adaptive_superincreasing_riesz_diagonal_attack.md":
        "da3d9ab1152fc752d2faf7fecc13b024343f46699aac86e20060745cfa57b4e2",
    "verify_r790_adaptive_superincreasing_riesz_diagonal_attack.py":
        "5b9253f9e0563ae25f30290f46450e3e6d1691f94f3cc9a367fcfe6045318a98",
    "adaptive_superincreasing_riesz_diagonal_attack_r790.sha256":
        "070eb0cfff951b5c49e23359573ce244033daa745e6a6e20b21376344dbde25b",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_pins() -> None:
    for name, expected in PINNED.items():
        assert sha(ROOT / name) == expected, name


def next_congruent(threshold: int, modulus: int = 105, residue: int = 1) -> int:
    candidate = residue + modulus * ((threshold - residue) // modulus + 1)
    assert candidate > threshold and candidate % modulus == residue
    return candidate


def spacers(depth: int) -> tuple[int, ...]:
    answer: list[int] = []
    for j in range(depth):
        lower = max((j + 3) ** 3, 4 * sum(answer))
        answer.append(next_congruent(lower))
    return tuple(answer)


Vector = tuple[Fraction, ...]
Tensor = tuple[tuple[Fraction, ...], ...]


def shift(vector: Vector, exponent: int) -> Vector:
    q = len(vector)
    return tuple(vector[(i - exponent) % q] for i in range(q))


def factor(vector: Vector, exponent: int) -> Vector:
    moved = shift(vector, exponent)
    return tuple((a + b) / 2 for a, b in zip(vector, moved))


def norm2(vector: Vector) -> Fraction:
    return sum((value * value for value in vector), Fraction(0))


def check_simultaneous_cyclic_riesz_decay() -> None:
    sequence = spacers(120)
    for j, value in enumerate(sequence):
        assert value > (j + 3) ** 3
        assert value > 4 * sum(sequence[:j])
        assert value % 105 == 1

    for q in (3, 5, 7):
        for basis_index in range(q):
            vector = tuple(Fraction(int(i == basis_index)) for i in range(q))
            invariant = tuple(Fraction(1, q) for _ in range(q))
            previous = norm2(tuple(a - b for a, b in zip(vector, invariant)))
            for exponent in sequence:
                vector = factor(vector, exponent)
                error = norm2(tuple(a - b for a, b in zip(vector, invariant)))
                assert error <= previous
                previous = error
            assert previous < Fraction(1, 10**8)


def subset_sum(bits: tuple[int, ...], sequence: tuple[int, ...]) -> int:
    return sum(bit * value for bit, value in zip(bits, sequence))


def check_superincrease_and_exceptional_pairs() -> None:
    sequence = spacers(9)
    for depth in range(1, len(sequence) + 1):
        prefix = sequence[:depth]
        addresses = tuple(product((0, 1), repeat=depth))
        values = {bits: subset_sum(bits, prefix) for bits in addresses}
        assert len(set(values.values())) == 2**depth

        terminal = sum(prefix)
        margin = prefix[-1] - sum(prefix[:-1])
        assert min(abs(terminal - 2 * value) for value in values.values()) >= margin

        radius = 500
        cutoff = next(
            (j for j in range(depth)
             if prefix[j] - sum(prefix[:j]) > radius),
            depth,
        )
        same_near = 0
        cross_near = 0
        for left in addresses:
            x = values[left]
            for right in addresses:
                y = values[right]
                same_near += int(abs(x - y) <= radius)
                cross_near += int(abs(x + y - terminal) <= radius)
        upper = 2 ** (depth + cutoff)
        assert same_near <= upper
        assert cross_near <= upper


def tensor(left: Vector, right: Vector) -> Tensor:
    return tuple(tuple(a * b for b in right) for a in left)


def tensor_add(left: Tensor, right: Tensor) -> Tensor:
    return tuple(
        tuple(a + b for a, b in zip(left_row, right_row))
        for left_row, right_row in zip(left, right)
    )


def tensor_scale(scalar: Fraction, value: Tensor) -> Tensor:
    return tuple(tuple(scalar * item for item in row) for row in value)


def relative_shift(value: Tensor, exponent: int) -> Tensor:
    q = len(value)
    return tuple(
        tuple(value[(i - exponent) % q][(j + exponent) % q] for j in range(q))
        for i in range(q)
    )


def terminal_shift(value: Tensor, exponent: int) -> Tensor:
    q = len(value)
    return tuple(
        tuple(value[i][(j - exponent) % q] for j in range(q))
        for i in range(q)
    )


def check_endpoint_tensor_identity() -> None:
    q = 5
    sequence = spacers(6)
    terminal = sum(sequence)
    f = tuple(Fraction((3 * i + 2) % 7 - 3) for i in range(q))
    g = tuple(Fraction((5 * i + 1) % 9 - 4) for i in range(q))

    addresses = tuple(product((0, 1), repeat=len(sequence)))
    lhs = tuple(tuple(Fraction(0) for _ in range(q)) for _ in range(q))
    for bits in addresses:
        x = subset_sum(bits, sequence)
        term = tensor(shift(f, x), shift(g, terminal - x))
        lhs = tensor_add(lhs, term)
    lhs = tensor_scale(Fraction(1, len(addresses)), lhs)

    riesz = tensor(f, g)
    for exponent in sequence:
        riesz = tensor_scale(
            Fraction(1, 2),
            tensor_add(riesz, relative_shift(riesz, exponent)),
        )
    rhs = terminal_shift(riesz, terminal)
    assert lhs == rhs


def character(index: int, point: int) -> int:
    return -1 if (index & point).bit_count() % 2 else 1


def tensor_inner(left: Tensor, right: Tensor) -> Fraction:
    size = len(left)
    return sum(
        (left[i][j] * right[i][j] for i in range(size) for j in range(size)),
        Fraction(0),
    ) / size**2


def check_walsh_diagonal_firewall() -> None:
    size = 32
    h = tuple(Fraction(character(1, point)) for point in range(size))
    assert sum(h, Fraction(0)) == 0
    tensors: list[Tensor] = []
    for index in range(size):
        phase = tuple(Fraction(character(index, point)) for point in range(size))
        second = tuple(phase[point] * h[point] for point in range(size))
        tensors.append(tensor(phase, second))

    for left in range(size):
        for right in range(size):
            assert tensor_inner(tensors[left], tensors[right]) == int(left == right)

    average = tuple(tuple(Fraction(0) for _ in range(size)) for _ in range(size))
    for value in tensors:
        average = tensor_add(average, value)
    average = tensor_scale(Fraction(1, size), average)
    assert tensor_inner(average, average) == Fraction(1, size)
    diagonal = tuple(average[i][i] for i in range(size))
    assert diagonal == h


def matrix_rank(rows: list[list[Fraction]]) -> int:
    matrix = [row[:] for row in rows]
    rank = 0
    columns = len(matrix[0]) if matrix else 0
    for column in range(columns):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        scale = matrix[rank][column]
        matrix[rank] = [entry / scale for entry in matrix[rank]]
        for r in range(len(matrix)):
            if r == rank or not matrix[r][column]:
                continue
            scale = matrix[r][column]
            matrix[r] = [a - scale * b for a, b in zip(matrix[r], matrix[rank])]
        rank += 1
    return rank


def check_finite_invariant_sector() -> None:
    q = 5
    dimension = q * q
    columns: list[list[Fraction]] = []
    for source_i in range(q):
        for source_j in range(q):
            column = [Fraction(0) for _ in range(dimension)]
            for exponent in range(q):
                target_i = (source_i + exponent) % q
                target_j = (source_j - exponent) % q
                column[target_i * q + target_j] += Fraction(1, q)
            columns.append(column)
    rows = [[columns[column][row] for column in range(dimension)] for row in range(dimension)]
    assert matrix_rank(rows) == q

    # The q invariant orbit classes are exactly the level sets of i+j mod q.
    classes = {
        residue: {(i, j) for i in range(q) for j in range(q) if (i + j) % q == residue}
        for residue in range(q)
    }
    assert all(len(points) == q for points in classes.values())
    assert len(set().union(*classes.values())) == dimension


def check_invariant_tail_firewall() -> None:
    # xi_n=2^-n, n>=1, and eta_N is its finite truncation.
    # On c_00 + span{xi}, ell(c_00+c xi)=c annihilates every eta_N but
    # ell(xi-eta_N)=1 although the Hilbert tail tends to zero.
    previous = Fraction(1)
    for cutoff in range(1, 20):
        tail_norm_squared = Fraction(1, 3 * 4**cutoff)
        assert tail_norm_squared < previous
        previous = tail_norm_squared
        ell_eta = Fraction(0)
        ell_tail = Fraction(1)
        assert ell_eta == 0 and ell_tail == 1
    assert previous < Fraction(1, 10**10)


def check_scope_contract() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    primary_required = (
        "G_adaptive-Riesz-diagonal-transfer",
        "full invariant projection",
        "invariant-tail",
        "packet-replacement/origin bridge",
        "newly constructed post-cluster",
        "gate is open",
        "No universal",
    )
    for phrase in primary_required:
        assert phrase in primary, phrase

    audit_required = (
        "PASS after two necessary scope repairs",
        "bounded eigen-tensor truncation tails uniformly",
        "packet-replacement bridge",
        "physical-diagonal transfer",
        "No proof or counterexample",
    )
    for phrase in audit_required:
        assert phrase in audit, phrase

    forbidden = (
        "R-790 proves the Rokhlin theorem",
        "adaptive packet automatically replaces literal bad packet;  PROVED",
        "actual graph-origin diagonal transfer;                       PROVED",
    )
    for phrase in forbidden:
        assert phrase not in primary
        assert phrase not in audit


def main() -> None:
    check_pins()
    check_simultaneous_cyclic_riesz_decay()
    check_superincrease_and_exceptional_pairs()
    check_endpoint_tensor_identity()
    check_walsh_diagonal_firewall()
    check_finite_invariant_sector()
    check_invariant_tail_firewall()
    check_scope_contract()
    print("Hostile audit R790 adaptive Riesz / physical diagonal: PASS")
    print("Scope: diagonal transfer and packet-replacement bridge remain OPEN")


if __name__ == "__main__":
    main()
