#!/usr/bin/env python3
"""Exact finite ledgers and scope guards for the R-751 hostile memo.

The checker verifies the role inversion count, a nested-projection
commutator model, the parity conditional-dependence stress, diagonal-kernel
positivity/diffusion, and the Bernoulli majority identities.  It certifies
neither a physical intermediate swap path nor direct AFS.
"""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
MEMO = ROOT / "r751_physical_kernel_soft_no_go.md"
HIDDEN_ANCHOR_MEMO = ROOT / "r751_hidden_anchor_label_bundle_memo.md"
EXPECTED_HIDDEN_ANCHOR_SHA256 = (
    "e19c704774c1e0af67b7fb33f50ea48baa9f19fd0fa19027471db9948cee807e"
)


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def matmul(left, right):
    columns = transpose(right)
    return [
        [sum((x * y for x, y in zip(row, column)), Fraction())
         for column in columns]
        for row in left
    ]


def subtract(left, right):
    return [
        [x - y for x, y in zip(row_l, row_r)]
        for row_l, row_r in zip(left, right)
    ]


def check_scope_markers():
    text = MEMO.read_text(encoding="utf-8")
    assert sha256(HIDDEN_ANCHOR_MEMO.read_bytes()).hexdigest() == (
        EXPECTED_HIDDEN_ANCHOR_SHA256
    )
    required = (
        "combinatorial count.",
        "extra hypotheses",
        "conditional projection-commutator bound",
        "G_AFS OPEN",
        "G_graph+chron OPEN",
        "G_split OPEN",
        "implication no-go",
        "No proof or counterexample",
        "Hostile audit of the hidden-anchor compiler",
        "exact finite-rank",
        "diffuse noncompact limit",
    )
    for marker in required:
        assert marker in text, marker
    forbidden = (
        r"intermediate adjacent-swap path;\s+PROVED",
        r"direct scalar AFS endpoint;\s+(?:PROVED|CLOSED)",
        r"Bernoulli[^.\n]{0,100}(?:AFS|Rokhlin) counterexample",
        r"d\(d-1\)/2[^.\n]{0,100}independent limit axes",
    )
    for pattern in forbidden:
        assert re.search(pattern, text, flags=re.IGNORECASE) is None, pattern


def check_role_inversion_count():
    for depth in range(2, 30):
        grouped = [f"a{j}" for j in range(depth)] + [
            f"b{j}" for j in range(depth)
        ]
        interleaved = [
            role for j in range(depth) for role in (f"a{j}", f"b{j}")
        ]
        position = {role: index for index, role in enumerate(interleaved)}
        inversions = sum(
            position[grouped[i]] > position[grouped[j]]
            for i in range(2 * depth)
            for j in range(i + 1, 2 * depth)
        )
        assert inversions == depth * (depth - 1) // 2


def check_projection_commutator():
    # R=span(e0), A=R+span(e1), B=R+span((3e1+4e2)/5).
    zero = Fraction()
    one = Fraction(1)
    p_r = [
        [one, zero, zero],
        [zero, zero, zero],
        [zero, zero, zero],
    ]
    p_a = [
        [one, zero, zero],
        [zero, one, zero],
        [zero, zero, zero],
    ]
    p_b = [
        [one, zero, zero],
        [zero, Fraction(9, 25), Fraction(12, 25)],
        [zero, Fraction(12, 25), Fraction(16, 25)],
    ]
    q_a = subtract(p_a, p_r)
    q_b = subtract(p_b, p_r)
    commutator_p = subtract(matmul(p_a, p_b), matmul(p_b, p_a))
    commutator_q = subtract(matmul(q_a, q_b), matmul(q_b, q_a))
    assert commutator_p == commutator_q
    assert commutator_p == [
        [zero, zero, zero],
        [zero, zero, Fraction(12, 25)],
        [zero, Fraction(-12, 25), zero],
    ]
    # Here rho=3/5 and ||commutator||=12/25 <= 2 rho.
    assert Fraction(12, 25) <= 2 * Fraction(3, 5)


def check_parity_stress():
    states = tuple((a, b, a * b) for a, b in product((-1, 1), repeat=2))
    assert sum(a * b for a, b, _ in states) == 0
    assert sum(a * r for a, _, r in states) == 0
    assert sum(b * r for _, b, r in states) == 0
    for a, b, r in states:
        assert b == r * a
        assert a == r * b
    # Given R and either arm, the other arm is determined: conditional
    # maximal correlation is one.
    for r in (-1, 1):
        fibre = tuple((a, b) for a, b, value in states if value == r)
        assert len(fibre) == 2
        assert all(b == r * a for a, b in fibre)


def check_diagonal_kernel_and_diffusion():
    c = Fraction(7, 11)
    for size in range(2, 40):
        kernel = [
            [c if i == j else Fraction() for j in range(size)]
            for i in range(size)
        ]
        synchronized = sum(kernel[i][i] for i in range(size)) / size
        rectangular = sum(
            (value for row in kernel for value in row), Fraction()
        ) / (size * size)
        assert synchronized == c
        assert rectangular == c / size

        # PSD is exact: z^T K z=c sum z_i^2 >=0.
        vector = [Fraction((3 * i + 2) % 9 - 4, i + 3)
                  for i in range(size)]
        quadratic = c * sum((value * value for value in vector), Fraction())
        assert quadratic >= 0

        # Uniform diffuse weights give the same 1/J loss.
        weights = [Fraction(1, size) for _ in range(size)]
        weighted = c * sum((weight * weight for weight in weights), Fraction())
        assert weighted == c / size

        # Any probability weights obey sum alpha^2 <= max alpha.
        raw = [Fraction(i + 1) for i in range(size)]
        total = sum(raw, Fraction())
        weights = [value / total for value in raw]
        assert sum((value * value for value in weights), Fraction()) <= max(weights)


def check_bernoulli_majority_kernel():
    for count in range(3, 14, 2):
        states = tuple(product((-1, 1), repeat=count))
        expected_abs = Fraction(
            sum(abs(sum(state)) for state in states), len(states)
        )
        beta = expected_abs / count
        c_squared = expected_abs * expected_abs / count

        for label in (-1, 1):
            fibre = tuple(
                state for state in states
                if (1 if sum(state) > 0 else -1) == label
            )
            assert 2 * len(fibre) == len(states)
            for word in range(count):
                mean = Fraction(
                    sum(state[word] for state in fibre), len(fibre)
                )
                assert mean == beta * label

        total_response = count * beta * beta
        word_diagonal = beta * beta
        grouped = total_response - word_diagonal
        assert total_response == c_squared
        assert grouped == c_squared * Fraction(count - 1, count)
        assert grouped > 0

        # Independent label/payload blocks have zero conditional means, so
        # the off-diagonal block-index kernel is zero.
        mean_sign = Fraction(sum(state[0] for state in states), len(states))
        assert mean_sign == 0


def check_hidden_anchor_law_and_matching_weight():
    # A finite anchor, a two-atom label and a binary remote channel.
    nu = (Fraction(1, 6), Fraction(2, 6), Fraction(3, 6))
    channel = (
        (Fraction(1), Fraction(0)),
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(0), Fraction(1)),
    )
    atoms = ((0, 1), (2,))
    probabilities = tuple(sum((nu[x] for x in atom), Fraction())
                          for atom in atoms)
    assert probabilities == (Fraction(1, 2), Fraction(1, 2))

    averaged_channels = []
    for atom, probability in zip(atoms, probabilities):
        averaged_channels.append(tuple(
            sum((nu[x] * channel[x][y] for x in atom), Fraction())
            / probability
            for y in range(2)
        ))

    rho_label = [[Fraction() for _ in range(2)] for _ in range(2)]
    for probability, averaged in zip(probabilities, averaged_channels):
        for y0 in range(2):
            for y1 in range(2):
                rho_label[y0][y1] += (
                    probability * averaged[y0] * averaged[y1]
                )

    # Directly audit <Kf,P_L Kg> = integral f*g d rho_L.
    f = (Fraction(2, 3), Fraction(-3, 5))
    g = (Fraction(-1, 4), Fraction(5, 7))
    kf = tuple(sum((channel[x][y] * f[y] for y in range(2)), Fraction())
               for x in range(3))
    kg = tuple(sum((channel[x][y] * g[y] for y in range(2)), Fraction())
               for x in range(3))
    p_kg = [Fraction() for _ in range(3)]
    for atom, probability in zip(atoms, probabilities):
        atom_mean = sum((nu[x] * kg[x] for x in atom), Fraction()) / probability
        for x in atom:
            p_kg[x] = atom_mean
    anchor_form = sum((nu[x] * kf[x] * p_kg[x] for x in range(3)), Fraction())
    remote_form = sum(
        (rho_label[y0][y1] * f[y0] * g[y1]
         for y0 in range(2) for y1 in range(2)),
        Fraction(),
    )
    assert anchor_form == remote_form

    # The inverse-frequency matching density has integral one and produces
    # the same remote common-label law from independent anchors.
    rho_weighted = [[Fraction() for _ in range(2)] for _ in range(2)]
    density_integral = Fraction()
    label_of = {x: gamma for gamma, atom in enumerate(atoms) for x in atom}
    for x0 in range(3):
        for x1 in range(3):
            if label_of[x0] != label_of[x1]:
                weight = Fraction()
            else:
                weight = 1 / probabilities[label_of[x0]]
            mass = nu[x0] * nu[x1] * weight
            density_integral += mass
            for y0 in range(2):
                for y1 in range(2):
                    rho_weighted[y0][y1] += (
                        mass * channel[x0][y0] * channel[x1][y1]
                    )
    assert density_integral == 1
    assert rho_weighted == rho_label

    # One shared full anchor gives a different law in this nonconstant
    # channel, auditing the within-label residual.
    rho_shared = [[Fraction() for _ in range(2)] for _ in range(2)]
    for x in range(3):
        for y0 in range(2):
            for y1 in range(2):
                rho_shared[y0][y1] += nu[x] * channel[x][y0] * channel[x][y1]
    assert rho_shared != rho_label


def main():
    check_scope_markers()
    check_role_inversion_count()
    check_projection_commutator()
    check_parity_stress()
    check_diagonal_kernel_and_diffusion()
    check_bernoulli_majority_kernel()
    check_hidden_anchor_law_and_matching_weight()
    print("R-751 physical-kernel soft no-go audit: PASS")
    print("role inversions are combinatorial, not a physical swap path: PASS")
    print("conditional commutator and parity ledgers: PASS")
    print("PSD/diffusion and Bernoulli CE stresses: PASS")
    print("hidden-anchor K*P_LK and matching-weight ledgers: PASS")
    print("verdict: physical first swap and direct AFS remain OPEN")


if __name__ == "__main__":
    main()
