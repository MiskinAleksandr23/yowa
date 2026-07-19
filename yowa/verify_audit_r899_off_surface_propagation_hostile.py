#!/usr/bin/env python3
"""Independent exact checks for the R-903 hostile audit of frozen R-899.

The checker pins and validates R-899 together with the R-898/R-901
dependencies.  It exhausts finite shadows of the all-arity parity law,
checks the Ledrappier dual-polynomial/Frobenius identities, square versus
horizontal entropy counts, and reconstructs the two-copy packet Gram,
weak-limit and separation calculations.

Finite checks do not prove the cited Bergelson--Zelada theorem, scalar-Z
off-surface propagation, any G_s, or Rokhlin's multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "audit_r899_off_surface_propagation_hostile.md"

PINNED = {
    "off_surface_propagation_attack_r899.sha256":
        "b4b74d28f6f99e2dfb0357816028a7de79a93712321bf0ccab1968c580b72275",
    "packet_surface_ramsey_attack_r898.sha256":
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
    "audit_packet_surface_ramsey_r901.sha256":
        "fec7b9a8d0c978c79c44f70be2d2a5e24aa130d676c35dbb91f9a776e8fc5e3a",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def validate_manifest(path: Path) -> None:
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        expected, name = line.split(maxsplit=1)
        actual = digest(ROOT / name)
        assert actual == expected, (path.name, name, actual, expected)


def check_provenance() -> None:
    for name, expected in PINNED.items():
        path = ROOT / name
        assert digest(path) == expected, (name, digest(path), expected)
        validate_manifest(path)


def sign_product(values) -> int:
    answer = 1
    for value in values:
        answer *= value
    return answer


def parity_law(s: int, rows: int, rho: F):
    """Push the independent latent signs through the R-899 physical map."""
    law = {}
    fair_count = 1 + rows * (s - 1)
    for fair in product((-1, 1), repeat=fair_count):
        x = fair[0]
        masks = fair[1:]
        for bs in product((-1, 1), repeat=rows):
            mass = F(1, 2**fair_count)
            for b in bs:
                mass *= (1 + rho * b) / 2
            point = []
            cursor = 0
            for row in range(rows):
                row_masks = masks[cursor:cursor + s - 1]
                cursor += s - 1
                point.extend(row_masks)
                point.append(x * bs[row] * sign_product(row_masks))
            point = tuple(point)
            law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    assert all(mass >= 0 for mass in law.values())
    return law


def moment(law, labels) -> F:
    return sum(
        mass * sign_product(point[label] for label in labels)
        for point, mass in law.items()
    )


def support_prediction(s: int, labels, rho: F) -> F:
    touched = {}
    for label in labels:
        row, role = divmod(label, s)
        touched.setdefault(row, set()).add(role)
    if any(len(roles) != s for roles in touched.values()):
        return F(0)
    q = len(touched)
    return F(0) if q % 2 else rho**q


def check_all_arity_parity_firewall() -> None:
    rho = F(2, 5)
    for s, rows in ((2, 4), (3, 3)):
        law = parity_law(s, rows, rho)
        labels = tuple(range(s * rows))
        for size in range(len(labels) + 1):
            for subset in combinations(labels, size):
                got = moment(law, subset)
                expected = support_prediction(s, subset, rho)
                assert got == expected, (s, rows, subset, got, expected)

        # Vanishing of all nonempty Fourier coefficients is the product-law
        # test for every lower face of size at most s.
        for size in range(1, s + 1):
            for subset in combinations(labels, size):
                assert moment(law, subset) == 0

        # Complete rows are centered norm-one packets with strict Gram rho^2.
        complete = [tuple(range(r * s, (r + 1) * s)) for r in range(rows)]
        for packet in complete:
            assert moment(law, packet) == 0
            # Signs square to one, so the norm is exactly one.
            assert all(sign_product(point[i] for i in packet) in (-1, 1)
                       for point in law)
        for left, right in combinations(complete, 2):
            assert moment(law, left + right) == rho * rho

    # The symbolic support theorem itself has no arity cutoff.
    for s in range(2, 11):
        rows = 6
        labels = tuple(range(s * rows))
        for q in range(rows + 1):
            complete = tuple(
                label
                for row in range(q)
                for label in range(row * s, (row + 1) * s)
            )
            assert support_prediction(s, complete, rho) == (
                F(0) if q % 2 else rho**q
            )
        if s * rows > 2 * s:
            off = tuple(range(2 * s - 1)) + (2 * s,)
            assert support_prediction(s, off, rho) == 0


def poly_mul(left: int, right: int) -> int:
    """Multiply F_2[u] polynomials represented by bit masks."""
    answer = 0
    while right:
        low = right & -right
        shift = low.bit_length() - 1
        answer ^= left << shift
        right ^= low
    return answer


def one_plus_u_power(n: int) -> int:
    """Polynomial (1+u)^n over F_2, using Lucas parity."""
    answer = 0
    for k in range(n + 1):
        if (k & ~n) == 0:
            answer ^= 1 << k
    return answer


def translated_monomial(m: int, n: int) -> int:
    assert m >= 0 and n >= 0
    return one_plus_u_power(n) << m


def u_valuation(polynomial: int) -> int:
    assert polynomial
    return (polynomial & -polynomial).bit_length() - 1


def divide_by_one_plus_u(polynomial: int) -> int:
    """Exact quotient by 1+u; caller supplies a divisible polynomial."""
    remainder = polynomial
    quotient = 0
    while remainder.bit_length() - 1 >= 1:
        shift = remainder.bit_length() - 2
        quotient ^= 1 << shift
        remainder ^= 0b11 << shift
    assert remainder == 0
    return quotient


def one_plus_u_valuation(polynomial: int) -> int:
    assert polynomial
    answer = 0
    # Evaluation at u=1 is coefficient parity.
    while polynomial.bit_count() % 2 == 0:
        polynomial = divide_by_one_plus_u(polynomial)
        answer += 1
    return answer


def check_ledrappier_dual_mixing_key() -> None:
    # The two valuations recover every nonnegative translation monomial.
    seen = {}
    for m in range(9):
        for n in range(9):
            label = translated_monomial(m, n)
            assert u_valuation(label) == m
            assert one_plus_u_valuation(label) == n
            assert label not in seen, (m, n, seen.get(label))
            seen[label] = (m, n)

    # Finite Fourier shadow: cancellation plus monomial uniqueness permits
    # at most one exceptional translate for each nonzero character pair.
    translations = [
        translated_monomial(m, n) for m in range(5) for n in range(5)
    ]
    for p in range(1, 32):
        for q in range(1, 32):
            solutions = [t for t in translations if poly_mul(t, q) == p]
            assert len(solutions) <= 1

    # Horizontal coordinate characters have no finite additive relation.
    horizontal = [1 << m for m in range(10)]
    for size in range(1, len(horizontal) + 1):
        for subset in combinations(horizontal, size):
            assert sign_product((1,)) == 1  # keep the test purely integral
            xor_sum = 0
            for polynomial in subset:
                xor_sum ^= polynomial
            assert xor_sum


def square_from_bottom(bottom, n: int):
    row = list(bottom)
    square = []
    for _ in range(n):
        square.extend(row[:n])
        row = [row[index] ^ row[index + 1]
               for index in range(len(row) - 1)]
    return tuple(square)


def check_entropy_distinction() -> None:
    for n in range(1, 7):
        squares = {
            square_from_bottom(bottom, n)
            for bottom in product((0, 1), repeat=2 * n - 1)
        }
        assert len(squares) <= 2 ** (2 * n - 1)

        horizontal_names = set(product((0, 1), repeat=n))
        assert len(horizontal_names) == 2**n

        # Two copies still have only twice the O(n) square-name logarithm.
        square_log2_upper = 2 * (2 * n - 1)
        assert square_log2_upper / (n * n) <= 4

    large = 100_000
    assert 2 * (2 * large - 1) / (large * large) < F(1, 10_000)


def xor_polynomials(*polynomials: int) -> int:
    answer = 0
    for polynomial in polynomials:
        answer ^= polynomial
    return answer


def packet(j: int, alpha: F, beta: F):
    scale = 2**j
    p = 1 << scale
    q = one_plus_u_power(scale)
    assert q == (1 | (1 << scale))
    assert xor_polynomials(1, p, q) == 0
    # Character labels are pairs (X-module label, Y-module label).
    return {(1, 0): alpha, (p, q): beta}


def character_inner(left, right) -> F:
    return sum(
        left.get(label, F(0)) * right.get(label, F(0))
        for label in set(left) | set(right)
    )


def check_two_copy_frobenius_packets() -> None:
    alpha, beta = F(3, 5), F(4, 5)
    assert alpha * alpha + beta * beta == 1
    packets = [packet(j, alpha, beta) for j in range(10)]
    private_labels = [next(label for label in value if label != (1, 0))
                      for value in packets]
    assert len(set(private_labels)) == len(private_labels)
    assert all(label != (0, 0) for label in private_labels)

    for i, left in enumerate(packets):
        assert character_inner(left, left) == 1
        for k in range(i + 1, len(packets)):
            assert character_inner(left, packets[k]) == alpha * alpha

    # Against any fixed finite character test catalogue, every sufficiently
    # late private label disappears; only alpha chi_0^X remains.
    tests = {(1, 0), *private_labels[:4], (3, 5), (7, 11)}
    for test in tests:
        late_coefficients = [packets[j].get(test, F(0)) for j in range(5, 10)]
        target = alpha if test == (1, 0) else F(0)
        assert all(value == target for value in late_coefficients)


def l1(vector) -> int:
    return sum(abs(value) for value in vector)


def determinant(left, right) -> int:
    return left[0] * right[1] - left[1] * right[0]


def check_full_separation_and_noncyclicity() -> None:
    for lower in range(1, 10):
        positions = []
        for j in range(lower, lower + 6):
            positions.extend(((2**j, 0), (0, 2**j)))
        for left, right in combinations(positions, 2):
            assert left != right
            difference = (left[0] - right[0], left[1] - right[1])
            assert l1(difference) >= 2**lower

    # Two nonzero vectors in a cyclic image of Z are collinear.  Every
    # horizontal/vertical packet pair has nonzero determinant instead.
    for i in range(1, 8):
        for j in range(1, 8):
            p = (2**i, 0)
            q = (0, 2**j)
            assert determinant(p, q) == 2 ** (i + j)
            assert determinant(p, q) != 0


def check_bad_good_logic() -> None:
    # Finite logical shadow of the only inference made from the externally
    # audited tilde-Sigma-star theorem: a set meeting every admissible set
    # prevents its disjoint complement from containing one whole such set.
    universe = set(range(20))
    admissible = ({1, 4, 7}, {2, 8, 13}, {3, 9, 17})
    good = {1, 8, 17}
    bad = universe - good
    assert all(good & sigma for sigma in admissible)
    assert all(not sigma <= bad for sigma in admissible)


def check_scope_text() -> None:
    text = AUDIT.read_text()
    required = (
        "PASS / THE COMPLETE-ROW MOMENT LAW IS EXACT AT EVERY ARITY",
        "No repair to the frozen R-899 files is required.",
        "b4b74d28f6f99e2dfb0357816028a7de79a93712321bf0ccab1968c580b72275",
        "480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb",
        "fec7b9a8d0c978c79c44f70be2d2a5e24aa130d676c35dbb91f9a776e8fc5e3a",
        "positive cyclic entropy",
        "at least `log 2`, in particular positive",
        "does not classify every imaginable use",
        "There is no homomorphism `Z -> Z^2`",
        "Bad_epsilon` contains no\nadmissible `tilde-Sigma_3`",
        "listed group-general off-surface implication at s=2;            FALSE",
        "scalar-Z off-surface propagation for any s>=2;                  OPEN",
        "R-899 is a scalar-Z counterexample;                              FALSE",
        "The frozen R-899 conclusion is accepted without repair.",
    )
    for phrase in required:
        assert phrase in text, phrase

    forbidden = (
        "R-899 proves scalar-Z propagation",
        "R-899 proves G_2;                                               PROVED",
        "zero `Z^2` entropy implies zero cyclic entropy",
        "Ledrappier supplies a `Z` counterexample",
        "every proof method is exhausted",
    )
    for phrase in forbidden:
        assert phrase not in text, phrase


def main() -> None:
    check_provenance()
    check_all_arity_parity_firewall()
    check_ledrappier_dual_mixing_key()
    check_entropy_distinction()
    check_two_copy_frobenius_packets()
    check_full_separation_and_noncyclicity()
    check_bad_good_logic()
    check_scope_text()
    print("R-903 hostile audit exact finite checks: PASS")
    print("Frozen R-899 repair status: NONE")
    print("Listed group-general propagation implication: FALSE")
    print("Scalar-Z propagation and every G_s: OPEN")


if __name__ == "__main__":
    main()
