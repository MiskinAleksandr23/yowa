#!/usr/bin/env python3
"""Exact finite checks and scope markers for R-747.

The checker verifies the response-marked Schur functional, the exact K=I
cancellation, the finite-rank trace ledger, a genuinely active fixed clipping
on iid Walsh words, and the binary-factor relative-square model.  It edits no
files and deliberately does not certify graph origin or the remaining
chronology/splitting compilers.
"""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "response_marked_anchor_compression_r747.md"


def mean(values):
    values = list(values)
    return sum(values, Fraction(0)) / len(values)


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [[sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt] for row in a]


def matadd(a, b):
    return [[x + y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def matsub(a, b):
    return [[x - y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def scale_matrix(c, a):
    return [[c * x for x in row] for row in a]


def identity(n):
    return [[Fraction(i == j) for j in range(n)] for i in range(n)]


def phi_matrix(a):
    """Phi(A)=<b,Ab>-N^{-1} sum_w <F_w,AF_w>."""
    n = len(a)
    assert all(len(row) == n for row in a)
    total = sum((sum(row, Fraction(0)) for row in a), Fraction(0)) / n
    diagonal = sum((a[i][i] for i in range(n)), Fraction(0)) / n
    return total - diagonal


def cyclic_signed_permutation(n, shift):
    """A same-space unitary stress, not a physical-origin certificate."""
    a = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for j in range(n):
        i = (j + shift) % n
        a[i][j] = Fraction(-1 if (j + shift) % 3 == 0 else 1)
    return a


def check_word_diagonal_persistent_identity():
    # Same-space graph-row pullbacks give the familiar unitary stress
    # U_m^*U_m=I.  This is only an analogy: it does not type or prove the
    # physical deleted-square coefficient.
    for n in range(2, 13):
        eye = identity(n)
        for m in range(2 * n + 1):
            k = cyclic_signed_permutation(n, m)
            gram = matmul(transpose(k), k)
            assert gram == eye
            assert phi_matrix(gram) == 0
            total = sum((sum(row, Fraction(0)) for row in gram), Fraction(0)) / n
            diagonal = sum((gram[i][i] for i in range(n)), Fraction(0)) / n
            assert total == diagonal == 1

    # The correctly typed physical word identity from the persistent-word
    # ledger is K_d F_w=K_w Qz.  Orthogonality of the different K_w copies
    # makes its word Gram matrix ||Qz||^2 I.  The rational q below represents
    # ||Qz|| and checks the resulting exact zero off-diagonal mask.  No graph
    # origin is inferred from this finite algebra.
    for n in range(2, 13):
        for q in (Fraction(1, 4), Fraction(2, 3), Fraction(1)):
            word_map = scale_matrix(q, cyclic_signed_permutation(n, n + 1))
            gram = matmul(transpose(word_map), word_map)
            assert gram == scale_matrix(q * q, identity(n))
            assert phi_matrix(gram) == 0


def check_finite_rank_trace_bound_and_sharpness():
    for n in range(2, 15):
        eye = identity(n)

        # For a coordinate projection P of rank r and a diagonal contraction
        # K, N^{-1} Tr(K^* P K) <= r/N.  K=I attains equality.
        for r in range(1, n + 1):
            p = [[Fraction(i == j and i < r) for j in range(n)] for i in range(n)]
            k = [[Fraction(0) for _ in range(n)] for _ in range(n)]
            for i in range(n):
                k[i][i] = Fraction(i + 1, n + 1)
            compressed = matmul(transpose(k), matmul(p, k))
            diagonal = sum((compressed[i][i] for i in range(n)), Fraction(0)) / n
            assert diagonal <= Fraction(r, n)

            sharp = matmul(transpose(eye), matmul(p, eye))
            sharp_diagonal = sum((sharp[i][i] for i in range(n)), Fraction(0)) / n
            assert sharp_diagonal == Fraction(r, n)

            # In physical notation u_w=K_w Qz are orthogonal with common
            # squared norm ||Qz||^2.  A rank-r conditional expectation (or
            # any positive contraction of rank at most r) spends at most
            # r||Qz||^2 on their diagonal; this coordinate model is sharp.
            qnorm2 = Fraction(4, 9)
            u_gram = scale_matrix(qnorm2, eye)
            spent = sum((matmul(p, u_gram)[i][i] for i in range(n)), Fraction(0))
            assert spent == r * qnorm2
            assert spent <= r * qnorm2

        # P_b=|b><b| is a rank-one positive anchor compression.  It retains
        # all flat energy, pays exactly 1/N on the word diagonal, and hence
        # has positive masked mass 1-1/N.
        p_flat = [[Fraction(1, n) for _ in range(n)] for _ in range(n)]
        assert matmul(p_flat, p_flat) == p_flat
        assert sum((p_flat[i][i] for i in range(n)), Fraction(0)) == 1
        flat_total = sum((sum(row, Fraction(0)) for row in p_flat), Fraction(0)) / n
        flat_diagonal = sum((p_flat[i][i] for i in range(n)), Fraction(0)) / n
        assert flat_total == 1
        assert flat_diagonal == Fraction(1, n)
        assert phi_matrix(p_flat) == Fraction(n - 1, n)

    # A sublinear effective rank gives a vanishing normalized word
    # diagonal.  The square sequence makes the exact scale transparent:
    # rank(P_N)=sqrt(N) and N^{-1}Tr(P_N)=N^{-1/2}.
    for m in range(2, 11):
        n = m * m
        p = [[Fraction(i == j and i < m) for j in range(n)] for i in range(n)]
        effective_diagonal = sum((p[i][i] for i in range(n)), Fraction(0)) / n
        assert effective_diagonal == Fraction(1, m)


def check_invariant_finite_rank_endpoint():
    # Finite linear-algebra endpoint of the invariance/Rajchman no-go.  The
    # same spectral argument rules out compact invariant positive M: each
    # nonzero compact eigenspace is finite-dimensional and W-invariant.
    # If a finite-rank positive operator M commutes with the Koopman map W,
    # Ran(M) is W-invariant.  In the actual system that finite-dimensional
    # invariant range is pure point, hence orthogonal to a Rajchman vector.
    # Here P_const is the rank-one invariant range and every centered vector
    # is killed exactly.  The continuous-spectrum conclusion itself is a
    # theorem/scope marker, not something finite enumeration can certify.
    for n in range(3, 15):
        # Use the unsigned cyclic shift so that constants are invariant.
        w = [[Fraction(i == (j + 1) % n) for j in range(n)] for i in range(n)]
        p_const = [[Fraction(1, n) for _ in range(n)] for _ in range(n)]
        assert matmul(p_const, p_const) == p_const
        assert matmul(w, p_const) == matmul(p_const, w)

        centered = [Fraction(0) for _ in range(n)]
        centered[0], centered[1] = Fraction(1), Fraction(-1)
        image = [sum((p_const[i][j] * centered[j] for j in range(n)), Fraction(0)) for i in range(n)]
        assert image == [Fraction(0) for _ in range(n)]
        rayleigh = sum((centered[i] * image[i] for i in range(n)), Fraction(0))
        assert rayleigh == 0


def check_phi_decomposition_and_identity_cancellation():
    for n in range(2, 12):
        eye = identity(n)
        shift = cyclic_signed_permutation(n, 1)
        # The average of two orthogonal maps is a contraction; only exact
        # algebraic decomposition is used here.
        k = scale_matrix(Fraction(1, 2), matadd(eye, shift))
        p = [[Fraction(i == j and i == 0) for j in range(n)] for i in range(n)]
        residual_projection = matsub(eye, p)
        full = matmul(transpose(k), k)
        marked = matmul(transpose(k), matmul(p, k))
        residual = matmul(transpose(k), matmul(residual_projection, k))
        assert full == matadd(marked, residual)
        assert phi_matrix(full) == phi_matrix(marked) + phi_matrix(residual)

        # With K=I and P=P_b, the positive marked response is cancelled
        # exactly by I-P_b.  Thus response positivity alone cannot control
        # the unweighted arm square.
        p_flat = [[Fraction(1, n) for _ in range(n)] for _ in range(n)]
        marked_phi = phi_matrix(p_flat)
        residual_phi = phi_matrix(matsub(eye, p_flat))
        assert phi_matrix(eye) == 0
        assert marked_phi == Fraction(n - 1, n) > 0
        assert residual_phi == -marked_phi


@dataclass(frozen=True)
class Quadratic:
    """Exact a+b*sqrt(d) arithmetic for one nonsquare positive d."""

    a: Fraction
    b: Fraction
    d: int

    def __init__(self, a=0, b=0, d=1):
        object.__setattr__(self, "a", Fraction(a))
        object.__setattr__(self, "b", Fraction(b))
        object.__setattr__(self, "d", d)

    def _coerce(self, other):
        if isinstance(other, Quadratic):
            assert other.d == self.d
            return other
        return Quadratic(other, 0, self.d)

    def __add__(self, other):
        other = self._coerce(other)
        return Quadratic(self.a + other.a, self.b + other.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Quadratic(-self.a, -self.b, self.d)

    def __sub__(self, other):
        return self + (-self._coerce(other))

    def __rsub__(self, other):
        return self._coerce(other) - self

    def __mul__(self, other):
        other = self._coerce(other)
        return Quadratic(
            self.a * other.a + self.b * other.b * self.d,
            self.a * other.b + self.b * other.a,
            self.d,
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self._coerce(other)
        denominator = other.a * other.a - other.b * other.b * self.d
        assert denominator != 0
        numerator = self * Quadratic(other.a, -other.b, self.d)
        return Quadratic(numerator.a / denominator, numerator.b / denominator, self.d)

    def is_zero(self):
        return self.a == 0 and self.b == 0


def sign(x):
    assert x != 0
    return 1 if x > 0 else -1


def fixed_clip(value_sum, n, level=1):
    """q_level(value_sum/sqrt(n)), exactly in Q(sqrt(n))."""
    if value_sum * value_sum <= level * level * n:
        return Quadratic(0, Fraction(value_sum, n), n)
    return Quadratic(level * sign(value_sum), 0, n)


def normalized_sum(value_sum, n):
    return Quadratic(0, Fraction(value_sum, n), n)


def qmean(values, n):
    values = list(values)
    return sum(values, Quadratic(0, 0, n)) / len(values)


def check_fixed_clipping_walsh_symmetry_and_cancellation():
    # N is kept nonsquare so that the pair representation a+b*sqrt(N) is
    # unique.  q_1 is one fixed clipping for every N, and clipping is active
    # (the all-plus and all-minus states lie outside [-1,1]).
    for n in (3, 5, 7, 11, 13):
        states = tuple(product((-1, 1), repeat=n))
        g_values = [fixed_clip(sum(bits), n, level=1) for bits in states]
        b_values = [normalized_sum(sum(bits), n) for bits in states]
        assert fixed_clip(n, n, level=1) == Quadratic(1, 0, n)
        assert fixed_clip(-n, n, level=1) == Quadratic(-1, 0, n)
        assert qmean(g_values, n).is_zero()
        assert qmean((b * b for b in b_values), n) == Quadratic(1, 0, n)

        norm_g = qmean((g * g for g in g_values), n)
        response = qmean((g * b for g, b in zip(g_values, b_values)), n)
        assert norm_g.b == 0 and norm_g.a > 0
        # Every summand g*b is nonnegative, with a positive rational or
        # sqrt(N) coefficient, so positivity is exact (not a float check).
        assert response.a >= 0 and response.b >= 0 and not response.is_zero()

        alphas = []
        for w in range(n):
            alpha = qmean((g * bits[w] for g, bits in zip(g_values, states)), n)
            alphas.append(alpha)
        alpha_expected = response * Quadratic(0, Fraction(1, n), n)
        assert all(alpha == alpha_expected for alpha in alphas)

        marked_total = response * response / norm_g
        marked_diagonal = sum((alpha * alpha for alpha in alphas), Quadratic(0, 0, n)) / (n * norm_g)
        marked_phi = marked_total - marked_diagonal
        expected_phi = (response * response / norm_g) * Fraction(n - 1, n)
        assert marked_phi == expected_phi
        assert marked_phi.a >= 0 and marked_phi.b >= 0 and not marked_phi.is_zero()

        # On the Walsh word span, P_g has the constant matrix
        # <F_u,g><g,F_v>/||g||^2.  Since Phi(I)=0, I-P_g supplies the exact
        # negative of the marked off-diagonal mass.
        entry = alpha_expected * alpha_expected / norm_g
        restricted_projection = [[entry for _ in range(n)] for _ in range(n)]
        restricted_residual = [
            [Quadratic(Fraction(i == j), 0, n) - restricted_projection[i][j] for j in range(n)]
            for i in range(n)
        ]

        def qphi(a):
            total = sum((sum(row, Quadratic(0, 0, n)) for row in a), Quadratic(0, 0, n)) / n
            diagonal = sum((a[i][i] for i in range(n)), Quadratic(0, 0, n)) / n
            return total - diagonal

        assert qphi(restricted_projection) == marked_phi
        assert qphi(restricted_residual) == -marked_phi


def walsh(bits, subset):
    value = 1
    for i in subset:
        value *= bits[i]
    return value


def check_binary_factor_relative_square():
    # H(x)=product_i x_i is independent of every proper coordinate face.
    # Taking two conditionally independent copies over the two-atom factor H
    # (the special case sum_l p_l kappa_bar_l tensor kappa_bar_l) gives
    # density 1+H(x)H(y).  The centered sibling channel is rank one.  This is
    # a lawful coarsened/post-limit law, not a one-T graph realization.
    for t in range(2, 6):
        states = tuple(product((-1, 1), repeat=t))
        full_subset = tuple(range(t))

        def h(bits):
            return walsh(bits, full_subset)

        joint = {}
        for x in states:
            for y in states:
                probability = Fraction(1, 2 ** (2 * t - 1)) if h(x) == h(y) else Fraction(0)
                joint[(x, y)] = probability
                reference = Fraction(1, 2 ** (2 * t))
                assert probability / reference == 1 + h(x) * h(y)
        assert sum(joint.values(), Fraction(0)) == 1

        # Integrating any one coordinate kills the unique full-top density
        # term, so every codimension-one marginal is exactly uniform.  This
        # implies the same for all smaller proper faces.
        joined_states = tuple(product((-1, 1), repeat=2 * t))
        for missing in range(2 * t):
            retained_indices = tuple(i for i in range(2 * t) if i != missing)
            for retained in product((-1, 1), repeat=2 * t - 1):
                fixed = dict(zip(retained_indices, retained))
                marginal = Fraction(0)
                for omitted_value in (-1, 1):
                    z = tuple(fixed.get(i, omitted_value) for i in range(2 * t))
                    assert z in joined_states
                    marginal += joint[(z[:t], z[t:])]
                assert marginal == Fraction(1, 2 ** (2 * t - 1))

        subsets = tuple(tuple(i for i in range(t) if mask & (1 << i)) for mask in range(1 << t))
        cochannel = []
        for a in subsets:
            row = []
            for b in subsets:
                coefficient = sum(
                    (probability * walsh(x, a) * walsh(y, b) for (x, y), probability in joint.items()),
                    Fraction(0),
                )
                row.append(coefficient)
            cochannel.append(row)

        for i, a in enumerate(subsets):
            for j, b in enumerate(subsets):
                expected = Fraction(a == b and (a == () or a == full_subset))
                assert cochannel[i][j] == expected
        centered_nonzero = [
            (i, j)
            for i, a in enumerate(subsets)
            for j, b in enumerate(subsets)
            if a and b and cochannel[i][j] != 0
        ]
        assert centered_nonzero == [(subsets.index(full_subset), subsets.index(full_subset))]


def check_report_scope():
    text = REPORT.read_text(encoding="utf-8")
    required_literals = [
        "Phi",
        "K_d^*(I-P_d)K_d",
        "K=I",
        "finite-rank",
        "fixed clipping",
        "proper-face",
        "rank-one",
        "Rajchman",
        "G_graph OPEN",
        "G_chron OPEN",
        "G_split OPEN",
        "finite-rank graph provenance; CLOSED NO",
        "compact graph provenance; CLOSED NO",
        "effective diagonal",
    ]
    for marker in required_literals:
        assert marker in text, marker

    required_patterns = [
        r"Phi\s*\(\s*K_d\^\*\s*K_d\s*\)",
        r"Phi\s*\(\s*K_d\^\*\s*P_d\s*K_d\s*\)",
        r"rank\s*\(\s*P_d\s*\).{0,40}o\s*\(\s*N_d\s*\)",
        r"K_dF_w\s*=\s*(?:K_wQz|J_wq)",
        r"no (?:unrestricted |full |multiple-mixing )?theorem",
        r"(?:no counterexample|no multiple-mixing theorem or counterexample)",
    ]
    for pattern in required_patterns:
        assert re.search(pattern, text, flags=re.IGNORECASE), pattern

    forbidden_patterns = [
        r"G_graph\s+(?:PROVED|CLOSED)",
        r"G_chron\s+(?:PROVED|CLOSED)",
        r"G_split\s+(?:PROVED|CLOSED)",
        r"R-747 proves (?:the )?multiple mixing",
        r"counterexample to (?:the )?Rokhlin",
        r"twofold mixing implies G_graph",
        r"bounded separation violates (?:the )?final quantifier",
        r"bounded hidden-anchor offset is impossible",
        r"finite-rank graph provenance;\s*(?:OPEN|PROVED)",
        r"compact graph provenance;\s*(?:OPEN|PROVED)",
        r"finite-rank compression (?:closes|proves) G_graph",
    ]
    for pattern in forbidden_patterns:
        assert not re.search(pattern, text, flags=re.IGNORECASE), pattern


def main():
    check_word_diagonal_persistent_identity()
    check_finite_rank_trace_bound_and_sharpness()
    check_invariant_finite_rank_endpoint()
    check_phi_decomposition_and_identity_cancellation()
    check_fixed_clipping_walsh_symmetry_and_cancellation()
    check_binary_factor_relative_square()
    check_report_scope()
    print("R-747 response-marked anchor compression audit: PASS")
    print("persistent K=I and exact residual cancellation: PASS")
    print("finite-rank trace and fixed-clipping Walsh ledgers: PASS")
    print("invariant finite-rank/Rajchman endpoint: PASS")
    print("binary-factor proper-face/rank-one relative square: PASS")
    print("verdict: G_graph, G_chron and G_split remain OPEN")


if __name__ == "__main__":
    main()
