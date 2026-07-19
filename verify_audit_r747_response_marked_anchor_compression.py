#!/usr/bin/env python3
"""Independent hostile verifier for the frozen R-747 package."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "response_marked_anchor_compression_r747.md"
PRIMARY_CHECKER = ROOT / "verify_r747_response_marked_anchor_compression.py"
PRIMARY_MANIFEST = ROOT / "response_marked_anchor_compression_r747.sha256"
AUDIT = ROOT / "audit_r747_response_marked_anchor_compression.md"

EXPECTED = {
    PRIMARY: "db2b397dfa3642d80dde432517207c03a86df755319aebdf66ea48e72eb4d85a",
    PRIMARY_CHECKER: "4a89deb43a3b5c79a3d70797db1c627671b975d74e344f2bbbf7f7720362b8a0",
    PRIMARY_MANIFEST: "d81ce31c53ed85f0bac339920c48a4e07fc8b5e2336ca3eebaafcb35944f3b75",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_frozen_primary():
    for path, expected in EXPECTED.items():
        assert digest(path) == expected, path.name
    subprocess.run(
        ["sha256sum", "-c", PRIMARY_MANIFEST.name],
        cwd=ROOT,
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run([sys.executable, str(PRIMARY_CHECKER)], cwd=ROOT, check=True)


def identity(n):
    return [[Fraction(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [
        [sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in bt]
        for row in a
    ]


def matadd(a, b):
    return [[x + y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def matsub(a, b):
    return [[x - y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def phi(a):
    """<b,Ab>-N^{-1}sum_w<e_w,Ae_w> without irrational b entries."""
    n = len(a)
    total = sum((sum(row, Fraction(0)) for row in a), Fraction(0)) / n
    diagonal = sum((a[i][i] for i in range(n)), Fraction(0)) / n
    return total - diagonal


def flat_projection(n):
    return [[Fraction(1, n) for _ in range(n)] for _ in range(n)]


def check_persistent_phi_and_marked_residual():
    # The physical identity K_dF_w=J_wq has word Gram ||q||^2 I.
    # Its Phi is zero.  The flat rank-one mark and its complement cancel.
    for n in range(2, 31):
        for q2 in (Fraction(1, 7), Fraction(4, 9), Fraction(1)):
            gram = scale(q2, identity(n))
            mark = scale(q2, flat_projection(n))
            residual = matsub(gram, mark)
            assert phi(gram) == 0
            assert phi(mark) == q2 * Fraction(n - 1, n)
            assert phi(residual) == -phi(mark)
            assert gram == matadd(mark, residual)


def check_rank_trace_and_effective_diagonal():
    for n in range(2, 31):
        q2 = Fraction(5, 11)
        for rank in range(1, n + 1):
            projection = [
                [Fraction(i == j and i < rank) for j in range(n)]
                for i in range(n)
            ]
            trace_spend = sum(
                (q2 * projection[i][i] for i in range(n)), Fraction(0)
            )
            assert trace_spend == rank * q2
            assert trace_spend / n <= rank * q2 / n

    # A concrete sublinear-rank sequence has vanishing normalized trace.
    for m in range(2, 16):
        n = m * m
        assert Fraction(m, n) == Fraction(1, m)

    # The noncompact Hilbert model restricts to the flat word projection on
    # every fixed internal vector q: total one, diagonal 1/N.
    for n in range(2, 31):
        s = flat_projection(n)
        assert matmul(s, s) == s
        assert transpose(s) == s
        assert phi(s) == Fraction(n - 1, n)
        diagonal = sum((s[i][i] for i in range(n)), Fraction(0)) / n
        assert diagonal == Fraction(1, n)


def parity(bits):
    value = 1
    for bit in bits:
        value *= bit
    return value


def check_three_label_coarsened_proper_faces():
    # Three anchor atoms with sum p_l theta_l=0.  Each conditional arm has
    # only a full-top parity perturbation, so every incomplete arm is uniform.
    weights = (Fraction(1, 6), Fraction(1, 3), Fraction(1, 2))
    theta = (Fraction(1), Fraction(1, 2), Fraction(-2, 3))
    assert sum((p * t for p, t in zip(weights, theta)), Fraction(0)) == 0
    full_corr = sum((p * t * t for p, t in zip(weights, theta)), Fraction(0))
    assert full_corr > 0

    for arity in range(2, 5):
        states = tuple(product((-1, 1), repeat=arity))
        kernels = []
        for t in theta:
            kernel = {
                x: Fraction(1, 2**arity) * (1 + t * parity(x)) for x in states
            }
            assert all(probability >= 0 for probability in kernel.values())
            assert sum(kernel.values(), Fraction(0)) == 1
            kernels.append(kernel)

        law = {}
        for x in states:
            for y in states:
                law[(x, y)] = sum(
                    (
                        weights[label]
                        * kernels[label][x]
                        * kernels[label][y]
                        for label in range(len(weights))
                    ),
                    Fraction(0),
                )
        assert sum(law.values(), Fraction(0)) == 1

        # Every codimension-one face is uniform; all smaller faces follow.
        for missing in range(2 * arity):
            retained_indices = tuple(i for i in range(2 * arity) if i != missing)
            for retained in product((-1, 1), repeat=2 * arity - 1):
                fixed = dict(zip(retained_indices, retained))
                marginal = Fraction(0)
                for omitted in (-1, 1):
                    joined = tuple(fixed.get(i, omitted) for i in range(2 * arity))
                    marginal += law[(joined[:arity], joined[arity:])]
                assert marginal == Fraction(1, 2 ** (2 * arity - 1))

        measured_corr = sum(
            (
                probability * parity(x) * parity(y)
                for (x, y), probability in law.items()
            ),
            Fraction(0),
        )
        assert measured_corr == full_corr

        # The centered anchor multiplier h=theta retains exactly this top
        # response and therefore changes the complete one-arm marginal.
        weighted_arm_top = sum(
            (p * h * t for p, h, t in zip(weights, theta, theta)), Fraction(0)
        )
        assert weighted_arm_top == full_corr > 0


def cyclic_shift(n, shift=1):
    return [
        [Fraction(i == (j + shift) % n) for j in range(n)] for i in range(n)
    ]


def kronecker(a, b):
    rows = []
    for arow in a:
        for brow in b:
            row = []
            for avalue in arow:
                row.extend(avalue * bvalue for bvalue in brow)
            rows.append(row)
    return rows


def check_compact_invariant_endpoint_and_word_offsets():
    # Finite endpoint of the compact proof: an invariant rank-one range is
    # pure point and kills a centered vector orthogonal to it.
    for n in range(3, 18):
        w = cyclic_shift(n)
        p_const = flat_projection(n)
        assert matmul(w, p_const) == matmul(p_const, w)
        centered = [Fraction(1), Fraction(-1)] + [Fraction(0)] * (n - 2)
        image = [
            sum((p_const[i][j] * centered[j] for j in range(n)), Fraction(0))
            for i in range(n)
        ]
        assert image == [Fraction(0)] * n

    # Fixed anchor offsets act inside each word block, never between words.
    for words in range(2, 8):
        for internal in range(2, 7):
            word_identity = identity(words)
            for offset in range(-2 * internal, 2 * internal + 1):
                u = kronecker(word_identity, cyclic_shift(internal, offset))
                # The matrix is block diagonal in the word label.
                for row_word in range(words):
                    for col_word in range(words):
                        if row_word == col_word:
                            continue
                        for i in range(internal):
                            for j in range(internal):
                                assert u[row_word * internal + i][col_word * internal + j] == 0

    # Bounded hidden-anchor gaps do not obstruct separation after the
    # anchors are deleted: two remote rows can be put on widely different
    # scales while all retained gaps diverge.
    for scale in range(5, 16):
        for arity in range(2, 6):
            for offset in range(-3, 4):
                first = [i * scale**2 for i in range(1, arity + 1)]
                second = [offset + j * scale**5 for j in range(1, arity + 1)]
                retained = first + second
                min_gap = min(
                    abs(retained[i] - retained[j])
                    for i in range(len(retained))
                    for j in range(i + 1, len(retained))
                )
                assert min_gap > scale


def check_scope_markers():
    text = AUDIT.read_text(encoding="utf-8")
    required = [
        "**ACCEPT.**",
        "K_d=C_d^*: H_remote -> H_anchor",
        "K_dF_w=J_wq",
        "Phi(K_d^*K_d)=0",
        "Phi(K_d^*(I-P_g)K_d)=-Phi(K_d^*P_gK_d)",
        "rank(P_d)=m_d",
        "M_G=K_d^*E(.|G_d)K_d",
        "every proper-face marginal of `rho_G` is product",
        "finite-rank graph provenance;                        CLOSED NO",
        "compact graph provenance;                            CLOSED NO",
        "noncompact response-retaining physical mixer;        G_graph OPEN",
        "grouped coefficient -> interleaved hierarchy;        G_chron OPEN",
        "physical edge -> normalized pair-flat/CI entrance;   G_split OPEN",
        "it would be wrong to say that a bounded hidden",
        "offset violates the final pairwise-separated quantifier",
        "Fixed offsets",
        "are licensed but do not solve the response-rematching gate",
        "S_d=(N_d^(-1) 1 1^*) tensor I_(H_0)",
        "R-747 -> full multiple-mixing theorem;                           NOT PROVED",
        "R-747 -> Rokhlin counterexample;                                 NOT PROVED",
        "The frozen primary files remain untouched.",
    ]
    for marker in required:
        assert marker in text, marker

    forbidden = [
        "finite-rank graph provenance;                        G_graph OPEN",
        "compact graph provenance;                            G_graph OPEN",
        "bounded hidden offsets are forbidden",
        "R-747 proves the full multiple-mixing theorem",
    ]
    for marker in forbidden:
        assert marker not in text, marker


def main():
    check_frozen_primary()
    check_persistent_phi_and_marked_residual()
    check_rank_trace_and_effective_diagonal()
    check_three_label_coarsened_proper_faces()
    check_compact_invariant_endpoint_and_word_offsets()
    check_scope_markers()
    print("R-747 independent frozen hostile audit: ACCEPT")
    print("frozen primary, persistent orientation and Phi ledgers: PASS")
    print("marked residual, rank trace and proper faces: PASS")
    print("compact/Rajchman endpoint and fixed-offset scope: PASS")
    print("effective diagonal and OPEN/CLOSED labels: PASS")


if __name__ == "__main__":
    main()
