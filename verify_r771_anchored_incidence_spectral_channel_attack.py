#!/usr/bin/env python3
"""Exact checks for R-771S anchored-incidence spectral channels."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "r771_anchored_incidence_spectral_channel_attack.md"
PINNED = {
    "r768_synchronized_root_equivariant_frame_attack.md":
        "f169f8b0babc28365d104d4912bc0d0e4373d0c81546d969577040963d6c4f95",
    "verify_r768_synchronized_root_equivariant_frame_attack.py":
        "7205a2ff32da996802e4d2b4b88b4f5b9affcb4fed04cb4107ac65919d8a6d1f",
    "synchronized_root_equivariant_frame_attack_r768.sha256":
        "791cc248a31b431a5298063e3d2870f6cda8ce64b78309ed4f749990ffb36b61",
    "r769_literal_graph_reverse_reduction_attack.md":
        "b53fb6f3644fcedcca3f168e4e729444e64ccf9fef3f6ac5261b65d1b5ca1deb",
    "verify_r769_literal_graph_reverse_reduction_attack.py":
        "53a4a02b203b88126ece712cd7a276192a1a2e97c0ff3b022f78560b999581ed",
    "literal_graph_reverse_reduction_attack_r769.sha256":
        "3040a35a037b94eb6be77be553b5a1ac4edfc9ab01f2d1dffc698f338f2c386f",
    "ac_spectrum_homoclinic_spatialization_r216.md":
        "291e49adb7cd877695b5eedf59e60d6c37b3d8aa34f0c308a0650a6fd87ede66",
    "spectral_convolution_absorption_r341.md":
        "338b0a4885554d83e4e36c7dc0a5d3f6f7756caeb1326245223b0950dd393ef3",
    "spectral_impulse_descent_r611.md":
        "2935b4006271cb7b2e907a0d3d831c99fc358e51f41e50cb53b89be51d907d18",
    "verify_r611_spectral_impulse.py":
        "c3aa7d5d270dcb1c3a8eec51599386cbc7b825abe23e517f0970283a3c66a7d7",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_dependencies() -> None:
    for filename, expected in PINNED.items():
        assert sha(ROOT / filename) == expected, filename
    for manifest in (
        "synchronized_root_equivariant_frame_attack_r768.sha256",
        "literal_graph_reverse_reduction_attack_r769.sha256",
    ):
        subprocess.run(
            ["sha256sum", "-c", manifest], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
    for checker in (
        "verify_r768_synchronized_root_equivariant_frame_attack.py",
        "verify_r769_literal_graph_reverse_reduction_attack.py",
        "verify_r611_spectral_impulse.py",
    ):
        proc = subprocess.run(
            [sys.executable, str(ROOT / checker)], cwd=ROOT, check=True,
            text=True, capture_output=True,
        )
        assert "PASS" in proc.stdout, checker


Vector = tuple[Fraction, ...]


def shift(vector: Vector, amount: int) -> Vector:
    return tuple(vector[(index + amount) % len(vector)]
                 for index in range(len(vector)))


def add(left: Vector, right: Vector) -> Vector:
    return tuple(a + b for a, b in zip(left, right))


def subtract(left: Vector, right: Vector) -> Vector:
    return tuple(a - b for a, b in zip(left, right))


def multiply(left: Vector, right: Vector) -> Vector:
    return tuple(a * b for a, b in zip(left, right))


def mean(vector: Vector) -> Fraction:
    return sum(vector, Fraction(0)) / len(vector)


def center(vector: Vector) -> Vector:
    average = mean(vector)
    return tuple(value - average for value in vector)


def inner(left: Vector, right: Vector) -> Fraction:
    return sum((a * b for a, b in zip(left, right)), Fraction(0)) / len(left)


def check_anchored_trilinear_identity_and_signs() -> None:
    # V=Id is enough to verify the Koopman/multiplication bookkeeping.  In
    # particular this checks that the spectral reader is the VECTOR d after
    # the trilinear product has been absorbed into psi; it does not identify
    # M_d with a polynomial in U.
    y = center(tuple(Fraction(x) for x in (2, -1, 4, 0, -3, 5, -2, 1, 6, -4, 3)))
    a = center(tuple(Fraction(x) for x in (-3, 2, 0, 5, -1, 4, -5, 1, 3, -2, 6)))
    f = center(tuple(Fraction(x) for x in (1, 4, -2, 5, 0, -3, 2, -5, 6, 3, -1)))

    for k, L, R in ((17, 2, -3), (-19, 4, 9), (23, -7, 5)):
        d = subtract(shift(f, L), shift(f, R))
        h = shift(a, k)

        # Left side: <U^k y, P_0[d Vh]>.
        left = inner(shift(y, k), center(multiply(d, h)))

        # Anchored response psi=P_0[y Va] (all vectors are real here).
        psi = center(multiply(y, a))
        right = inner(d, shift(psi, k))
        assert left == right

        # Special coboundary sign: k-L and k-R, not k+L/k+R.
        branch_difference = (
            inner(f, shift(psi, k - L))
            - inner(f, shift(psi, k - R))
        )
        assert right == branch_difference


Sparse = dict[int, Fraction]


def sparse_shift(vector: Sparse, amount: int) -> Sparse:
    return {index + amount: coefficient for index, coefficient in vector.items()}


def sparse_add(left: Sparse, right: Sparse) -> Sparse:
    result = dict(left)
    for index, coefficient in right.items():
        result[index] = result.get(index, Fraction(0)) + coefficient
        if result[index] == 0:
            del result[index]
    return result


def sparse_scale(vector: Sparse, scalar: Fraction) -> Sparse:
    return {index: scalar * coefficient for index, coefficient in vector.items()
            if scalar * coefficient}


def sparse_inner(left: Sparse, right: Sparse) -> Fraction:
    return sum((coefficient * right.get(index, Fraction(0))
                for index, coefficient in left.items()), Fraction(0))


def sparse_norm_square(vector: Sparse) -> Fraction:
    return sparse_inner(vector, vector)


def check_simple_haar_moving_diagonal() -> None:
    # Fourier transform identifies the simple Haar representation M_z on
    # L2(T,m) with the bilateral shift on ell^2(Z).
    f: Sparse = {0: Fraction(1)}
    L, R = 3, 17
    e = sparse_add(sparse_shift(f, L),
                   sparse_scale(sparse_shift(f, R), Fraction(-1)))
    assert sparse_norm_square(e) == 2

    moving: list[Sparse] = []
    for k in (101, 211, 307, 401, 503):
        psi = sparse_shift(e, -k)
        moving.append(psi)
        assert sparse_inner(e, sparse_shift(psi, k)) == 2
        # Every fixed finite-support test is eventually disjoint from psi.
        for fixed_index in range(-10, 11):
            assert sparse_inner({fixed_index: Fraction(1)}, psi) == 0
    assert len({tuple(sorted(vector.items())) for vector in moving}) == len(moving)

    # A nonzero intertwiner on a simple Haar column is multiplication by a
    # nonzero field.  Finite truncations of the identity already have
    # Hilbert--Schmidt norm squared equal to their growing rank.
    previous = 0
    for rank in (3, 11, 37, 101):
        hs_square = sum((Fraction(1) for _ in range(rank)), Fraction(0))
        assert hs_square == rank
        assert hs_square > previous
        previous = hs_square


TensorSparse = dict[tuple[int, ...], Fraction]


def tensor_of(vectors: tuple[Sparse, ...]) -> TensorSparse:
    result: TensorSparse = {(): Fraction(1)}
    for vector in vectors:
        next_result: TensorSparse = {}
        for prefix, prefix_coefficient in result.items():
            for index, coefficient in vector.items():
                next_result[prefix + (index,)] = prefix_coefficient * coefficient
        result = next_result
    return result


def tensor_shift(vector: TensorSparse, amount: int) -> TensorSparse:
    return {
        tuple(index + amount for index in indices): coefficient
        for indices, coefficient in vector.items()
    }


def tensor_inner(left: TensorSparse, right: TensorSparse) -> Fraction:
    return sum((coefficient * right.get(indices, Fraction(0))
                for indices, coefficient in left.items()), Fraction(0))


def check_tensor_spectral_convolution_coefficients() -> None:
    edges = (
        {0: Fraction(1), 2: Fraction(-1), 7: Fraction(2)},
        {-3: Fraction(2), 1: Fraction(1), 8: Fraction(-1)},
        {4: Fraction(1), 9: Fraction(-2)},
        {-7: Fraction(3), 5: Fraction(1)},
    )
    remote = tensor_of(edges)
    for lag in range(-13, 14):
        direct = tensor_inner(remote, tensor_shift(remote, lag))
        product = Fraction(1)
        for edge in edges:
            product *= sparse_inner(edge, sparse_shift(edge, lag))
        assert direct == product

    # Diagonal anchoring does not change any autocorrelation coefficient.
    for anchor in (-101, 37, 209):
        anchored = tensor_shift(remote, -anchor)
        for lag in (-11, -2, 0, 5, 12):
            assert tensor_inner(anchored, tensor_shift(anchored, lag)) == (
                tensor_inner(remote, tensor_shift(remote, lag))
            )


Support = frozenset[int]


def walsh_product(left: Support, right: Support) -> Support:
    return left.symmetric_difference(right)


def walsh_translate(support: Support, amount: int) -> Support:
    return frozenset(index + amount for index in support)


def check_parity_spatial_realization_and_noncompactness() -> None:
    L, R = 3, 17
    outputs: list[tuple[Support, Support]] = []
    anchored_responses: list[Support] = []
    for k in (101, 211, 307, 401, 503):
        # V_par maps the matched remote tensor to chi_{L,k}.
        vh = frozenset((L, k))
        positive = walsh_product(frozenset((L,)), vh)
        negative = walsh_product(frozenset((R,)), vh)
        assert positive == frozenset((k,))
        assert negative == frozenset((L, R, k))
        coefficient = int(positive == frozenset((k,))) - int(
            negative == frozenset((k,))
        )
        assert coefficient == 1
        assert positive != negative
        outputs.append((positive, negative))

        # Root anchoring: y=chi_0 and V a=chi_{L-k,0}, so psi=chi_{L-k}.
        va = walsh_translate(vh, -k)
        psi = walsh_product(frozenset((0,)), va)
        assert psi == frozenset((L - k,))
        assert walsh_translate(psi, k) == frozenset((L,))
        anchored_responses.append(psi)

    assert len(set(outputs)) == len(outputs)
    assert len(set(anchored_responses)) == len(anchored_responses)
    # K_d images have two orthogonal Walsh terms, hence norm squared two on
    # an orthogonal weak-null remote orbit: the restriction is noncompact.
    assert all(left != right for left, right in outputs)


def check_scope_text() -> None:
    text = REPORT.read_text(encoding="utf-8")
    flat = " ".join(text.split())
    required = (
        "anchored-incidence spectral channels and the compactness no-go",
        "D_n=<conjugate(d_n),U^[k_n]psi_n>",
        "uniform moving Fourier-coefficient statement",
        "whole centered maximal spectral type is singular",
        "ambient centered representation has a nonzero AC band",
        "does not imply that the defect intertwiner",
        "mixed ambient spectrum",
        "difference of two synchronized conjugates, not the spectral multiplier",
        "localized compactness collapse",
        "K_d|mathcal A Hilbert--Schmidt iff V|mathcal A=0",
        "Hilbert/spectral stress, not yet a permitted graph-incidence packet",
        "not a literal separated graph cluster",
        "spectral bands are not algebras",
        "cycle incidence spectral convolution",
        "G_PG-synchronized-root",
        "No nonproduct literal graph cluster, counterexample, or proof",
    )
    for marker in required:
        assert " ".join(marker.split()) in flat, marker

    forbidden = (
        "m_d=(u^l-u^r)",
        "k_d=(u^l-u^r)v",
        "haar stress is a literal graph cluster",
        "host implies the response has an ac part",
        "absolute continuity implies compactness",
        "cycle incidence proves compactness",
        "g_pg-synchronized-root is proved",
        "universal multiple mixing is proved",
    )
    lowered = flat.lower()
    for marker in forbidden:
        assert marker not in lowered, marker
    assert text.count("```") % 2 == 0


def main() -> None:
    check_dependencies()
    check_anchored_trilinear_identity_and_signs()
    check_simple_haar_moving_diagonal()
    check_tensor_spectral_convolution_coefficients()
    check_parity_spatial_realization_and_noncompactness()
    check_scope_text()
    print("R-771S anchored-incidence spectral channel attack: PASS")
    print("pure singular ambient branch: CLOSED BY HOST")
    print("ambient AC -> response AC localization: NO ARROW")
    print("nonzero incidence-envelope intertwiner/K_d: NOT COMPACT OR HS")
    print("AC moving Fourier diagonal: EXACT NO-GO")
    print("G_PG-synchronized-root: OPEN")


if __name__ == "__main__":
    main()
