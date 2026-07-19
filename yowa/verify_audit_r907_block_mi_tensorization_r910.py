#!/usr/bin/env python3
"""Independent finite/provenance checks for the hostile R-910 audit.

These checks verify exact finite identities and frozen hashes.  They do
not prove the open fixed-reader redundancy deficit, G_2, triple mixing, or
the universal Rokhlin multiple-mixing implication.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import log2
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r907_block_mi_tensorization_attack.md"
AUDIT = ROOT / "audit_r907_block_mi_tensorization_r910.md"

PINNED_DIGESTS = {
    "block_mi_tensorization_attack_r907.sha256":
        "846790ebca0506ff32303468e07c68a6764008b6f1c4e48ef41b64c0c645a37b",
    "audit_scalar_z_interval_entropy_r906.sha256":
        "e27a2a9bd46be30e5a5ae889d7d03795fe4d7493e822212b227621b16ef216f5",
}


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def verify_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        raw = raw.strip()
        if not raw:
            continue
        expected, name = raw.split(maxsplit=1)
        assert digest(ROOT / name.strip()) == expected, (path.name, name)


def check_frozen_provenance() -> None:
    for name, expected in PINNED_DIGESTS.items():
        path = ROOT / name
        assert digest(path) == expected, (name, digest(path), expected)
        verify_manifest(path)


def entropy(law: dict[object, F]) -> float:
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def marginal(law, transform):
    out = {}
    for point, mass in law.items():
        key = transform(point)
        out[key] = out.get(key, F(0)) + mass
    assert sum(out.values(), F(0)) == 1
    return out


def mi(law, xmap, ymap) -> float:
    return (
        entropy(marginal(law, xmap))
        + entropy(marginal(law, ymap))
        - entropy(marginal(law, lambda z: (xmap(z), ymap(z))))
    )


def cmi(law, xmap, ymap, zmap) -> float:
    return (
        entropy(marginal(law, lambda p: (xmap(p), zmap(p))))
        + entropy(marginal(law, lambda p: (ymap(p), zmap(p))))
        - entropy(marginal(law, zmap))
        - entropy(marginal(law, lambda p: (xmap(p), ymap(p), zmap(p))))
    )


def arbitrary_word_law(length: int = 3):
    words = tuple(product((0, 1), repeat=length))
    raw = {}
    for number, (x, y) in enumerate(product(words, repeat=2), start=1):
        raw[(x, y)] = F(1 + (number * number + 3 * number) % 11)
    total = sum(raw.values(), F(0))
    return {point: mass / total for point, mass in raw.items()}


def total_correlation(law, wordmap, length: int) -> float:
    site_sum = sum(
        entropy(marginal(law, lambda p, t=t: wordmap(p)[t]))
        for t in range(length)
    )
    return site_sum - entropy(marginal(law, wordmap))


def check_total_correlation_and_chain() -> None:
    n = 3
    law = arbitrary_word_law(n)
    xword = lambda p: p[0]
    yword = lambda p: p[1]
    wword = lambda p: tuple(zip(p[0], p[1]))

    block_mi = mi(law, xword, yword)
    site_mi = sum(
        mi(law, lambda p, t=t: p[0][t], lambda p, t=t: p[1][t])
        for t in range(n)
    )
    tc_x = total_correlation(law, xword, n)
    tc_y = total_correlation(law, yword, n)
    tc_w = total_correlation(law, wword, n)
    rhs = site_mi - tc_x - tc_y + tc_w
    assert abs(block_mi - rhs) < 1e-11
    assert tc_w + 1e-11 >= tc_x
    assert tc_w + 1e-11 >= tc_y
    omega = tc_x + tc_y - tc_w
    assert omega <= site_mi + 1e-11

    causal = sum(
        cmi(
            law,
            lambda p, t=t: p[0][t],
            lambda p, t=t: p[1][t],
            lambda p, t=t: tuple(zip(p[0][:t], p[1][:t])),
        )
        for t in range(n)
    )
    assert causal <= block_mi + 1e-11


def iid_pair_block_law(length: int):
    one = {
        (0, 0): F(3, 8),
        (0, 1): F(1, 8),
        (1, 0): F(1, 8),
        (1, 1): F(3, 8),
    }
    law = {((), ()): F(1)}
    for _ in range(length):
        extended = {}
        for (xword, yword), old_mass in law.items():
            for (x, y), mass in one.items():
                key = (xword + (x,), yword + (y,))
                extended[key] = extended.get(key, F(0)) + old_mass * mass
        law = extended
    return law


def relative_entropy(law, reference) -> float:
    answer = 0.0
    for point, mass in law.items():
        if not mass:
            continue
        ref = reference.get(point, F(0))
        assert ref > 0
        answer += float(mass) * log2(float(mass / ref))
    return answer


def product_reference(law):
    xlaw = marginal(law, lambda p: p[0])
    ylaw = marginal(law, lambda p: p[1])
    return {
        (x, y): px * py
        for x, px in xlaw.items()
        for y, py in ylaw.items()
    }


def check_kl_identity_and_growth() -> None:
    one_mi = None
    previous = -1.0
    for n in range(1, 6):
        law = iid_pair_block_law(n)
        block_mi = mi(law, lambda p: p[0], lambda p: p[1])
        kl = relative_entropy(law, product_reference(law))
        assert abs(block_mi - kl) < 1e-11
        if one_mi is None:
            one_mi = block_mi
            assert one_mi > 0
        assert abs(block_mi - n * one_mi) < 1e-10
        assert block_mi >= previous
        previous = block_mi


def biased_mass(sign: int, rho: F) -> F:
    return (1 + rho * sign) / 2


def check_common_root_schur_and_screening() -> None:
    rho = F(1, 3)
    theta = rho * rho
    ex = ey = exy = gram = F(0)
    for a, bi, bj, bk in product((-1, 1), repeat=4):
        mass = F(1, 2)
        mass *= biased_mass(bi, rho)
        mass *= biased_mass(bj, rho)
        mass *= biased_mass(bk, rho)
        x = F(a * bi)
        y = F(a) * (F(bk) - theta * F(bj))
        ex += mass * x
        ey += mass * y
        exy += mass * x * y
        gram += mass * F(a * bi) * F(a * bj)
    assert ex == 0 and ey == 0
    assert gram == theta
    assert exy == theta * (1 - theta) > 0

    # Independent coordinate words remain conditionally independent after
    # multiplication by an arbitrary common root word.
    root_law = {
        (1, 1, 1): F(1, 4),
        (1, -1, -1): F(1, 4),
        (-1, 1, -1): F(1, 4),
        (-1, -1, 1): F(1, 4),
    }
    private_law = {
        (1, 1, 1): F(1, 2),
        (1, -1, 1): F(1, 6),
        (-1, 1, 1): F(1, 6),
        (1, 1, -1): F(1, 6),
    }
    law = {}
    for a, bi, bj, bk in product(root_law, private_law,
                                  private_law, private_law):
        mass = root_law[a] * private_law[bi] * private_law[bj] * private_law[bk]
        x = tuple(F(a[t] * bi[t]) for t in range(3))
        y = tuple(F(a[t]) * (F(bk[t]) - theta * F(bj[t])) for t in range(3))
        point = (a, x, y)
        law[point] = law.get(point, F(0)) + mass
    assert sum(law.values(), F(0)) == 1
    conditional = cmi(law, lambda p: p[1], lambda p: p[2], lambda p: p[0])
    assert abs(conditional) < 1e-11
    block_mi = mi(law, lambda p: p[1], lambda p: p[2])
    root_entropy = entropy(marginal(law, lambda p: p[0]))
    assert block_mi <= root_entropy + 1e-11


def check_six_role_face_code() -> None:
    vectors = tuple(product((0, 1), repeat=2))
    law = {}
    mass = F(1, len(vectors) ** 5)
    for first_five in product(vectors, repeat=5):
        sixth = tuple(sum(word[t] for word in first_five) % 2 for t in range(2))
        point = first_five + (sixth,)
        law[point] = mass
    assert sum(law.values(), F(0)) == 1
    assert abs(entropy(law) - 10.0) < 1e-11
    for omitted in range(6):
        face = marginal(
            law,
            lambda p, omitted=omitted:
                tuple(p[r] for r in range(6) if r != omitted),
        )
        assert len(face) == len(vectors) ** 5
        assert all(value == mass for value in face.values())


def check_scope() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for phrase in (
        "G_R907-fixed-reader-temporal-redundancy-deficit",
        "I(X^N;Y^N)=D(Q_N||R_N)",
        "row label l equals a scalar T-time;                       NO",
        "R-907 proves neither (0.8)",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "PASS AS SCOPED",
        "The phrase \"no uniform rate is available\"",
        "it is not a scalar time of\n`T`",
        "literal fixed-reader, fully separated chronology ->linear release; OPEN",
        "no upgrade of the\nglobal theorem status",
    ):
        assert phrase in audit, phrase
    for forbidden in (
        "R-907 proves the fixed-reader temporal-redundancy deficit",
        "R-907 proves triple mixing",
        "The firewall is a counterexample to Rokhlin",
    ):
        assert forbidden not in audit, forbidden


def main() -> None:
    check_frozen_provenance()
    check_total_correlation_and_chain()
    check_kl_identity_and_growth()
    check_common_root_schur_and_screening()
    check_six_role_face_code()
    check_scope()
    print("R-910 independent hostile audit checks: PASS")
    print("R-907 total-correlation and fixed-triple KL claims: PASS")
    print("R-907 countable-product scalar firewall: PASS")
    print("Fixed-reader moving redundancy deficit and G_2: OPEN")


if __name__ == "__main__":
    main()
