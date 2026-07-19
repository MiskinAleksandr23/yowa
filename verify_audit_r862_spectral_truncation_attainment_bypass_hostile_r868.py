#!/usr/bin/env python3
"""Independent finite checks for the R-868 hostile audit of R-862."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
PRIMARY = ROOT / "r862_spectral_truncation_attainment_bypass_attack.md"
PRIMARY_CHECKER = ROOT / "verify_r862_spectral_truncation_attainment_bypass_attack.py"
PRIMARY_MANIFEST = ROOT / "spectral_truncation_attainment_bypass_r862.sha256"
AUDIT = ROOT / "audit_r862_spectral_truncation_attainment_bypass_hostile_r868.md"


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_manifest(path: Path) -> None:
    for raw in path.read_text().splitlines():
        if not raw.strip():
            continue
        expected, name = raw.split(maxsplit=1)
        assert digest(ROOT / name.strip()) == expected, (path.name, name)


def check_provenance() -> None:
    check_manifest(PRIMARY_MANIFEST)
    assert digest(PRIMARY) == (
        "7f114d4e7c24d5c85e54a1ca0d787c61cf9a233641604cd150610afe7945f85f"
    )
    assert digest(PRIMARY_CHECKER) == (
        "43d28f6e758d85313f03e09971855147ed57faaca9c6a3b3b166ff5407c22738"
    )
    check_manifest(ROOT / "graph_origin_norm_attainment_audited_r817.sha256")
    check_manifest(ROOT / "response_minimal_strict_spectrum_repaired_r859.sha256")
    check_manifest(ROOT / "audit_response_minimal_strict_spectrum_repair_r866.sha256")


def p(n: int, t: F) -> F:
    return 1 - (1 - t) ** n


def check_scalar_spectral_bounds() -> None:
    grid = [F(i, 1000) for i in range(1001)]
    for n in range(1, 16):
        # The report uses a deliberately safe bound rather than the exact max.
        assert max(t * (1 - t) ** (2 * n) for t in grid) <= F(1, 2 * n + 1)
        for t in grid:
            assert 0 <= p(n, t) <= 1
            assert p(n, t) <= n * t
        for k in range(1, 16):
            assert max((1 - t) * t ** (2 * k) for t in grid) <= F(1, 2 * k + 1)

    for n in range(1, 10):
        for eta_num in range(1, 20):
            eta = F(eta_num, 100)
            for t in grid:
                if t < eta:
                    assert (1 - t) * p(n, t) ** 2 <= n * n * eta * eta


def zero(n: int):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def eye(n: int):
    a = zero(n)
    for i in range(n):
        a[i][i] = F(1)
    return a


def add(a, b):
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def sub(a, b):
    return [[x - y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def mul(a, b):
    n, m, q = len(a), len(b), len(b[0])
    assert len(a[0]) == m
    return [[sum(a[i][k] * b[k][j] for k in range(m)) for j in range(q)]
            for i in range(n)]


def power(a, n: int):
    out = eye(len(a))
    base = a
    while n:
        if n & 1:
            out = mul(out, base)
        base = mul(base, base)
        n //= 2
    return out


def principal(a, n: int):
    return [row[:n] for row in a[:n]]


def check_global_is_not_unexpanded_compression() -> None:
    # Positive contraction with an excursion from e0 to e1 and back.
    s = [[F(1, 2), F(1, 4)], [F(1, 4), F(1, 2)]]
    first_global = s[0][0]
    second_global = power(s, 2)[0][0]
    compressed = [[s[0][0]]]
    assert power(compressed, 1)[0][0] == first_global
    assert power(compressed, 2)[0][0] != second_global


def check_expanding_compressions() -> None:
    # A positive contraction: S=(I+adjacency/2)/2 on a finite path.
    size = 18
    s = zero(size)
    for i in range(size):
        s[i][i] = F(1, 2)
        if i + 1 < size:
            s[i][i + 1] = s[i + 1][i] = F(1, 4)

    # A length-j word starting at e0 visits no coordinate beyond j.
    for j in range(0, 8):
        global_moment = power(s, j)[0][0]
        r = j + 1
        assert power(principal(s, r), j)[0][0] == global_moment

    # The filtered defect is a fixed polynomial and stabilizes in a large
    # enough compression.
    n = 3
    i = eye(size)
    one_minus = sub(i, s)
    filt = sub(i, power(one_minus, n))
    q = mul(one_minus, mul(filt, filt))
    r = 2 * n + 3
    sr = principal(s, r)
    ir = eye(r)
    one_minus_r = sub(ir, sr)
    filt_r = sub(ir, power(one_minus_r, n))
    qr = mul(one_minus_r, mul(filt_r, filt_r))
    assert qr[0][0] == q[0][0]


def check_path_algebra() -> None:
    # In the ideal finite Gram limit every P/Q word is S^(p+1)(I-S)^q;
    # summing all words returns S.
    s = [[F(2, 5), F(1, 10)], [F(1, 10), F(3, 5)]]
    c = sub(eye(2), s)
    for intermediate in range(0, 8):
        total = zero(2)
        for word in product((0, 1), repeat=intermediate):
            retained = sum(word)
            complementary = intermediate - retained
            total = add(total, mul(power(s, retained + 1),
                                   power(c, complementary)))
        assert total == s


def check_scalar_firewall() -> None:
    rho2 = F(9, 16)
    relative_defect = 1 - rho2
    last_filter = F(0)
    last_power = F(1)
    for n in range(1, 40):
        filt = p(n, rho2)
        assert filt >= last_filter
        last_filter = filt
        # Normalizing the filtered vector does not change relative defect.
        assert relative_defect == 1 - rho2
    for k in range(1, 40):
        amp = rho2 ** k
        assert amp < last_power
        last_power = amp
        absolute_defect = relative_defect * amp * amp
        assert absolute_defect > 0
    assert last_filter > F(999999, 1000000)
    assert last_power < F(1, 10**9)


def check_scope_language() -> None:
    primary = PRIMARY.read_text()
    audit = AUDIT.read_text()
    for phrase in (
        "tilde(nu)_d(B)=Tr[K_d 1_B(S)]",
        "not the finite-compression measure",
        "S_(d,R)^j h ->S^jh",
        "does not use the Moore--Penrose/simultaneous-span formulas",
        "G_visible-strict-graph-decoherence-release",
        "universal multiple mixing theorem;                             OPEN.",
    ):
        assert phrase in primary, phrase
    for phrase in (
        "PASS, with one mandatory inherited-provenance reading",
        "every leaf is an actual",
        "bounded legal finite-projective graph leaf",
        "Mere boundedness and pure-topness would not suffice",
        "G_visible-strict-graph-decoherence-release",
        "R-817 hypotheses on the abstract positive branch",
        "Moore--Penrose endpoint formula imported",
        "whole theorem              OPEN",
    ):
        assert phrase in audit, phrase


def main() -> None:
    check_provenance()
    check_scalar_spectral_bounds()
    check_global_is_not_unexpanded_compression()
    check_expanding_compressions()
    check_path_algebra()
    check_scalar_firewall()
    check_scope_language()
    print("R-868 hostile audit of R-862: PASS (scope-qualified)")


if __name__ == "__main__":
    main()
