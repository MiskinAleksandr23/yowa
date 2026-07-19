#!/usr/bin/env python3
"""Independent exact hostile checks for frozen R-727."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent
REPORT = ROOT / "interleaved_replica_gram_r727.md"
UPSTREAM = ROOT / "verify_r727_interleaved_replica_gram.py"
UPSTREAM_MANIFEST = ROOT / "interleaved_replica_gram_r727.sha256"

EXPECTED = {
    REPORT: "e39019dc8425257358fc28e6e2f630bab22f00d78db4f6427fa43a86582da91a",
    UPSTREAM: "bdfda74620cf2e49a2141a03df1c95ff066acca5599fb78699ee1781b7d3e71e",
    UPSTREAM_MANIFEST: "fc01da494c6d674af90c802637991aee0df72029c7b4f752e586235bf70d4ce4",
}


def frozen_hashes_and_upstream_pass():
    for path, expected in EXPECTED.items():
        assert sha256(path.read_bytes()).hexdigest() == expected, path.name
    checked = subprocess.run(
        ["sha256sum", "-c", UPSTREAM_MANIFEST.name],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "interleaved_replica_gram_r727.md: OK" in checked.stdout
    assert "verify_r727_interleaved_replica_gram.py: OK" in checked.stdout
    upstream = subprocess.run(
        ["python3", UPSTREAM.name],
        cwd=ROOT,
        check=True,
        text=True,
        capture_output=True,
    )
    assert "R-727 interleaved replica Gram optimization: PASS" in upstream.stdout


def histories(depth):
    return tuple(product((0, 1), repeat=depth))


def coefficient_pair(h, depth):
    zero = (0,) * depth
    one = (1,) * depth
    m = 2**depth - 2
    if h == zero:
        return Fraction(1), Fraction(0)
    if h == one:
        return Fraction(0), Fraction(1)
    return -Fraction(1, m), -Fraction(1, m)


def gram_from_block(depth, a, b, c):
    """Return B K B^T, using exact rational coefficient pairs."""
    hs = histories(depth)
    coeff = {h: coefficient_pair(h, depth) for h in hs}
    gram = {}
    for h, k in product(hs, repeat=2):
        x0, x1 = coeff[h]
        y0, y1 = coeff[k]
        gram[h, k] = a * x0 * y0 + c * (x0 * y1 + x1 * y0) + b * x1 * y1
    return hs, coeff, gram


def tier0_boundary_audit():
    probes = (
        (Fraction(1), Fraction(1), Fraction(1)),       # rank-one J
        (Fraction(1), Fraction(1), Fraction(-1)),      # u+v=0
        (Fraction(0), Fraction(1), Fraction(0)),       # zero endpoint
        (Fraction(0), Fraction(0), Fraction(0)),       # zero Gram
        (Fraction(1), Fraction(1, 4), Fraction(-1, 2)),
        (Fraction(3, 4), Fraction(1, 3), Fraction(1, 4)),
    )
    for depth in range(2, 8):
        zero, one = (0,) * depth, (1,) * depth
        m = 2**depth - 2
        for a, b, c in probes:
            assert a >= 0 and b >= 0 and a * b >= c * c
            hs, coeff, gram = gram_from_block(depth, a, b, c)
            assert gram[zero, zero] == a
            assert gram[one, one] == b
            assert gram[zero, one] == c
            # Sum of coefficient vectors is zero, hence all Gram row sums vanish.
            assert sum((coeff[h][0] for h in hs), Fraction()) == 0
            assert sum((coeff[h][1] for h in hs), Fraction()) == 0
            assert all(sum((gram[h, k] for k in hs), Fraction()) == 0 for h in hs)
            assert sum(gram.values(), Fraction()) / len(hs) == 0
            s = a + b + 2 * c
            for h in hs:
                if h not in (zero, one):
                    assert gram[h, h] == s / (m * m)
            if a <= 1 and b <= 1:
                assert all(Fraction(0) <= gram[h, h] <= 1 for h in hs)

    # Exact d=1 exception: no free histories.
    for a, b, c in probes:
        _, _, gram = gram_from_block(1, a, b, c)
        assert sum(gram.values(), Fraction()) / 2 == (a + b + 2 * c) / 2


def chi(subset, h):
    return -1 if sum(h[q] for q in subset) % 2 else 1


def tier1_spectral_audit():
    expected = {
        2: (Fraction(0), Fraction(1, 2)),
        3: (Fraction(1, 3), Fraction(2, 3)),
        4: (Fraction(1, 2), Fraction(3, 4)),
        5: (Fraction(3, 5), Fraction(4, 5)),
        6: (Fraction(2, 3), Fraction(5, 6)),
    }
    for depth in range(1, 7):
        hs = histories(depth)
        n = len(hs)
        directed_count = depth * n
        undirected = {
            tuple(sorted((h, h[:q] + (1 - h[q],) + h[q + 1 :])))
            for h in hs
            for q in range(depth)
        }
        assert len(undirected) == directed_count // 2

        # Every nonempty Walsh character has exact difference energy 4|S|.
        for mask in range(1, 2**depth):
            subset = tuple(q for q in range(depth) if mask & (1 << q))
            assert sum(chi(subset, h) for h in hs) == 0
            energy = Fraction()
            edge_inner_sum = Fraction()
            for h in hs:
                value = chi(subset, h)
                for q in range(depth):
                    k = h[:q] + (1 - h[q],) + h[q + 1 :]
                    other = chi(subset, k)
                    energy += Fraction((value - other) ** 2, n)
                    edge_inner_sum += Fraction(value * other, depth * n)
            assert energy == 4 * len(subset)
            assert edge_inner_sum == Fraction(depth - 2 * len(subset), depth)

        raw = Fraction(depth - 2, depth)
        agreement = Fraction(depth - 1, depth)
        anti_flat = 1 - raw
        flat = 1 + raw - 2 * agreement
        assert anti_flat == Fraction(2, depth)
        assert flat == 0
        assert Fraction(1 + raw, 2) == agreement
        if depth in expected:
            assert (raw, agreement) == expected[depth]


def provenance_and_wording_markers():
    report = REPORT.read_text()
    required = (
        "average edge inner product <=1-2/d",
        "directed-edge average",
        "agreement score=(1+edge inner product)/2",
        "not** claimed to have",
        "not a physical upgrade",
        "grouped/interleaved limit theorem",
        "need not be finite marginals of one stationary sign process",
        "physical interleaved provenance",
        "remains open",
        "Neither tier constructs",
    )
    for marker in required:
        assert marker in report, marker

    audit = (ROOT / "audit_r727_interleaved_replica_gram.md").read_text()
    assert "maximum directed-edge average" in audit
    assert "largest individual edge inner product" in audit
    assert "R-724" in audit and "R-726" in audit
    assert "No frozen R-727 file was modified" in audit


def main():
    frozen_hashes_and_upstream_pass()
    tier0_boundary_audit()
    tier1_spectral_audit()
    provenance_and_wording_markers()
    print("hostile audit R-727: ACCEPT")
    print("frozen hashes + upstream checker/manifest: PASS")
    print("Tier 0 boundary Gram completions: PASS")
    print("Tier 1 directed/undirected normalization and 4|S| spectrum: PASS")
    print("raw 1-2/d versus agreement 1-1/d: PASS")
    print("physical provenance firewall: PASS")


if __name__ == "__main__":
    main()
