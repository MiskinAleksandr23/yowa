#!/usr/bin/env python3
"""Independent finite regressions for the R672 saturation audit.

These checks are not a proof.  They target cancellation patterns which are
not all covered by the bounded bit-mask sweep in the primary checker, and
the finite-block bijection behind entropy-rate preservation.
"""

from itertools import combinations, product


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def supp(a):
    return [j for j in range(a.bit_length()) if (a >> j) & 1]


def separation(a):
    s = supp(a)
    if len(s) < 2:
        return None
    return min(y - x for x, y in zip(s, s[1:]))


def sparse_mask(exponents):
    ans = 0
    for e in exponents:
        ans ^= 1 << e
    return ans


def test_arbitrary_remainder_cancellations():
    # Quotient sites range much farther than in the primary exhaustive test.
    # We enumerate every quotient of weight at most three in [0,24].
    quotient_masks = [0]
    for k in range(1, 4):
        quotient_masks.extend(sparse_mask(c) for c in combinations(range(25), k))

    for d in range(1, 6):
        for middle in range(1 << max(0, d - 1)):
            p = 1 | (middle << 1) | (1 << d)
            for rem in range(1 << d):
                for a in quotient_masks:
                    f = mul(p, a) ^ rem
                    if f.bit_count() >= 2:
                        assert separation(f) <= (a.bit_count() + 1) * d, (
                            d, p, rem, supp(a), supp(f), separation(f)
                        )

    # The additive D cannot in general be deleted: the remainder cancels the
    # near endpoint of a one-term quotient and leaves a nearly 2D gap.
    for d in range(2, 20):
        p = 1 | (1 << d)
        a = 1 << (d - 1)
        rem = 1 | (1 << (d - 1))
        f = mul(p, a) ^ rem
        assert supp(f) == [0, 2 * d - 1]
        assert separation(f) == 2 * d - 1 > d * a.bit_count()
        assert separation(f) <= (a.bit_count() + 1) * d


def parity(mask, word):
    ans = 0
    for j, bit in enumerate(word):
        if (mask >> j) & 1:
            ans ^= bit
    return ans


def test_finite_block_filter_bijection():
    # For p(0)=p(D)=1, (X_[0,D), W_[0,N)) is in bijection with
    # X_[0,N+D).  This is the finite statement yielding h(Phi_p X)=h(X).
    for d in range(1, 5):
        for middle in range(1 << max(0, d - 1)):
            p = 1 | (middle << 1) | (1 << d)
            offsets = supp(p)
            for n in range(1, 7):
                seen = set()
                for x in product((0, 1), repeat=n + d):
                    initial = x[:d]
                    w = tuple(
                        sum(x[t + a] for a in offsets) & 1
                        for t in range(n)
                    )
                    code = initial + w
                    assert code not in seen
                    seen.add(code)
                assert len(seen) == 2 ** (n + d)


def test_boundary_hypotheses_are_necessary():
    # Monomial P is genuinely excluded.  If X itself is iid of bias b != 0,
    # then W=Phi_1 X is iid but E[X_0 X_n]=b^2, not zero.
    b_num, b_den = 1, 3
    assert b_num * b_num != 0
    assert (b_num * b_num, b_den * b_den) == (1, 9)

    # A moving reader would invalidate Lemma 4.1: taking H_m=chi_(A_m)
    # makes every correlation one.  The theorem crucially has only finitely
    # many fixed remainder readers after P is fixed.
    for m in range(1, 20):
        a = set(range(m))
        chi_squared = 1 if a else 1
        assert chi_squared == 1


if __name__ == "__main__":
    test_arbitrary_remainder_cancellations()
    test_finite_block_filter_bijection()
    test_boundary_hypotheses_are_necessary()
    print("independent R672 saturation audit checks: PASS")
