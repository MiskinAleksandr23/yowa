#!/usr/bin/env python3
"""Exact conditional-replica ledgers for R-586."""

from fractions import Fraction
from itertools import product


def sign_moment(law, mask):
    return sum(probability * product_sign(values[i] for i in mask)
               for values, probability in law.items())


def product_sign(values):
    out = 1
    for value in values:
        out *= value
    return out


def hidden_tag_law(k, rho, eta):
    """G,H fair; D_j iid given them with mean G(rho+eta H)."""
    law = {}
    for g, h in product((-1, 1), repeat=2):
        q = g * (rho + eta * h)
        assert -1 <= q <= 1
        for ds in product((-1, 1), repeat=k):
            probability = Fraction(1, 4)
            for d in ds:
                probability *= (1 + d * q) / 2
            law[(g, h) + ds] = probability
    assert sum(law.values(), Fraction(0)) == 1
    assert all(probability >= 0 for probability in law.values())
    return law


def check_hidden_tag_fourier_nonnegativity():
    rho = Fraction(1, 4)
    eta = Fraction(1, 8)
    k = 5
    law = hidden_tag_law(k, rho, eta)

    # Every Walsh coefficient of the full finite exchangeable law is
    # nonnegative, despite the hidden conditional-response component.
    dimension = k + 2
    for mask_bits in range(1 << dimension):
        mask = [i for i in range(dimension) if mask_bits & (1 << i)]
        assert sign_moment(law, mask) >= 0

    assert sign_moment(law, [0]) == 0
    assert sign_moment(law, [2]) == 0
    assert sign_moment(law, [0, 2]) == rho
    assert sign_moment(law, [2, 3]) == rho * rho + eta * eta

    # Projecting away H gives the exact BSC pair response E(D|G)=rho G.
    for g in (-1, 1):
        mass = sum(probability for values, probability in law.items()
                   if values[0] == g)
        d_mean = sum(probability * values[2]
                     for values, probability in law.items()
                     if values[0] == g) / mass
        assert d_mean == rho * g

    # The positive linear decoder retains the eta^2/rho^2 residual.
    mse = Fraction(0)
    for values, probability in law.items():
        g = values[0]
        ds = values[2:]
        a_k = sum(ds, Fraction(0)) / (rho * k)
        mse += probability * (a_k - g) ** 2
    q2 = rho * rho + eta * eta
    formula = q2 / (rho * rho) - 1 + (1 - q2) / (rho * rho * k)
    assert mse == formula
    assert mse > (1 - rho * rho) / (rho * rho * k)


def check_favorable_bsc_decoder():
    rho = Fraction(2, 5)
    for k in range(1, 8):
        law = hidden_tag_law(k, rho, Fraction(0))
        mse = Fraction(0)
        second_moment = Fraction(0)
        correlation = Fraction(0)
        for values, probability in law.items():
            g = values[0]
            ds = values[2:]
            a_k = sum(ds, Fraction(0)) / (rho * k)
            mse += probability * (a_k - g) ** 2
            second_moment += probability * a_k * a_k
            correlation += probability * a_k * g
        assert correlation == 1
        assert second_moment == 1 + (1 - rho * rho) / (rho * rho * k)
        assert mse == (1 - rho * rho) / (rho * rho * k)

        # A_K has K positive Walsh coefficients 1/(rho K).
        walsh_l1 = k * abs(Fraction(1, 1) / (rho * k))
        assert walsh_l1 == 1 / rho


def check_general_conditional_response_formula():
    """Directly verify the q/rho limiting target for a finite anchor."""
    rho = Fraction(1, 3)
    # Four equiprobable anchor atoms with a fair marked sign.  The response
    # has the correct projection onto G but a nonzero orthogonal component.
    anchors = [
        (1, Fraction(1, 2)),
        (1, Fraction(1, 6)),
        (-1, Fraction(-1, 6)),
        (-1, Fraction(-1, 2)),
    ]
    assert sum(q for g, q in anchors if g == 1) / 2 == rho
    assert sum(q for g, q in anchors if g == -1) / 2 == -rho
    q2 = sum(q * q for _, q in anchors) / len(anchors)

    for k in (1, 2, 5, 9):
        mse = Fraction(0)
        for g, q in anchors:
            for ds in product((-1, 1), repeat=k):
                probability = Fraction(1, len(anchors))
                for d in ds:
                    probability *= (1 + d * q) / 2
                a_k = sum(ds, Fraction(0)) / (rho * k)
                mse += probability * (a_k - g) ** 2
        formula = q2 / (rho * rho) - 1 + (1 - q2) / (rho * rho * k)
        assert mse == formula


def check_robust_gram_identity():
    rho = Fraction(1, 3)
    k = 4
    law = hidden_tag_law(k, rho, Fraction(1, 9))
    gamma = sign_moment(law, [2, 3])
    anchor = sign_moment(law, [0, 2])
    direct = Fraction(0)
    for values, probability in law.items():
        a_k = sum(values[2:], Fraction(0)) / (rho * k)
        direct += probability * (a_k - values[0]) ** 2
    expanded = (Fraction(1, rho * rho * k)
                + Fraction(k - 1, rho * rho * k) * gamma
                + 1 - 2 * anchor / rho)
    assert direct == expanded


def main():
    check_hidden_tag_fourier_nonnegativity()
    check_favorable_bsc_decoder()
    check_general_conditional_response_formula()
    check_robust_gram_identity()
    print("R-586 positive linear decoder ledgers: PASS")


if __name__ == "__main__":
    main()
