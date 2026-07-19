#!/usr/bin/env python3
"""Exact finite checks for R-628 and its independent audit.

Only finite algebraic and probability identities are checked here.  No
asymptotic multiple-mixing assertion is tested computationally.
"""

from fractions import Fraction as Q
from itertools import product


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), Q(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matvec(a, v):
    return [sum((a[i][j] * v[j] for j in range(len(v))), Q(0))
            for i in range(len(a))]


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), Q(0))


def add(a, b):
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def scale(c, a):
    return [[c * x for x in row] for row in a]


def kron(a, b):
    return [
        [a[i][j] * b[k][ell]
         for j in range(len(a[0])) for ell in range(len(b[0]))]
        for i in range(len(a)) for k in range(len(b))
    ]


def block2(a, b, c, d):
    """Two-by-two block matrix with equally sized square blocks."""
    n = len(a)
    return [a[i] + b[i] for i in range(n)] + [c[i] + d[i] for i in range(n)]


def qform(a, v):
    return dot(matvec(a, v), v)


def check_c3_orientation():
    # U e_j=e_(j+1), while R e_j=e_(-j), indices modulo three.
    u = [[Q(0) for _ in range(3)] for _ in range(3)]
    r = [[Q(0) for _ in range(3)] for _ in range(3)]
    for j in range(3):
        u[(j + 1) % 3][j] = Q(1)
        r[(-j) % 3][j] = Q(1)
    u_inv = transpose(u)
    assert matmul(r, u) == matmul(u_inv, r)
    assert transpose(r) == r
    assert matmul(r, r) == eye(3)
    assert matvec(r, [Q(1)] * 3) == [Q(1)] * 3
    assert qform(r, [Q(0), Q(1), Q(-1)]) == Q(-2)

    pi = [[Q(1, 3) for _ in range(3)] for _ in range(3)]
    assert matmul(pi, u) == matmul(u_inv, pi)
    assert matmul(pi, pi) == pi

    # Every real symmetric reverse matrix is Hankel-circulant.  Sample an
    # exact nonuniform one and verify that its centered compression has trace
    # zero and a negative determinant.
    a, b, c = Q(1, 2), Q(1, 3), Q(1, 6)
    k = [[a, b, c], [b, c, a], [c, a, b]]
    assert matmul(k, u) == matmul(u_inv, k)
    assert transpose(k) == k
    assert all(sum(row, Q(0)) == Q(1) for row in k)
    p = [Q(1), Q(-1), Q(0)]
    q = [Q(1), Q(1), Q(-2)]
    # Gram determinant in a nonorthonormal centered basis is still negative.
    kp, kq = matvec(k, p), matvec(k, q)
    det = dot(kp, p) * dot(kq, q) - dot(kp, q) * dot(kq, p)
    assert det < 0


def sign_product(word):
    ans = 1
    for x in word:
        ans *= x
    return ans


def pure_top_law(r, theta):
    return {
        word: Q(1, 2**r) * (Q(1) + theta * sign_product(word))
        for word in product((-1, 1), repeat=r)
    }


def marginal(law, indices):
    out = {}
    for word, mass in law.items():
        key = tuple(word[i] for i in indices)
        out[key] = out.get(key, Q(0)) + mass
    return out


def check_rank_one_and_pure_top():
    # Product reflection form on a two-point X: centered chiral readers have
    # zero form, while a full antisymmetric doubled reader is negative.
    states = tuple(product((-1, 1), repeat=2))
    f = {(x, y): Q(x) for x, y in states}
    centered_form = sum((f[z] * f[(z[1], z[0])] for z in states), Q(0)) / 4
    assert centered_form == 0
    anti = {(x, y): Q(x - y) for x, y in states}
    anti_form = sum((anti[z] * anti[(z[1], z[0])] for z in states), Q(0)) / 4
    norm2 = sum((anti[z] ** 2 for z in states), Q(0)) / 4
    assert anti_form == -norm2 < 0

    theta = Q(1, 2)
    law = pure_top_law(4, theta)
    assert sum(law.values(), Q(0)) == 1
    roles = range(4)
    for mask in range(1, 2**4 - 1):
        indices = tuple(i for i in roles if mask & (1 << i))
        got = marginal(law, indices)
        assert set(got.values()) == {Q(1, 2 ** len(indices))}

    # A=z0*z1 and B=z2*z3 are fair with E(AB)=theta.
    ea = sum((mass * word[0] * word[1] for word, mass in law.items()), Q(0))
    eb = sum((mass * word[2] * word[3] for word, mass in law.items()), Q(0))
    eab = sum((mass * sign_product(word) for word, mass in law.items()), Q(0))
    assert ea == eb == 0
    assert eab == theta


def folded_kernel(theta):
    # State a=(a_x,a_y); target c=(c_x,c_y).  Independent binary noise is
    # applied crosswise.  Rows are source states and columns target states.
    states = tuple(product((-1, 1), repeat=2))
    kernel = []
    for ax, ay in states:
        row = []
        for cx, cy in states:
            row.append(
                Q(1, 4)
                * (1 + theta * ay * cx)
                * (1 + theta * ax * cy)
            )
        kernel.append(row)
    return states, kernel


def expectation(states, values):
    return sum(values, Q(0)) / len(states)


def apply_kernel(kernel, values):
    return [sum((p * values[j] for j, p in enumerate(row)), Q(0))
            for row in kernel]


def check_folded_channel():
    theta = Q(1, 2)
    states, k = folded_kernel(theta)
    assert transpose(k) == k
    assert all(all(x >= 0 for x in row) for row in k)
    assert all(sum(row, Q(0)) == 1 for row in k)
    assert all(sum(k[i][j] for i in range(4)) == 1 for j in range(4))

    hx = [Q(x) for x, y in states]
    hy = [Q(y) for x, y in states]
    hp = [Q(x * y) for x, y in states]
    one = [Q(1)] * 4
    assert apply_kernel(k, one) == one
    assert apply_kernel(k, hx) == [theta * x for x in hy]
    assert apply_kernel(k, hy) == [theta * x for x in hx]
    assert apply_kernel(k, hp) == [theta**2 * x for x in hp]

    plus = [x + y for x, y in zip(hx, hy)]
    minus = [x - y for x, y in zip(hx, hy)]
    assert apply_kernel(k, plus) == [theta * x for x in plus]
    assert apply_kernel(k, minus) == [-theta * x for x in minus]
    assert expectation(states, [a * b for a, b in zip(apply_kernel(k, minus), minus)]) < 0

    # Squaring removes the negative eigenvalue but changes the orientation.
    k2 = matmul(k, k)
    assert transpose(k2) == k2
    assert qform(k2, [Q(2), Q(-1), Q(3), Q(-4)]) >= 0

    # A dummy Cartesian factor preserves the negative vector.
    pi2 = [[Q(1, 2), Q(1, 2)], [Q(1, 2), Q(1, 2)]]
    kt = kron(k, pi2)
    v = []
    for x in minus:
        v.extend((x, x))
    assert qform(kt, v) < 0


def check_cyclic_completion():
    a3 = [[Q(0) if i == j else Q(1, 2) for j in range(3)] for i in range(3)]
    assert transpose(a3) == a3
    assert all(sum(row, Q(0)) == 1 for row in a3)
    assert all(x >= 0 for row in a3 for x in row)
    assert qform(a3, [Q(1), Q(-1), Q(0)]) == Q(-1)


def check_bernoulli_hankel():
    # Exact cylinder enumeration for f=xi_0+xi_1.
    def corr(k):
        coordinates = tuple(range(0, k + 2))
        total = Q(0)
        for word in product((-1, 1), repeat=len(coordinates)):
            xi = dict(zip(coordinates, word))
            total += Q((xi[0] + xi[1]) * (xi[k] + xi[k + 1]))
        return total / (2 ** len(coordinates))

    c = [corr(k) for k in range(3)]
    assert c == [Q(2), Q(1), Q(0)]
    h = [[c[i + j] ** 2 for j in range(2)] for i in range(2)]
    assert h == [[Q(4), Q(1)], [Q(1), Q(0)]]
    assert h[0][0] * h[1][1] - h[0][1] * h[1][0] == Q(-1)
    assert qform(h, [Q(1), Q(-3)]) == Q(-2)

    # In contrast the Toeplitz correlation-square minor is PSD.
    toeplitz = [[c[abs(i - j)] ** 2 for j in range(2)] for i in range(2)]
    assert toeplitz == [[Q(4), Q(1)], [Q(1), Q(4)]]
    assert toeplitz[0][0] * toeplitz[1][1] - toeplitz[0][1] ** 2 == Q(15)

    # The flip-even vector u has ||Wu-W^{-1}u||^2=8.
    u_norm2 = c[0] ** 2
    cross = c[2] ** 2
    assert 2 * u_norm2 - 2 * cross == Q(8)


def check_absolute_value_orientation():
    # On C3 use positive noise N=aI+(1-a)Pi and K=R N.  Then K is reverse,
    # |K|=N is forward, and N is not reverse unless it is Pi.
    u = [[Q(0) for _ in range(3)] for _ in range(3)]
    r = [[Q(0) for _ in range(3)] for _ in range(3)]
    for j in range(3):
        u[(j + 1) % 3][j] = Q(1)
        r[(-j) % 3][j] = Q(1)
    u_inv = transpose(u)
    pi = [[Q(1, 3) for _ in range(3)] for _ in range(3)]
    alpha = Q(1, 2)
    n = add(scale(alpha, eye(3)), scale(1 - alpha, pi))
    k = matmul(r, n)
    assert matmul(k, u) == matmul(u_inv, k)
    assert matmul(n, u) == matmul(u, n)
    assert matmul(n, u) != matmul(u_inv, n)
    assert matmul(k, k) == matmul(n, n)


def check_tag_gram_completion():
    u = [[Q(0) for _ in range(3)] for _ in range(3)]
    for j in range(3):
        u[(j + 1) % 3][j] = Q(1)
    u_inv = transpose(u)
    zero = [[Q(0) for _ in range(3)] for _ in range(3)]
    ident = eye(3)
    pi = [[Q(1, 3) for _ in range(3)] for _ in range(3)]

    # A is an ordinary positive Markov channel commuting with U.
    channel = add(scale(Q(1, 2), ident), scale(Q(1, 2), pi))
    assert matmul(channel, u) == matmul(u, channel)
    gram = block2(
        matmul(channel, channel), channel,
        channel, ident,
    )
    # Exact Gram identity: <G(x,y),(x,y)>=||A x+y||^2.
    tests = (
        [Q(1), Q(-2), Q(3), Q(0), Q(1), Q(-1)],
        [Q(-1), Q(4), Q(2), Q(3), Q(-2), Q(1)],
    )
    for vector in tests:
        x, y = vector[:3], vector[3:]
        rhs = dot(
            [a + b for a, b in zip(matvec(channel, x), y)],
            [a + b for a, b in zip(matvec(channel, x), y)],
        )
        assert qform(gram, vector) == rhs >= 0

    # The factor-preserving tag swap advances U on either tag.  The Gram
    # completion is positive but fails the reverse block equations.
    w_factor = block2(zero, u, u, zero)
    w_factor_inv = transpose(w_factor)
    assert matmul(w_factor, w_factor) == block2(
        matmul(u, u), zero, zero, matmul(u, u)
    )
    assert matmul(gram, w_factor) != matmul(w_factor_inv, gram)

    # If the two tag transitions use U and U^{-1}, all base evolution cancels
    # in two steps.  A nontrivial positive Markov reverse channel now exists,
    # but only because the dynamics is period two.
    w_cancel = block2(zero, u, u_inv, zero)
    assert transpose(w_cancel) == w_cancel
    assert matmul(w_cancel, w_cancel) == eye(6)
    epsilon = Q(1, 2)
    g_cancel = scale(Q(1, 1) / (1 + epsilon), add(eye(6), scale(epsilon, w_cancel)))
    assert transpose(g_cancel) == g_cancel
    assert all(all(x >= 0 for x in row) for row in g_cancel)
    assert all(sum(row, Q(0)) == 1 for row in g_cancel)
    assert matmul(g_cancel, w_cancel) == matmul(transpose(w_cancel), g_cancel)
    # Positivity follows from eigenvalues (1+-epsilon)/(1+epsilon); verify
    # it also by the exact involution square identity on sample vectors.
    for vector in tests:
        reflected = matvec(w_cancel, vector)
        lhs = qform(g_cancel, vector)
        lower = Q(1 - epsilon, 1 + epsilon) * dot(vector, vector)
        assert lhs >= lower > 0
        assert matvec(w_cancel, reflected) == vector


def main():
    check_c3_orientation()
    check_rank_one_and_pure_top()
    check_folded_channel()
    check_cyclic_completion()
    check_bernoulli_hankel()
    check_absolute_value_orientation()
    check_tag_gram_completion()
    print("R-628 reversible/reflection checks passed exactly.")


if __name__ == "__main__":
    main()
