# Near-deterministic colored relations and bounded elimination

This note isolates the norm-one sector of a hypothetical failed triple.
Unlike a general soft defect, an asymptotically deterministic top relation
can be manipulated as a Laurent-module relation with an error ledger.  Three
colored relations eliminate two colors using only six translated errors.
The result is a sequence of arbitrarily accurate, at-most-six-site parity
checks on one fixed sign process.  The remaining passage from bounded-arity
checks to a two-site check still has a geometry-dependent coefficient and
cannot be made uniform from qualitative mixing alone.

## 1. Sign relations and the polynomial ledger

Let `R=F_2[u,u^(-1)]`.  Suppose fixed sign functions

```text
f_0,f_1,f_2:X->{-1,1}
```

and separated ordered shapes `(0,a_m,b_m)` satisfy

```text
epsilon_m=||1-f_0 (U^(a_m)f_1)(U^(b_m)f_2)||_1 ->0.   (1)
```

Write

```text
r_m=(1,u^(a_m),u^(b_m)) in R^3.                        (2)
```

For finitely supported `q_m in R`, multiply the translates of (1) indexed
by `supp q_m`.  Cancellation of repeated sign factors is exactly addition
over `F_2`, and the union bound gives

```text
||1-product_(i=0)^2 product_(s in supp(sum_m q_m r_(m,i)))
          U^s f_i||_1
 <=sum_m |supp q_m| epsilon_m.                         (3)
```

This identity retains negative Laurent exponents and needs no independence.

## 2. Constant-cost elimination of two colors

Choose three indices `j,k,l`, put `x_s=u^(a_s)`, `y_s=u^(b_s)`, and define

```text
q_j=x_k+x_l,       q_k=x_j+x_l,       q_l=x_j+x_k.     (4)
```

Then direct cancellation gives

```text
q_j r_j+q_k r_k+q_l r_l=(0,0,D_(jkl)),                 (5)

D_(jkl)=(x_k+x_l)y_j+(x_j+x_l)y_k+(x_j+x_k)y_l.       (6)
```

Thus `D_(jkl)` is the `3 by 3` determinant of the rows (2), has at most six
monomials, and (3) yields

```text
||1-product_(s in supp D_(jkl)) U^s f_2||_1
 <=2(epsilon_j+epsilon_k+epsilon_l).                   (7)
```

The cost in (7) is independent of all exponents.

There are nonzero determinants arbitrarily far out.  Otherwise the tail
rows would have rank at most two over `F_2(u)`, so there would be fixed
Laurent polynomials `P,Q,R`, not all zero, with

```text
P+Q u^(a_m)+R u^(b_m)=0                                (8)
```

for infinitely many `m`.  After passing to a further subsequence, the
three translated support bands in (8) are disjoint because
`a_m,b_m-a_m->infinity`.  Hence `P=Q=R=0`, a contradiction.

Consequently (7) supplies arbitrarily accurate nontrivial parity checks of
arity at most six for the one fixed process `(U^n f_2)`.

## 3. Separation and bounded-cluster audit

For a sequence of late triples `(j_s,k_s,l_s)`, diagonal thinning makes
every difference between the at most six exponents in (6) either eventually
a fixed integer or divergent in modulus.  A bounded nonzero difference
cannot in general be replaced by equality.  Group the monomials into the
resulting bounded clusters.  Coincident terms cancel over `F_2`; every
remaining cluster is a fixed Laurent polynomial `P_c`, translated by a
base point `t_c^s`, and (7) becomes

```text
||1-product_c U^(t_c^s) G_c||_1 ->0,
G_c=product_(d in supp P_c)U^d f_2,                   (8a)
```

where distinct cluster base points separate and there are at most six
clusters.

If only one cluster survives, stationarity in (8) makes its fixed sign
`G_1` equal a constant almost surely.  If two survive, twofold mixing makes
the expectation of their product tend to the product of their means; its
limit has modulus one, so both fixed signs are constants almost surely.
In either case a nonzero fixed Laurent polynomial `P` satisfies
`product_(d in supp P)U^d f_2=+/-1` almost surely.  Multiplying this exact
relation by a polynomial for which `P Q=1+u^L` gives an exact remote pair
relation, contradicting mixing of the centered nonconstant sign `f_2`.
Thus any surviving obstruction produced by (7) has between three and six
fully separated **fixed block** clusters.  Pairwise independence permits
such a bounded parity secret-sharing relation, so order-two mixing alone
does not evaluate it.

## 4. Why the binomial-multiple step is not yet uniform

Every fixed nonzero Laurent polynomial `D` with nonzero constant term
divides a binomial `1+u^L`.  If

```text
1+u^L=D Q,                                              (9)
```

then multiplying the check (7) at the translations in `supp Q` gives a
two-site relation, but only with the estimate

```text
||1-f_2 U^L f_2||_1
 <=|supp Q| times 2(epsilon_j+epsilon_k+epsilon_l).    (10)
```

The least possible support of `Q` can grow exponentially with the diameter
of `D`.  Qualitative convergence `epsilon_m->0` gives no subsequence on
which the right side of (10) tends to zero: the exponent geometry, and
hence `Q`, is known only after the indices carrying those errors have been
chosen.  A sequence may satisfy
`epsilon_m K_m->infinity` for every geometry-dependent bound `K_m` while
still having `epsilon_m->0`.

This is not merely a poor estimate.  A fixed low-density error process for
a long linear recurrence can make the local check highly accurate while
all pair correlations beyond its noise correlation length are small.  To
contradict mixing one needs a bound coupling check accuracy to the
binomial-certificate length, or a bounded-cost elimination which ends in a
binomial.  Neither follows from (1).

## 5. Exact scope

The argument applies when the limiting multilinear correlation has norm
one, so equality in Cauchy--Schwarz makes the local functions signs and
gives (1), after harmless phase normalization.  It does not apply to the
full-support noisy sector, whose maximal multilinear correlation stays
strictly below one under tensor powers (R-033).

The constant-cost determinant is a genuine strengthening of a bare
deterministic joining: it reduces three colored processes to bounded-arity
checks of one fixed process and keeps the error tending to zero.  It does
not yet prove a pair spike.  Promoting (7) to (10) with a vanishing uniform
error is the same soft certificate-length problem identified in the tower
and multiscale rounds.
