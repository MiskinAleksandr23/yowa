# Hostile self-audit of R-758 response-triangular fusion

## 0. Verdict and independence firewall

**SELF-AUDIT ACCEPT.**  The response-triangular fusion theorem, the strict
separation from total-variation projectivity, the orthogonal/randomized
no-go, and the collision-sharp base-`B` spike all check out.

This is an internal hostile check by the authoring agent, not an independent
agent audit.  It must not be registered as independent evidence without a
separate reader.

Frozen inputs checked here:

```text
3fc94e55d2be0dfacf32aff94bd2bc95f638997e4cdbf2eba55a1acf2959460e  r758_direct_der.md
a96344ba6633607178557cce391dd70837deb37bf230eb47395e4bc505be8df0  verify_r758_direct_der.py
```

No unconditional direct `DER`, endpoint future-reader modulus, or
multiple-mixing theorem is proved.

---

## 1. Quantifiers in Proposition 1.1

At fixed prefix length `k`, uniform tightness of all `k`-marginals on the
countable discrete space gives a total-variation convergent subsequence.
Nested extraction at `k=1,2,...` and a diagonal subsequence preserve
convergence at every already treated prefix.  Exact projection identities
pass to the limits because pushforward contracts TV.  Thus the limiting
probabilities are compatible.

For a selected old depth `d_j`, the same diagonal subsequence eventually has
index `n>=j`, and its `d_j` marginal converges in TV.  Therefore boundedness
of `K_j` licenses

```text
int Re K_j dnu_(d_j)=lim_n a_(n,j).
```

The definition

```text
ell_j=sup_(n>=j)[a_(j,j)-a_(n,j)]_+
```

gives a lower bound on every term in this limit, not merely on a selected
subsequence.  Hence the limiting response is at least `c-ell_j`.  No
interchange of an ordered graph limit with a moving endpoint test occurs in
this abstract fusion step; that interchange is precisely what remains open
when applying the proposition to R-425/R-749.

The event constant is correct.  From `X<=B`, `E X>=c/2`, and
`E={X>=c/4}`,

```text
c/2<=B P(E)+(c/4)(1-P(E))
```

gives `P(E)>=c/(4B-c)`.  Tail unions have at least this mass, so continuity
from above gives a positive limsup event without independence.

The theorem uses a one-sided loss because increases in an old real endpoint
mean are harmless.  It is a sufficient condition, not a necessary
characterization of all possible fusion arguments.

---

## 2. Incremental response rate and comparison with TV

For fixed `j`, telescoping from stage `j` to stage `N` gives

```text
|a_(N,j)-a_(j,j)|
 <=sum_(n=j)^(N-1)|a_(n+1,j)-a_(n,j)|
 <=sum_(n=j)^(N-1)epsilon_n.
```

Taking the one-sided loss and then the supremum proves the advertised tail
bound.  Only the finite list `K_1,...,K_n` is tested at increment `n`.

The binary strictness example is valid.  Consecutive point laws disagree in
the second bit and hence have TV distance one under `sup_A`, while every
response function sees only the fixed zero first bit.  Thus all response
increments vanish.  Compactness supplies compatible parity subsequential
limits.  This proves strict weakness relative to summable TV projectivity;
it does not say tightness can be removed.

The two mandatory firewalls are separated correctly:

- for `H_j`, all old responses persist, but the first coordinate escapes
  every finite subset of the natural numbers;
- for `J_j`, the binary prefix spaces are compact, but every later spike law
  gives zero to the old spike, so `ell_j=1`.

Because the `J_j` supports are disjoint first-one cylinders, their sum is at
most one pointwise.  The reciprocal finite-simultaneous-response bound is
therefore sharp.

---

## 3. Randomized-prefix and strong-average no-go

For orthonormal `e_m` and a probability vector `p`, exact Hilbert algebra
gives

```text
sum_m p_m <e_m,e_m>=1,
||sum_m p_m e_m||^2=sum_m p_m^2<=max_m p_m.
```

Thus even strong convergence of both averaged vector families does not
control the average of the paired diagonal scalars.  Independent randomized
prefixes replace the diagonal coupling by collision probability
`sum p_m^2`.  Diffuse weights make this vanish.

Banach--Saks therefore points in the wrong direction: Cesaro averages of an
orthonormal subsequence converge strongly to zero while the diagonal scalar
average remains one.  Independent Bernoulli signs give the corresponding
Komlos/SLLN realization.  The compact spike is stronger still: every Cesaro
average of distinct `J_j` is bounded by `1/L` pointwise.

The Ramsey statement is also correctly scoped.  The PSD nonnegative kernel
`1_(m=n)` has zero off-diagonal restriction on every infinite subset.  No
Ramsey thinning can turn its positive diagonal into an off-diagonal lower
frame.

---

## 4. Base-`B` collision and gap audit

Fix one branch.  Main word times use nonnegative base-`B` digits smaller
than `B`, one possible exponent from each pair `{2j,2j+1}`.  Equality with
`q_d` therefore forces equality of exponent support and digit values.  This
proves the unique collision

```text
epsilon=0^(d-1)1,       u=1^d.
```

In particular, unlike the earlier presentation, `q_d` cannot accidentally
equal a different main word off the spike.

For signed gaps, two representations have digit-difference coefficients in
`[-(r-1),r-1]`.  Subtracting them gives coefficients bounded by
`2(r-1)`.  If the largest nonzero occupied exponent is `k`, its contribution
has magnitude at least `B^k`, whereas all possible lower contributions are
at most

```text
2(r-1)(B^k-1)/(B-1)<B^k
```

because `B-1>2(r-1)`.  Hence the digit-difference vector is unique.  It has
exact multiplicity `product_j(r-|delta_j|)<=r^d`.  Zero gap has exactly the
`r^d` diagonal word pairs, so the main word times are injective.

The checker exhaustively confirms these assertions for several nontrivial
`r`, `d`, and every binary branch, including the exact multiplicity formula,
not only the upper bound.

At distinct Bernoulli times, the track blocks are independent and centered,
so every conditional projection in the majority kernel is exactly zero.  At
the same time, permutation symmetry gives

```text
gamma_N=(E|S|)^2/N-(E|S|)^2/N^2
        =c_N^2(1-1/N)>0                 (odd N>=3).
```

Thus `K_d=gamma_N J_d` is exact.

---

## 5. Provenance and claim audit

The stronger collision ledger does not promote the spike to the actual
endpoint.  Its positive value still uses the unique synchronized marked
block; `q_d`, the label, and the payload move with the depth.  The arithmetic
R-730 signed-gap capacity does not supply the full proper-face convergence
catalogue, completed R-425 deletion, or R-749 retained-reader chronology.
The Bernoulli system mixes of all orders.

Accordingly the correct handoff is only:

```text
prefix tightness + response-triangular loss o(1) -> DER branch; PROVED

actual ordered one-T origin
  -> those two hypotheses;                                  OPEN

actual ordered one-T origin -> direct DER;                   OPEN.
```

