# R-495: axis exchangeability does not commute chronological sector limits

## 0. Scope and verdict

R-490 leaves open whether the finite permutation symmetry of the complete
address grid can move a non-all-two letter to the licensed innermost
position.  This note separates three assertions which look similar but are
not equivalent.

1. The *unfiltered* finite grid is invariant under simultaneous permutation
   of its address axes and their scale variables.
2. The sector indexed by a word of letter classes is covariant: permuting
   axes also permutes the word.
3. Moving one fixed letter through the chronological word would require
   interchange of two iterated limits of the *same filtered sector*.

Only (1)--(2) are automatic.  A two-letter scalar model below satisfies
them exactly, has zero value whenever `H` is innermost, but retains value
one on the word `HA`.  Thus finite axis symmetrization does not close the
chronological gap in R-485.

There is a precise conditional positive statement.  If every adjacent
two-axis section of every filtered sector has the Grothendieck double-limit
property, then adjacent letters can be interchanged; a word containing `H`
can be moved until `H` is innermost and is zero.  In the physical pair
sector, however, this property is exactly a synchronized top-correlation
identity.  It is not implied by twofold or lower-order mixing.  Moreover an
all-fiber-two history contains no `H` at all, and the nontransversal
odd-cycle state of R-485 remains all-fiber-two under every permutation.

The result rules out axis symmetry by itself as the dynamic cancellation
missing in R-485.  It does not rule out a stronger one-`T` theorem which
proves the required filtered double-limit property.

## 1. Covariant sector arrays

Let `L` be a finite alphabet of letter classes, containing `A` (all fibers
two) and `H` (a non-all-two class).  For a word

```text
w=(w_1,...,w_d) in L^d
```

let

```text
F_w:N^d -> C,             |F_w|<=1.                 (1.1)
```

Use the convention

```text
I(F_w)=lim_(n_1) lim_(n_2) ... lim_(n_d)F_w(n_1,...,n_d),
                                                               (1.2)
```

so the `n_d` limit is taken first and `w_d` is the innermost letter.
The exact finite axis covariance is

```text
F_(pi w)(n_(pi(1)),...,n_(pi(d)))=F_w(n_1,...,n_d)  (1.3)
```

for every `pi in S_d`, with a consistent left/right convention for the
permuted word.  Consequently the unfiltered sum

```text
S_d(n)=sum_(w in L^d)F_w(n)                          (1.4)
```

is symmetric.  Equation (1.3) does **not** say that `F_w` itself is
symmetric, and it does not compare the two orders of limits of `F_w`.

### Proposition 1.1 (exact `HA` counterarray)

There are covariant two-axis arrays for which

```text
I(F_AH)=0,              I(F_HA)=1,                  (1.5)
```

while the full sum is symmetric and has the same iterated limit in both
orders.

#### Proof

Put

```text
F_HA(m,n)=1_(m<n),       F_AH(m,n)=1_(n<m),         (1.6)
F_AA=F_HH=0.
```

Swapping the two axes interchanges `HA` and `AH`, so (1.3) holds.  Since
the second variable is innermost,

```text
lim_m lim_n 1_(n<m)=0,
lim_m lim_n 1_(m<n)=1.                              (1.7)
```

Thus (1.5) holds: the sector with innermost `H` is zero and the sector with
outer `H` survives.  On distinct indices the full sum is

```text
F_HA+F_AH=1_(m!=n),                                  (1.8)
```

which is symmetric and has iterated limit one in either order.  Both
coordinates in the support of the surviving sector may be required to
tend to infinity with `n/m -> infinity`; the example is not a collision
on the diagonal.  QED.

The example is the scalar shadow of the `HA` warning: simultaneous
permutation of a scale and its letter preserves their chronological
position.  It never moves the same `H` through an already formed `A`.

## 2. The exact condition which would license reordering

For a bounded array `G:N^d->C`, say that axes `j,j+1` commute after the
other coordinates are frozen if for every choice of subsequences on which
both iterated limits exist,

```text
lim_a lim_b G(...,a,b,...)
 =lim_b lim_a G(...,a,b,...).                        (2.1)
```

This is the Grothendieck double-limit property for that two-axis section.
It follows, for example, if the corresponding rows form a relatively weakly
compact family in a fixed Banach dual pairing.  Mere boundedness, separate
pointwise convergence, positivity, or symmetry of the sum over sectors does
not imply (2.1).

### Proposition 2.1 (conditional adjacent-swap theorem)

Assume:

1. the sector covariance (1.3);
2. every adjacent two-axis section of every `F_w` obeys (2.1), uniformly
   after the other chronological limits have been taken; and
3. `I(F_w)=0` whenever `w_d=H`.

Then

```text
I(F_w)=0                                                (2.2)
```

for every word containing `H`.

#### Proof

Choose the rightmost occurrence of `H`.  Apply (2.1) to interchange its
axis limit with the limit immediately to its right.  Covariance (1.3)
identifies the relabeled finite sector after the transposition; no value is
changed.  Repeating adjacent transpositions moves this occurrence to the
innermost position.  Hypothesis 3 then gives zero.  The argument uses only
finitely many swaps and hence has no depth-uniform error issue once (2.1)
is exact.  QED.

The phrase "uniformly after the other chronological limits" is essential.
An estimate whose modulus depends on their moving outer payloads is exactly
the forbidden exchange of a weak limit against a moving test.

## 3. Why the physical pair sector is not covered automatically

At two address axes, a matching pair `sigma,tau` produces Gram entries of
the form

```text
A_(sigma,tau)(m,n)=<H_sigma(m,n),H_tau(m,n)>,         (3.1)

H_sigma(m,n)=product_i
 U^(p_i(m)+p_(sigma(i))(n))h.                        (3.2)
```

For fixed `n`, the `m`-row in (3.2) is an `r`-fold top correlation of the
moving payloads

```text
U^(p_(sigma(i))(n))h.                                (3.3)
```

After the `n` limit is taken, these payloads have already formed the
all-fiber-two quadratic response.  Reversing the two limits asks that the
same top response be weakly continuous against the other moving top
response.  Twofold mixing controls a fixed payload against one escaping
translate; mixing through order `r-1` controls proper role families.  It
does not give (2.1) for (3.1)--(3.3), where all `r` row labels occur.

This is not repaired by observing that the full unfiltered polynomial is
symmetric.  For two letters its iterated limit is

```text
I(F_HA)+I(F_AH),                                     (3.4)
```

and the reversed order is the same two summands in the opposite order.
Equality of the totals is therefore tautological and supplies no equality
between the summands.  Proposition 1.1 realizes this ledger exactly.

## 4. Random permutations and the all-`A` sector

Suppose a word of depth `d` contains `h` occurrences of `H`.  Under a
uniform random chronological ordering, the probability that the innermost
letter is `H` is exactly

```text
h/d.                                                  (4.1)
```

Even if every such ordering contributed zero, averaging gives no uniform
contraction when `h=o(d)`.  A word with one outer `H` loses only `1/d` of
its orderings.  More importantly, an all-`A` word has `h=0` and is untouched
by this mechanism.

The critical R-485 state is a sequence of perfect matchings of the `2r`
occurrences.  Permuting axes permutes those matchings but does not change
any column from all-fiber-two to non-all-two.  The odd cycle in the union of
the original role matching and two address matchings is invariant under
reordering the address matchings.  Hence every ordering of that history is
still in the nontransversal all-`A` sector.  There is no licensed `H` letter
to move inward.

## 5. Strength classification and tests

- **Proved mechanism:** exact sector covariance; the `HA` counterarray;
  the adjacent-swap theorem under filtered double-limit commutation; and the
  exact `h/d` random-order ledger.
- **First unresolved physical assertion:** establish (2.1) for the
  all-fiber-two filtered Gram sectors, or derive a different signed
  cancellation on the all-`A` nontransversal history tree.
- **Strength:** filtered commutation at the critical sector is an
  order-descent statement.  It is not a consequence of ordinary axis
  symmetry or of the lower-order row limits already certified.
- **Tests:** the strict-order scalar array (1.6); a word with one outer `H`;
  the R-485 odd-triangle matching history; hard tensor parity; and the
  diffuse coefficient field of R-490.  All pass the automatic symmetry
  identities while retaining the stated obstruction.

Status: completed.  Axis permutation can organize the chronological words,
but it neither interchanges filtered limits nor touches the critical
all-fiber-two sector.
