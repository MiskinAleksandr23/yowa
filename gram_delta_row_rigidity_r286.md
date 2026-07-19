# R-286: Gram energy on a hereditary affine-row forest

## 0. Scope and conclusion

Let `r=s+1>=3` be a least failed mixing order.  After translating the
anchor to time zero, a centered bad correlation may be written

```text
H_m=product_(i=1)^s U^(p_i(m))f_i,
min( |p_i(m)|, |p_i(m)-p_j(m)| : i!=j )->infinity,
H_m -> q weakly in L2,             q!=0.                 (0.1)
```

Here the `f_i` are fixed bounded centered observables, all integer times
are signed, and `T` is assumed mixing through order `s`.  This note tests
whether the positive Gram kernel

```text
K(m,n)=<H_m,H_n>                                      (0.2)
```

can force many pairs of rows to have a common-shift, perfect-matching, or
other affine alignment to which order-`s` mixing applies.

There is a useful and completely origin-preserving negative result.  Every
sequence in (0.1), hypothetical or otherwise, has a subsequence with both
of the following properties.

1. All off-diagonal Gram coefficients converge jointly to the positive
   common-component value:

   ```text
   <H_j,H_k> -> ||q||_2^2
   as min(j,k)->infinity, j!=k.                         (0.3)
   ```

2. The integer rows form a hereditary affine forest.  After arbitrary
   common translations, two distinct late rows have at most one bounded
   cross-match.  More generally, for any fixed finite collection of
   nonzero integer dilations and fixed role pre-shifts, every bounded-
   difference incidence diagram of finitely many distinct late rows is a
   forest.  In particular, no two late rows have a bounded perfect
   matching after a common shift.

Thus the set of affine-perfect-matching pairs has density zero--indeed it
is eventually empty--while every late pair carries essentially the full
positive Gram coefficient in (0.3).  This simultaneous conclusion follows
only from weak convergence and pairwise separation; it does not discard
the fixed observables or the one-generator origin.

The forest has an exact cluster-count consequence.  If `d>=2` distinct
rows, each containing `s` sites, occur in a finite translated Gram or
moment word, then after all bounded clusters have been merged and every
cluster whose fixed observable is scalar has been deleted, at least

```text
d(s-2)+2                                                (0.4)
```

nonconstant separated clusters remain.  For `s>=3` this is strictly
larger than `s`.  Hence mixing through order `s` cannot evaluate any such
finite multirow word.  At `s=2`, the only subcritical endpoint is an
aligned tree word with two centered leaf clusters, whose limit is zero;
Gram positivity supplies no transfer from (0.3) to that aligned word.

Higher Gram determinants do not change the conclusion.  After a further
harmless thinning, every fixed late principal Gram matrix tends to

```text
(D-||q||_2^2) I + ||q||_2^2 J,       D>=||q||_2^2,     (0.5)
```

whose determinants and all Schur complements are positive.  Determinants
see the common Hilbert component, not the exponent labels.

Two exact fixed-system audits make the boundary sharp.  An irrational
rotation with fixed character observables realizes maximal Gram energy on
hierarchical nonmatching rows while every proper displayed role moment is
zero.  At `s=2`, a stationary cyclic sign process has pairwise-independent
displayed coordinates, a nonzero weak row shadow, positive zero-shift Gram
energy, and identically zero coefficient after every one-site row
alignment.  These systems are not mixing automorphisms and therefore are
not counterexamples to Rokhlin's conjecture.  They show that the missing
transfer must use full mixing for arbitrary fixed observables, not Gram
positivity, stationarity, cyclic origin, fixed row observables, or the
proper moment table alone.

The new point relative to R-271, R-276, and R-277 is the universal
thinning theorem: no special superlacunary row has to be postulated.  A
hypothetical bad row itself can always be thinned simultaneously to
positive equicorrelated Gram energy and to a multirow affine forest.

---

## 1. Weak-shadow and Gram thinning

We begin in an abstract Hilbert space.  The statement is quantitative
enough to be combined with arithmetic thinning.

### Lemma 1.1 (joint off-diagonal Gram limit)

Let `(h_m)` be a bounded sequence in a Hilbert space and suppose

```text
h_m -> q weakly.                                        (1.1)
```

There is a subsequence, again denoted `(h_k)`, and a number

```text
D=lim_k ||h_k||^2 >= ||q||^2                            (1.2)
```

such that

```text
<h_j,h_k> -> ||q||^2
as min(j,k)->infinity, j!=k.                            (1.3)
```

The subsequence may be chosen inside arbitrary prescribed tails at every
stage.

#### Proof

First pass to a subsequence on which the squared norms converge to `D`.
Weak lower semicontinuity gives the inequality in (1.2).  Put

```text
v_m=h_m-q.                                              (1.4)
```

Then `v_m->0` weakly.  Recursively choose indices `m_k`, beyond any
prescribed stage-`k` cutoff, so that

```text
|<q,v_(m_k)>|<2^(-k),
|<v_(m_j),v_(m_k)>|<2^(-j)       for every j<k.         (1.5)
```

Only finitely many fixed vectors are tested at stage `k`, so weak
convergence supplies the choice.  For `j<k`, expansion gives

```text
<h_(m_j),h_(m_k)>-||q||^2
 =<q,v_(m_k)>+<v_(m_j),q>+<v_(m_j),v_(m_k)>.           (1.6)
```

The first and third terms are bounded by (1.5), and the middle term tends
to zero with `j`.  This proves the joint limit.  The norm limit is retained
under thinning.  QED.

For (0.1), `c=||q||_2^2>0`.  Lemma 1.1 says that, after thinning, every
late off-diagonal edge of the row-index complete graph has

```text
Re K(j,k)>c/2.                                          (1.7)
```

This is stronger than a positive average over pairs.

### Corollary 1.2 (all finite Gram determinants are exhausted)

For every fixed `N`, if `k_1<...<k_N` and `k_1->infinity`, then

```text
(<h_(k_a),h_(k_b)>)_(a,b<=N)
 -> (D-c)I_N+cJ_N,              c=||q||^2.             (1.8)
```

Consequently

```text
det((D-c)I_N+cJ_N)
 =(D-c)^(N-1)[D+(N-1)c]>=0.                            (1.9)
```

The centered residual Gram matrices tend to `(D-c)I_N`.  The same is true
for every fixed principal Schur complement.

#### Proof

The diagonal entries converge by (1.2), and the off-diagonal entries by
(1.3).  The eigenvalues of the matrix in (1.8) are `D-c`, with
multiplicity `N-1`, and `D+(N-1)c`, with multiplicity one.  Since `D>=c`,
(1.9) follows.  Schur complementation is continuous whenever the pivot is
invertible, and singular cases follow by an arbitrarily small diagonal
regularization.  QED.

Thus increasing the size of a Gram determinant creates no pressure on the
arithmetic row labels.  It only resolves the common vector `q` and an
asymptotically orthogonal residual family.

---

## 2. Universal hierarchical thinning of separated integer rows

For a finite nonempty set `A subset Z`, write

```text
gap(A)=min{|a-b|:a,b in A, a!=b},
diam(A)=max A-min A.                                    (2.1)
```

In the normalized setting put

```text
B_m={0,p_1(m),...,p_s(m)}.                              (2.2)
```

Then `gap(B_m)->infinity`.

### Lemma 2.1 (super-scale subsequence)

Every sequence of finite sets `(B_m)` of one fixed cardinality with
`gap(B_m)->infinity` has a subsequence `(B_k)` such that

```text
gap(B_k)>k^2[1+sum_(j<k)(1+diam(B_j))].                 (2.3)
```

The subsequence may simultaneously satisfy all the Hilbert conditions of
Lemma 1.1.

#### Proof

At stage `k`, the right side of (2.3) is a finite number determined by the
already chosen rows.  Since the gaps tend to infinity, some arbitrarily
late row has gap larger than that number.  The Hilbert requirements at the
same stage consist of finitely many weak matrix-coefficient inequalities,
and hence also hold on a sufficiently late tail.  Choose a row satisfying
both sets of conditions.  QED.

The factor `k^2` is inessential.  It is included so that every fixed finite
catalogue of dilations, role pre-shifts, and bounded cluster radii is
eventually dominated.

### Proposition 2.2 (no two bounded matches after translation)

Let `(B_k)` satisfy (2.3).  Fix `K<infinity`.  For all sufficiently late
distinct `j,k`, every translate of `B_j` and every translate of `B_k` have
at most one pair of points at distance at most `K`.  More precisely, if
`j<k`, `t,u in Z`, and

```text
|a_1+t-b_1-u|<=K,
|a_2+t-b_2-u|<=K,                                      (2.4)
```

for `a_1!=a_2` in `B_j` and `b_1!=b_2` in `B_k`, then

```text
gap(B_k)<=diam(B_j)+2K.                                (2.5)
```

This contradicts (2.3) once `k` is late.

#### Proof

Subtract the two inequalities in (2.4).  The common translations cancel,
and

```text
|(b_1-b_2)-(a_1-a_2)|<=2K.                             (2.6)
```

Therefore

```text
gap(B_k)<=|b_1-b_2|<=|a_1-a_2|+2K
                               <=diam(B_j)+2K,          (2.7)
```

which is (2.5).  Condition (2.3) makes its right side strictly smaller
than `gap(B_k)` for late `k`.  QED.

The conclusion is hereditary under further subsequences.  It applies in
particular to the remote `s`-point subsets

```text
A_k={p_1(k),...,p_s(k)} subset B_k.                    (2.8)
```

### Corollary 2.3 (perfect-match density is zero)

Fix `K`.  Let `E_K` be the graph on the selected row indices in which
`j!=k` is an edge if there are a permutation `pi in S_s` and an integer
`t` satisfying

```text
max_(i<=s)|p_i(j)-p_(pi(i))(k)-t|<=K.                  (2.9)
```

Then `E_K` has no sufficiently late edge.  In particular its upper pair
density is zero.  On the same row set, (1.7) holds on every sufficiently
late pair.

#### Proof

Since `s>=2`, (2.9) supplies two bounded matches after translating one
row, contrary to Proposition 2.2.  The Gram assertion is Lemma 1.1.  QED.

Fixed role pre-shifts merely enlarge `K` by a fixed constant.  Fixed
nonzero integer dilations also do not change the conclusion.  Indeed, for
fixed `c,d!=0`, two bounded matches between

```text
cB_j+t,                 dB_k+u                         (2.10)
```

would imply

```text
|d|gap(B_k)<=|c|diam(B_j)+O(K).                        (2.11)
```

Condition (2.3) excludes (2.11) for every fixed `c,d,K` on late pairs.
A diagonal argument handles any prescribed countable catalogue of fixed
affine templates.  Parameters allowed to change with the row pair are not
powers of one fixed auxiliary transformation and cannot be submitted to a
fixed-order mixing hypothesis.

This is stronger than constructing one translation-Sidon stress family:
it is available inside every hypothetical bad sequence and preserves its
weak shadow `q`.

---

## 3. The bounded-cluster incidence forest

The pair statement extends to any fixed finite number of rows.  This is
the Delta-system content of the route.

Consider distinct selected rows `B_(k_1),...,B_(k_d)`.  Give row `a` a
fixed nonzero integer dilation `c_a`, a common translation `t_a`, and
fixed role pre-shifts `e_(a,i)`.  Thus its sites have the form

```text
c_a p_i(k_a)+t_a+e_(a,i).                              (3.1)
```

Along a sequence of such finite configurations, extract so that every
difference between two displayed sites is either eventually constant or
tends to infinity in modulus.  A **bounded cluster** is one equivalence
class for the relation of having bounded difference.  Within-row
separation implies that a bounded cluster contains at most one site from
each row.

Form the bipartite incidence graph `G`: its left vertices are the `d` row
labels, its right vertices are the bounded clusters, and each displayed
site gives one edge from its row to its cluster.

### Theorem 3.1 (affine incidence forest)

For rows satisfying (2.3), every sufficiently late incidence graph `G`
formed from a fixed finite collection of affine templates as in (3.1) is
a forest.

#### Proof

Suppose that `G` contains a simple cycle.  Let `k_*` be the largest row
index appearing on that cycle.  The two cycle edges incident to this row
come from two distinct sites of `B_(k_*)`, because a simple bipartite cycle
uses two distinct cluster vertices.  Traversing the cycle and summing the
bounded difference identities expresses

```text
c_*[p_i(k_*)-p_j(k_*)]                                 (3.2)
```

as a signed sum of one internal difference from every other row on the
cycle, plus the fixed role pre-shifts and a bounded error.  Common
translations telescope out.  If all fixed dilation moduli are at most
`C`, all fixed pre-shifts at most `E`, and the extracted cluster radius is
at most `K`, then (3.2) gives

```text
gap(B_(k_*))
 <= C sum_(l<k_*)diam(B_l)+O_(d,C,E,K)(1).             (3.3)
```

For the fixed finite diagram, (2.3) contradicts (3.3) once `k_*` is late.
Therefore no simple cycle exists.  QED.

The proof is valid for signed times and for arbitrary interlacing of the
rows.  It is a deterministic scale argument, not a Ramsey exchange of two
limits.

### Theorem 3.2 (exact surviving-cluster lower bound)

Suppose `d>=2` distinct rows, each contributing `s` sites, have an
incidence forest with `c` connected components.  Merge every bounded
cluster to its fixed cluster observable.  Delete every cluster whose
observable is an almost-everywhere scalar.  If each original one-site
observable is nonzero and centered, the number `L` of remaining
nonconstant clusters satisfies

```text
L>=d(s-2)+2c>=d(s-2)+2.                                (3.4)
```

#### Proof

Let `C` be the number of bounded-cluster vertices.  The forest has

```text
E=ds,            V=d+C,            E=V-c.              (3.5)
```

Hence

```text
C=ds-d+c.                                              (3.6)
```

A cluster of degree one carries a translate of one original nonzero
centered observable and therefore is not scalar.  Every scalar cluster
has degree at least two.  Moreover

```text
sum_(cluster vertices z)(deg(z)-1)=E-C=d-c.             (3.7)
```

Thus at most `d-c` cluster vertices can be scalar.  Deleting all of them
from (3.6) leaves

```text
L>=C-(d-c)=d(s-2)+2c,                                  (3.8)
```

as required.  QED.

### Corollary 3.3 (order-`s` mixing cannot evaluate the forest word)

If `s>=3` and `d>=2`, then

```text
L>=d(s-2)+2>=2s-2>s.                                   (3.9)
```

Therefore mixing through order `s` gives no value for a finite word made
from two or more distinct hierarchical rows, even after all bounded
clusters and all scalar cancellations have been exploited.

At `s=2`, (3.4) gives `L>=2c`.  The only possibility with `L<=2` has one
connected component and equality throughout (3.7).  Then every internal
cluster is scalar and the two surviving cluster vertices are degree-one
leaves.  Their observables are centered.  Twofold mixing therefore sends
that aligned tree coefficient to zero.

#### Proof

The inequality in (3.9) is immediate.  For `s=2`, equality `L=2` forces
`c=1` and exactly `d-1` scalar cluster vertices.  A finite bipartite tree
in which every row vertex has degree two has at least two cluster-side
leaves; since only two nonscalar clusters remain, they are precisely those
leaves.  Their fixed observables are centered, and their exponent
difference escapes, so twofold mixing applies.  QED.

This corollary covers higher Gram constructions in which pointwise
products of several aligned row words are formed before taking an
expectation.  Ordinary Gram determinants themselves are even weaker: they
are polynomials in the scalar entries (0.2), and Corollary 1.2 already
exhausts their positivity.

---

## 4. Why Delta systems and positive density do not repair the transfer

For two rows, the bounded-cluster incidence graph is a matching.  Theorem
3.1 says that it has at most one edge after arbitrary affine alignment.
Thus the Delta-system root is empty before alignment and has size at most
one after a chosen alignment.  A perfect matching of the `s` roles would
give `s` distinct cluster vertices adjacent to the same two row vertices,
which already contains a four-cycle when `s>=2`; it is impossible in the
selected forest.

This conclusion coexists with positive Gram energy on every pair.  In
particular, no averaging convention on pairs can help:

```text
liminf_(N->infinity)
  [2/(N(N-1))] sum_(1<=j<k<=N) Re <H_j,H_k>
 >=||q||_2^2,                                           (4.1)
```

after discarding a finite initial segment, while the corresponding
average of the indicator of a `K`-perfect matching is exactly zero.

A finite coloring or Ramsey thinning sees only two independent facts:
the Gram color can be made constantly close to `||q||^2`, and the shape
color can be made constantly "forest."  Positive semidefiniteness places
no relation between those colors.  Convex blocks do not create one.  A
convex block averages scalar Gram entries from many forest pairs, but it
does not turn their mutually different exponent tables into one physical
row with fixed observables.

The same audit applies to the conditional square of R-272.  A literal
`T times T` power row would require the two role tables to agree after one
common component shift, or, with fixed products of powers and fixed role
pre-shifts, to satisfy one fixed affine perfect matching.  Corollary 2.3
eliminates every such pair on the selected bad subsequence.  This does not
contradict R-272's abstract nonproduct conditional square: it shows that a
Gram/Delta argument cannot give that square the missing physical row
shape.

---

## 5. Exact cyclic stress for arbitrary `s`: a character circuit

This model retains one invertible `Z`-system, fixed observables, literal
powers, hierarchical rows, and the complete proper moment table for those
observables.

Let `X=R/Z` with Haar measure and let

```text
Tx=x+alpha,                     alpha irrational.      (5.1)
```

Choose positive integers `k_1,...,k_s` and put

```text
K=sum_(i=1)^s k_i,
f_0(x)=exp(-2 pi i Kx),
f_i(x)=exp(2 pi i k_i x),       1<=i<=s.               (5.2)
```

All `f_i` are centered unitary observables.  Choose distinct positive
integers `a_1,...,a_s` and set

```text
L=sum_(i=1)^s k_i a_i !=0.                              (5.3)
```

Since `L alpha` is irrational, there are arbitrarily large positive
integers `N` with `||NL alpha||_(R/Z)` arbitrarily small.  Recursively
choose such `N_m` so fast that the rows

```text
p_i(m)=a_i N_m                                         (5.4)
```

satisfy (2.3), and also

```text
||N_mL alpha||_(R/Z)<1/m.                              (5.5)
```

Then

```text
H_m(x)=product_(i=1)^s U^(p_i(m))f_i(x)
      =exp(2 pi i Kx) exp(2 pi i N_mL alpha)
      ->q(x)=exp(2 pi i Kx)             strongly.      (5.6)
```

Consequently

```text
<H_m,H_n>->1                                           (5.7)
```

on the hereditary affine forest.

Every nonempty proper subproduct of the `s+1` displayed roles has zero
expectation for every choice of their times.  Indeed, its spatial Fourier
frequency is either a positive proper subsum of the `k_i`, or

```text
-K+sum_(i in I)k_i !=0                                 (5.8)
```

for a proper subset `I` of the remote roles.  The full correlation is

```text
int f_0 product_(i=1)^s U^(p_i(m))f_i dmu
 =exp(2 pi i N_mL alpha)->1.                           (5.9)
```

Thus all proper displayed correlations factor exactly, the top displayed
correlation is nonzero, and all finite Gram and higher determinant
constraints hold.  Nevertheless the row shapes have no late affine
perfect matching by Section 2.

The irrational rotation is ergodic but not mixing.  Therefore this is not
a counterexample to the conjecture.  It proves that cyclic origin, fixed
observables, exact proper-role cancellation, positive Gram energy, and
arbitrarily many determinant inequalities do not by themselves encode the
full lower-order mixing hypothesis for arbitrary block observables.

---

## 6. Sharp `s=2` stress: pairwise-independent displayed coordinates

At `s=2`, Corollary 3.3 says that every one-collision aligned word is
visible to twofold mixing.  The remaining issue is transfer of positive
zero-shift Gram energy to such an aligned coefficient.  The following one-
system example shows that no algebraic or positivity transfer exists.

Let `(a,b)` be Haar on `(R/Z)^2`, let `(u_n)_(n in Z)` be iid uniform on
`[0,1]`, and define

```text
S(a,b,u)=(a,b+a,shift(u)).                              (6.1)
```

Put

```text
h(t)=[cos(2 pi t)+cos(4 pi t)]/2,
G(a,b,u)= 1  if u_0<=[1+h(b)]/2,
           -1 otherwise.                               (6.2)
```

For distinct times `n_1,...,n_l`, conditional independence of the
thresholds gives

```text
E product_j G o S^(n_j)
 =int product_j h(b+n_j a) da db.                      (6.3)
```

The Fourier support of `h` is `{+-1,+-2}`, every coefficient being `1/4`.
For two distinct times, the equations

```text
z_1+z_2=0,                 n_1 z_1+n_2 z_2=0           (6.4)
```

have no solution in that support.  Hence

```text
E G o S^n=0,
E (G o S^n)(G o S^m)=0          for n!=m.              (6.5)
```

On `(0,N,2N)`, `N!=0`, the two Fourier solutions
`(1,-2,1)` and `(-1,2,-1)` give

```text
E G (G o S^N)(G o S^(2N))=rho=1/32.                   (6.6)
```

Choose positive `N_k` satisfying the super-scale condition (2.3) for the
two-point remote rows

```text
A_k={N_k,2N_k}.                                        (6.7)
```

Put

```text
H_k=(G o S^(N_k))(G o S^(2N_k)).                       (6.8)
```

The unit ball of `L2` is weakly sequentially compact.  Along a subsequence

```text
H_k ->q weakly,
<G,q>=rho,                    int q=0,                 (6.9)
```

so `q!=0`.  Apply Lemma 1.1 without disturbing (2.3).  Then

```text
<H_j,H_k>->||q||_2^2>0                                 (6.10)
```

on every late distinct pair.

Now translate the row `A_k` so that one of its sites agrees with one site
of `A_j`.  Since `N_j!=N_k`, the two rows cannot have a second overlap:
two translated two-point sets agree at both sites only when their absolute
gaps are equal.  In the product of the two homogeneous sign words, the
common sign cancels and exactly two distinct signs remain.  Equation (6.5)
therefore gives, for every such one-site alignment,

```text
<H_j,U^t H_k>=0.                                       (6.11)
```

Here `t` is the exact row-aligning translation, with the harmless choice
of conjugation omitted because the signs are real.

Thus one fixed stationary cyclic process has all of the following at once:

```text
fixed homogeneous sign G;
pairwise-independent displayed time coordinates;
nonzero weak row shadow q;
positive Gram energy on every late zero-shift pair;
zero coefficient at every one-collision alignment.     (6.12)
```

The transformation `S` is not mixing because the coordinate `a` is
invariant.  The example is therefore not a counterexample to the
conjecture.  It is an exact countermodel to any proposed inequality that
uses only stationarity, the fixed cyclic row origin, pairwise displayed
moments, and Gram positivity to transfer (6.10) to (6.11).

---

## 7. Quantifier and order audit

1. **Signed times.**  Every argument uses differences, diameters, and
   common translations.  Negative or interlaced rows require no change.
2. **Ordinary subsequences.**  Lemmas 1.1 and 2.1 use one recursive
   subsequence.  There is no density-one, Cesaro, ultrafilter, or exchange
   of iterated limits.
3. **Fixed observables.**  The `f_i` never depend on the selected row.
   Role pre-shifts in Section 3 are fixed before the limit.
4. **Full pairwise separation.**  The normalized sets `B_m` contain the
   anchor zero, so `gap(B_m)->infinity` is exactly the original
   pairwise-separation condition.
5. **Use of mixing.**  Mixing through order `s` is invoked only after a
   word has at most `s` nonconstant fixed clusters.  Theorem 3.2 proves
   that this never occurs for `s>=3`; for `s=2`, Corollary 3.3 identifies
   the exact two-cluster endpoint.
6. **No pairwise-to-joint inference.**  Positive semidefiniteness is used
   only for genuine Hilbert Gram matrices.  No pairwise-independent
   joining is declared product.
7. **Affine parameters.**  The forest excludes every fixed finite, and by
   diagonalization every prescribed countable, catalogue of nonzero
   dilations and role pre-shifts.  Allowing those parameters to vary with
   the row pair changes the auxiliary transformation or its observables.
8. **Higher matrices.**  A determinant is a polynomial in scalar Gram
   entries, not an expectation of the pointwise cocycle product.  Section
   1 computes its complete asymptotic matrix; Section 3 separately audits
   genuine multirow products.

---

## 8. Exact frontier and strength classification

The strongest result of this branch is the simultaneous
Gram--affine-forest theorem obtained by combining Lemmas 1.1 and 2.1 with
Theorems 3.1 and 3.2:

> Any nonzero weak shadow of a separated fixed-observable row sequence
> survives on a subsequence whose every late pair has Gram coefficient
> tending to `||q||_2^2`, while every finite bounded-cluster diagram of
> distinct affine row copies is a forest.  Perfect matching has zero pair
> density, and for `s>=3` every genuine multirow word remains above the
> known mixing order after all scalar cancellations.

Consequently the proposed conclusion

```text
positive common Gram component
  ==> positive-density affine/common-shift matching       (8.1)
```

cannot follow from positive semidefiniteness, Delta-system extraction,
higher Gram determinants, finite Ramsey coloring, or the integer row
geometry.  Those inputs are all present on the forest subsequence, where
the conclusion is arithmetically impossible.

At `s=2`, a successful continuation would have to prove a new
origin-sensitive transfer from the positive zero-shift coefficient

```text
<H_j,H_k>~||q||_2^2                                    (8.2)
```

to a nonzero one-collision aligned coefficient.  Section 6 shows that
such a transfer is false for a fixed stationary cyclic process even when
the displayed coordinates are pairwise independent; it must use full
twofold mixing for arbitrary fixed observables in a way not expressible as
a finite Gram inequality.

For `s>=3`, a successful continuation must first escape the affine forest:
it must introduce an operation not reducible to finitely many fixed
translations, dilations, pre-shifts, Gram products, or bounded-cluster
cancellations of selected rows.  Merely asserting that some forest word
vanishes would be a uniform moving-observable estimate at arity above `s`,
which is the missing induction step rather than a consequence of the
hypothesis.

Accordingly this family is blocked at a theorem-strength step: a genuinely
new cyclic dynamic identity would have to couple the scalar Gram kernel to
row shape despite the hereditary forest thinning.  R-271's tensor
Blum--Hanson averages, R-276's common convex blocks, and R-277's fixed
affine auxiliary systems do not provide such an identity.  The present
result strengthens their arithmetic boundary by showing that the forest
can be imposed inside every hypothetical bad sequence rather than only in
a separately constructed stress row.
