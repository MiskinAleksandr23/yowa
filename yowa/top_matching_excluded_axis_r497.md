# R-497: top-matching symmetrization leaves an excluded-axis defect

## 0. Scope and verdict

Fix `r>=5` and consider the sole disjoint `v=2r` pair endpoint of
R-478/R-485.  Because the two occurrences in every quadratic role carry
the same payload, the fixed labeled top-role matching may indeed be
averaged over all labeled perfect matchings of the `2r` occurrences.  At
the finite unfolded stage, the resulting monomial is covariant under
simultaneously permuting the top row scale and the address row scales.

This does **not** make the physical disjoint all-two scalar symmetric in
those scales.  The reason is finite and exact.  Disjointness tests
injectivity of the address word and therefore omits the top-role matching.
After swapping the top axis with address axis `j`, one obtains the sector
whose injectivity test omits axis `j`, not the original sector.  The first
failed equality already occurs at two address axes on the R-485
odd-triangle matchings:

```text
(chi_0,chi_1,chi_2)=(1,0,1).                         (0.1)
```

Here `chi_j` is injectivity after omitting matching axis `j`.  Thus the
original indicator differs from its fully symmetrized version by `1/3`
on a literal disjoint history.

The possible R-478 repair can also be decided exactly.  The difference
`chi_0-chi_j` is supported on arrays which become colliding after one of
the two interpretations.  However, it is a collision sector multiplied
by the filter that every other address coordinate is all-fiber-two.  If
`K` is the equality-state matrix of R-485 and

```text
n_r=(2r)!/2^r,
a_1=r!(2r-3)!!=n_r/(2r-1),                           (0.2)
```

then the exact normalized `ell_infinity`-dual norm of this filtered
defect is

```text
2r^(-rd) sum_(k=1)^r (K^(d-2))_(r,k)
                         K_(k,0)(n_r-K_(k,0)).        (0.3)
```

It grows at least as a positive constant times

```text
(a_1/r^r)^d,                                         (0.4)
```

and `a_1/r^r=4.032` at `r=5` and is increasing thereafter.  Averaging
over all possible omitted axes loses only a factor `d+1`; its positive
defect norm still grows at least as `(a_1/r^r)^d/(d+1)`.

Consequently R-478's aggregate collision estimate cannot be applied
after inserting this history mask.  A signed physical coefficient field
could have additional one-`T` cancellation, but that is a new multiplier
or dynamic-cancellation theorem.  Formula (0.3) is a positive occurrence
norm, not a spectral value or lower bound for the physical signed field.
No physical counterexample and no endpoint decay theorem are claimed.

R-495 gives an independent obstruction: even a genuinely axis-covariant
filtered array need not commute its chronological limits.  R-497 shows
that top-matching averaging encounters an earlier additional defect:
before any limits are exchanged, the physical injectivity filter is not
top-axis symmetric.

R-499, completed independently, supplies a different Hilbert--Schmidt
argument which makes the physical constant/all-two aggregate decay despite
this growing positive mask norm.  Thus (0.3)--(0.4) do not reopen the pure
all-two sector.  Their role is to rule out the proposed *identity-based*
axis exchange and every absolute-value use of R-478; the remaining physical
frontier consists of histories with a nonconstant non-all-two letter.

---

## 1. The licensed finite top-matching average

Put

```text
O=[r] times {0,1},
mathcal M_r={Q:O->[r]:|Q^(-1){i}|=2 for every i},
n_r=|mathcal M_r|=r!(2r-1)!!=(2r)!/2^r.              (1.1)
```

Write `E(Q)` for the underlying perfect matching
`{Q^(-1){i}:i<r}`.  The original labeled role matching is

```text
iota(i,epsilon)=i.                                   (1.2)
```

For finite row scales `m_0,...,m_d` and labeled matchings
`Q_0,...,Q_d`, the unfolded symmetric-payload monomial is

```text
H_m(Q_0,...,Q_d)
 =int product_(x in O)
   h o T^[sum_(a=0)^d p_(Q_a(x))(m_a)] dmu.          (1.3)
```

Frozen translates may be absorbed into the displayed finite unfolding.
The assertion below uses that all occurrence payloads are the same `h`.
It is not an assertion for an arbitrary polarization `(f_x)_(x in O)`.

For `0<=j<=d`, define

```text
chi_j(Q_0,...,Q_d)
 =1_[x |->(Q_a(x))_(a!=j) is injective].             (1.4)
```

Because every `Q_a` has fibers of size two,

```text
chi_j=1_[ intersection_(a!=j)E(Q_a)=emptyset].       (1.5)
```

The top-averaged physical all-two disjoint scalar is

```text
D_0^(d)(m)
 ={1/(n_r r^(rd))}
   sum_(Q_0,...,Q_d in mathcal M_r)
      chi_0(Q)H_m(Q).                                (1.6)
```

The factor `r^(-rd)` is the exact address normalization from R-485; the
factor `n_r^(-1)` is only the licensed averaging of the fixed top
matching.

### Proposition 1.1 (exact averaging identity)

The original fixed-top all-two disjoint scalar equals (1.6):

```text
r^(-rd)sum_(Q_1,...,Q_d)chi_0(iota,Q_1,...,Q_d)
       H_m(iota,Q_1,...,Q_d)
 =D_0^(d)(m).                                        (1.7)
```

#### Proof

For every `Q_0 in mathcal M_r`, choose a permutation `sigma` of `O`
which carries the labeled fibers of `iota` to those of `Q_0`.  Relabel
all occurrences by `sigma`.  The set `mathcal M_r^d`, the empty-common-
edge condition in (1.5), and the product of the identical payloads are
all preserved.  Hence the fixed-top sum has the same value with `iota`
replaced by any `Q_0`.  Averaging these `n_r` equal expressions proves
(1.7).  QED.

This is the full legal content of top-role symmetrization.  It does not
put `Q_0` into the address used by `chi_0`.

---

## 2. Simultaneous covariance and the excluded-axis identity

Integer addition and multiplication of the occurrence payloads give the
finite covariance

```text
H_(pi m)(pi Q)=H_m(Q)                                (2.1)
```

for every permutation `pi` of the `d+1` matching/scale axes.  Define the
other excluded-axis sums by

```text
D_j^(d)(m)
 ={1/(n_r r^(rd))}sum_Q chi_j(Q)H_m(Q).              (2.2)
```

If `tau_(0j)` swaps axes `0` and `j`, a change of matching variables gives

```text
D_j^(d)(m)=D_0^(d)(tau_(0j)m).                       (2.3)
```

Equation (2.3) is covariance.  Symmetry of the physical scalar would
require the additional equality

```text
D_j^(d)(m)=D_0^(d)(m),                               (2.4)
```

which is precisely an equality between two different injectivity masks.

The exact difference of the masks is visible by inclusion--exclusion.
Let `mathcal P_s(O)` be the set of `s`-edge partial matchings of `O`.
Since every intersection in (1.5) is itself a partial matching,

```text
chi_0-chi_j
 =sum_(s=1)^r(-1)^s sum_(S in mathcal P_s(O))
   [1_(S subset E(Q_j))-1_(S subset E(Q_0))]
   product_(a notin {0,j})1_(S subset E(Q_a)).       (2.5)
```

Thus every defect term has a nonempty partial matching which survives all
the common axes, while axes `0` and `j` disagree about retaining it.

The deliberately symmetrized scalar

```text
bar D^(d)=(d+1)^(-1)sum_(j=0)^dD_j^(d)               (2.6)
```

is invariant under all simultaneous axis/scale permutations.  But the
physical scalar is `D_0`, and

```text
D_0-bar D
 ={1/(n_r r^(rd))}sum_Q delta_d(Q)H_m(Q),

delta_d=chi_0-(d+1)^(-1)sum_(j=0)^dchi_j.            (2.7)
```

There is no finite identity making `delta_d` zero.

---

## 3. The first failed equality is the R-485 triangle

Write the occurrences as `a_i,b_i`, with indices in `Z/rZ`, and use the
three matchings from R-485/R-490:

```text
P_0={{a_i,b_i}:i in Z/rZ},
Q_1={{b_i,a_(i+1)}:i in Z/rZ},

Q_2={{a_0,a_1},{b_0,b_1}}
    union {{a_i,b_i}:2<=i<=r-1}.                    (3.1)
```

Their pairwise intersections are

```text
E(Q_1) intersection E(Q_2)=emptyset,
E(P_0) intersection E(Q_1)=emptyset,

E(P_0) intersection E(Q_2)
 ={{a_i,b_i}:2<=i<=r-1}.                            (3.2)
```

At depth `d=2`, (1.5) therefore gives

```text
chi_0(P_0,Q_1,Q_2)=1,
chi_1(P_0,Q_1,Q_2)=0,
chi_2(P_0,Q_1,Q_2)=1.                               (3.3)
```

In particular

```text
chi_0-(chi_0+chi_1+chi_2)/3=1/3.                    (3.4)
```

This is the first possible depth: with only one address matching, a
two-to-one matching cannot give an injective address map, so all the
corresponding indicators vanish.

Equations (3.3)--(3.4) also give a literal finite counterarray to an
algebraic symmetry claim.  Take a bounded coefficient array supported on
the simultaneous occurrence-relabeling and matching-label-relabeling
orbit of the ordered triple `(P_0,Q_1,Q_2)`.  Every supported tuple has
the same indicator pattern (3.3), so the coefficient of `D_0-D_1` is
strictly positive.  With distinct formal scale tags, define its values on
permuted scale tuples by (2.1); this produces a fully covariant finite
array while preserving the failure at the original chronological tuple.

Equivalently, choose separated positional integer weights so that the
sum of the row labels encodes the whole column
`(Q_0(x),Q_1(x),Q_2(x))`.  In the universal commutative polynomial in the
symbols indexed by those integer sums, the monomial belonging to (3.1)
has positive coefficient in `D_0-D_1`.  Tuples giving the same monomial
differ only by an occurrence permutation, which preserves (3.3).  Hence
commutativity of the finite Koopman powers cannot make (2.4) a polynomial
identity.

This counterarray is an implication test, not a claimed correlation array
of a mixing automorphism.

---

## 4. Exact size of the filtered collision defect

Recall the equality-state matrix from R-485:

```text
K_(k,l)
 =binom(k,l)r! sum_(s=0)^(k-l)(-1)^s binom(k-l,s)
                      (2(r-l-s)-1)!!,   0<=l<=k.     (4.1)
```

Its row sum is `n_r`.  For a fixed `k`-edge partial matching, put

```text
z_k=K_(k,0).                                         (4.2)
```

Thus `z_k` is the number of labeled perfect matchings avoiding all `k`
old edges, and `n_r-z_k` is the number hitting at least one of them.

For a bounded history field `c:mathcal M_r^(d+1)->C`, define

```text
Lambda_(0j)^(d)(c)
 ={1/(n_r r^(rd))}sum_Q(chi_0(Q)-chi_j(Q))c(Q).      (4.3)
```

### Proposition 4.1 (exact defect norm)

For every `d>=2` and `1<=j<=d`,

```text
||Lambda_(0j)^(d)||_(ell_infinity^*)
 =2r^(-rd)sum_(k=1)^r (K^(d-2))_(r,k)
                         z_k(n_r-z_k).               (4.4)
```

The value is independent of `j`.

#### Proof

Freeze the `d-1` common matchings with indices outside `{0,j}` and let

```text
S=intersection_(a notin {0,j})E(Q_a),       |S|=k.  (4.5)
```

Choose the first of these matchings in `n_r` ways.  Starting from its
`r`-edge state, the remaining `d-2` intersections follow (4.1), so the
number of common histories ending with `|S|=k` is

```text
n_r(K^(d-2))_(r,k).                                  (4.6)
```

Now

```text
chi_0=1_[E(Q_j) intersection S=emptyset],
chi_j=1_[E(Q_0) intersection S=emptyset].            (4.7)
```

Exactly one indicator equals one in

```text
2z_k(n_r-z_k)                                        (4.8)
```

choices of `(Q_0,Q_j)`.  Hence the number of histories on which
`|chi_0-chi_j|=1` is

```text
2n_r sum_k(K^(d-2))_(r,k)z_k(n_r-z_k).               (4.9)
```

The `k=0` term is zero.  Divide (4.9) by the normalization in (4.3).
The upper bound is attained by `c=sign(chi_0-chi_j)`, proving (4.4).
QED.

Put

```text
a_1=K_(1,1)=r!(2r-3)!!=n_r/(2r-1),
z_1=K_(1,0)=n_r-a_1.                                (4.10)
```

Also `K_(r,1)>0`: it counts labeled perfect matchings sharing exactly one
edge with a fixed perfect matching.  The path

```text
r -> 1 -> 1 -> ... -> 1
```

in the equality automaton gives, for `d>=3`,

```text
(K^(d-2))_(r,1)>=K_(r,1)a_1^(d-3).                  (4.11)
```

Combining (4.4), (4.10), and (4.11),

```text
||Lambda_(0j)^(d)||
 >=[2K_(r,1)(n_r-a_1)/a_1^2]
       (a_1/r^r)^d.                                 (4.12)
```

At `r=5`,

```text
n_5=113400,       a_1=12600,       K_(5,1)=36000,
a_1/5^5=4.032.                                      (4.13)
```

For general `r`, let `s_r=a_1/r^r`.  Then

```text
s_(r+1)/s_r=(2r-1)(r/(r+1))^r>1                    (4.14)
```

for `r>=5`, and (4.13) proves `s_r>1` throughout the relevant range.
Thus the positive occurrence norm in (4.4) grows exponentially.

### Proposition 4.2 (full axis averaging does not attenuate the mask)

Define the symmetrization-defect functional

```text
bar Lambda_d(c)
 ={1/(n_r r^(rd))}sum_Q delta_d(Q)c(Q),              (4.15)
```

with `delta_d` from (2.7).  Then, for `d>=3`,

```text
||bar Lambda_d||
 >= {K_(r,1)(n_r-a_1)a_1^(d-2)
       /[(d+1)r^(rd)]}.                              (4.16)
```

In particular its norm grows at least as a positive constant times
`s_r^d/(d+1)`.

#### Proof

Fix one address axis `j`.  Consider common histories (4.5) with exactly
one surviving edge, take `Q_0` to contain that edge, and take `Q_j` to
avoid it.  Then `chi_0=1` and `chi_j=0`.  Since every other `chi_l` is at
most one,

```text
delta_d>=1/(d+1).                                    (4.17)
```

There are

```text
n_r(K^(d-2))_(r,1)a_1(n_r-a_1)                      (4.18)
```

such histories.  Divide (4.18) by `n_r r^(rd)(d+1)` and use (4.11).
Choosing the sign of `delta_d` gives at least this much dual norm.  QED.

The factor introduced by averaging the location of the excluded axis is
therefore polynomial, while the all-two filtered occurrence mass is
exponential.

---

## 5. Why R-478 does not bound (4.3)

On the support `chi_0=1,chi_j=0`, the original address tuple is injective,
but the tuple obtained by swapping top axis `0` with address axis `j` has
a repeated source address.  It has some incidence order `v<2r` and is
therefore of the type whose **complete aggregate** is controlled by
R-478.  On the opposite support, the original interpretation is the
colliding one.

The crucial word is complete.  R-478 groups the entire source-address sum
for a fixed incidence pattern and applies the canonical injection estimate
to that sum.  Formula (2.5) retains only those source maps for which every
one of `d-1` other coordinate maps is a labeled perfect matching containing
a prescribed partial matching, together with an avoid/hit condition on the
last two matchings.  This is a depth-dependent mask coupling all source
vertices.  It is not a bounded one-cell payload to which the uniformity in
R-478 Lemma 4.1 applies.

Indeed, (4.12) rules out every universal estimate of the form

```text
|Lambda_(0j)^(d)(c)|<=epsilon_d||c||_infinity,
epsilon_d->0,                                        (5.1)
```

and (4.16) rules out its fully symmetrized analogue.  This does not
contradict R-478: multiplying a canceling aggregate by an arbitrary
history mask is not among its conclusions.

There is also a diffuse signed stress.  Put

```text
L_d=||bar Lambda_d||,
c_d(Q)=sign(delta_d(Q))/L_d                          (5.2)
```

for the sufficiently large depths at which `L_d>=1`.  Then

```text
|c_d|<=1,             bar Lambda_d(c_d)=1.           (5.3)
```

If each top-averaged normalized history is assigned its literal weight
`(n_r r^(rd))^(-1)c_d(Q)`, its raw squared coefficient energy is at most

```text
n_r^(d+1)/(n_r^2r^(2rd)L_d^2)
 <=C_r d^2(n_r/a_1^2)^d ->0.                         (5.4)
```

Here `n_r/a_1^2<1` for `r>=5`.  Thus even a diffuse, vanishing-energy
bounded signed array can retain the normalized symmetrization defect.
As in R-483/R-490, (5.2) is an assigned coefficient field.  It is not
claimed to arise from one mixing transformation, and (5.4) is not a claim
about a collected physical Walsh polynomial.  In particular it has not
been shown to descend to the entries of the one contractive pair cochannel
used in R-499; it is not a counterstress to R-499's Hilbert--Schmidt bound.

---

## 6. Chronological consequence and exact remaining theorem

The finite scalar `bar D` in (2.6) is genuinely symmetric.  Under a common
limit filter, or once the relevant iterated limits are independently known
to commute, its axes may be renamed.  This is a statement about `bar D`,
not about the physical `D_0`.

To transfer that symmetry back to the physical sector one would need the
uniform signed identity

```text
sup_(finite outer row scales)
 |{1/(n_r r^(rd))}sum_Q delta_d(Q)Gamma_m(Q)| ->0,   (6.1)
```

for the actual chronological coefficient field `Gamma_m`.  The supremum
must include the moving top-synergy payloads formed by inner all-two
letters.  R-478 supplies no masked estimate of this form, and (4.16) shows
that boundedness and matching symmetry alone cannot supply it.

Even (6.1) would address only the excluded-top injectivity defect.  R-495
shows separately that covariance of filtered `A/H` sectors does not
interchange the two limits of one `HA` sector.  Full chronological closure
by this route would therefore require both:

1. the signed masked-collision cancellation (6.1); and
2. the filtered adjacent double-limit commutation isolated in R-495, or a
   different dynamic identity which bypasses it.

Neither assertion follows from finite-stage commutativity.  The R-485
nontransversal all-`A` subtree is also unchanged by moving a bad letter,
because it contains no bad letter.  R-499 now decays that subtree by the
separate one-matrix Hilbert--Schmidt estimate, not by axis exchange.

---

## 7. Quantifier and strength audit

1. The top matching is averaged only after orienting the identical
   quadratic payloads.  No arbitrary polarized matching average is used.
2. Equations (1.3), (2.1), and (2.3) are finite identities.  No row limit
   is interchanged in their derivation.
3. The injectivity indicator always omits exactly one matching.  The
   physical omission is the top matching `Q_0`; replacing it by the
   average over omissions changes the statistic by (2.7).
4. The triple (3.1) has `2r` distinct physical address endpoints because
   `Q_1` and `Q_2` share no edge.  Its failed swapped interpretation is a
   real collision, not a failure of the original disjoint restriction.
5. The matrix `K` and all label multiplicities in Section 4 are the exact
   physical occurrence counts of R-485.  No factor `r!` is divided out.
6. The growing values (4.12) and (4.16) are norms of filtered occurrence
   functionals.  They are not norms of the physical coefficient evolution.
7. The counterarrays in Sections 3 and 5 prove only that symmetry,
   boundedness, and coefficient energy do not imply the missing identity.
   They are not one-`T` counterexamples.

## 8. Registered conclusion

Top-role symmetrization is licensed and makes the unfiltered finite
matching monomial axis-covariant.  It does not make the disjoint all-two
sector top-axis symmetric, because address injectivity excludes the top
matching.  The exact first failure is (3.3), and the exact filtered defect
norm is (4.4).  Its normalized positive mass grows exponentially for every
`r>=5`; full excluded-axis averaging changes this only by a polynomial
factor.

Therefore the chronological `HA` gap in R-485 is not closed by finite
commutativity and matching averaging.  The endpoint remains open.  A
successful symmetrized-axis proof would need a new one-`T` signed
masked-collision identity such as (6.1), in addition to the filtered limit
commutation isolated in R-495.  Separately, R-499 has closed the
constant/all-two subfamily, so the remaining endpoint here means the
histories containing a nonconstant non-all-two letter, not the pure
all-two tree.
