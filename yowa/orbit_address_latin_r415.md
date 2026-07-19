# R-415 — finite orbit-address Latin retractions and the transversal boundary

## 0. Scope and outcome

Fix a least potentially failed order `r=s+1>=3` and a separated row

```text
p(m)=(p_0(m),...,p_(r-1)(m)).
```

The external word retraction of R-409 is a genuine positive multiplicative
map, but its letters are not physical orbit addresses.  This note tests the
most literal way to internalize those letters: replace a word address by the
corresponding finite sum of powers of the one transformation and implement
each branch by the resulting orbit translations.

There are four exact conclusions.

1. For every fixed depth `d`, the scales can be chosen so that all `r^d`
   word sums are pairwise separated.  Thus every unequal address difference
   is a legitimate twofold-mixing lag; no quantitative rate is needed.
2. Let `phi:W^s->W`, `W=[r]^d`, satisfy only

   ```text
   phi(w,...,w)=w.
   ```

   The uniformly averaged physical orbit transports associated with `phi`
   converge weakly on the pure centered `s`-fold tensor sector to

   ```text
   |W|^(1-s) I=r^(-d(s-1))I.
   ```

   This is independent of the Latin rule away from the diagonal.  Hence the
   external norm-one retraction is not recovered by simply replacing its
   label branches with powers of `T`; the missing-label probability returns
   exactly.  Undoing it by square-root postselection has the Hellinger cost
   `r^(d(s-1)/2)` of R-405/R-409.
3. A selector whose atoms stay precompact in `L2` has the same limit: every
   branch containing one nonzero address lag is killed by ordinary twofold
   mixing.  Consequently any nonattenuating physical selector must have
   complexity escaping every fixed finite measurable algebra.  This is a
   quantified moving-selector statement, not a contradiction: Bernoulli
   coordinate partitions show that such escape is possible in a standard
   probability space.
4. Restricting to collision-free Latin transversals does not repair the
   problem.  At one letter their mass is

   ```text
   q_r=r!/r^(r-1),
   ```

   and prefix coherence through depth `d` costs `q_r^d`.  More importantly,
   line defects do not determine transversal defects.  The explicit static
   tensor-code square `W_r tensor W_r` has a hard parity relation on every
   row and every column, while every permutation transversal has zero parity
   moment.  Therefore an argument using transversals needs a new marked
   one-`T` identity; axis-line recursion alone is insufficient.

The results below cover deterministic orbit translations and selectors
which are compact at the relevant scales.  They do not rule out a genuinely
data-dependent, prefix-coherent selector with escaping complexity, and they
do not prove order descent.

## 1. Separated word sums

After a common translation and passage to a fixed role permutation
subsequence, write

```text
0=p_0(m)<p_1(m)<...<p_(r-1)(m),
g(m)=min_(a!=b)|p_a(m)-p_b(m)| -> infinity.
```

The ordering is used only in this finite additive lemma.  All later formulas
depend only on differences and therefore apply to signed rows after the
usual normalization.

### Lemma 1.1 (superlacunary address separation)

For every fixed `d` there are triangular choices

```text
m_1(k),...,m_d(k),       k=1,2,...,
```

such that, with

```text
tau_w(k)=sum_(q=1)^d p_(w_q)(m_q(k)),       w in [r]^d,
```

one has

```text
min_(u!=v)|tau_u(k)-tau_v(k)| -> infinity.             (1.1)
```

#### Proof

Put `R(m)=max_a |p_a(m)|`.  Choose the scales successively so that

```text
g(m_1(k))>k,
g(m_q(k))>k+2sum_(h<q)R(m_h(k))       (q>=2).          (1.2)
```

This is possible because `g(m)->infinity`.  They may also be chosen beyond
all previously used indices.  If `u!=v`, let `q` be the largest coordinate
where they differ.  All later summands cancel, while (1.2) gives

```text
|tau_u-tau_v|
 >=g(m_q)-2sum_(h<q)R(m_h)>k.
```

This proves (1.1).  QED.

This diagonal choice is only a finite-depth device.  It neither exchanges
iterated joining limits nor supplies uniformity in `d`.

## 2. Literal orbit implementation of a word retraction

Let `H=L2_0(mu)` and let

```text
Uf=f o T.
```

Fix `d`, put `W=[r]^d`, `N=|W|=r^d`, and use the times from Lemma 1.1.
Let

```text
phi:W^s->W,          phi(w,...,w)=w.                  (2.1)
```

No balance, section-bijection, or group law is needed for the next result.
For `v=(v_1,...,v_s)` put

```text
delta_i(v,k)=tau_(v_i)(k)-tau_(phi(v))(k),

Q_k=N^(-s)sum_(v in W^s)
       U^(delta_1(v,k)) tensor ... tensor U^(delta_s(v,k)).  (2.2)
```

Each summand is a Koopman unitary of the product system, and `Q_k` is a
positive unital Markov contraction on the uncentered product space.

### Theorem 2.1 (exact missing-label coefficient)

If `T` is mixing, then on `H^(tensor s)`

```text
Q_k -> N^(1-s)I                                      (2.3)
```

in the weak operator topology.

#### Proof

It is enough to test bounded pure tensors

```text
f=f_1 tensor ... tensor f_s,
g=g_1 tensor ... tensor g_s,
```

with every factor centered.  The matrix coefficient of the `v` summand is

```text
product_(i=1)^s <g_i,U^(delta_i(v,k))f_i>.            (2.4)
```

If some `v_i!=phi(v)`, Lemma 1.1 gives
`|delta_i(v,k)|->infinity`, so twofold mixing makes the corresponding
factor tend to zero.  A term survives exactly when

```text
v_1=...=v_s=phi(v).
```

By (2.1), these are precisely the `N` tuples `(w,...,w)`, and their
operators are the identity.  There are finitely many terms at fixed `d`,
so termwise convergence in (2.2) gives (2.3).  Density and uniform
contractivity extend it to all of `H^(tensor s)`.  QED.

For the external retraction

```text
phi(v_1,...,v_s)=-sum_i v_i
```

on `(Z/rZ)^d`, Theorem 2.1 applies with the correct minus sign and gives

```text
r^(-d(s-1))I.                                        (2.5)
```

Thus Haar preservation, full Latin sections, diagonal agreement, and
prefix coherence do not improve the literal orbit average.  The external
label remembers which of the `N^s` branches was selected; (2.2) forgets it.
The surviving fraction is `N/N^s=N^(1-s)`.  A Hilbert square-root
postselection that retains unit norm costs

```text
(N^(1-s))^(-1/2)=N^((s-1)/2),                         (2.6)
```

the reciprocal Hellinger affinity of the common-word and product-word
laws.  Equation (2.6) is an information cost, not a claim that the Markov
operator `Q_k` itself can be renormalized while remaining unital.

## 3. Fixed-complexity and precompact selectors

The preceding calculation remains valid when branches are weighted by a
fixed joint selector.  This records precisely where a data-dependent
escape must occur.

Let `e_v in L-infinity(X^s)`, `v in W^s`, be fixed bounded functions and
define, initially on bounded pure tensors,

```text
R_k f=sum_v e_v
 (U^(delta_1(v,k)) tensor ... tensor U^(delta_s(v,k)))f. (3.1)
```

### Proposition 3.1 (fixed-selector limit)

For bounded pure centered `f` and arbitrary `g in L2(X^s)`,

```text
<g,R_kf>
 ->sum_(w in W)<g,e_((w,...,w)) f>.                  (3.2)
```

#### Proof

Fix a branch `v`.  Approximate `conj(g)e_v` in `L2(X^s)` by a finite sum of
product functions.  For a product summand the integral factors over the
`s` roles.  If some `delta_i(v,k)` escapes, the corresponding factor tends
to zero because `f_i` is centered and `T` is twofold mixing; all other
factors stay bounded.  The `L2` approximation error is uniform in the
unitaries.  Hence every non-diagonal branch vanishes.  The diagonal
branches have all `delta_i=0` by (2.1), giving (3.2).  QED.

Now allow weights `e_v^(k)` bounded by one.  If there are fixed `e_v` with

```text
sum_v ||e_v^(k)-e_v||_2 ->0,                          (3.3)
```

then (3.2) still holds with `e_v`.  Indeed,

```text
|sum_v <g,(e_v^(k)-e_v)U_delta(v,k)f>|
 <=||g||_2 ||f||_infinity sum_v||e_v^(k)-e_v||_2.    (3.4)
```

### Corollary 3.2 (escaping-complexity certificate)

Suppose a sequence of selector weights produces, for some bounded pure
centered `f` and `g`, a limit separated by `eta>0` from every diagonal
limit in (3.2).  Then for every fixed candidate family `(e_v)` one has

```text
liminf_k sum_v||e_v^(k)-e_v||_2
 >=eta/(||g||_2||f||_infinity).                       (3.5)
```

In particular the selector atoms cannot be uniformly approximated by one
fixed finite measurable algebra.

This is the strongest conclusion available from qualitative mixing in
this calculation.  It is not a compactness contradiction.  In a Bernoulli
shift, the partitions read at times tending to infinity are pairwise
separated in measure and satisfy exactly such escape.  Standardness gives
a countable approximation algebra, but no uniform complexity bound for a
moving sequence of selector atoms.

## 4. Collision-free transversals and their exact cost

At one letter let

```text
A_r={(v_1,...,v_s) in [r]^s: v_1,...,v_s are distinct}.
```

Since `s=r-1`, every `v in A_r` has a unique missing symbol `m(v)`.  For
each output symbol there are `(r-1)!` orderings of the remaining symbols.
Therefore

```text
|A_r|=r!,
P_uniform(A_r)=q_r=r!/r^(r-1),
m_*(uniform on A_r)=uniform on [r].                   (4.1)
```

The tuple

```text
(m(v),v_1,...,v_s)
```

is a permutation of all `r` letters.  This is the maximal literal
collision-free transversal.  Requiring this property coordinatewise for a
prefix-coherent depth-`d` word selector has product mass

```text
q_r^d.                                                (4.2)
```

Selecting only distinct complete words has probability tending to one as
`|W|->infinity`, but a missing complete word chosen that way does not
commute with prefix deletion and therefore does not satisfy the certified
interlevel face recursion.  Thus the two attractive properties occur on
different normalizations.

Even a complete transversal need not carry any response.  The following
finite model makes this exact.

### Proposition 4.1 (hard line defects with zero transversal moment)

Let

```text
W_r={u in F_2^r: sum_i u_i=0},
V=W_r tensor W_r subset F_2^([r]x[r]),
```

and let `K` be Haar-uniform on `V`.  Put `X_(ij)=(-1)^(K_(ij))`.  Then:

```text
product_j X_(ij)=1             for every row i,
product_i X_(ij)=1             for every column j,     (4.3)

E product_i X_(i,pi(i))=0      for every permutation pi. (4.4)
```

#### Proof

Every element of `W_r tensor W_r` has even parity in each row and each
column, proving (4.3).  For a character indexed by a matrix `A`, Haar
orthogonality gives expectation one exactly when

```text
A in V^perp
 =span(1) tensor F_2^r + F_2^r tensor span(1).         (4.5)
```

Matrices in (4.5) have the form `A_(ij)=a_i+b_j`; hence every `2 by 2`
rectangle has even parity.  A permutation matrix has a rectangle with
exactly one `1`: choose a row `i`, a second row `k`, and a column different
from both `pi(i)` and `pi(k)`, which is possible for `r>=3`.  Therefore the
permutation matrix is not in `V^perp`, and Haar orthogonality gives (4.4).
QED.

This field is a static finite stress, not a counterexample for a mixing
`Z`-automorphism.  It proves the precise limited statement needed here:
axis-line parity, all finite face marginals, and a collision-free
transversal do not algebraically force a nonzero transversal moment.  Any
successful orbit-address argument must use additional one-`T` marked
provenance rather than the Latin incidence pattern alone.

## 5. Fixed affine address words cannot be full Latin

The literal Koopman implementation above averaged orbit translations.  A
different possibility is to ask for one algebraic identity which turns the
physical time of the selected output address into a fixed affine word in
the input times.  The ordered nature of `Z` rules this out already on a
finite row.

### Proposition 5.1 (affine full-Latin diameter obstruction)

Let `A={a_b:b in B}` be a finite subset of `Z` with positive diameter, let
`s>=2`, and suppose `psi:B^s->B` has bijective one-variable sections.  There
are no integers `c,c_1,...,c_s` such that

```text
a_(psi(b_1,...,b_s))=c+sum_(i=1)^s c_i a_(b_i)       (5.1)
```

for all inputs.

#### Proof

Fix every input except `b_i`.  Since the `i`-th section of `psi` is a
bijection, the set of values of the left side is exactly `A`.  The set of
values on the right is a translate of `c_iA`.  Taking diameters gives

```text
diam(A)=|c_i|diam(A),
```

so `|c_i|=1` for every `i`.  On the other hand, as all inputs vary, the
right side of (5.1) has diameter

```text
diam(sum_i c_iA)=sum_i |c_i|diam(A)=s diam(A),        (5.2)
```

whereas it is contained in `A` by (5.1).  This contradicts `s>=2` and
`diam(A)>0`.  QED.

Before any limiting operation, a depth-`d` graph cell has the exact time

```text
tau_d(w)=sum_(q=1)^d p_(w_q)(m_q).                    (5.3)
```

Every fixed composition and inversion of its Koopman coordinate maps has
an affine integer exponent in the input addresses.  If a coordinatewise
full-Latin selector satisfied such an identity for the word times, freeze
all marked levels but one in (5.3).  Proposition 5.1 applied to the
remaining row gives a contradiction.  Hence the external group formula
`phi=-sum` cannot be converted into a fixed algebraic word in the physical
integer powers.  A surviving implementation must be nonlinear,
data-dependent, or asymptotic.

## 6. A static equivariant address is trivial on a finite graph

Let

```text
Gamma(x)=(T^(t_w)x)_(w in W),
S((x_w)_w)=(Tx_w)_w.
```

Then `Gamma T=S Gamma`.  If `A` is a finite-valued measurable function on
the graph image with

```text
A o S=A,                                               (6.1)
```

then `A o Gamma` is `T`-invariant.  Since mixing implies ergodicity,
`A o Gamma` is almost surely constant.  Thus a nontrivial deterministic
face address cannot be a static invariant random variable on an exact
finite graph diagram.

This observation does not pass automatically to an off-diagonal weak
limit.  A sequence of moving almost-invariant sets can have a nontrivial
limit joining selector even though each exact pullback has no invariant
version.  Measurability of such a selector, and multiplication of its
pullback with the response payload, are not continuous in weak convergence.
Section 3 quantifies the same escape on the `L2` side.

## 7. Torsion and Rokhlin towers: the sharp finite boundary

The obstruction in Proposition 5.1 is specific to an ordered torsion-free
address set.  Let `M` be divisible by `r` and let `H` be the order-`r`
subgroup of `Z/MZ`.  On `H^s`, `s=r-1`,

```text
phi(h_1,...,h_s)=-sum_i h_i                           (7.1)
```

has bijective sections and obeys `phi(h,...,h)=h`.  Thus exact Latin
address arithmetic is available in a finite cyclic phase.

For any aperiodic probability automorphism, choose a Rokhlin tower of height
`L>>M` with complement of measure `epsilon` and label its levels
periodically modulo `M`:

```text
theta(T^j b)=j mod M.
```

For every finite set of physical offsets bounded by `K<L/2`, all identities

```text
theta(T^n x)=theta(x)+n mod M                          (7.2)
```

hold outside the tower complement and the first/last `K` levels of the
height-`L` tower, a set of
measure at most

```text
epsilon+2K/L.                                         (7.3)
```

Consequently every fixed finite cyclic address diagram can be simulated
with arbitrarily small error by first fixing its modulus and offsets and
then taking `L` much larger than both.  There is no uniform statement when
the modulus, offsets, and required tower height move together.

An exact nonconstant phase satisfying `theta o T=theta+1 mod M` would give
the nonconstant eigenfunction `exp(2 pi i theta/M)`, impossible for a
mixing transformation.  Moving tower phases evade this eigenfunction test;
their characters need not have a nonzero strong or weak limit.  This is the
same moving-complexity boundary as Corollary 3.2.

## 8. Quantifier and scope audit

* Lemma 1.1 is for each fixed finite depth.  It does not assert a single
  uniform scale choice over all depths.
* Negative times are harmless after a common row translation; Theorem 2.1
  uses only absolute escape of word-time differences.
* Every use of mixing in Sections 2 and 3 has fixed test functions and a
  fixed finite number of branches.  Moving selector atoms are explicitly
  excluded unless they satisfy the uniform approximation (3.3).
* The conclusion is ordinary weak-operator convergence, not Cesaro or
  density-one convergence.
* Proposition 4.1 is only an adversarial probability model.  It is not
  asserted to have the same-marked-row realization by powers of one `T`.
* The surviving unresolved case is a selector with escaping measurable
  complexity which is simultaneously prefix coherent, tied to the physical
  face address, and compatible with the fixed bad off-diagonal hierarchy.
  Establishing or excluding that object remains theorem-strength.
