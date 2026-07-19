# R-140: symmetric common-scale codes, Frobenius recovery, and the one-generator boundary

## 0. Scope and verdict

Fix `r>=3` and put `s=r-1`.  This note audits the precise fork between
the common-scale cubes of R-129 and the ordered fixed-source hierarchy of
R-109.

There is a complete projectively consistent soft parity model for **all**
common-scale depths, not only for the square treated explicitly in R-129.
Its cells are the multisets of the axis labels, every parent star has the
same full-support noisy-XOR law, and every set of fewer than `r` distinct
cells is iid fair.  The hidden parity field is even exactly recoverable
from the noisy inverse-limit field by a sparse Frobenius majority decoder.
Thus all-depth symmetry and zero-face compatibility do not by themselves
reduce the top coefficient.

The bilateral version is the standard principal algebraic
`Z^s`-action with relation

```text
1+u_1+...+u_s=0.
```

Along the Frobenius scales `q=2^n` it supplies literal fixed-source
recursive grids, exact permutation symmetry, proper product marginals,
and a fixed nonzero top coefficient, while the action is twofold mixing.
Consequently Ramsey, WAP, double-limit, and compact-semigroup arguments
which retain only commuting-direction graph identities cannot close the
R-129 fork.  The clause which this model fails is sharp: its `s`
directions do not lie in one cyclic subgroup and hence are not powers of
one mixing `Z`-automorphism.

The note does not construct a `Z` counterexample.  It isolates what a
valid bridge must use beyond all equality-pattern compactness and beyond
the existence of a recoverable compact code tail.

---

## 1. The finite symmetric simplex code

Work over `F_2`.  For `d>=0` let

```text
V_d={alpha=(alpha_0,...,alpha_s) in N^r: |alpha|=d},
P_d=the homogeneous polynomials of degree d in F_2[x_0,...,x_s].
```

Use the harmless convention `P_(-1)=0` when `d=1` below.

Identify the coordinate vector at `alpha` with the monomial `x^alpha`.
Let

```text
L=x_0+x_1+...+x_s
```

and define

```text
D_d:F_2^(V_d) -> F_2^(V_(d-1)),
(D_d k)_beta=sum_(i=0)^s k_(beta+e_i),
K_d=ker D_d.                                             (1.1)
```

Thus every degree-`d-1` parent `beta` gives an `r`-cell star
`{beta+e_i:0<=i<=s}` of even parity.

### Lemma 1.1 (minimum weight of a linear-form multiple)

Over an arbitrary field, every nonzero polynomial multiple of a linear
form having `r` nonzero terms has at least `r` monomials.  In particular,

```text
0!=Lf in F_2[x_0,...,x_s]  implies  |supp(Lf)|>=r.       (1.2)
```

#### Proof

After rescaling variables it is enough to treat `L=x_0+...+x_s`.
Induct on the number `r` of variables.  The assertion for one variable is
immediate.  Let `g=Lf!=0`, factor from `g` the greatest common monomial
`M`, and write `g=Mh`.  Since `L` is prime and divides no monomial,
`L|h`; the number of terms has not changed.  By maximality of `M`, for
every variable `x_j` at least one term of `h` has `x_j`-exponent zero.

Specialize `x_j=0`.  The result is nonzero, its surviving terms do not
merge, and it is divisible by the corresponding `(r-1)`-term linear
form.  Induction therefore says that at least `r-1` terms of `h` survive
each specialization.  If `h` had fewer than `r` terms, it would have
exactly `r-1`, and every one of its terms would survive every
specialization.  Every term would then have exponent zero in every
variable.  There cannot be `r-1` distinct constant monomials, and a
nonzero constant is not divisible by `L`.  This contradiction proves
(1.2).  QED.

Equivalently, one may use Newton polytopes:
`Newt(Lf)=Newt(L)+Newt(f)` contains an `(r-1)`-dimensional simplex and
hence has at least `r` vertices, each of which is a support monomial.

### Corollary 1.2 (dual distance and star laws)

The rows of `D_d` are linearly independent,

```text
K_d^perp=L P_(d-1),                                    (1.3)
```

and this dual code has minimum Hamming distance exactly `r`.
Consequently Haar measure on `K_d` has the following properties.

1. Every set of fewer than `r` distinct cells is iid fair.
2. On every parent star, the coordinates are uniform subject only to
   even parity.

#### Proof

The transpose of `D_d` is multiplication by `L` from `P_(d-1)` to
`P_d`.  The polynomial ring is a domain, so this map is injective and
(1.3) follows.  Lemma 1.1 gives the lower bound `r`, and a single row
`Lx^beta` has weight `r`.  A coordinate marginal of Haar measure is
uniform precisely when there is no nonzero dual word supported on those
coordinates.  This gives (1).  On one star the all-cell parity word is
present, while (1) excludes every proper supported word; over `F_2` it is
the only nonzero full-support word on that star.  This gives (2).  QED.

---

## 2. Exact zero-face projectivity

Use role `0` as the zero role.  The zero face of `V_d` is the coordinate
set `alpha_0>=1`, identified with `V_(d-1)` by
`alpha -> alpha-e_0`.  Let

```text
pi_d:K_d -> F_2^(V_(d-1))                              (2.1)
```

be restriction to this face.

### Proposition 2.1 (surjective zero-face maps)

For every `d>=1`,

```text
pi_d(K_d)=K_(d-1).                                     (2.2)
```

Hence Haar measure on `K_d` projects to Haar measure on `K_(d-1)`.

#### Proof

The check at `beta+e_0`, for `beta in V_(d-2)`, shows directly that
`pi_d(K_d)` is contained in `K_(d-1)`.

For surjectivity use finite-group duality.  A degree-`d` dual word is
supported on the zero face exactly when its polynomial is divisible by
`x_0`.  From (1.3),

```text
(L P_(d-1)) intersect x_0 P_(d-1)=x_0 L P_(d-2).      (2.3)
```

Indeed, if `Lf` is divisible by the prime `x_0`, then `x_0` does not
divide `L`, so `x_0|f`.  The right side of (2.3) is exactly the embedded
annihilator of `K_(d-1)`.  The dual criterion for surjectivity of a
coordinate projection now gives (2.2).  QED.

The inverse limit has a particularly transparent form.  A persistent cell
is indexed by

```text
v=(alpha_1,...,alpha_s) in N^s;
```

at depth `d>=|v|` its omitted coordinate is `alpha_0=d-|v|`.  Therefore

```text
K_infty={k in F_2^(N^s):
          k_v+sum_(j=1)^s k_(v+e_j)=0 for every v}.    (2.4)
```

The projective Haar law is Haar measure on this compact group.  This is
an all-depth completion of the common-scale multiset geometry.

---

## 3. One globally consistent soft field

Write `kappa_v=(-1)^(k_v)`.  Let `(W_v)_(v in N^s)` be iid signs with
mean `t`, where `0<t<1`, independent of `k`, and put

```text
X_v=sigma_v kappa_v W_v.                               (3.1)
```

For a desired `rho` with `0<|rho|<1`, take
`t=|rho|^(1/r)`.  Choose the deterministic sign field as follows:

```text
sigma_v=1                         if rho>0;
sigma_v=-1                        if rho<0 and r is odd;
sigma_v=(-1)^(v_1)                if rho<0 and r is even. (3.2)
```

In all cases

```text
product_(i=0)^s sigma_(v+e_i)=sign(rho),   e_0=0.      (3.3)
```

### Proposition 3.1 (all-depth soft noisy parity)

The law of `(X_v)` is projectively consistent over every depth and:

1. every set of fewer than `r` distinct cells is iid fair;
2. every parent star has law

   ```text
   P((X_(v+e_i))_i=x)=2^(-r)(1+rho product_i x_i);     (3.4)
   ```

3. every finite sign pattern has positive probability.

#### Proof

Haar characters show that a proper set of hidden `kappa` coordinates is
iid fair by Corollary 1.2.  Multiplication by independent signs, biased or
not, preserves that uniform proper marginal.  On a full star, the hidden
product is one and (3.3) gives top moment
`sign(rho)t^r=rho`.  All its proper nonempty moments vanish, so Fourier
inversion on `{+1,-1}^r` gives (3.4).  Independent noise with both signs
of positive probability gives full support on every finite set.  The same
global `k,W,sigma` field is used at all depths, so projectivity is literal,
not merely equality of finite-level distributions.  QED.

Thus the finite square adversary of R-129 extends without loss of the soft
coefficient through the entire symmetric zero-face tower.

---

## 4. Frobenius tail recovery

The full-support noise does not destroy the hidden code in the infinite
tower.  For clarity take `sigma=1` and any `t!=0`.  In characteristic two,

```text
(1+x_1+...+x_s)^(2^n)=1+x_1^(2^n)+...+x_s^(2^n).      (4.1)
```

Every `k in K_infty` consequently satisfies, in sign notation,

```text
kappa_v=product_(j=1)^s kappa_(v+2^n e_j).             (4.2)
```

Define the observable using the `n`-th sparse successor shell,

```text
Y_n(v)=product_(j=1)^s X_(v+2^n e_j).                 (4.3)
```

Then

```text
Y_n(v)=kappa_v E_n(v),
E E_n(v)=t^s.                                         (4.4)
```

For distinct `n`, the successor shells in (4.3) are disjoint, so the
`E_n(v)` are iid.  The strong law gives

```text
(1/N)sum_(n=1)^N Y_n(v) -> kappa_v t^s almost surely. (4.5)
```

Hence every hidden bit `kappa_v` is measurable from the observed field,
and the decoding is equivariant wherever the coordinate shifts are
defined.  The same proof works in the bilateral model below.

This fact must not be overread.  In the scalar common-scale inverse limit,
`kappa_0` is not measurable from the single zero-face scalar `X_0`; it is
measurable from infinitely many remote cells.  An actual off-diagonal
proof would still have to show that this remote decoder is a fixed factor
of the zero-face `Z`-system, rather than a factor living only in the cube
tail.  Nor does zero entropy by itself turn the recovered algebraic factor
into an eigenfunction: nonergodic compact algebraic automorphisms may have
infinite character orbits.  No entropy/eigenfunction descent is asserted
here.

---

## 5. A fixed-source bilateral stress model

The preceding construction is not just a collection of finite codes.  Let

```text
R=F_2[u_1^(+-1),...,u_s^(+-1)],
L=1+u_1+...+u_s,
K={k in F_2^(Z^s): k_v+sum_j k_(v+e_j)=0 for all v}.  (5.1)
```

Let `m_K` be Haar measure and let `S^g` be coordinate translation by
`g in Z^s`.  The dual module is `R/(L)`.

### Lemma 5.1 (twofold mixing of the algebraic action)

For `s>=2`, the `Z^s`-action on `(K,m_K)` is twofold mixing.

#### Proof

The quotient `R/(L)` is a domain: solve the linear relation for `u_s` and
localize the polynomial domain in the remaining variables at the images
of the invertible monomials.  If two translates of two nonzero characters
coincide for group elements `g!=h`, then in this domain

```text
(u^(g-h)-1)b=0
```

for a nonzero `b`, so `u^(g-h)-1=0` modulo `L`.  That would make the
two-term Laurent polynomial `u^(g-h)-1` a nonzero multiple of `L`,
contrary to Lemma 1.1 because `r>=3`.  Thus for any two fixed nonzero
characters there is at most one group displacement with nonzero
correlation.  Character density proves mixing.  QED.

Take an independent iid sign field `W` on `Z^s` with mean `0<t<1` and
observe

```text
X_v=kappa_v W_v.                                      (5.2)
```

The product action is mixing and the observed process is a mixing factor.
Section 4 shows conversely that its hidden `K`-factor is exactly
recoverable from the full observed process.

Put `u_0=1`, `e_0=0`, and choose any strictly increasing sequence
`N_m`; write `q_m=2^(N_m)`.  Frobenius gives

```text
1+sum_(j=1)^s u_j^(q_m)=L^(q_m).                       (5.3)
```

Therefore for the centered origin observable `f(X)=X_0`,

```text
E product_(i=0)^s f(S^(q_m e_i)X)=t^r=:rho!=0.        (5.4)
```

The group times `{0,q_m e_1,...,q_m e_s}` are pairwise separated.

### Lemma 5.2 (proper full-process marginals of a Frobenius row)

For every proper `I subsetneq {0,...,s}`, the joining of the full
configurations `(S^(q_m e_i)X)_(i in I)` tends to product measure.

#### Proof

It is enough first to treat Haar characters of `K`; the Bernoulli factor
then follows by the usual cylinder approximation and products.  Embed
`R/(L)` in its fraction field

```text
F=F_2(u_1,...,u_(s-1)),
u_s=1+u_1+...+u_(s-1).                                 (5.5)
```

A nonproduct character correlation along the roles in `I` would give,
after discarding trivial terms, fixed nonzero `a_i in F` such that

```text
sum_(i in I) a_i u_i^(q_m)=0                           (5.6)
```

for infinitely many `m`.

For every nonempty proper `I` there is a rank-one monomial valuation `v`
of `F` for which the numbers `v(u_i)`, `i in I`, have a unique minimum.
Indeed:

* if `u_s` is not in `I` and some `u_j`, `1<=j<s`, is in `I`, set
  `v(u_j)=-1` and all other `v(u_k)=0`;
* if `u_s` is in `I` and some `u_j`, `1<=j<s`, is omitted, use the same
  weights; then `v(u_s)=-1` and it is the unique minimum inside `I`;
* if `I` contains `u_1,...,u_s`, properness means `u_0=1` is omitted;
  set every `v(u_j)=1` for `j<s`, so `v(u_s)=0` is uniquely minimal;
* the singleton `{u_0}` is immediate.

In each use of (5.5), the displayed minimum in the defining sum for
`u_s` is unique, so the asserted valuation is exact.  For large `q_m`,
the values

```text
v(a_i)+q_m v(u_i)
```

also have a unique minimum.  A nonarchimedean sum equal to zero cannot
have a uniquely least-valued term, contradicting (5.6).  Hence every
nontrivial proper character correlation is eventually zero.  Density of
characters, followed by the independent Bernoulli cylinder calculation,
proves the claim.  QED.

Equations (5.4) and Lemma 5.2 give exactly the pairwise/proper-product
joining ledger of a least-order bad row, but for a `Z^s`-action.

For any finite list of scales `m_1,...,m_d`, form the literal grid

```text
(S^(sum_(a=1)^d q_(m_a)e_(i_a))X)_(i_1,...,i_d).       (5.7)
```

It has all of the structural features relevant to the R-129 fork:

1. adding a new axis is application of the row of transformations
   `{Id,S^(q_m e_1),...,S^(q_m e_s)}` to one fixed source law;
2. permuting the pairs `(axis a,scale m_a)` identifies cells pointwise;
3. every axis line is a common translate of a Frobenius row and retains
   the coefficient `rho`;
4. equal scales collapse cells to multiset indices, and zero faces are
   literal prior grids;
5. all the transformations commute, so every finite word and face
   commutation identity used by a WAP or compact-semigroup bridge holds.

Thus even a successful abstract passage from the symmetric diagonal to a
fixed-source ordered grid would not, on these identities alone, force the
top coefficient to vanish.

---

## 6. Why standard diagonal bridges do not identify the two regimes

After a Ramsey thinning, a compact-valued array can be made canonical on
each finite order/equality type of its scale indices.  This does not merge
the all-equal type with the strict-order types.  The scalar kernel

```text
c(m,l)=1_(m=l)                                         (6.1)
```

remains diagonal-one and off-diagonal-zero on every subsequence.  It is
also the Gram kernel of an orthonormal sequence.  Hence Hilbert
reflexivity and the WAP double-limit criterion, though they control the
two iterated off-diagonal limits, do not control the diagonal norms.

Block or Folner averaging has the same exact ledger.  If scales are drawn
with weights `(w_m)`, the probability of a repeated pair is
`sum_m w_m^2`.  Diffuse blocks make this tend to zero and erase a
coefficient supported on the equality pattern.  Keeping it bounded away
from zero requires an atom and therefore does not approximate the strict
ordered regime.  Extracting one ordinary tuple from a nonzero average
does not repair the problem: the retained contribution may be precisely
the repeated-scale configuration rather than a tuple of distinct
independently nested scales.

The algebraic construction in Section 5 is stronger than the scalar
warning.  It is a positive, probability-preserving, fixed-source model in
which the symmetric and ordered finite grids coexist and the top
coefficient still survives.  Thus positivity, compactness, separate
continuity, commuting maps, and all-depth projectivity do not supply the
missing implication.

---

## 7. The exact missing one-`Z` clause

In the model above the marked transformations live in the rank-`s`
subgroup generated by `S^(e_1),...,S^(e_s)`.  For `s>=2` there are no
`g in Z^s` and integers `p_i(m)` with

```text
p_i(m)g=q_m e_i   for all i=1,...,s.                  (7.1)
```

The right sides span rank at least two, while the left sides lie in one
cyclic subgroup.  Therefore these maps are not powers of a single
automorphism.  The Frobenius relation (5.3) is an independent-direction
relation in the Laurent module, not a bounded relation among separated
powers of one generator.

The recovered code tail of Section 4 does not remove this distinction.
In the scalar inverse limit it is a remote-cube factor, not a function of
the single zero-face scalar.  In the bilateral process model it is indeed
a factor of the full observed `Z^s` process, but its auxiliary shifts are
the same rank-`s` directions which fail (7.1).  Showing that an analogous
decoder for an actual off-diagonal `Z` hierarchy descends to a fixed
zero-face factor with usable one-generator covariance is an additional
theorem, not a consequence of projectivity or tail recovery.

Accordingly, the R-129 fork can only be reopened by a bridge which uses a
new identity special to the simultaneous facts

```text
all marked maps are powers of one fixed mixing T,
and the system/observables stay fixed at every scale.                 (7.2)
```

A bridge formulated merely for commuting directions is refuted by
Section 5.  A bridge which replaces ordinary configurations by a Cesaro
or equality-pattern limit loses the required coefficient by Section 6.

---

## 8. Quantifier audit

1. The all-depth code is one global inverse-limit law; no depth-dependent
   choice of noise or extension is made.
2. Minimum distance controls **all** sets of fewer than `r` distinct
   cells, not only subsets of one star.
3. Zero-face maps are onto, so no hidden infinite-depth constraint shrinks
   an earlier marginal.
4. Tail recovery uses ordinary almost-sure convergence of a fixed sequence
   of disjoint noise shells.  It is not asserted to be a finite decoder or
   a zero-face decoder.
5. The `Z^s` rows are genuinely pairwise separated and have proper product
   full-process marginals; their top moment is the fixed number `t^r`.
6. The stress model is not a `Z`-action counterexample.  Failure of the
   cyclic-origin clause (7.1) is explicit and is the only way it is used.
7. No symmetry of iterated weak limits is inferred from finite-stage
   symmetry, and no diagonal value is inferred from WAP double limits.
