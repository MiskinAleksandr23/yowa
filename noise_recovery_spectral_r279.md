# R-279 — All-noise recovery, multiplicative domains, and the spectral endpoint

## 0. Outcome

Let `X=(X_n)_(n in Z)` be a stationary binary process and, for
`0<|a|<1`, let

```text
Y_n^[a]=X_n E_n^[a],
E E_n^[a]=a,
```

where the signs `E_n^[a]` are iid and independent of `X`.  This note audits
the extra conclusion obtained in R-272: a fixed nonzero bad response `q`
is recovered exactly from `Y^[a]` for every `a!=0`.

The conclusion is strong measure-theoretically but supplies no spectral
contradiction.

1. Every zero-entropy stationary binary process is recovered from every
   nondegenerate BSC.  Conversely, recovery from BSCs with parameters
   tending to zero forces zero entropy by the channel-capacity inequality.
   Thus, at the process level relevant after Pinsker localization,
   all-noise recovery is exactly a zero-entropy property.
2. A decoder embeds the whole source algebra equivariantly into the
   multiplicative domain of the output-to-source Markov operator.  It
   preserves, rather than restricts, the spectral measure of every source
   observable.  Cascading BSCs gives coherent copies of the same hard
   factor for every finite nonzero product of channel parameters; the copy
   disappears discontinuously only at the rank-zero endpoint.
3. The R-272 degree-`s` bouquet decoder necessarily escapes to unbounded
   complexity.  If a linear combination of `d` degree-`s` output monomials
   approximates a nonzero source function with error `epsilon`, then

   ```text
   d >= [(1-a^2)^(s/2)(||q||_2-epsilon)
          /(|a|^s epsilon)]^2.                         (0.1)
   ```

   In particular the `d` of any decoder family must grow at least on the
   order of `|a|^(-2s)` as `a->0`.  R-272's empirical bouquet has exactly
   this order.  Hence no finite-window, norm-compact, or endpoint decoder
   follows from the full family.
4. The time-one horocycle map, coded by a binary Krieger generator, is an
   exact zero-rate flat-spectrum error-correcting stress.  It is mixing,
   has zero entropy and countable Lebesgue spectrum, yet its whole source
   process is recovered from every nondegenerate BSC.  Every recovered
   nonzero centered source observable therefore has nonzero absolutely
   continuous spectral measure.

The graph cochannel still gives the valid domination

```text
sigma_q <= sigma_G^(*s),                               (0.2)
```

but all-noise recovery gives no second measure with which to contradict
(0.2).  It neither forces `sigma_q` to be singular nor puts the decoder in
the first cyclic space of one fixed output observable.  Any remaining use
of R-272 must therefore involve the common-shift shape of the original
off-diagonal rows, not merely the family of noisy multiplicative domains.

All sigma-algebras below are completed only after regular conditional
probabilities and decoders have been selected on standard Borel path
spaces.

---

## 1. Universal BSC recovery at entropy zero

Write `p=(1-a)/2`, so that `H(E_0)=H_b(p)`.  The endpoint cases
`a=+-1` are noiseless and will be omitted.

### Theorem 1.1 (posterior-square recovery)

If the stationary sign process `X` has entropy rate zero and `a!=0`, then
there is an equivariant measurable map

```text
d_a:{+-1}^Z -> {+-1}^Z
```

such that

```text
d_a(Y^[a])=X almost surely.                            (1.1)
```

#### Proof

Take two conditionally independent posterior samples `X,X'` given `Y`.
The posterior kernel is Dirac exactly when `X=X'` almost surely.  Put

```text
D=XX',       E=YX,       E'=YX'=DE.                  (1.2)
```

Both `X` and `X'` have zero entropy, hence so does their joint process and
its factor `D`.  The marginal process `E` is the iid BSC noise.  The
standard entropy-disjointness lemma for an iid Bernoulli process and a
zero-entropy stationary process says that `E` and `D` are independent.
For completeness, it follows by writing the relative entropy formula

```text
H(E_0 | E_(-infinity,-1] join sigma(D_n:n in Z))
 =H(E_0),                                               (1.3)
```

which is forced by `h(D)=0`; equality in conditional entropy makes `E_0`
independent of the displayed algebra, and stationarity gives independence
of the processes.

The pair `(X',Y)` has the same source-channel law as `(X,Y)`, so

```text
E E'_0=E E_0=a.                                       (1.4)
```

On the other hand, (1.2), independence, and (1.4) give

```text
a=E(D_0E_0)=a E D_0.                                  (1.5)
```

Since `a!=0` and `D_0` is a sign, `E D_0=1` implies `D_0=1` almost
surely.  Stationarity gives `D_n=1` for every `n`, hence `X=X'`.  A Dirac
regular conditional law on the standard Borel path space has a measurable
barycentric selector, giving (1.1).  Equivariance follows by choosing the
unique posterior point and using stationarity.  QED.

The proof does not use singular spectrum, a mixing rate, or special code
structure.  It applies to every stationary zero-entropy binary process.

### Proposition 1.2 (zero-capacity converse)

Suppose the whole binary source is recovered from BSCs with parameters
`a_k->0`.  Then `h(X)=0`.  More generally, if a stationary process factor
`Z` is a common deterministic factor of `X` and `Y^[a]`, then

```text
h(Z)<=C(a):=log 2-H_b((1-a)/2).                       (1.6)
```

#### Proof

For whole-source recovery, `X` is a factor of `Y`, while
`h(Y|X)=H_b(p)`.  Relative entropy addition and the binary output alphabet
give

```text
h(X)+H_b(p)=h(Y)<=log 2.                              (1.7)
```

For a common factor `Z`, approximate a finite generating partition of `Z`
simultaneously by source and output blocks.  Block data processing gives

```text
h(Z)<=lim_N N^(-1) I(X_[1,N];Y_[1,N])<=C(a),          (1.8)
```

the last inequality being the usual memoryless-channel capacity bound.
Letting the two block approximations improve proves (1.6).  Since
`C(a)->0` as `a->0`, the converse follows.  QED.

Combining Theorem 1.1 and Proposition 1.2 shows why the all-noise family
has no hidden positive information cost.  A zero-entropy process carries
zero bits per unit time and can remain a deterministic global factor even
as the one-letter channel capacity tends to zero.

---

## 2. Exact multiplicative-domain and semigroup identities

Let `nu_a` be the output law and define the output-to-source Markov
operator

```text
Q_a:L2(nu_a)->L2(mu),
Q_a h(x)=E(h(Y^[a])|X=x).                              (2.1)
```

The decoder gives the equivariant isometric algebra embedding

```text
D_a:L2(mu)->L2(nu_a),
D_af=f o d_a.                                         (2.2)
```

### Proposition 2.1 (hard multiplicative domain)

For every bounded `f,g`,

```text
Q_aD_af=f,
Q_a[(D_af)(D_ag)]=fg=(Q_aD_af)(Q_aD_ag).              (2.3)
```

Consequently

```text
D_a L-infinity(mu) subset MD(Q_a),                    (2.4)
```

and for every source observable `f`,

```text
sigma_(D_af)^(Y^[a])=sigma_f^X.                       (2.5)
```

#### Proof

Equations (2.3) are immediate from `d_a(Y)=X`.  Equality in Kadison's
inequality is the definition of the multiplicative domain.  Equivariance
of `d_a` gives

```text
U_Y^nD_af=D_aU_X^nf,
```

and the equality of all two-point matrix coefficients proves (2.5).  QED.

Thus a noisy decoder preserves arbitrary Rajchman, singular, or Lebesgue
spectral measures.  Measurable recovery cannot by itself force any one of
these alternatives.

There is also no gain from composing channels.  Cascade BSC parameters
`a,b`, so that the endpoint channel has parameter `ab`.  If

```text
Q_b:L2(nu_(ab))->L2(nu_a)
```

is the second conditional-expectation operator, then

```text
Q_(ab)=Q_aQ_b.                                        (2.6)
```

All contractions in

```text
||f||_2=||Q_aQ_bD_(ab)f||_2
       <=||Q_bD_(ab)f||_2<=||D_(ab)f||_2=||f||_2     (2.7)
```

are equalities.  Equality in conditional expectation, together with the
decoder at level `a`, yields the exact compatibility

```text
Q_bD_(ab)f=D_af.                                      (2.8)
```

Hence every finite cascade carries the same source factor isometrically.
If `a_1...a_k!=0`, its path maximal correlation with the source is one,
even though every one-letter maximal-correlation coefficient is strictly
below one.  At parameter zero, however,

```text
Q_0h=integral h dnu_0
```

on the centered source sector, so no nonzero right inverse exists.  The
family (2.8) is discontinuous at the endpoint; it does not converge to an
endpoint multiplicative domain.

---

## 3. Why compactness at complete noise fails

The discontinuity can be seen without entropy theory.

### Lemma 3.1 (fixed-window loss)

Let `q=q(X)` be bounded and centered, and let `W subset Z` have `L`
elements.  Then

```text
||E(q|Y_W^[a])||_2
 <=||q||_infinity [(1+|a|)^L-1]/(1-|a|)^L.            (3.1)
```

In particular the left side tends to zero for every fixed window as
`a->0`.

#### Proof

For `y in {+-1}^W`, put

```text
R_y(X)=product_(n in W)(1+aX_ny_n).
```

Bayes' formula gives

```text
E(q|Y_W=y)=E(qR_y)/E R_y=E(q(R_y-1))/E R_y.           (3.2)
```

Pointwise,

```text
E R_y>=(1-|a|)^L,
|R_y-1|<=(1+|a|)^L-1.                                (3.3)
```

Equations (3.2)--(3.3) prove the uniform pointwise bound and hence (3.1).
QED.

If a family of exact decoders were uniformly approximable by one fixed
finite output window, the best predictor from that window would have norm
arbitrarily close to `||q||_2`, contradicting (3.1).  Thus the family of
decoder representatives is not tight in finite-cylinder complexity.

The R-272 response has a sharper homogeneous-degree certificate.  Put

```text
b=(1-a^2)^(1/2),
xi_n=(E_n-a)/b.
```

Then the `xi_n` are iid, centered, normalized, and the products
`xi_F=product_(n in F)xi_n` are orthonormal as `F` ranges over finite
subsets of `Z`.

### Theorem 3.2 (degree-`s` escape certificate)

Let `F_1,...,F_d` be distinct `s`-element subsets of `Z`, and put

```text
H=sum_(j=1)^d c_j product_(n in F_j)Y_n^[a].          (3.4)
```

If `q` is source-measurable and

```text
||H-q||_2<=epsilon<||q||_2,                           (3.5)
```

then (0.1) holds.

#### Proof

Write `X_F=product_(n in F)X_n`.  The noise-chaos expansion is

```text
product_(n in F)Y_n
 =X_F sum_(S subset F)a^(s-|S|)b^|S| xi_S.           (3.6)
```

The projection of `H` onto the noise-free source algebra is

```text
P_0H=a^s sum_j c_jX_(F_j),                            (3.7)
```

while its projection onto the top noise chaos is

```text
P_sH=b^s sum_j c_jX_(F_j)xi_(F_j).                   (3.8)
```

The summands in (3.8) are orthonormal, regardless of dependencies among
the source coordinates.  Since `P_sq=0`, (3.5) gives

```text
b^s(sum_j|c_j|^2)^(1/2)<=epsilon.                     (3.9)
```

Projection (3.7), the triangle inequality, and Cauchy--Schwarz give

```text
||q||_2-epsilon
 <=|a|^s||sum_jc_jX_(F_j)||_2
 <=|a|^s sum_j|c_j|
 <=|a|^s sqrt(d)(sum_j|c_j|^2)^(1/2).                (3.10)
```

Combining (3.9)--(3.10) and squaring proves (0.1).  QED.

No nonzero finite linear combination of distinct homogeneous degree-`s`
output monomials can therefore lie in the source algebra.  A source
function can enter their closed span only through coefficient arrays whose
`ell^2` norm tends to zero while the correlated hidden synthesis remains
nonzero.

For R-272's equal-weight bouquet,

```text
c_j=1/(d a^s),
```

and the top-chaos norm is exactly

```text
b^s/(sqrt(d)|a|^s).                                  (3.11)
```

Thus its requirement `d much larger than |a|^(-2s)` is not a proof
artifact.  It is forced already by the top independent-noise sector.
Composing several channels merely replaces `a` by their product and makes
the required bouquet still larger.

### 3.3 Intersections do not create the endpoint

Take conditionally independent outputs `Y^[a_j]` over one source.  If each
decodes `X`, then

```text
sigma(Y^[a_j]) intersection sigma(Y^[a_k])=sigma(X)   (3.12)
```

for `j!=k`.  Indeed, conditional independence over `X` makes any common
event have an `X`-conditional probability equal to its square, hence that
event is `X`-measurable.  Conversely `X` lies in both output algebras.
Conditional Kolmogorov zero-one similarly gives

```text
intersection_N join_(j>=N)sigma(Y^[a_j])=sigma(X).    (3.13)
```

Countably many levels therefore reproduce the same zero-entropy source
factor.  They do not manufacture an output at `a=0`.  An uncountable
parameter set adds no standard-space compactness: already every individual
positive level contains `X`, while Lemma 3.1 shows that every fixed finite
coordinate test converges to complete noise.

---

## 4. The exact spectral ledger for a bad response

Let the least-order cluster cochannel be

```text
A:L2(mu^s)->L2(mu),       A U^(tensor s)=UA,
q=A(G^(tensor s)).                                     (4.1)
```

For every Borel set `B` on the circle, spectral functional calculus gives

```text
sigma_q(B)
 =||A E_(U^tensor s)(B)G^(tensor s)||_2^2
 <=||E_(U^tensor s)(B)G^(tensor s)||_2^2
 =(sigma_G^(*s))(B).                                  (4.2)
```

This is the valid fixed spectral consequence.  It says neither that
`sigma_q` is absolutely continuous nor that it is singular.  Even if a
separate argument locates `q` in the absolutely continuous subspace,
Proposition 2.1 shows that its output decoder has exactly the same
absolutely continuous spectral measure.

The explicit R-272 decoder lies in the closure of a family of degree-`s`
monomials whose shapes change with the graph scale.  It is not in the
cyclic space generated by the orbit of one fixed output monomial.  The
linear singular-support projection used for a single noisy coordinate
therefore does not apply.  Theorem 3.2 identifies the exact failure: the
finite coefficient vectors go to zero in `ell^2`, while their hidden
source images have a nonzero limit.  Ordinary spectral calculus has no
uniform Bessel bound that reverses this singular synthesis.

At the representation-only level the limitation is even sharper.  A
countable Lebesgue Koopman representation and its diagonal `s`-fold tensor
power are both countable sums of the regular representation of `Z`, so
there are abundant unitary intertwiners between them.  Such an intertwiner
does not have to be positive, unital, or multiplicative.  Combining it
with noisy multiplicative domains cannot spatialize a new factor or force
a singular spectral component.

---

## 5. Flat-spectrum zero-rate error-correcting stress

Let `T` be the time-one map of the classical horocycle flow on a compact
hyperbolic surface.  The standard theorems recalled in R-216 give

```text
T is mixing,
h(T)=0,
U_T on L2_0 has countable Lebesgue maximal spectral type.  (5.1)
```

Krieger's finite-generator theorem, since `0<log 2`, supplies a binary
generating partition.  Let `X_n` be its sign name.  Theorem 1.1 gives, for
every `a!=0`, an equivariant measurable decoder

```text
d_a(XE^[a])=X.                                        (5.2)
```

Thus the binary horocycle name is a stationary zero-rate code which
corrects every nontrivial iid BSC, however close it is to complete noise.
For any nonzero bounded centered source observable `q`, define

```text
h_a=q o d_a.                                          (5.3)
```

Then

```text
h_a in MD(Q_a),
sigma_(h_a)=sigma_q,
0!=sigma_q << Haar.                                  (5.4)
```

The last statement follows from the pure Lebesgue maximal type in (5.1).
Consequently the package

```text
mixing + zero entropy + exact recovery for every a!=0
       + nonzero absolutely continuous recovered spectrum              (5.5)
```

is consistent in one fixed standard probability automorphism.  This is
an exact countermodel to both proposed implications

```text
all-noise multiplicative domain => singular recovered spectrum,
all-noise multiplicative domain + AC spectrum => positive entropy.      (5.6)
```

The horocycle map is mixing of all orders and is not claimed to provide a
bad off-diagonal row.  Its role is precise: it falsifies any final step
which uses only the noisy recovery family, zero entropy, mixing, and the
spectral type of the recovered function.

---

## 6. Consequence for R-272

R-272 has already obtained more than generic recovery: it gives the
degree-`s` empirical formula and the proper-product conditional-square
joining.  The present audit shows exactly what the continuum of BSC
parameters adds to that formula.

* Capacity localizes the recovered response factor at entropy zero.
* Every finite nonzero channel parameter gives an isometric
  multiplicative-domain copy with unchanged spectrum.
* Composition and countable intersections return the same factor.
* The copies have no compact extension to parameter zero; their finite
  cylinder and homogeneous-degree complexity diverges at least as in
  (0.1).
* The graph cochannel supplies only (4.2), already present before adding
  noise.

Accordingly there is no licensed inference of spectral singularity,
Lebesgue-to-entropy conversion, a fixed endpoint decoder, or a strict
maximal-correlation contraction.  A successful use of the hard response
must retain an additional off-diagonal-origin identity, such as a
rolewise common-shift realization of the replica square.  The family of
noisy multiplicative domains alone cannot supply that identity.

## 7. Quantifier and circularity audit

1. Recovery is asserted separately for every fixed `a!=0`; no decoder is
   selected at `a=0`.
2. The finite-window bound is uniform over the source law but only for one
   fixed finite window, exactly the order needed to refute compactness.
3. Theorem 3.2 uses distinct degree-`s` patterns and no mixing assumption.
   Its orthogonality comes solely from the top iid-noise chaos.
4. Spectral equality (2.5) follows from an equivariant factor embedding,
   not from a linear approximation by raw output coordinates.
5. Domination (4.2) is the full conclusion of the invariant contraction;
   it is not strengthened to equivalence or absolute continuity.
6. The horocycle example tests the recovery-to-spectral inference only.
   It is not relabeled as an off-diagonal cluster or a counterexample to
   multiple mixing.
7. No entropy, spectrum, or decoder statement here changes the two-column
   exponent table of R-272 into a common-power row of `T times T`.

Status: completed/registered.  Reopen this route only if a new argument
uses the literal graph-scale monomial shapes before taking their empirical
limit; further BSC composition, decoder intersections, endpoint
compactness, or spectral multiplicative-domain arguments are exhausted by
the identities above.
