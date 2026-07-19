# R-602: cross-scale Laurent rigidity, near-hard interpolation, and the soft wall

**Status:** completed/registered after independent R-606 audit
(2026-07-15 UTC).

## 0. Scope and strongest exact conclusions

Put `R=F_2[u,u^(-1)]` and let `K=F_2(u)`.  For fixed
`p_0,...,p_(d-1) in R`, consider the consecutive-exponent pencil

```text
q_n=sum_(i=0)^(d-1) u^(in)p_i.                         (0.1)
```

The following statements are exact.

1. If `q_n=0` at `d` distinct signed integer scales, then every `p_i=0`.
   This is the Laurent Vandermonde lemma.  For `d=3`, two scales leave
   exactly the module found in R-600 and a third scale kills it.
2. There is a scale-independent near-hard version.  If the characters
   `chi_(q_(n_j))` equal `+1` outside sets of measure `epsilon_j`, then
   `chi_(Delta p_i)` equals `+1` outside a set of measure at most
   `(d-1)! sum_j epsilon_j`, where

   ```text
   Delta=product_(j<k)(u^(n_j)+u^(n_k)).                (0.2)
   ```

   The bound follows from the adjugate formula and a union bound; it does
   not depend on the magnitudes of the scales.
3. Near-hardness is essential.  A fixed positive Fourier coefficient is
   not an approximate polynomial relation.  Biased iid signs and a fair
   primitive Markov chain give all-orders-mixing counterstresses for fixed
   noncentered block characters, exactly as audited in R-600.
4. In the fair homogeneous triple-AP case, if both scales `n` and `2n`
   have nonnegative correlations at least `rho>1/2`, twofold mixing is
   contradicted.  The constant `1/2` is sharp for the information retained
   by pairwise independence and Fourier nonnegativity: an explicit mixture
   of two pairwise-independent linear laws has correlation `1/2` on every
   edge of an arbitrarily long dilation path and zero on every adjacent
   edge product.

Items 1--4 do not prove order descent for an arbitrary fixed `rho>0` or for
an arbitrary sequence of separated shapes.  The unresolved passage from a
soft connected coefficient to a near-hard character is not supplied by
Vandermonde interpolation; assuming it would be a theorem-strength
amplification statement.

The independent R-606 audit proves one further exact strengthening of the
dilation part below: the finite catalogue can be replaced by **all positive
integer dilations at once**, in one fixed countable product system and on the
same bad subsequence.  The resulting lower bound is positive at every fixed
dilation but necessarily decays with the dilation.  This strengthening is
recorded in Section 6.1 and does not supply the missing soft hardening.

## 1. Laurent Vandermonde lemma

Let `n_0,...,n_(d-1)` be distinct integers and put `x_j=u^(n_j) in K`.
The equations `q_(n_j)=0` form

```text
V p=0,       V_(j,i)=x_j^i.                            (1.1)
```

Over the field `K`,

```text
det V=product_(0<=j<k<d)(x_k+x_j).                    (1.2)
```

Every factor is nonzero: `u^(n_k)+u^(n_j)=0` would imply `n_k=n_j`.
Thus `V` is invertible over `K`, and `p_i=0` in `K`, hence in `R`.
Negative scales create no issue because Laurent monomials are units.

For `d=3`, two equations at distinct scales `n,m` give

```text
(p_0,p_1,p_2)=h(u^(n+m),u^n+u^m,1),       h in R,      (1.3)
```

as proved independently in R-600.  Applying (1.3) to a second pair sharing
one scale proves the three-scale case without determinants.

The consecutive powers `0,1,...,d-1` matter.  A generalized alternant with
arbitrary exponent pattern has a Schur factor in addition to the
Vandermonde factor; no nonvanishing claim for every specialization is used
here.

## 2. Quantitative near-hard adjugate lemma

Let `X` be any random sign configuration and write

```text
chi_a(X)=product_(t in supp(a))X_t.                    (2.1)
```

For `c=sum_(ell in L)u^ell in R`,

```text
chi_(ca)=product_(ell in L) chi_a(S^ell X).            (2.2)
```

Repeated monomials cancel in both formulas.  If

```text
P(chi_(q_(n_j))=-1)<=epsilon_j,                        (2.3)
```

then the same estimate holds for every translate of that character.
The adjugate identity gives, for each `i`,

```text
Delta p_i=sum_j C_(i,j)q_(n_j),                        (2.4)
```

where `C_(i,j)` is a cofactor of `V`.  Its determinant expansion has at
most `(d-1)!` Laurent monomials.  Equations (2.2)--(2.4) and the union bound
therefore give

```text
P(chi_(Delta p_i)=-1)
 <=sum_j wt(C_(i,j))epsilon_j
 <=(d-1)! sum_j epsilon_j.                             (2.5)
```

Equivalently, if every expectation in (2.3) is at least `1-2epsilon`,

```text
E chi_(Delta p_i)>=1-2d! epsilon.                      (2.6)
```

No independence, stationarity, or mixing was used.  The estimate is useful
only when the input characters are close to deterministic.  For a fixed
soft lower bound `rho`, the probability of a negative sign can be
`(1-rho)/2`, and (2.5) yields no information after even a modest number of
cofactor occurrences.

## 3. Why the determinant character does not descend the order

If the last scale `n_(d-1)` tends to infinity while the preceding scales
are held fixed, (0.2) is a polynomial in `u^(n_(d-1))` of degree `d-1`:

```text
Delta=sum_(k=0)^(d-1) u^(k n_(d-1)) A_k,              (3.1)
```

with fixed Laurent coefficients `A_k`.  Consequently
`chi_(Delta p_i)` is a `d`-fold correlation of fixed block characters at
the arithmetic-progression times

```text
0,n_(d-1),..., (d-1)n_(d-1).                          (3.2)
```

Twofold mixing does not control (3.2).  Thus the adjugate moves an exact or
near-hard relation from arbitrary selected scales into another correlation
of the same arity; it does not produce a two-point coefficient.

For `d=3`,

```text
Delta=(u^a+u^b)(u^a+u^c)(u^b+u^c).                   (3.3)
```

After removing a monomial and writing the two independent differences as
`s,t`, this is

```text
(1+u^s)(1+u^t)(1+u^(s+t)),                            (3.4)
```

whose generic support has six, not two, points.  Treating (3.4) by
twofold mixing would silently assume uniformity for a moving block.

## 4. A sharp `1/2` dilation-path lemma

Let `(X_k)` be a stationary fair sign process and define

```text
C_n=X_0X_nX_(2n).                                     (4.1)
```

The literal identity

```text
C_n C_(2n)=X_nX_(4n)                                  (4.2)
```

holds pointwise.  For any signs `A,B`, nonnegativity of
`P(A=-1,B=-1)` gives

```text
E(AB)>=EA+EB-1.                                       (4.3)
```

Hence, if `EC_n,EC_(2n)>=rho`, then

```text
E(X_nX_(4n))>=2rho-1.                                 (4.4)
```

Twofold mixing and fairness send the left side to zero as `|n|` tends to
infinity.  Therefore a dilation-linked family with `rho>1/2` cannot occur.
The conclusion includes signed `n` after reversing all displayed indices.

The threshold cannot be lowered using only the finite limiting constraints
behind (4.2).  Fix a path of edge labels `j=0,...,M-1`.  Choose a fair
phase `K in {0,1}`.  Conditional on `K=k`, choose `X_0` and one fresh fair
base sign for each edge `j congruent k (mod 2)`, impose

```text
X_0Y_jY_(j+1)=1                                       (4.5)
```

on those disjoint vertex pairs, and fill the remaining degrees of freedom
with fair independent signs.  Equivalently, use Haar measure on the linear
subgroup cut out by the parity-`k` equations and average the two subgroup
Haar laws.  Then

```text
E X_0=E Y_j=E(X_0Y_j)=E(Y_jY_l)=0       (j!=l),        (4.6)
E(X_0Y_jY_(j+1))=1/2,                                 (4.7)
E[(X_0Y_jY_(j+1))(X_0Y_(j+1)Y_(j+2))]=0.             (4.8)
```

Every Walsh coefficient is `0`, `1/2`, or `1`, because the law is a convex
combination of Haar subgroup laws; in particular all coefficients are
nonnegative.  Mixing with the full Haar law realizes every threshold
`0<=rho<=1/2`.  This is an abstract finite cluster stress, not a claimed
one-transformation counterexample.  It proves that positivity, proper
pairwise product marginals, every adjacent cancellation (4.2), and
arbitrarily long dilation paths still do not yield a soft contradiction.

## 5. Raw soft-bias stresses and connected scope

For biased iid signs with mean `beta`, any three fixed blocks whose shifted
supports are eventually disjoint have coefficient `beta^W`.  For the fair
primitive Markov chain

```text
X_(t+1)=X_t E_t,       E E_t=theta,                   (5.1)
```

the fixed block character `X_tX_(t+1)=E_t` gives a three-block coefficient
`theta^3` at every sufficiently separated triple.  Both systems mix of all
orders.  These values are products of the block means and hence have zero
connected defect.

The R-566 normal form is narrower: coordinates are fair, supports have
fixed cardinality and diverging internal gaps, and the retained coefficient
is a pure top/connected one.  The examples above do not realize that
conjunction.  Conversely, asserting that no fair mixing process can realize
that conjunction is precisely the homogeneous multiple-mixing statement
delivered by the normal form, not a consequence of the exact Laurent
lemma.

## 6. A finite dilation lift forced by one counterexample

There is a further origin-preserving construction which is stronger than
merely choosing several unrelated filters.  Work at a least failed order
`r` in the R-566 fair sign normal form.  Thus one fixed mixing sign process
has

```text
phi(A)>=0 for every finite A,
phi(P_m)>=rho>0,                                      (6.1)
P_m=sum_(i<r)u^(n_(i,m)),                             (6.2)
```

and all orders below `r` are mixing.

Fix `M` and put `L=lcm(1,...,M)`.  Pass to a subsequence on which

```text
n_(i,m)=Lq_(i,m)+a_i,       0<=a_i<L.                 (6.3)
```

On the product of `M` copies use

```text
S=product_(k=1)^M T^(L/k),                            (6.4)
F_i=sum_(k=1)^M X_(a_i) on coordinate k.              (6.5)
```

At the dilated row `(s q_(i,m))_(i<r)`, `1<=s<=M`,
expand the `r`-fold correlation of the typed tuple `(F_i)`.  A term which
uses two or more product coordinates factors into correlations involving
proper role subsets, and tends to zero by the minimal-order hypothesis and
fairness.  Every constant-coordinate term is a Fourier coefficient and is
nonnegative.  The term on coordinate `k=s` is exactly `phi(P_m)`.  Hence

```text
liminf_m int product_(i<r) S^(s q_(i,m))F_i dmu >=rho
                                                   (1<=s<=M). (6.6)
```

This already gives one fixed mixing product system and one fixed typed
tuple for all finitely many dilations.

It can be homogenized simultaneously.  After extracting all correlations
on the finite-dimensional span of the `F_i`, symmetrize each of the `M`
limiting `r`-linear forms.  Fourier nonnegativity makes every permuted typed
term nonnegative, while the identity term in (6.6) remains positive.  Thus
each symmetric form is nonzero.  The product of their diagonal homogeneous
polynomials is a nonzero real polynomial, so one centered bounded `H`
avoids all `M` zero sets.  Independent threshold rounding gives a fair sign
whose separated correlation is a fixed nonzero scalar multiple of the
correlation of `H`; taking the coordinatewise product of two independent
copies squares every Walsh coefficient.  Consequently, for every fixed
`M`, failure produces another fixed mixing fair sign process and a sequence
`Q_m=sum_i u^(q_(i,m))` such that

```text
phi_new(Q_m(u^s))>=rho_M>0       for every s=1,...,M, (6.7)
```

where `rho_M` is independent of `m`.  The construction uses arbitrary
signed times and no mixing rate.  It does **not** give a lower bound on
`rho_M` uniform in `M`, and the process produced may depend on `M`.

### 6.1 One countable cyclic-root lift for every positive dilation

R-606 removes that last dependence on `M`.  For each `k>=1`, on `X^k` put

```text
R_k(x_0,...,x_(k-1))=(x_1,...,x_(k-1),T x_0).
```

Then `R_k^k=T^(times k)`.  Since `T` mixes through order `r-1`, so does
`R_k`: on each of the finitely many joint residue classes of the role times
modulo `k`, write `t_i=kq_i+b_i`; pairwise separation of the `t_i` implies
pairwise separation of the `q_i`, and order-`j` mixing of `R_k^k` applies to
the fixed observables `R_k^(b_i)f_i`.  Finite-residue subsequences recover
ordinary convergence along the whole row.  The countable product

```text
S=product_(k>=1)R_k
```

therefore mixes through order `r-1`, first for finite-lane cylinder
functions and then, with a tuple-uniform telescoping approximation, for all
bounded measurable functions.

Choose `w_k>0`, `C=sum_k w_k<infinity`, let `Z^(k)` be the original sign in
internal coordinate zero of lane `k`, and define

```text
H=C^(-1)sum_(k>=1)w_k Z^(k).
```

For every signed integer `t=qk+b`, `0<=b<k`, direct iteration gives

```text
Z^(k) o R_k^t = Z o T^q
```

on internal coordinate `b`.  Expand the `r`-fold correlation of `H` at the
times `s n_(i,m)`.  The `l^1` bound makes the expansion absolutely
convergent.  Independence first factors a term over outer lanes and then,
inside a lane, over internal residue classes.  Every resulting factor is an
original Walsh coefficient, hence is nonnegative.  The assignment placing
all roles in lane `k=s` has residue zero and quotient `n_(i,m)`, so it alone
contributes

```text
C^(-r)w_s^r phi(P_m).
```

Thus, simultaneously for every `m` and every fixed `s>=1`,

```text
E product_(i<r) H o S^(s n_(i,m))
 >=C^(-r)w_s^r rho.                                  (6.8)
```

Independent threshold rounding and a two-copy pointwise product give one
fixed fair mixing sign process with global nonnegative Walsh coefficients
and

```text
phi_new(P_m(u^s))
 >=delta_s=C^(-2r)w_s^(2r)rho^2>0                    (6.9)
```

for all retained `m` and every `s>=1`.  If the least-order defect has first
been localized to a zero-entropy factor, the iid threshold can instead be
implemented using a uniform observable in a fixed nonatomic zero-entropy
all-orders-mixing auxiliary.  Finite-valued quantization and
`||g_h-g_h'||_1=|h-h'|` preserve each separated correlation in the limit;
the final two-copy square makes every finite Walsh coefficient exactly
nonnegative.  Cyclic roots, countable products, and factors all retain zero
entropy.  This zero-entropy version gives the same positive limit for each
fixed `s` (with an `s`-dependent discarded prefix).

Necessarily `inf_s delta_s=0` for every positive `l^1` weight sequence.
Consequently (6.9) is an all-dilation soft catalogue, not a uniform or
near-hard catalogue.  R-606 constructs literal stationary all-orders-mixing
fixed-catalogue stresses, so no argument examining only one finite set of
dilations can turn (6.9) into a binomial coefficient at arbitrary `rho`.

## 7. Power-sum rigidity of a finite dilation catalogue

Let

```text
P(u)=sum_(i=1)^r u^(a_i),       a_i distinct,          (7.1)
G=gcd(P(u),P(u^2),...,P(u^r)).                          (7.2)
```

Every irreducible factor of `G` is cyclotomic.  Indeed, if `alpha!=0` is a
common root and `z_i=alpha^(a_i)`, then

```text
sum_i z_i^k=0,             k=1,...,r.                  (7.3)
```

Group equal `z_i` and retain those occurring with odd multiplicity.  If
there were `s>0` retained values, the first `s` equations would have the
invertible matrix

```text
[z_j^k]_(1<=k,j<=s),
det=(product_j z_j) product_(j<l)(z_l+z_j),            (7.4)
```

a contradiction.  Thus every value occurs an even number of times.  In
particular `alpha^(a_i-a_j)=1` for some pair, so the minimal polynomial of
`alpha` divides a binomial `1+u^d`.  It follows that `G` divides
`1+u^D` for some `D` after a sufficiently large Frobenius power.  If `r`
is odd, (7.3) is impossible for any common root and therefore

```text
G=1.                                                   (7.5)
```

For a trinomial there is a bounded explicit certificate already at
dilations `1` and `3`.  With `x=u^a`, `y=u^b`,

```text
P=1+x+y,
Q=y^2+y(1+x)+(1+x)^2,
P(u^3)+QP=x+x^2.                                      (7.6)
```

The multiplier `Q` has weight at most five, independent of `a,b`.
Thus simultaneous **hard** constraints at dilations `1` and `3` create a
remote binomial and contradict mixing.  For soft constraints, however,
(7.6) asks for a joint moment of at most six biased syndrome occurrences.
The nonnegative Fourier law

```text
2^(-6)(1+delta sum_(j=1)^6 d_j),       delta<=1/6,     (7.7)
```

has all six singleton biases `delta` and zero complete product.  Hence the
bounded certificate alone still has no soft lower bound.  The genuinely
new conjunction left by (6.7) is: one fixed mixing fair process, infinitely
many separated `Q_m`, and the whole dilation catalogue biased at every
`m`.  R-602 does not infer hardening from that conjunction.

## 8. Audit checklist

* The Vandermonde argument uses exact polynomial zero, never a Fourier
  coefficient of positive modulus.
* The near-hard estimate records its error constant and never replaces a
  fixed `rho>0` by `1-o(1)`.
* The AP path lemma requires both `n` and `2n` in the biased family and does
  not apply to arbitrary separated tuples.
* The Markov and iid stresses concern raw block bias, not a connected
  higher-order failure.
* The alternating-subgroup model is only an abstract limiting probability
  model; realizability as one off-diagonal limit is not asserted.
* No Cesaro, density-one, or subsequential conclusion is substituted for
  ordinary multiple mixing.

The companion checker verifies the Laurent determinants, the cofactor
monomial bound in small dimensions, (4.2), the complete Walsh table of the
alternating-subgroup stress, the trinomial certificate, and the dilation
gcd conclusion for exhaustive/random small sparse polynomials.
