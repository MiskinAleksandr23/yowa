# R-065: Fock/cumulant linearization and the two-block barrier

## 0. Scope and verdict

This branch asks whether a separated `r`-point correlation of one mixing
automorphism can be made into a two-point coefficient of two fixed `L^2`
observables of one auxiliary mixing probability automorphism.  Gaussian,
Poisson, symmetric-Fock, stochastic-exponential, crossed-product, and
matrix dilations were audited with the auxiliary system allowed to depend
on the entire prescribed tuple sequence.

There is one exact positive construction which is useful for locating the
boundary.  After thinning only to make the normalized tuple shapes
distinct, **every** prescribed `r`-point correlation is the joint cumulant
of `r` fixed first-Poisson-chaos `L^2` variables in one mixing Poisson
suspension.  No coefficient tends to zero.  The construction uses rare
dissipative orbits of mass `p_m` and amplitudes `p_m^(-1/r)`.

It does not solve the problem.  The kernels necessarily fail `L^r`, the
resulting Poisson observables are unbounded, and their products are not
uniformly integrable.  If the kernels have one fixed `L^r` bound, a
uniform truncation lemma makes every separated cumulant tend to zero.  If
one groups the `r` factors into two fixed Hilbert-space blocks, Holder and
Cauchy force coefficient dilution: one of the two blocks has infinite
`L^2` cost.  Bounded Poisson characters lose the rare-orbit signal at the
explicit rate `O(p_m)`.  Thus the construction is an exact higher-cumulant
linearization, but not a two-point linearization.

Gaussian and bosonic Fock functors retain only Hilbert pairings.  Finite
intensity Poissonization has an invariant total count; conditioning or
removing that invariant subspace leaves mixing symmetric powers but does
not repair the moving-product problem.  Crossed products give an exact
closed-word formula, while a two-point coefficient has only two fixed
word clusters.  Finite matrix amplification and properly-infinite channel
packing cannot avoid the same Hilbert/Bessel cost in a probability GNS
space.

The first unresolved assertion for this family would be a genuinely
coherent, non-tagwise construction which makes the moving products one
orbit of a fixed vector while independently proving that orbit mixing.
No such construction is supplied here.  Merely declaring that orbit is a
unitary dilation is equivalent to the desired two-point conclusion.

## 1. Target, normalization, and the two-block requirement

Let `U f=f o T`, let `r>=3`, and let bounded functions `f_i` and integer
tuples `n_i(m)` be given, with every pairwise difference tending to
infinity.  Common translation permits

```text
n_0(m)=0.                                                   (1.1)
```

This is valid for negative times because `T` is invertible.  A normalized
shape is

```text
s_m=(n_1(m),...,n_(r-1)(m)).                               (1.2)
```

Every fixed shape can occur only finitely often under pairwise separation,
so a harmless thinning makes the `s_m` distinct.  A proof along every
subsequence with nonzero limiting defect would prove the original limit.

Write

```text
c_m=int_X product_(i<r) U^(n_i(m))f_i dmu.                 (1.3)
```

A useful two-point dilation must give one mixing probability automorphism
`S`, fixed `F,G in L^2(S)`, and integers `k_m` with `|k_m|->infinity`, such
that

```text
<F,U_S^(k_m)G>=c_m+o(1),                                  (1.4)
```

or a fixed nonzero multiple thereof.  An identity
`w_m c_m=<F,U_S^(k_m)G>` with `w_m->0` is silent without a quantitative
mixing rate.  The two requirements “fixed `L^2` blocks” and “one ordinary
lag” are the points at which all constructions below are audited.

## 2. Gaussian and symmetric-Fock formulas

Let `H` be a real Hilbert space and let `V` be an orthogonal operator with
`<h,V^n g>->0` for all `h,g`.  The Gaussian functor has

```text
L^2(Gauss(H))=direct_sum_(q>=0) H^(symmetric tensor q),
Gamma(V)=direct_sum_(q>=0) V^(symmetric tensor q).          (2.1)
```

On every positive chaos, simple-tensor coefficients are finite sums of
products of coefficients of `V`.  Approximation first by finitely many
chaoses and then by simple tensors proves that `Gamma(V)` is mixing.  This
also proves the corresponding statement for bosonic second quantization.

For first-chaos fields `W(h)`, Wick's formula is

```text
E product_(i=1)^q W(h_i)
 =sum_(pairings pi) product_({a,b} in pi)<h_a,h_b>,         (2.2)
```

with value zero for odd `q`.  It contains no pointwise product
`int product_i h_i`.  For Gaussian coherent vectors

```text
E_G(h)=exp(W(h)-||h||^2/2),
<E_G(h),E_G(g)>=exp(<h,g>),                                (2.3)
```

and hence

```text
Cov(E_G(h),E_G(V^n g))=exp(<h,V^n g>)-1.                  (2.4)
```

Thus stochastic exponentiation is a continuous nonlinear response to the
same two-point Hilbert coefficient; it does not insert the multiplication
map of `L^infinity(X)`.

The missing diagonal is genuinely non-Hilbertian.  Pointwise
multiplication is not bounded from `L^2 tensor_2 L^2` to `L^2`: if
`mu(A)=1/N` and `a=sqrt(N)1_A`, then

```text
||a tensor a||_2=1,             ||a^2||_2=sqrt(N).         (2.5)
```

For an equal-atom partition with `N` atoms, the density of its `r`-fold
partition diagonal in `X^r` has `L^2` norm `N^((r-1)/2)`.  On a non-atomic
space these norms diverge under refinement.  Equivalently, the identity
kernel which would contract independent Fock legs to one base point is not
Hilbert--Schmidt.  A nontrivial mixing probability automorphism is
non-atomic, since a positive atom would have an equal-mass finite orbit and
give a nontrivial periodic factor.

Countably many Gaussian/Fock tag channels do not change this.  If
`h=sum_m h_m tensor e_m` and `g=sum_m g_m tensor e_m` in an orthogonal tag
sum, their available scalar tag overlap is bounded by a matrix coefficient
of the bilateral shift on `l^2`; it tends to zero when the selected tag
escapes.  Applying (2.3) changes a vanishing overlap `a_m` into
`exp(a_m)-1`, which still vanishes.

## 3. Poisson formulas and the finite-intensity count

Let `(Y,nu,R)` be standard sigma-finite and let `N` be its Poisson random
measure.  For sufficiently integrable `h`, denote by

```text
I_1(h)=int h(dN-dnu)                                     (3.1)
```

the compensated first-chaos integral.  If every displayed product is
integrable, then for `q>=2`

```text
kappa(I_1(h_1),...,I_1(h_q))=int_Y product_i h_i dnu.    (3.2)
```

The first product formula already exhibits the diagonal contraction:

```text
I_1(h)I_1(g)
 =I_2(sym(h tensor g))+I_1(hg)+int hg dnu.              (3.3)
```

Thus Poisson cumulants, unlike Gaussian Wick moments, remember pointwise
multiplication.  But the contraction `(h,g)|->hg` in (3.3) is the same
unbounded multiplication map as (2.5).

For `h in L^1 intersect L^2`, define the **signed Poisson exponential**
(complex if `h` is complex) by

```text
E_P(h)=exp(-int h dnu) product_(y in N)(1+h(y)).          (3.4)
```

No positivity assumption `1+h>=0` is imposed.  Since
`E sum_(y in N)|h(y)|=int|h|dnu<infinity`, the product converges absolutely
almost surely (with the evident value zero if one factor vanishes).  For a
joint product below we additionally assume every mixed product of at least
two of the kernels is in `L^1`; these conditions hold in Proposition 4.1.
Thus (3.4) is an honest signed/complex `L^2` random variable, not a change
of probability density.

It satisfies

```text
E E_P(h)=1,
E[E_P(h)E_P(g)]=exp(int hg dnu),
||E_P(h)||_2^2=exp(||h||_2^2)                 (real h).  (3.5)
```

More generally,

```text
E product_(i in A) E_P(h_i)
 =exp int[product_(i in A)(1+h_i)-1-sum_(i in A)h_i]dnu.
                                                               (3.6)
```

Mobius inversion of the exponential exponents in (3.6) gives exactly

```text
sum_(A subset [q])(-1)^(q-|A|)
log E product_(i in A)E_P(h_i)
     =int product_(i=1)^q h_i dnu.                     (3.7)
```

Here `log` denotes the canonical exponent displayed on the right side of
(3.6), so no branch of a complex logarithm is being chosen.

If `nu=lambda mu` on the original probability base, the total point count

```text
N(Y)~Poisson(lambda)                                    (3.8)
```

is invariant under the lifted `T`; the full Poisson system is not
ergodic.  Conditioning on `N(Y)=q` gives the symmetric factor of `T^q`,
which is mixing when `T` is mixing.  Equivalently, the orthogonal complement
of `L^2(sigma(N(Y)))` is a countable direct sum of centered symmetric-power
representations and is mixing.  Gaussianizing that mixing subrepresentation
removes the invariant count, but it does not improve (3.3): the moving
vector `I_1(product_i U^(n_i(m))f_i)` is still not one power of a fixed
vector.  The case `N=1` is simply the original system again.

## 4. Exact rare-orbit cumulant coding in one mixing extension

This section gives the strongest positive lemma of the branch.

**Proposition 4.1 (exact sequence-dependent Poisson cumulant dilation).**
Let `r>=3`, let `T` be any invertible probability-preserving
automorphism, and let bounded `f_0,...,f_(r-1)` and distinct normalized
shapes (1.2) be given.  There are

1. one standard infinite-measure zero-type automorphism `R`;
2. one standard mixing probability Poisson suspension `S=R_*`; and
3. fixed `Z_i in L^2(S)`, `0<=i<r`,

such that for every `m`, including arbitrary negative entries of the
tuple,

```text
kappa(Z_0 o S^(n_0(m)),...,Z_(r-1) o S^(n_(r-1)(m)))
 =c_m.                                                   (4.1)
```

**Construction and proof.**  Choose positive numbers

```text
p_q=2^(-q r/(r-2)).                                     (4.2)
```

Put

```text
Y=disjoint_union_(q>=1) ({q} x X x Z),
nu on component q =p_q mu x counting,
R(q,x,k)=(q,Tx,k+1).                                    (4.3)
```

The map is invertible and measure preserving.  Functions supported on
finitely many `q`-components and finitely many integer layers are dense in
`L^2(Y)`; their correlations under `R^n` are exactly zero for sufficiently
large `|n|`.  Hence its Koopman operator `W` satisfies

```text
<a,W^n b>->0,                 a,b in L^2(Y).             (4.4)
```

The symmetric-chaos decomposition then proves that the Poisson suspension
`S=R_*` is a mixing probability automorphism.

Define fixed kernels on all components simultaneously by

```text
h_i(q,x,k)=p_q^(-1/r) f_i(x) 1_(k=n_i(q)),
Z_i=I_1(h_i).                                             (4.5)
```

They lie in `L^1 intersect L^2`, since

```text
||h_i||_2^2=||f_i||_2^2 sum_q p_q^(1-2/r)<infinity,
||h_i||_1 <=||f_i||_1 sum_q p_q^(1-1/r)<infinity.        (4.6)
```

For the Koopman convention `Wh=h o R`, one has for every integer `t`

```text
(W^t h_i)(q,x,k)
 =p_q^(-1/r)f_i(T^t x)1_(k+t=n_i(q)).                   (4.7)
```

At the time tuple indexed by `m`, all `r` layer indicators in (4.7) have a
common point precisely when

```text
n_i(q)-n_i(m) is independent of i.                      (4.8)
```

Normalization `n_0(q)=n_0(m)=0` and distinctness of the shapes force
`q=m` and the common layer to be `k=0`.  Consequently

```text
int_Y product_(i<r) W^(n_i(m))h_i dnu
 =p_m p_m^(-1)c_m=c_m.                                  (4.9)
```

Every proper subproduct is integrable: a subproduct of size `s<r` is
bounded in absolute integral by a constant times
`sum_q p_q^(1-s/r)<infinity`.  Formula (3.2) applies and gives (4.1).
The use of the bilateral layer `Z` makes (4.7)--(4.9) valid without any
sign restriction on the original times.  QED.

The construction may be combined with a least-failed-order assumption and
centered witnesses.  For a proper subset `A`, its interaction in (3.6) is
a bounded weight times the corresponding proper base correlation; hence it
tends to zero by lower-order mixing.  If `c_m->c`, formula (3.6) therefore
gives

```text
E product_(i<r) [E_P(h_i) o S^(n_i(m))] ->exp(c),        (4.10)
```

whenever the coherent variables are used in a version for which (3.4) is
defined.  Each individual coherent variable is in `L^2` by (3.5).  This
does not contradict mixing of all orders for bounded observables: the
variables in (4.10) are unbounded and their products are not uniformly
integrable.

## 5. The exact integrability boundary

The rare-orbit normalization in Proposition 4.1 is forced outside `L^r`:
for every nonzero `f_i`,

```text
||h_i||_r^r=||f_i||_r^r sum_q p_q p_q^(-1)=infinity.    (5.1)
```

For bounded sign witnesses this boundary is sharp at the Lorentz endpoint.
Since the value `p_q^(-1/r)` occurs on a set of measure `p_q` and the
`p_q` decrease geometrically,

```text
sup_(lambda>0) lambda^r
  nu(|h_i|>lambda)<infinity.                             (5.1a)
```

Thus the kernels lie in weak `L^r=L^(r,infinity)` but not in `L^r`.
Weak `L^r` supplies no uniform integrability and does not suffice for the
truncation argument below.  This is not an artefact of choosing equal
amplitudes.

**Lemma 5.1 (Holder cost of persistent disjoint tags).**  Let disjoint
tags have masses `p_m`, and on tag `m` let factor `i` have scalar amplitude
`a_(i,m)`.  If every factor has finite `L^r` cost,

```text
sum_m p_m |a_(i,m)|^r<infinity          for every i,    (5.2)
```

then the absolute full-tag signals are summable:

```text
sum_m p_m product_(i<r)|a_(i,m)|
 <=product_(i<r)(sum_m p_m|a_(i,m)|^r)^(1/r)<infinity. (5.3)
```

In particular, they cannot stay bounded below along infinitely many tags.

This is just Holder on the discrete measure with atom masses `p_m`.

There is also a non-tagwise formulation.

**Lemma 5.2 (uniform `L^r` truncation).**  Let `R` be zero type on a
sigma-finite space and let fixed `h_0,...,h_(r-1)` lie in
`L^2 intersect L^r`.  If the integer times `t_i(m)` are pairwise separated,
then

```text
int product_(i<r) W^(t_i(m))h_i dnu ->0.               (5.4)
```

The same conclusion holds with exponents `q_i` satisfying
`sum_i 1/q_i=1` if `h_i in L^(q_i)` and the bounded finite-support
approximants used below lie in `L^2`.

**Proof.**  Approximate each `h_i` in both `L^2` and `L^r` by a bounded
finite-measure-support simple function `g_i`.  Holder and telescoping give,
uniformly in all the moving times,

```text
|int product_i W^(t_i)h_i-int product_i W^(t_i)g_i|
 <=sum_j ||h_j-g_j||_r
       product_(i<j)||h_i||_r product_(i>j)||g_i||_r.  (5.5)
```

For the bounded approximants, choose any pair, say `0,1`.  Then

```text
|int product_i W^(t_i)g_i|
 <=product_(i>=2)||g_i||_infinity
   <|g_0|,W^(t_1-t_0)|g_1|> ->0                       (5.6)
```

by zero type.  First choose the approximants in (5.5), then take the
limit in (5.6).  QED.

Proof (5.5) is also the needed uniform-integrability ledger: the moving
products are uniformly approximable in `L^1` by uniformly bounded moving
products.  More generally, any fixed Orlicz hypotheses which imply this
uniform multilinear truncation yield the same conclusion.  The spike
kernels fail exactly this ledger.

For a concrete Orlicz corollary, let `Phi` be a Young function such that
`Phi(t)/t^r->infinity` as `t->infinity`.  If every `h_i` lies in `L^2` and

```text
int Phi(|h_i|)dnu<infinity,                              (5.6a)
```

then `h_i in L^r`: on `|h_i|<=1` use `|h_i|^r<=|h_i|^2`, and on the
complement use eventual domination by `Phi`.  Lemma 5.2 applies.  More
generally, complementary Orlicz spaces for which generalized Holder makes
the product map continuous admit the same proof, replacing (5.5) by the
Orlicz--Holder inequality.  Proposition 4.1 evades all such hypotheses at
the non-uniform weak-`L^r` endpoint.

For homogeneous sign witnesses the obstruction to a two-block split can
be seen directly.  If a tag of mass `p_m` carries `s` of the `r` factors
on one side, the natural block amplitude is `p_m^(-s/r)` and its squared
`L^2` cost is

```text
p_m^(1-2s/r).                                           (5.7)
```

For a partition `s+(r-s)=r`, both exponents in (5.7) cannot be positive;
if `r` is even and `s=r/2`, each tag already has constant Hilbert cost.
Therefore storing infinitely many tuple tags in two fixed blocks makes at
least one block leave `L^2`.  In arbitrary asymmetric amplitudes this is
the two-sequence Cauchy inequality: if an unweighted tag needs
`p_m a_m b_m=1`, then

```text
sum_m 1=sum_m (sqrt(p_m)a_m)(sqrt(p_m)b_m)
 <=(sum_m p_m|a_m|^2)^(1/2)(sum_m p_m|b_m|^2)^(1/2),   (5.8)
```

which is impossible for two fixed `L^2` blocks.

## 6. Why bounded Poisson transforms lose the spike

Let `E` be a Poisson region of intensity `p`.  Any bounded functional whose
dependence on another block is carried only by the common restriction
`N|E` can be coupled to its independent-block version with failure
probability at most

```text
P(N(E)>=1)=1-exp(-p)<=p.                                (6.1)
```

Hence its bounded mixed-moment defect is at most a constant (depending only
on the number and sup norms of the observables) times `p`.  This elementary
coupling already rules out compensating a rare tag by an unbounded kernel
and then applying a fixed bounded truncation.

For unit-modulus Poisson characters the same estimate is algebraically
exact.  Put

```text
chi_g(N)=exp(i int g dN).
```

For a finite family,

```text
log E product_(i in A)chi_(g_i)
 =int (exp(i sum_(i in A)g_i)-1)dnu.                    (6.2)
```

Full Mobius interaction gives

```text
sum_(A subset [r])(-1)^(r-|A|)
 log E product_(i in A)chi_(g_i)
 =int product_(i<r)(exp(i g_i)-1)dnu.                  (6.3)
```

On a rare common region of mass `p_m`, its absolute contribution is at
most

```text
2^r p_m.                                                (6.4)
```

No choice of large phases changes (6.4).  In contrast, the unbounded
coherent variables (3.4) replace the bounded factors in (6.3) by `h_i` and
can make `p_m product_i|h_i|` constant.  Equations (5.1)--(5.8) show the
exact price.

Zero type also rules out a non-disjoint bounded reuse scheme at the kernel
level.  For fixed bounded `L^2` kernels, the estimate (5.6) applies without
any disjoint-tag assumption.  Poisson exponential cylinders generated by
such kernels consequently have factorizing joint moments along every
pairwise-separated tuple.  Bounded cylinder approximation then shows that
the particular dissipative Poisson suspension in Proposition 4.1 is in
fact mixing of all finite orders for bounded observables, even though
(4.1) and (4.10) persist for non-uniformly-integrable `L^2` variables.

## 7. Moving levels cannot be turned into one fixed lag

Poisson multiplication does give the exact identity

```text
kappa(I_1(f_0),I_1(U^(n_1)f_1),...,I_1(U^(n_d)f_d))
 =<I_1(f_0), I_1(product_(i=1)^d U^(n_i)f_i)>.          (7.1)
```

The second entry in (7.1) is a moving vector.  A power of the Poisson
automorphism sends `I_1(g)` to `I_1(W^k g)` and therefore preserves the
distribution and all internal relative offsets of a fixed `g`; it does not
send one fixed kernel through arbitrary products indexed by
`Z^(r-1)`.

The sequence-dependent clock (4.3) can store all these moving kernels on
separate layers.  If a first-chaos vector `F` uses layer components `F_j`
and `G` uses `G_j`, then

```text
|<F,W^nG>|
 <=sum_j ||F_j||_2 ||G_(j+n)||_2 ->0.                  (7.2)
```

The last assertion is the `l^2` shift-coefficient lemma.  Thus decoding one
tuple per remote layer gives a vanishing multiplier.  Replicating the tag
many times does not help (7.2); the aggregate component norms still lie in
`l^2`.  The `r`-way spike evades (7.2) only before grouping into two
Hilbert blocks, exactly as quantified in (5.7)--(5.8).

The possible even-order observation that two moving half-products may have
uniform `L^2` norm is not a fixed-observable construction.  Their internal
time shapes still depend on `m`.  Taking their Hilbert ultraproduct produces
one coefficient at a hyperinteger/moving level, not a sequence of standard
powers of one standard mixing system.  Storing all half-products in a
standard countable product reintroduces (5.8).  Proving a stationary
standardization with fixed vectors would be the missing theorem-strength
step.

## 8. Crossed products and matrix/noncommutative dilations

Let `A=L^infinity(X)` and `M=A crossed_product_T Z`, with trace `tau` and
implementing unitary `u` satisfying `u a u^*=theta(a)`,
`theta(a)=a o T`.  With gaps

```text
d_i=n_i-n_(i-1)  (1<=i<r),       d_r=-n_(r-1),          (8.1)
```

one has the exact closed-word identity

```text
int product_(i<r) theta^(n_i)(f_i)dmu
 =tau(f_0 u^(d_1)f_1 u^(d_2)...f_(r-1)u^(d_r)).         (8.2)
```

Negative gaps cause no problem because `u` is unitary.  Formula (8.2) is a
faithful noncommutative encoding, but not a two-point linearization.  A
fixed two-point coefficient under `Ad(u)` has the form

```text
<A,Ad(u)^k B>_2=tau(A^*u^kBu^(-k)),                     (8.3)
```

which has two fixed internal word clusters separated by the single moving
gap `k`.  For `r>2`, arbitrary pairwise-separated configurations cannot be
partitioned into two clusters whose internal gaps are all fixed.  Finite
matrix amplification adds only finitely many fixed clusters.

Infinite matrix channels encounter a finite-state capacity obstruction.
In every finite von Neumann algebra `(N,tau)`, orthogonal channel
decompositions `F=sum_m F_m`, `G=sum_m G_m` satisfy

```text
sum_m |tau(F_m^*G_m)|
 <=(sum_m||F_m||_2^2)^(1/2)(sum_m||G_m||_2^2)^(1/2).   (8.4)
```

Thus infinitely many unweighted channel coefficients cannot be stored in
two fixed `L^2` vectors.  A Cuntz-style attempt to use isometries with a
common initial projection and orthogonal ranges is impossible in finite
trace: if `v_m^*v_m=1`, then `tau(v_mv_m^*)=1`, so two orthogonal ranges
already exceed `tau(1)=1`.  Classical probability algebras are commutative
finite algebras, so a properly-infinite matrix trick cannot be imported.

Passing through a nontracial or free Fock algebra does not remove the
Hilbert obstruction.  A state-preserving automorphism acts unitarily on its
GNS space, and fixed GNS vectors still obey Bessel/Cauchy.  If such a
construction actually produced a mixing unitary and (1.4), its real
orthogonal representation could itself be Gaussian-realized as a classical
mixing system; the missing content is precisely the construction of that
mixing coefficient, not commutativity.  Free creation operators linearize
words indexed by a free semigroup, whereas powers of one automorphism form
one cyclic group; identifying arbitrary closed words (8.2) with powers
requires the same nonstationary clock and hence (7.2)/(8.4).

## 9. Adversarial tests and surviving frontier

1. **Finite intensity.**  The invariant total count is genuine.  Passing
   to a fixed-count component or to its centered mixing representation is
   legitimate, but it gives symmetric products and the moving vector
   (7.1), not fixed `F,G`.
2. **Infinite intensity.**  The dissipative construction (4.3) is a genuine
   mixing probability Poisson suspension and handles both positive and
   negative times.  It proves that “all cumulants vanish for fixed `L^2`
   first-chaos variables” is false.
3. **Integrability.**  Proposition 4.1 has exact fixed `L^2` kernels, but
   they are outside `L^r`.  Lemmas 5.1--5.2 prove that this failure is
   necessary for the rare-orbit mechanism.
4. **Bounded observables.**  The coupling bound (6.1) and character identity
   (6.3) show explicitly that every rare-orbit signal decays after a bounded
   transform.  No set-level failure is produced.
5. **Two blocks.**  Equations (5.7), (5.8), (7.2), and (8.4) are four forms
   of the same Hilbert capacity constraint.  The higher cumulant can spread
   its cost over `r>=3` legs; a two-point coefficient cannot.
6. **Diagonal singularity.**  Gaussian/symmetric powers use product measure
   and lose the same-particle diagonal.  Poisson cumulants recover it via
   contractions, but the recovery is unbounded and ceases to be a fixed
   two-block operation.
7. **Non-disjoint reuse.**  For the natural zero-type Poisson clocks,
   Lemma 5.2 applies without a tag decomposition, so bounded-kernel reuse
   cannot help.  A nonzero bounded two-point encoding would have to alter
   the clock mechanism, while still proving the resulting probability
   automorphism mixing from twofold mixing of `T` alone.

The exact unresolved step is therefore not “show that the cumulant equals
the original correlation”: Proposition 4.1 already does that.  It is to
convert the `r`-leg rare-spike budget into two fixed `L^2` legs without a
vanishing multiplier and without moving levels, or to find an entirely
different coherent stationary reuse mechanism.  For all orthogonal-tag,
finite/symmetric-Fock, coherent-exponential, and finite-matrix versions,
the lemmas above rule out that conversion.
