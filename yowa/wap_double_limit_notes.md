# R-046: higher correlations, WAP, and the diagonal/iterated gap

## 0. Verdict

Put `G=Z^(r-1)` and, with `t_0(n)=0` and `t_i(n)=n_i`, write

```text
C(n)=integral product_(a=0)^(r-1) U^(t_a(n)) f_a dmu.       (1)
```

There are three different assertions which must not be conflated.

1. For an arbitrary probability automorphism and bounded `f_a`, `C` is a
   coefficient on a projective tensor product and is Fourier--Stieltjes/WAP
   in each of the `r` root directions separately.  Joint WAP can fail, and
   can fail as badly as tameness.
2. If `r` is a least possibly failed mixing order, i.e. `T` is mixing of
   every order `<r`, then the full function `C` on `G` **is WAP**.  For
   `r=3`, ordinary twofold mixing is exactly the needed hypothesis.  The
   proof below keeps all pairwise differences, arbitrary signs, and all
   orders of limits.
3. WAP plus the exact two-step annihilation of directional remainders still
   does not control a bad diagonal.  A compact metrizable WAP marker system
   has a nonconstant continuous remainder `p` with `p^2=c`, and its scalar
   matrix is exactly `delta_(ij)`: both iterated limits are zero while every
   diagonal entry is one.  Positivity, affinity, metrizability, and
   commutativity do not change this.

Global Fourier--Stieltjes (equivalently, unitary Hilbert coefficient)
membership would be substantially stronger.  Together with the translated
two-step identity it would eliminate every directional bad sequence by a
spectral-measure argument.  Thus proving that membership from ordinary
mixing is not a harmless functional-analytic reduction; it already has the
strength needed to solve the diagonal problem.  Multiplication on the
diagonal is precisely where the naive Hilbert proof breaks.

## 1. Root lattice and exact unconditional representation

The `r` root directions in normalized coordinates are

```text
rho_0=-(1,...,1),             rho_i=e_i,  1<=i<=r-1.       (2)
```

They correspond to moving one of the `r` absolute times and then rebasing
the zeroth time to zero.  In particular,

```text
C(n+h rho_i)
 = integral f_0 product_(a!=i) U^(n_a)f_a U^(n_i+h)f_i dmu,

C(n+h rho_0)
 = integral U^h f_0 product_(a=1)^(r-1) U^(n_a)f_a dmu.    (3)
```

Here and below an omitted `n_0` is zero.

There is an exact joint Banach representation.  Let

```text
E = L^r(mu) tensor_pi ... tensor_pi L^r(mu)                (4)
```

be the `r`-fold projective tensor product, let

```text
pi(n)=I tensor U^(n_1) tensor ... tensor U^(n_(r-1)),
xi=f_0 tensor ... tensor f_(r-1),
Lambda(v_0 tensor ... tensor v_(r-1))=integral product_a v_a dmu.
```

Holder gives `||Lambda||<=1`, and

```text
C(n)=Lambda(pi(n)xi).                                      (5)
```

All factor spaces in (4) are reflexive for `r>1`, and the multilinear form
before linearization is separately weakly continuous.  The projective
tensor product itself need not be reflexive; already
`L^2 tensor_pi L^2` contains the trace-class rather than the Hilbert tensor
geometry.  Thus (5) is not a reflexive or Hilbert coefficient theorem.

### 1.1 Strong separate Fourier--Stieltjes/WAP statement

Fix a root `rho_a`.  There is a bounded linear map

```text
A_a:L^2(mu) -> l^infinity(G)                               (6)
```

obtained by putting its argument in the `a`th slot of (3), such that

```text
tau_(h rho_a) C=A_a(U^(epsilon_a h)f_a),
||A_a|| <= product_(b!=a)||f_b||_infinity,                 (7)
```

where `epsilon_0=1` and the other signs depend only on the translation
convention.  A bounded linear map is weak-to-weak continuous, so the root
orbit in (7) is relatively weakly compact in the **ambient**
`l^infinity(G)`, not merely after freezing the other coordinates.

Equivalently, for arbitrary sequences `h_i in Z` and `x_j in G`,

```text
lim_i lim_j C(x_j+h_i rho_a)
 =lim_j lim_i C(x_j+h_i rho_a)                             (8)
```

whenever both limits exist.  Every affine root slice

```text
h |-> C(x+h rho_a)                                        (9)
```

is a matrix coefficient of `U` and hence lies in `B(Z)`, with the uniform
bound

```text
||C(x+ . rho_a)||_(B(Z))
 <= ||f_a||_2 product_(b!=a)||f_b||_infinity.              (10)
```

This is the precise unconditional meaning of separately
Fourier--Stieltjes/separately WAP.

If `T` is twofold mixing, (7) gives the stronger ambient weak limit

```text
tau_(h rho_a)C  ->  C^(a) weakly in l^infinity(G)
as |h|->infinity,                                         (11)
```

where `C^(a)` is obtained by replacing `f_a` by its mean.  There is no
uniform-norm convergence in (11), because the transverse configuration is
allowed to move.

For `r=2`, (1) itself is a unitary coefficient and belongs to `B(Z)`.  For
`r>=3`, (5), (8), and (10) are all that boundedness alone gives in the
standard classes listed above.

### 1.2 The forbidden diagonal-functional shortcut

On a nonatomic space take an orthonormal Rademacher sequence `q_k`.  Then
`q_k ->0` weakly in `L^2`, but

```text
integral q_k q_k dmu=1.                                  (12)
```

Consequently `(v,w)|->integral f_0vw` is not jointly weakly continuous,
and, for `f_0=1`, it corresponds to the identity rather than a
Hilbert--Schmidt operator.  It is not a continuous functional on the
Hilbert tensor product.  Adding constant factors gives the same obstruction
at every `r>3`.  This is exactly why the separate Hilbert models in (6)
cannot be combined into a joint unitary representation of `G`.

## 2. Full WAP at a least failed order

Assume from now on that `T` is mixing of every order `<r`.  No order-`r`
mixing is assumed.  We prove that every function (1) is WAP on `G`.

For a sequence `g_k in G`, pass to a subsequence so that every one of the
finitely many root differences

```text
t_a(g_k)-t_b(g_k),       0<=a<b<=r-1,                    (13)
```

is either eventually a fixed integer or tends to infinity in absolute
value.  This works without ordering the times: first pass to a sign
subsequence for every unbounded difference.  Let `P_g` be the partition of
`{0,...,r-1}` whose blocks consist of indices with an eventually fixed
difference.  Thus `P_g` is discrete exactly when `g_k` is fully directional,
and it has one block exactly when `g_k` is eventually fixed.

We need one joining lemma.

**Lemma 2.1 (a pure joining is killed by every escaping configuration).**
Let `lambda` be a diagonally `T`-invariant `r`-fold joining all of whose
proper marginals are product.  Suppose `g_k` is not eventually fixed and
has been thinned as above.  Then

```text
R_(g_k)lambda -> mu^r.                                   (14)
```

**Proof.** Let `A` be the block of `P_g` containing coordinate zero and
`B=A^c`, which is nonempty.  After a common translation, all offsets inside
`A` are fixed and `|t_b(g_k)|->infinity` for every `b in B`.  The `A` and
`B` marginals of `lambda` are `mu^A` and `mu^B`.  Conditional expectation
therefore defines a contraction

```text
V_lambda:L^2(mu^B)->L^2(mu^A).                           (15)
```

Under the product measure on `X^B`,

```text
tensor_(b in B) U^(t_b(g_k))f_b
 -> tensor_(b in B) integral f_b dmu                    (16)
```

weakly: test first on elementary tensors and use twofold mixing in every
factor.  Pair (16), after applying (15), with the fixed product in the `A`
coordinates.  Since both proper marginals are product and `V_lambda 1=1`,
the limit is the product of all means.  Rectangle density proves (14).
QED.

**Theorem 2.2.** Under mixing of every order `<r`, `C in WAP(G)`.

**Proof.** By Grothendieck's criterion it suffices to consider sequences
`g_i,h_j in G` for which both iterated limits of

```text
C(g_i+h_j)                                               (17)
```

exist.  Passing to subsequences preserves those limits, so form `P_g` and
`P_h` as above.

If both partitions are discrete, take a joining cluster

```text
R_(h_j)Delta -> lambda.                                  (18)
```

Every proper marginal of `lambda` is product, by the lower-order mixing
hypothesis and full pairwise separation.  For fixed `i`, the inner limit in
(17) is evaluation on `R_(g_i)lambda`; Lemma 2.1 makes the outer limit the
product value.  Reversing `g` and `h` gives the same answer.  This is exactly
the two-step directional annihilation identity, now at arbitrary `r`.

Suppose next that `P_h` is neither discrete nor the one-block partition.
It has `k<r` separated blocks.  For fixed `i`, order-`k` mixing groups the
inner limit into the product of the within-block correlations.  Every block
has size `<r`, so lower-order mixing then factors each of those correlations
along `P_g` as `i->infinity`.  The result is the product of the fixed
correlations indexed by the nonempty intersections

```text
B_g intersect B_h,      B_g in P_g, B_h in P_h.          (19)
```

The fixed offsets in (19) are the sums of the `g` and `h` offsets.  Reversing
the order gives the same meet partition and the same summed offsets.

If `P_g` is discrete while `P_h` is nondiscrete, the preceding computation
gives the product value in the order with `h` inside.  In the reverse order,
a cluster of the directional `g` sequence has all proper marginals product,
and the escaping `h` sequence is killed by Lemma 2.1.  Finally, a one-block
partition means that the corresponding sequence is eventually fixed, in
which case the two orders are tautologically equal.  These cases exhaust
all possibilities and prove the double-limit equality.  QED.

For fixed observables one may always restrict to the separable invariant
sigma-algebra generated by their countably many translates.  Hence the
joining cluster in (18) is sequential/metric; no hidden standardness
assumption is used.

Important specializations are:

- for `r=3`, ordinary twofold mixing already implies
  `C in WAP(Z^2)`;
- at a least failed arbitrary order, the induction hypotheses give exactly
  the assumptions of Theorem 2.2;
- with only twofold mixing and arbitrary `r`, but without mixing of orders
  `3,...,r-1`, only Section 1 is available.  A nondirectional sequence may
  have between three and `r-1` separated blocks, and its factorization is
  not supplied by twofold mixing.

Since WAP functions are reflexive-Banach representable, they are also
Asplund/HNS and tame in the usual compact-dynamical hierarchy.  The theorem
does **not** put `C` in the Fourier--Stieltjes algebra or make it a unitary
Hilbert coefficient.

## 3. Joint WAP is false without the mixing hypothesis

This section gives an actual probability system and actual bounded
observables, rather than an abstract array.

Let `X=T^2` with Haar measure, let `alpha` be irrational, and take the skew
shift

```text
T(x,y)=(x+alpha,y+x) mod 1.                              (20)
```

It is an ergodic invertible probability automorphism (and is not mixing).
With `e(t)=exp(2 pi i t)`, put

```text
f_0=e(y),              f_1=e(y),              f_2=e(-2y).
```

Since

```text
T^n(x,y)=(x+n alpha, y+n x+alpha n(n-1)/2),             (21)
```

direct integration gives

```text
C(n,m)=1_(n=2m) e(alpha m^2).                            (22)
```

Here is a literal Grothendieck matrix.  Weyl equidistribution of

```text
n |-> (alpha n,alpha n^2) mod 1                          (23)
```

and the same equidistribution on the odd residue class allow increasing
positive sequences `a_i,b_j`, with every `b_j` odd, such that

```text
alpha a_i -> 1/4,       alpha a_i^2 ->0,
alpha b_j -> 0,         alpha b_j^2 ->0                  (mod 1).           (24)
```

Put `g_i=(2a_i,a_i)` and `h_j=(2b_j,b_j)`.  Then

```text
C(g_i+h_j)=e(alpha(a_i+b_j)^2).                          (25)
```

For fixed `i` and then `i->infinity`, (24) gives

```text
lim_i lim_j C(g_i+h_j)=1.                                (26)
```

For fixed odd `b_j`, the cross term tends to
`e(2 b_j/4)=e(b_j/2)=-1`, and hence

```text
lim_j lim_i C(g_i+h_j)=-1.                               (27)
```

Thus `C` is not WAP and therefore is neither Fourier--Stieltjes nor a
unitary Hilbert coefficient.

It is in fact not tame.  On the supporting line put
`q(n)=e(alpha n^2)`.  Its translates satisfy

```text
q(n+k)=q(n)e(2 alpha k n)e(alpha k^2).                   (28)
```

For the Hadamard set `k_l=2^l`, density of `2 alpha Z` in the circle gives

```text
sup_n |sum_l c_l q(n+k_l)|
 =sup_(z in T)|sum_l c_l e(alpha k_l^2) z^(k_l)|
 >=c sum_l |c_l|,                                       (29)
```

by the standard Sidon inequality for a Hadamard set.  Hence the translation
orbit contains an `l^1` sequence, which is the obstruction to tameness (and
a fortiori to Asplund representability).

For arbitrary `r>=3`, take `f_3=...=f_(r-1)=1` and restrict to the line

```text
v(k)=(2k,k,3k,4k,...,(r-1)k) in Z^(r-1).                (30)
```

All `r` absolute slopes, including zero, are distinct.  Thus `v(a_i)` and
`v(b_j)` are fully pairwise separated, (26)--(29) are unchanged, and the
counterexample retains every separation quantifier.  It does not contradict
Theorem 2.2 because (20) is not mixing.

## 4. What the Arens products do, and what the diagonal is not

Let `A=l^1(G)`, so `C in A^*`.  For weak-star limits `p,q in A^**` of point
masses, the two Arens evaluations are the two Fubini orders

```text
<p square q,C>   =lim_i lim_j C(g_i+h_j),
<p diamond q,C>  =lim_j lim_i C(g_i+h_j).                (31)
```

Membership in WAP is equivalent to equality of the two extensions for all
`p,q`.  Theorem 2.2 therefore proves genuine Arens regularity for this one
functional, not joint continuity of multiplication in an Ellis compactum.

For a bad sequence `s_k=a_k+b_k`, its diagonal limit is the pushforward of
one ultrafilter under the **coupled** map

```text
k |-> a_k+b_k.                                           (32)
```

It is not either product/Fubini ultrafilter in (31).  Weak convergence of
the translated functions and weak-star convergence of the evaluations do
not control their moving pairing.  The elementary matrix

```text
M_(ij)=delta_(ij)                                        (33)
```

already has both iterated limits zero and diagonal identically one.  It is
the Gram matrix of an orthonormal Hilbert sequence, so even the words
"weakly compact" or "Hilbert matrix" do not repair this quantifier.

Two-step annihilation says that the relevant independent Arens products of
directional remainders equal the product point `c`.  WAP adds that the two
orders agree.  It does not say that the coupled diagonal (32) equals that
product.  Algebraically, a commutative compact semitopological semigroup may
have a nonzero element `p` with `p^2=c`.

## 5. A WAP, metric, positive-affine root-direction test

The following model realizes (33) while also imposing the full two-step-null
law on all escaping remainders.

Let `d=r-1`, let

```text
v=(1,2,...,d),       M_k=2^(2^k),       S={M_k v:k>=1},
x=1_S in {0,1}^G.                                        (34)
```

Let `R_g` be the `G`-shift and

```text
K=closure{R_g x:g in G}.                                 (35)
```

The increasing gaps in (34) give exactly three layers:

```text
K={R_gx:g in G} union {R_g e_0:g in G} union {0}.         (36)
```

Every nonzero difference has only finitely many representations as a
difference of two points of `S`.  This implies directly from Grothendieck's
criterion that

```text
F(g)=1_S(g)                                              (37)
```

is WAP: unequal binary iterated limits would give two distinct translates
of `S` with an infinite intersection.  The coordinate functions generated
by (37) separate (36), so `K` is a compact metrizable WAP system.

Along `s_k=M_kv`, the shifts converge pointwise on all of `K` to the
continuous map

```text
p(R_gx)=R_g e_0,        p(R_g e_0)=0,        p(0)=0.      (38)
```

Thus `p` is nonconstant and `p^2=c_0`.  More strongly, every cluster map of
an escaping sequence sends the orbit layer into the singleton/zero layers
and sends the singleton layer to zero.  The composition of **any two** such
remainders is `c_0`; fully directional sequences are a subclass of escaping
sequences.

Since `M_k` is even, put

```text
a_k=b_k=(M_k/2)v.                                        (39)
```

Both sequences are fully pairwise separated.  Binary uniqueness of powers
of two gives

```text
F(a_i+b_j)=delta_(ij),                                   (40)
```

so the iterated limits are zero and the bad diagonal is one.

Passing from `K` to `Prob(K)` makes every `R_g` a positive affine
homeomorphism and makes `p_*` a continuous nonconstant positive affine map
with `p_*^2(nu)=delta_0`.  The action is abelian, the phase spaces are
metrizable, and all `r` root differences in (34) tend to infinity.  This is
the function-algebra version of the R-010/B-006 positive-affine obstruction.
It is not claimed to be the graphical joining orbit of one mixing
automorphism.  The missing property is exactly that singular off-diagonal
origin, not WAP, positivity, a root lattice, or metrizability.

For comparison, diagonal matrices can also occur inside a scalar Hilbert
coefficient.  If `H=Zv<G` and `F_H=1_H`, then `F_H` is the positive-definite
coefficient of the quasi-regular representation on `l^2(G/H)`.  Taking

```text
a_i=(N_i/2)v+i u,       b_i=(N_i/2)v-i u                 (41)
```

with `u` of infinite order modulo `H` and `N_i>>i` gives fully directional
`a_i,b_i`, directional `a_i+b_i=N_iv`, and
`F_H(a_i+b_j)=delta_(ij)`.  This last example does not satisfy the global
two-step annihilation law (directions inside `H` survive); it only emphasizes
that a Hilbert-looking scalar matrix by itself is not enough.

## 6. Why genuine Fourier--Stieltjes membership would be sufficient

There is nevertheless a sharp distinction between WAP and a global unitary
coefficient once the **translated** two-step identity is retained.

**Proposition 6.1.** Let `F in B(G)`, with `G=Z^d`.  Let `s_k` be a fully
directional sequence.  Suppose, after every subsequence extraction needed
to make the inner limit exist, that

```text
lim_i lim_j F(g+s_i+s_j)=0             for every fixed g in G.             (42)
```

Then `F(s_k)->0`.

**Proof.** If not, pass to a subsequence with `F(s_k)->L!=0`.  Write

```text
F(n)=integral_(T^d) chi_n(z) dnu(z)                      (43)
```

for a finite complex measure.  After another subsequence,
`chi_(s_k)->phi` weak-star in `L^infinity(|nu|)`.  (The predual is separable.)
Taking the two limits in (42) using (43) gives

```text
integral chi_g phi^2 dnu=0             for every g in G.                  (44)
```

Uniqueness of Fourier coefficients implies `phi^2 nu=0`.  Writing
`nu=w|nu|`, with `|w|=1`, gives `phi=0` almost everywhere with respect to
`|nu|`.  But then

```text
L=integral phi dnu=0,
```

a contradiction.  QED.

At a least failed order, apply this to the centered correlation
`F=C-product_a integral f_a`.  The exact joining two-step lemma supplies
(42), including every fixed translate `g`.  Hence global
`C in B(Z^(r-1))` for all bounded observables would prove order-`r` mixing.

The operator form says the same thing.  The weak-operator closure of a
unitary representation of an abelian group lies in an abelian von Neumann
algebra; its elements are normal multipliers, so a square-zero centered
remainder is zero.  A general WAP/reflexive compactification may contain
nonzero nilpotents, as (38) shows.

Therefore the first unavailable strengthening is not another double-limit
lemma.  It is a graph-origin theorem putting the actual correlation in a
global Fourier--Stieltjes (or at least reduced, nilpotent-free Hilbert)
compactification.  The multiplication/diagonal map in Section 1.2 is not
such a theorem.

## 7. Sequential, metrizable, commutative, and one-generator audit

- `G` is countable and discrete, so the sequential Grothendieck criterion
  used above is exact.  Eberlein--Smulian removes any weak-compactness
  sequence/net ambiguity.
- For fixed observables the invariant sigma-algebra they generate is
  separable.  Joining clusters can therefore be taken in a compact metric
  space.  The WAP marker obstruction (35) is itself compact metric.
- Metrizability gives subsequences; it does not make evaluation jointly
  continuous on a weak function orbit times a moving sequence of points.
  Equation (40) is the explicit failure.
- The configuration group is abelian.  In a WAP compactification separate
  continuity extends commutativity from `G` to its compactification, but a
  commutative semigroup can still contain the square-zero map (38).
- In the genuine system every coordinate shift is built from powers of the
  same `T`.  The skew-shift calculation (20)--(27) shows that one-generator
  origin alone does not imply WAP.  Under mixing, Theorem 2.2 gives WAP, but
  the scalar function algebra forgets that its orbit consists of singular
  graph joinings.  Recovering an identity from that graph origin which is
  absent in (35) is exactly the unresolved work.
- All uses of infinity above mean absolute value.  The partition proof uses
  every root `t_a-t_b`, so negative times, changing order of the absolute
  times, and arbitrary pairwise-separated sequences are included without a
  positive-cone reduction.

## 8. Route status

### 8.1 Cross-test with R-045 extremal common syndromes

The R-045 conclusion does not promote (1) from WAP to `B(G)`.

If a finite extremizer exists, its decoder `u in L^2(X^d)` is fixed as a
function on a product row, and two replicated cluster rows satisfy
`u(W_1)=u(W_2)`.  At graph stages, however, it is pulled back as

```text
x |-> u(T^(n_(m,1))x,...,T^(n_(m,d))x),                  (45)
```

whose internal time geometry moves with `m`.  Independent translation of
the entries of a row again requires restriction from `X^d` to the singular
orbit diagonal.  Thus even finite attainment supplies only coefficients for
a common translation of the whole product row--a root slice already covered
by (9)--and not one unitary representation and one pair of vectors whose
coefficient is `C(n)` for every `n in G`.  Expanding `u` into pure tensors
merely produces more higher correlations and repeats the same diagonal-map
problem.

In the genuine nonattainment case the obstruction is sharper: `d_m`, the
decoder `u_m`, its Hilbert space, and its Laurent/circuit presentation all
change.  The pro common syndrome is a countable-row variable and only each
fixed finite cylinder transfers back.  This gives a triangular family of
coefficients on selected configurations, with neither a single finite
measure `nu` as in (43), a uniform `B(G)` norm, nor uniform approximation on
all of `G`.

The layered binary-symmetric-channel test from R-045 is decisive here.  Its
centered conditional-expectation norm can be one while no centered vector
attains that norm and the common sigma-algebra is trivial.  Near-maximizing
vectors escape to later noise layers.  Consequently a supremal Hilbert
projection or an exact common variable only in the pro-completion cannot be
replaced by the fixed spectral vector/measure required in Proposition 6.1.

R-045 also does not strengthen the translated two-step identity (42).  That
identity is already available for every fixed `g` from the proper-marginal
joining lemma.  What is missing is simultaneous spectral representation of
all those translates; an extremal decoder relation at one cluster, or a
triangular sequence of such relations, supplies no such representation.
Finite attainment plus a separately proved, uniformly controlled
character/tensor factorization could become additional graph-origin input,
but finite attainment and that control are exactly what R-045 leaves open.

The functional-algebra route yields a real new bookkeeping theorem:
higher correlations at a least failed order are WAP on the entire
configuration group, not only separately WAP.  Grothendieck/Arens equality,
however, compares two independent Fubini limits and leaves the coupled bad
diagonal untouched.  The root-direction WAP marker model retains exact
two-step annihilation and all the proposed soft regularity while keeping
that diagonal.

Reopen this route only with a property derived from the singular graphical
off-diagonal orbit which excludes nonzero nilpotents in its WAP
compactification--for example a proved global Fourier--Stieltjes/Hilbert
representation, or an equally strong reduced-semigroup identity.  Such a
property cannot be obtained by declaring multiplication or restriction to
the diagonal weakly continuous.
