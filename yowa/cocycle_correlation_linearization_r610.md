# R-610 — Cocycle correlation linearization, role clocks, and the stationary-mass wall

## 0. Question and exact outcome

Let `T` be an invertible mixing probability automorphism and let

```text
c_m=int_X product_(i<r) f_i(T^(n_i(m))x)dmu(x),
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                 (0.1)
```

The times may be positive, negative, or interlaced.  This report asks for
one probability-preserving extension `S`, two fixed observables `F,G`, and
ordinary lags `N_m` such that `c_m` is an ordinary two-point coefficient of
`S`, while mixing of `S` follows from **twofold** mixing of `T` and an
independently verified clock/fiber condition.  The extension is not allowed
to be declared mixing merely because the coefficient carrying `c_m`
vanishes.

There is no lossless construction in the audited classes.  The precise
outcome is stronger than that negative sentence.

1. Every finite catalogue of arbitrary signed tuples has an exact
   lossless encoding by two fixed bounded observables in one explicitly
   mixing finite-state role-clock extension.  The construction is a
   positive recurrent excursion clock with a persistent fair sign.  It is
   not restricted to arithmetic progressions.
2. The identical countable construction encodes every infinite catalogue
   by two fixed `L2` endpoints with exact coefficients

   ```text
   int F (G o S^(L_m))=lambda_m c_m,
   sum_m |lambda_m|<infinity.                           (0.2)
   ```

   Conversely, inside this whole orthogonal excursion-tag architecture,
   `lambda in l^1` is forced by the two endpoint `L2` norms.  Hence an
   infinite lossless catalogue has infinite Hilbert cost.  This is a narrow
   no-go theorem and a sharp surviving construction, not an appeal to the
   definition of mixing.  At the exact heavy-tail boundary, for every
   `1<=p<2` the same clock can encode the infinite catalogue losslessly with
   fixed endpoints in `L^p\L^2`.  Their pair products are not uniformly
   integrable, so mixing gives no limit for them; every bounded transform,
   including every set indicator, again sees only the vanishing type mass.
3. A finite-state Markov additive clock has a separate exact dichotomy.
   Either every point atom of its accumulated displacement tends to zero,
   even with endpoints prescribed, or its edge label is an affine
   coboundary

   ```text
   phi(i,j)=c+h(j)-h(i),
   A_N=Nc+h(Z_N)-h(Z_0).                               (0.3)
   ```

   Thus nonvanishing path atoms cover only one affine ray with finitely many
   endpoint corrections.  Curved signed shapes and arbitrary separated
   tuples are not reduced to the AP case.
4. A compact group accumulator gives the cleanest lossless algebraic
   formula, but the desired signal lies in a nontrivial Peter--Weyl sector.
   Base mixing alone does not mix that sector: a compact coboundary over a
   Bernoulli base already has an invariant fiber character.  Direct
   interpolation of the physical row products also violates the exact
   cocycle rectangle.  Independent compact refresh either contracts that
   sector at every step or leaves a norm-one compact obstruction.
5. Scalar random clocks and invertible common-orbit groupoid paths really
   do have rate-free mixing criteria based only on twofold mixing of `T`.
   They supply only one common additive displacement between two fixed
   endpoint clusters.  Stationarity makes the internal shapes of those
   clusters tight.  Independent-root routing is mixing but factorizes into
   ordinary pair coefficients; common-root routing collapses to the scalar
   clock.
6. Exterior algebra gives an exact top-monomial coefficient, but its
   creation matrices are not unitary.  Gaussian, symmetric, exterior, and
   ordinary Fock functors of a mixing representation are mixing because
   every finite-chaos coefficient is a sum of products of two-point
   coefficients.  Orthogonally packing the changing row templates then
   has the same `l^2 x l^2 -> l^1` endpoint cost as (0.2).  Poisson
   cumulants retain pointwise multiplication only as an `r`-linear,
   generally non-uniformly-integrable object, not as two fixed Hilbert
   blocks.
7. Inducing is not a safe mixing functor.  A union of `q` consecutive
   Rokhlin levels has an induced return map with the exact eigenvalue
   `exp(2 pi i/q)`, even when the ambient `T` is mixing.  Random suspension
   roofs remove the phase only by paying the Kac bridge probability, which
   tends to zero.

The remaining construction would have to be nonregenerative,
non-finite-state, noncompact (or use a compact sector whose decay is proved
independently), and coherently reuse one common `T`-orbit without reducing
to one additive clock.  No such construction is supplied.  No order
descent or counterexample to multiple mixing is claimed.

---

## 1. Normalization and what a useful coefficient must say

After translating each row by `-n_0(m)`, put

```text
d_0(m)=0,
d_i(m)=n_i(m)-n_0(m),
c_m=int f_0(x) product_(1<=i<r) f_i(T^(d_i(m))x)dmu.   (1.1)
```

This uses invertibility and is valid without ordering the tuple.  If an
ordering is ever useful, pass to one of finitely many ordering
permutations; none of the constructions below does so.  Pairwise
separation becomes

```text
D_m=min_(i!=j)|d_i(m)-d_j(m)| -> infinity.             (1.2)
```

At a least failed order, multilinear centering lets one take the `f_i`
centered and `|c_m|>=delta` on a subsequence.  More generally, all formulas
below are identities for the raw correlation (1.1).

A lossless order-reduction mechanism would give a mixing probability
automorphism `S`, fixed centered `F,G in L2(S)`, lags `|N_m|->infinity`, and
a fixed `lambda!=0` such that

```text
int F (G o S^(N_m))=lambda c_m+o(1).                   (1.3)
```

Of course, once all of (1.3) and mixing of `S` have been proved, `c_m->0`.
That observation is not used below as an architecture theorem.  Every
negative result below instead identifies an exact cocycle compatibility,
stationary-mass, Markov concentration, or Hilbert-cost obstruction before
one assumes that the output is mixing.

### Unit-phase normalization

For `|f|<=1`, one may adjoin a uniform variable `u` and choose a unit phase
`v(f,u)` with

```text
|v(f,u)|=1,                 E(v(f,u)|f)=f.             (1.4)
```

Use independent role/time variables in a relative Bernoulli extension.
Conditioning on the original base gives, for every signed integer tuple,

```text
E product_i v_i o T_ext^(n_i)
 =int product_i f_i o T^(n_i)dmu.                      (1.5)
```

The extension is a product of `T` with a Bernoulli shift, so its mixing
follows from twofold mixing of `T`.  Consequently sharp Hilbert-budget
statements may be proved for unit-modulus `f_i` without losing the original
correlation.  This phase lift is nonlinear and `r`-linear; it is not itself
the desired two-point compiler.

---

## 2. Compact accumulators: the exact formula and three independent walls

### 2.1 The lossless moving shear

Assume the unit-phase form and put

```text
h_m(x)=product_(1<=i<r) f_i(T^(d_i(m))x),
|h_m|=1.                                                (2.1)
```

On `X times S^1`, with Haar coordinate `z`, define a **moving** vertical
shear

```text
V_m(x,z)=(x,z h_m(x)),
F(x,z)=conjugate(z) f_0(x),
G(x,z)=z.                                               (2.2)
```

Then the tests are fixed and bounded and

```text
int F (G o V_m)d(mu times Haar)=c_m.                   (2.3)
```

This is the cleanest exact linearization found.  Its defect is equally
clean: `V_m` changes with `m`.  Stationarization requires the shears to be
selected powers of one cocycle.

### 2.2 Abelian and nonabelian skew criteria

Let `(Y,nu,R)` be a probability automorphism, `K` a compact metrizable
group, and `a:Y->K`.  For the left skew product

```text
S(y,z)=(Ry,a(y)z),                                     (2.4)
```

write, for positive and negative `n`,

```text
A_n(y)=a(R^(n-1)y)...a(y),
A_(-n)(y)=A_n(R^(-n)y)^(-1).                           (2.5)
```

For every signed `n,l`,

```text
A_(n+l)(y)=A_l(R^n y)A_n(y),                           (2.6)
A_l(R^n y)A_n(y)=A_n(R^l y)A_l(y).                    (2.7)
```

Equation (2.7) is the ordered cocycle rectangle; it survives
noncommutativity.

For a nontrivial irreducible representation `pi:K->U(H_pi)`, the
corresponding Peter--Weyl sector is `L2(Y;H_pi)` with twisted powers whose
matrix coefficients are

```text
int conjugate(alpha(y)) beta(R^n y)
    <u,pi(A_n(y))v>dnu(y).                             (2.8)
```

Thus `S` is mixing exactly when `R` is mixing and every coefficient (2.8)
tends to zero for every nontrivial `pi`.  In the abelian case this says that
for every nontrivial character `chi`,

```text
(V_chi g)(y)=chi(a(y))g(Ry),
(V_chi)^n ->0 in WOT.                                  (2.9)
```

For `F=conjugate(chi(z))alpha(y)` and
`G=chi(z)beta(y)`, the two-point coefficient is exactly (2.8).  Hence the
compact accumulator places the desired product in a named nontrivial
sector, but Peter--Weyl decomposition does not prove decay in that sector.

### 2.3 Base mixing alone never guarantees compact-fiber mixing

Take even a Bernoulli `R`, choose a nonconstant `b:Y->S^1`, and set

```text
a(y)=b(y)/b(Ry).                                       (2.10)
```

Then

```text
H(y,z)=z b(y),                 H o S=H.                (2.11)
```

So the compact extension is not ergodic.  The same example works for a
finite compact group; for `K={-1,+1}`, inverse equals itself and
`a=b(b o R)`.  This is an unconditional counterexample to the rule
"mixing base implies mixing compact cocycle."  It does not depend on a
hypothetical failure of higher mixing.

### 2.4 Direct interpolation violates the physical rectangle

Suppose the cocycle base factors onto the physical phase-lift action and
one tries to realize

```text
A_(N_m)=h_m                                             (2.12)
```

for distinct nonzero encoder lags `N_m`.  In an abelian fiber, (2.7) would
give

```text
h_m (h_l o T^(N_m))=h_l (h_m o T^(N_l)).              (2.13)
```

For role `i>0`, the phase sites on the two sides are respectively

```text
{d_i(m), N_m+d_i(l)}
and
{d_i(l), N_l+d_i(m)}.                                  (2.14)
```

After thinning, each `d_i(m)` and `N_m` is distinct.  Equality of the two
two-point multisets would require either

```text
d_i(m)=d_i(l) and N_m=N_l,
```

or the crossed match `N_m=N_l=0`.  Both are excluded.  Independent
nondegenerate role phases therefore make (2.13) fail almost surely.  A
quantitative phase lift whose every nonzero Fourier coefficient has modulus
at most `theta<1` gives

```text
||h_m(h_l o T^(N_m))-h_l(h_m o T^(N_l))||_2
 >=sqrt(2(1-theta)).                                   (2.15)
```

So even asymptotically exact `L2` interpolation fails in this physical-factor
class before mixing is considered.  The argument uses the actual signed
sites and is not an AP calculation.

### 2.5 Independent refresh: contraction or compact persistence

Insert iid compact increments `xi_t`.  For an abelian character put

```text
alpha_chi=E chi(xi_0).                                 (2.16)
```

Every character coefficient spanning `n` refreshed steps is multiplied by
`alpha_chi^n`.  If `|alpha_chi|<1`, the encoded signal is exponentially
attenuated.  If `|alpha_chi|=1`, equality in the triangle inequality makes
`chi(xi_0)` deterministic; refresh has left a norm-one compact mode.  For a
nonabelian irrep the safe sufficient condition is

```text
||Q_pi||<1,              Q_pi=E pi(xi_0),              (2.17)
```

which gives the same operator-norm attenuation even with interspersed
unitary signal matrices.  A norm-one sector cannot be called mixing from
base mixing alone; it requires a separate twisted-sector proof.

These three walls are logically independent:

* (2.10)--(2.11) refutes automatic inheritance;
* (2.13)--(2.15) refutes direct physical cocycle interpolation;
* (2.16)--(2.17) quantifies the cost of the standard mixing repair.

---

## 3. Finite-state clocks: complete words and additive paths

Let `P` be an irreducible aperiodic transition matrix on a finite state set
`E`, with stationary law `pi`.  Its two-sided stationary Markov shift is an
invertible mixing probability automorphism.

### 3.1 Exact words are exponentially rare

Assume the chain is nontrivial.  Let

```text
beta=max{P(i,j):0<P(i,j)<1}<1,       q=|E|.            (3.1)
```

There is no directed cycle consisting entirely of probability-one edges.
Such a cycle would be closed; irreducibility would make it the whole chain,
which is either the trivial one-state chain or periodic.  Therefore every
`q` consecutive transitions in any allowed path contain an edge of
probability at most `beta`.  For every complete path word `w` of length
`N`,

```text
P(w | its initial state)<=beta^floor(N/q).             (3.2)
```

A deterministic role cycle avoids (3.2) only by losing aperiodicity.  A
primitive refresh repairs mixing and makes coherent survival decay.

### 3.2 Markov-additive affine-ray dichotomy

Give every allowed edge an arbitrary label

```text
phi(i,j) in Z^d,
B_N=sum_(t=0)^(N-1)phi(Z_t,Z_(t+1)).                   (3.3)
```

No span, moment, positivity, or one-dimensional assumption is imposed.

**Theorem 3.1 (finite Markov additive dichotomy).**  Exactly one of the
following alternatives holds.

1. For every pair of endpoint states `i,j`,

   ```text
   sup_(v in Z^d) P_i(B_N=v,Z_N=j) ->0.                (3.4)
   ```

2. There are `c in Q^d` and `h:E->Q^d` such that on every allowed edge

   ```text
   phi(i,j)=c+h(j)-h(i),                               (3.5)
   B_N=Nc+h(Z_N)-h(Z_0)                               (3.6)
   ```

   pathwise.

The conclusion is valid for reverse time as well, using the stationary
reverse chain and the negated reversed labels.

**Proof.**  For `theta in T^d` twist the transition matrix by

```text
P_theta(i,j)=P(i,j) exp(i<theta,phi(i,j)>).            (3.7)
```

Its spectral radius is at most one.  Equality in the Perron--Frobenius and
triangle inequalities holds exactly when the edge phases are a scalar
eigenphase times a vertex coboundary.  The set `H` of such `theta` is a
closed subgroup of `T^d`.

If `H` is proper, it has Haar measure zero.  Outside `H`, every matrix entry
of `P_theta^N` tends to zero.  Fourier inversion, dominated convergence,
and

```text
sup_v |Fourier coefficient at v|
 <=int_(T^d)|(P_theta^N)(i,j)|dtheta                   (3.8)
```

give (3.4).

If `H=T^d`, equality of the phase identities for every `theta` says that
all equal-length paths with the same endpoints have exactly the same
integer sum.  Comparing repeated closed paths shows that every directed
cycle has one common vector average `c`.  Aperiodicity makes `c` rational
with compatible denominators.  Fix a reference vertex and define `h(j)` as
the label sum along a path to `j` minus its length times `c`.  The cycle
identity makes this path-independent and yields (3.5), hence (3.6).  QED.

Thus a finite Markov clock which hits prescribed displacement vectors with
nonvanishing atom mass can only hit

```text
Nc+{h(j)-h(i):i,j in E},                               (3.9)
```

a finite union of parallel affine rays.  For instance the normalized
triple shapes `(0,m,m^2)` escape every such finite union, whereas
`(0,m,2m)` can lie on one ray.  The AP example is the sharp reason that
Theorem 3.1 is an architecture no-go, not an order-descent proof.

### 3.3 Finite permutation cocycles

For a deterministic finite-fiber extension

```text
S_p(x,a)=(Tx,p(x)a),          p(x) in Sym(E),           (3.10)
```

decompose `l2(E)` into constants and `l2_0(E)`.  The extension is mixing if
and only if `T` is mixing and the matrix cocycle on
`L2(X;l2_0(E))` tends weakly to zero.  A permutation coboundary exposes an
invariant finite-fiber function exactly as in (2.10)--(2.11).  Hence a
finite-state cocycle is not made mixing by citing base mixing; the relative
matrix condition is additional.  Adding Markov refresh makes that matrix
primitive, but any prescribed coherent path then pays (3.2) or the atom
dilution (3.4).

---

## 4. The exact role-excursion compiler

This section gives the materially surviving construction.

### 4.1 The clock

Choose distinct positive auxiliary lags `L_m`.  For a finite catalogue
`1<=m<=M`, choose probabilities `q_m>0`, `sum_m q_m=1`, and put

```text
bar_tau=sum_m q_m(L_m+1).                              (4.1)
```

The clock states are

```text
(m,j,epsilon),       0<=j<=L_m,       epsilon in {-1,+1}. (4.2)
```

Inside an excursion the transition is deterministic:

```text
(m,j,epsilon)->(m,j+1,epsilon),       j<L_m.           (4.3)
```

At its endpoint choose a fresh type and fair sign:

```text
P((m,L_m,epsilon),(k,0,eta))=q_k/2.                   (4.4)
```

The stationary law is exactly

```text
pi(m,j,epsilon)=q_m/(2 bar_tau).                       (4.5)
```

Indeed each excursion of type `m` contributes one visit to every phase.
If `gcd{L_m+1:q_m>0}=1`, the chain is irreducible and aperiodic.  Otherwise
add one dummy excursion type, never read by the observables, whose return
length makes the gcd one.  The two-sided stationary Markov shift `R` is
then invertible and mixing.

Let

```text
S=R times T.                                           (4.6)
```

This is a literal extension of `T`, and its mixing follows only from
twofold mixing of `R` and `T`.

### 4.2 Fixed endpoint observables

Put

```text
H_m(x)=product_(1<=i<r) f_i(T^(d_i(m)-L_m)x),
p_m=q_m/bar_tau.                                       (4.7)
```

For scalar weights `a_m,b_m`, define two single, fixed functions on the
whole extension:

```text
F(omega,x)=epsilon a_m f_0(x)
  if omega_0=(m,0,epsilon), and 0 otherwise,           (4.8)

G(omega,x)=epsilon b_m H_m(x)
  if omega_0=(m,L_m,epsilon), and 0 otherwise.         (4.9)
```

The fair sign gives `int F=int G=0` without requiring the original
functions to be centered.

**Theorem 4.1 (exact arbitrary-tuple formula).**  For every catalogue entry,
including arbitrary signed and interlaced `d_i(m)`,

```text
int F (G o S^(L_m))=p_m a_m b_m c_m.                  (4.10)
```

**Proof.**  Starting at `(m,0,epsilon)`, after exactly `L_m` steps the clock
is `(m,L_m,epsilon)`.  On this event,

```text
H_m(T^(L_m)x)
 =product_(1<=i<r)f_i(T^(d_i(m))x),                   (4.11)
```

and the two signs multiply to one.  The stationary mass of the two possible
start signs is `p_m`.

If the initial excursion has a longer different length, time `L_m` is not
its endpoint.  If it has a shorter length, at least one regeneration occurs
before the endpoint read; the new endpoint sign is independent of the
initial fair sign, so its contribution is exactly zero.  Distinctness of
the `L_m` excludes a different direct excursion endpoint.  These cases
exhaust all clock paths and prove (4.10).  QED.

No property of the tuple other than being a finite integer tuple was used.
The auxiliary lag `L_m` is independent of its diameter and signs.

### 4.3 Every finite catalogue is lossless

For finite `M`, take

```text
a_m=b_m=p_m^(-1/2).                                   (4.12)
```

Then `F,G` are fixed bounded functions (their bounds may depend on the
finite catalogue) and

```text
int F(G o S^(L_m))=c_m,             1<=m<=M.           (4.13)
```

This is a genuine stationary, mixing, fixed-observable two-point compiler
for every finite collection.  It shows why no finite collection of
cocycle/clock identities can by itself rule out the proposed idea.  The
obstruction is the infinite catalogue budget.

### 4.4 Countably many entries: exact `l1` theorem

Now let `m>=1`, choose distinct `L_m->infinity`, and choose `q_m>0` with

```text
sum_m q_m=1,
bar_tau=sum_m q_m(L_m+1)<infinity.                    (4.14)
```

The same chain is irreducible positive recurrent; after the gcd repair its
stationary path shift is mixing.  Formula (4.10) remains exact.

Use the unit-phase normalization of Section 1, so `|f_i|=|H_m|=1`.  Then

```text
||F||_2^2=sum_m p_m|a_m|^2,
||G||_2^2=sum_m p_m|b_m|^2.                           (4.15)
```

Let

```text
lambda_m=p_m a_m b_m.                                 (4.16)
```

For any two fixed `L2` endpoints, Cauchy--Schwarz gives the sharp bound

```text
sum_m |lambda_m|
 <=(sum_m p_m|a_m|^2)^(1/2)
   (sum_m p_m|b_m|^2)^(1/2)
 =||F||_2||G||_2.                                     (4.17)
```

Therefore `lambda_m->0`, and `lambda_m=1` for infinitely many entries is
impossible.  This is an intrinsic no-go for the whole excursion-tag class;
it does not use mixing of the output or the values of `c_m`.

The boundary is exact.  Given any `lambda in l1`, choose phases and

```text
|a_m|=|b_m|=sqrt(|lambda_m|/p_m).                      (4.18)
```

Then both endpoint norms equal `(sum|lambda_m|)^(1/2)` and (4.10) realizes
`lambda_m c_m` exactly.  The endpoints need not be bounded, but they are
honest fixed `L2` observables.  A bounded implementation additionally needs
`|lambda_m|=O(p_m)`.

### 4.5 Heavy tails below `L2`: lossless coefficients but no set signal

The Hilbert threshold in (4.17) is sharp, rather than a generic
integrability threshold.  Fix `1<=p<2`.  Choose strictly increasing `L_m`
and raw weights `w_m>0` decreasing sufficiently fast that

```text
sum_m w_m(L_m+1)<infinity,
sum_m w_m^(1-p/2)<infinity.                            (4.19)
```

Normalize

```text
p_m=w_m/[sum_k w_k(L_k+1)].                           (4.20)
```

Then `sum_m p_m(L_m+1)=1`.  Setting

```text
q_m=p_m/sum_k p_k,             bar_tau=1/sum_k p_k    (4.21)
```

gives exactly `p_m=q_m/bar_tau`, so these are legitimate stationary start
probabilities for the countable excursion clock.

Take the lossless amplitudes

```text
a_m=b_m=p_m^(-1/2).                                   (4.22)
```

They have

```text
||F||_p^p=||G||_p^p=sum_m p_m^(1-p/2)<infinity,
||F||_2^2=||G||_2^2=sum_m 1=infinity.                 (4.23)
```

Formula (4.10) now gives

```text
int F(G o S^(L_m))=c_m                                (4.24)
```

for every `m`.  Each individual integral is absolutely defined.  Indeed,
at lag `L_m`, a start type `k>m` has not reached an endpoint, while every
start or endpoint type that can contribute has length at most `L_m`; with
strictly increasing lengths there are only finitely many such types.

There is no contradiction with mixing.  The usual extension of set mixing
to observables uses the dual pairs `L2-L2`, or more generally `L^s-L^t`
with `1/s+1/t=1`.  For every such dual pair the discrete Holder inequality
again gives

```text
sum_m p_m|a_mb_m|
 <=(sum_m p_m|a_m|^s)^(1/s)
   (sum_m p_m|b_m|^t)^(1/t)<infinity.                 (4.25)
```

The symmetric choice `p<2` is not a dual pair.  Its products fail the
uniform-integrability ledger needed to approximate them by bounded
functions uniformly in the moving lag.

Nor can the heavy amplitudes be thresholded into a counterexample for
sets.  Couple the type-`m` direct excursion to a version in which its
endpoint scenery/sign is freshly resampled.  The two bounded endpoint
products differ only on the direct type-`m` bridge, whose probability is
`p_m`.  Therefore, for arbitrary bounded transforms `Phi,Psi`,

```text
|E Phi(F)Psi(G o S^(L_m))
 -E Phi(F)Psi(G_fresh o S^(L_m))|
 <=2||Phi||_infinity||Psi||_infinity p_m ->0.          (4.26)
```

In particular every pair of set indicators loses the schedule-specific
correlation.  Large `L^p` amplitudes can cancel a rare probability in an
unbounded moment, but bounded functional calculus restores the stationary
mass wall.

Kac gives the same conclusion without the explicit Markov presentation.
For a stationary renewal roof `L` of finite mean, the probability that one
excursion bridges a lag `N` is

```text
b(N)=E[(L-N)_+]/E L ->0.                              (4.27)
```

Any bounded decoder whose only common data are inside that excursion has
dependence at most a constant times `b(N)`.  Infinite mean is not a
stationary probability repair: a nonempty stationary marker process has
positive intensity and finite Palm mean return time.

---

## 5. Random clocks that genuinely inherit mixing

### 5.1 Scalar integer skew products

Let `(Y,nu,R)` be mixing, let `a:Y->Z`, and define

```text
S_a(y,x)=(Ry,T^(a(y))x),
A_n(y)=sum_(t=0)^(n-1)a(R^t y)                         (5.1)
```

with the usual signed inverse formula.  For endpoint tensors,

```text
int conjugate(alpha(y)f(x))
    beta(R^n y)g(T^(A_n(y))x)dnu dmu                  (5.2)
```

is the complete coefficient formula.

**Theorem 5.1 (rate-free scalar-clock criterion).**  For nontrivial mixing
`T`, the skew product is mixing if and only if

```text
R is mixing and
nu(|A_n|<=K)->0 for every finite K as |n|->infinity.  (5.3)
```

For sufficiency, outside `[-K,K]` use twofold mixing of `T`, inside use
(5.3), then use tensor density and mixing of `R`.  Necessity is also
rate-free: if a finite cocycle window has positive mass on a subsequence,
choose a small Rokhlin-tower set `B` with
`mu(B triangle T^kB)<<mu(B)` for all `|k|<=K`; the centered indicator of
`B` then has a nonvanishing skew correlation.  No higher mixing of `T` is
used.

This is a valid source of mixing extensions.  It does not supply several
independent physical clocks on one source point.

### 5.2 Two endpoint clusters remain tight

Consider fixed endpoint monomials

```text
F(y,x)=alpha(y) product_(i in I)f_i(T^(p_i(y))x),
G(y,x)=beta(y)  product_(j in J)f_j(T^(q_j(y))x),      (5.4)
```

where all offsets are finite integer-valued random variables.  At lag `n`,
the physical sites are

```text
{p_i(y):i in I}
 union
{A_n(y)+q_j(R^n y):j in J}.                           (5.5)
```

The cocycle moves the whole second cluster by one common translation.  It
does not change its internal gaps.  Since `r>=3`, one of `I,J` contains at
least two roles.  Its maximum internal gap is a fixed finite random
variable and hence has a tight distribution.  Matching (5.5), up to a
common translation and role permutation, to a target with minimum gap
`D_m` has probability tending to zero as `D_m->infinity`, uniformly in the
auxiliary lag.  Finite sums of endpoint monomials obey the same finite-union
bound; arbitrary fixed `L2` endpoints follow by a uniform cylinder
approximation.

Thus an escaping scalar clock proves mixing but supplies only one additive
translation.  Putting the changing tuple inside a countable endpoint state
returns exactly to the atom/`l1` budget of Section 4.

### 5.3 Independent roots versus one common root

Let a clock route independent copies `(x_i)_(i in I)` by a clock-dependent
permutation and powers of `T`.  Conditional on the clock, an endpoint
cylinder integral has at most one factor from each endpoint on a common
source coordinate.  It is therefore a finite product of ordinary
two-point coefficients of `T`.  If every fixed route either leaves its
source label or accumulates an escaping `T`-displacement, the routed product
system is mixing using only twofold mixing of `T`.  It cannot reproduce the
same-source product (1.1), because invertible routing cannot clone a root.

For a common-root graph bundle write

```text
x_i=T^(b_i(y))x.                                       (5.6)
```

Suppose one step routes coordinate `sigma_y(i)` to coordinate `i` with an
extra exponent `e(y,i)`.  Preservation of the graph bundle is equivalent,
by essential freeness of mixing `T`, to one scalar `c(y)` satisfying

```text
e(y,i)+b_(sigma_y(i))(y)=b_i(Ry)+c(y)                 (5.7)
```

for every `i`.  The root map is then exactly

```text
(y,x)->(Ry,T^(c(y))x),                                (5.8)
```

the scalar skew of Theorem 5.1.  Hence an invertible groupoid path has the
dichotomy

```text
independent roots: pair factorization, no cloning;
one common root: one scalar cocycle, two endpoint shapes. (5.9)
```

A many-to-one fork could create the required common source, but it does not
preserve the independent product law and is not an invertible probability
automorphism in this routing class.

---

## 6. Suspensions, return maps, and inducing

### 6.1 Discrete suspension formula

For a roof `tau:Y->N` of finite mean, the stationary discrete suspension is

```text
Y_hat={(y,j):0<=j<tau(y)},
nu_hat(H)=1/(int tau dnu) int sum_(j<tau(y))1_H(y,j)dnu. (6.1)
```

The level map increments `j`, returning to `(Ry,0)` at the roof.  If one
attaches a common `T`-root and an integer increment to each level, its
`N`-step action is again a scalar cocycle of the form (5.1).  Endpoint
observables give two fixed internal shapes plus that common cocycle.

If instead one excursion stores the entire row template, stationarity gives
exactly the bridge mass

```text
nu_hat(0 and N lie in one roof column)
 =E[(tau-N)_+]/E tau ->0.                              (6.2)
```

Thus suspension/return notation changes neither the additive-clock wall nor
the Kac attenuation.

### 6.2 Inducing does not preserve mixing

Let `T` be any aperiodic automorphism and choose `B` so that

```text
B,TB,...,T^(q-1)B
```

are disjoint.  Put

```text
A=disjoint_union_(j=0)^(q-1)T^jB.                     (6.3)
```

The first-return map `T_A` moves the level label cyclically: lower levels
move up one.  For a top point `T^(q-1)b`, let `R_B(b)` be the first return
time of `b` to `B`.  Tower disjointness gives `R_B(b)>=q`, and the orbit
returns from the top to `B` after `R_B(b)-(q-1)` steps.  This is its first
return to `A`: an earlier hit in `T^jB` would, after a further `q-1-j`
steps, give a return of `b` to `B` strictly before `R_B(b)`.  Thus the top
really returns to phase zero, and

```text
Phi(T^j b)=exp(2 pi i j/q),
Phi o T_A=exp(2 pi i/q) Phi.                           (6.4)
```

So `T_A` is not weakly mixing, even when ambient `T` is mixing.  Conversely,
a constant-height suspension over a mixing return map has the same phase
eigenfunction.  Inducing can be used only after its own mixing criterion is
proved; it is not an automatic order-lowering functor.

Conditioning on the type-`m` return section would remove the factor `p_m`
in (4.10), but it changes the section (and hence the induced system) with
`m`.  One fixed section retains the stationary type weights, which tend to
zero.

---

## 7. Exterior, symmetric, Gaussian, and Poisson encodings

### 7.1 Exact exterior top monomial

Let `Lambda(C^r)` have vacuum `Omega` and top vector
`e_0 wedge ... wedge e_(r-1)`.  Let `ell_i` be exterior creation by `e_i`.
Since `ell_i^2=0` and the creation operators anticommute,

```text
<e_0 wedge ... wedge e_(r-1),
 product_(i=0)^(r-1)(I+z_i ell_i) Omega>
 =product_i z_i                                       (7.1)
```

up to the fixed sign chosen for the order convention.  Setting
`z_i=f_i(T^(d_i(m))x)` and integrating gives `c_m` exactly.

But

```text
||(I+z ell_i)Omega||^2=1+|z|^2,                       (7.2)
```

so these triangular creation matrices are not unitary unless `z=0`.
They are algebraic transfer matrices, not Koopman operators of a
probability automorphism.  A unitary dilation must store the departure and
arrival channels.  Distinct row templates then occupy orthogonal endpoint
channels and pay the Section 4 Hilbert budget; reusing one channel with a
nonvanishing return coefficient produces a nonmixing unitary sector.

### 7.2 Safe Fock functors erase fixed coefficients

Let `V` be a mixing orthogonal/unitary representation.  The Gaussian and
symmetric Fock Koopman representation is

```text
Gamma(V)=direct_sum_(k>=0)V^(symmetric tensor k).      (7.3)
```

On a fixed positive chaos, every simple-tensor coefficient is a finite
permanent-type sum of products of ordinary coefficients
`<u,V^n v>`.  It tends to zero from twofold mixing of `V`.  Finite-chaos
and simple-tensor density then prove mixing of `Gamma(V)`.  Exterior powers
have determinant-type sums and the identical conclusion.  A fixed full
Fock observable has a uniformly small high-chaos tail, so moving the
catalogue to ever higher chaos does not evade the argument.

Gaussian coherent vectors satisfy

```text
<E(u),E(V^n v)>=exp(<u,V^n v>),                        (7.4)
```

which is only a nonlinear function of the same vanishing pair coefficient.
It does not insert pointwise multiplication on `L2(X)`.

Orthogonal schedule tags give, for fixed endpoint vectors,

```text
lambda_m=<a,e_m><e_m,b>,
sum_m |lambda_m|<=||a||_2||b||_2,                     (7.5)
```

the same `l1` law as (4.17).

### 7.3 Poisson diagonal contraction remains higher-linear

For a compensated Poisson first chaos,

```text
kappa(I_1(h_1),...,I_1(h_r))=int product_i h_i dnu.   (7.6)
```

This does remember pointwise multiplication, unlike Gaussian Wick
pairings.  Rare dissipative carriers can normalize (7.6) to retain every
prescribed `c_m` with fixed first-chaos `L2` variables.  The output is still
an `r`-fold cumulant, not a two-point coefficient.  Grouping the `r` legs
into two fixed blocks on disjoint carriers requires

```text
p_m a_m b_m=1                                         (7.7)
```

and contradicts Cauchy exactly as in (4.17).  At the sharp construction the
kernels leave `L^r`, products are not uniformly integrable, and bounded
Poisson characters see a rare carrier only with `O(p_m)` influence.

Thus exterior and Poisson algebra locate the diagonal multiplication
precisely, but the probability/Hilbert stationarization still pays either a
moving map, a higher-linear read, or a vanishing tag.

---

## 8. Adversarial stresses

### 8.1 Noisy parity

For fair signs `s_0,...,s_(r-1)`, the law

```text
P(s)=2^(-r)(1+rho product_i s_i),       0<|rho|<1      (8.1)
```

has every proper marginal product and top moment `rho`.  It is the cleanest
soft stress for all proposed linearizations.

* A compact parity accumulator places `rho` in a nontrivial character
  coefficient.  Persistence of that coefficient is failure of the compact
  mixing criterion, despite perfect proper marginals.
* A refreshed finite-state accumulator multiplies it by the coherent path
  or Fourier factor from (3.2), (3.4), or (2.16).
* The excursion compiler gives exactly `lambda_m rho`; infinitely many
  nonattenuated `L2` copies violate (4.17).  Heavy `L^p`, `p<2`, copies can
  retain `rho` only as non-uniformly-integrable unbounded moments; bounded
  parity/set reads are `O(p_m)` by (4.26).
* Exterior creation gives the top monomial exactly but fails unitarity.

The iid-in-time sequence of laws (8.1) is Bernoulli and mixing of all
orders.  It is a stress of the fiber/channel identities, not claimed to be
an off-diagonal graph cluster of the one original `T`.

### 8.2 Bernoulli base

A Bernoulli `T` is already mixing of all orders, so every genuine separated
base correlation factors.  It nevertheless exposes false inheritance
claims:

* the compact coboundary (2.10) gives a nonergodic extension over a
  Bernoulli base;
* independent phase coordinates make the rectangle mismatch (2.14)
  literal;
* the finite/countable excursion product is genuinely mixing and verifies
  (4.10), showing that the stationary-mass loss is not caused by a weak
  ambient base;
* a nondegenerate Markov additive path diffuses its atoms even when every
  clock coordinate is Bernoulli.

### 8.3 Compact cocycle endpoint

At the hard endpoint, a norm-one compact character transports the product
without amplitude loss, but coboundary/character rigidity supplies an
invariant or compact sector.  At every strict noisy endpoint, Fourier norm
contraction supplies mixing but attenuates.  A nonsaturated nonabelian
matrix entry can hide orientation at one time, but stationarizing it must
still solve every ordered rectangle (2.7) and separately prove all of its
Peter--Weyl sectors mixing.  No such arbitrary-row cocycle is constructed.

### 8.4 Slow rank-one mixing

Replace `T` by a mixing rank-one transformation with arbitrarily slow
visible scales; in particular the restricted-growth staircase and tower
paintings used in R-608 have zero entropy, mix of all orders, and retain
polynomial-mass coherent runs.  Every positive result above remains valid:

* the product role clock is mixing by a rate-free tensor proof;
* the scalar-skew criterion uses escape in probability and qualitative
  twofold mixing only;
* the compact coboundary is still nonergodic;
* Kac and the `l1` endpoint budget are unchanged.

This stress forbids a hidden division by `lambda_m` in (0.2).  Qualitative
mixing gives no rate with which to compare a prescribed vanishing compiler
weight, and slow rank-one bases can postpone finite-test decorrelation past
any previously fixed finite scale.  The attenuation theorem is therefore a
classification of the compiler, not an estimate from which one may infer
the unweighted base limit.

---

## 9. Finite verification and registry verdict

The checker `verify_r610_cocycle_linearization.py` verifies, with exact
rational arithmetic where applicable:

1. the exterior top-monomial identity (7.1);
2. stationarity of the excursion clock (4.5);
3. formula (4.10) on explicit four-role tuples with negative, positive, and
   interlaced entries over a finite test transformation;
4. exact lossless finite-catalogue normalization and its linear Hilbert
   cost;
5. the heavy-tail `L^p\L2` budget and restoration of vanishing mass for
   bounded reads;
6. affine-coboundary and diffusive examples for Theorem 3.1;
7. finite-word path attenuation;
8. compact `Z/2` coboundary telescoping, independent-refresh attenuation,
   and the signed physical rectangle mismatch.

It passes.  The asymptotic mixing and concentration theorems are proved
above and are not delegated to finite computation.

The rigorous branch verdict is

```text
finite arbitrary catalogue
  -> exact fixed bounded two-point compiler in a mixing role clock;

countable regenerative/orthogonal catalogue
  -> exact lambda_m c_m with lambda in l1 for L2 endpoints, sharply;

heavy L^p endpoints, 1<=p<2
  -> lossless unbounded moments are possible, but not bounded/set defects;

finite Markov additive common path
  -> diffuse target atoms, or one affine ray plus endpoint coboundary;

compact accumulator
  -> exact product sector, but physical rectangle + twisted mixing wall;

independent-root / scalar common-root groupoids
  -> pair factorization / one additive displacement;

Gaussian/exterior/Fock safe mixing
  -> finite-chaos pair products and the same Hilbert tag budget.
```

The first unresolved architecture is a coherent nonregenerative common-root
stationarization outside these classes, with a mixing proof independent of
the coefficient it is supposed to encode.  Producing it would be a genuine
new order-reduction theorem, not a reformulation of a compact-cocycle
criterion.  Status: completed/registered; no unrestricted multiple-mixing
conclusion is claimed.
