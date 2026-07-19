# R-592: joint stationary syndrome factors and the one-stream entropy wall

**Status:** completed/registered exact no-go with a saturation theorem
(2026-07-15 UTC).

## 0. Verdict

Work in the R-566 fair stationary sign normal form.  In additive notation
over `F_2`, let

```text
Y^(j)=Phi_(P_j)X,
P_j in F_2[u,u^(-1)] minus {0},
E(-1)^(Y^(j)_0)=phi(P_j)>=rho>0.                     (0.1)
```

The `P_j` may be sparse, internally separated, and drawn from one fixed
infinite bad family.  The proposed entropy mechanism fails for an exact
algebraic reason:

> A finite joint syndrome catalogue is only one binary entropy stream.

For a nonempty finite family put

```text
g=gcd(P_1,...,P_M),       P_j=gq_j,
Psi(x)=(Phi_(P_1)x,...,Phi_(P_M)x).                  (0.2)
```

Then

```text
ker Psi=ker Phi_g,                                   (0.3)
```

so every fiber has exactly `2^deg(g)` points after one-sided
normalization.  Moreover

```text
Q:z |->(Phi_(q_1)z,...,Phi_(q_M)z)                   (0.4)
```

is an injective finite-radius code with a finite-radius Bezout inverse on
its image.  Hence `Psi=Q Phi_g`, and for every stationary source law

```text
h((Y^(1),...,Y^(M)))=h(Y^(j))=h(X)                  (j arbitrary). (0.5)
```

In fact every nonempty subcatalogue has entropy rate `h(X)`.  Therefore

```text
h(Y^(j) | any nonempty old catalogue)=0,             (0.6)
I_rate(Y^(i);Y^(j))=h(X),                            (0.7)
I_rate(Y^(i);Y^(j) | any nonempty third catalogue)=0. (0.8)
```

The outputs are rate-maximally redundant, not conditionally fresh.
Gcds and Laurent resultants control only finite-window boundary bits.

This boundary can be computed exactly.  Translate each Laurent filter
once so that it is a one-sided polynomial, normalize `g`, and let

```text
q=(q_1,...,q_M),       gcd(q_1,...,q_M)=1,
D=max_j deg(q_j).                                      (0.9)
```

Choose a row-reduced polynomial basis of the syzygy module

```text
Syz(q)={c in F_2[u]^M:sum_jq_jc_j=0}                 (0.10)
```

with predictable degrees `delta_1,...,delta_(M-1)`.  A self-contained
reduction below proves

```text
sum_l delta_l=D.                                     (0.11)
```

For `N` translates of every filter, the exact row rank is

```text
R_N=MN-sum_(l=1)^(M-1) max(0,N-delta_l).             (0.12)
```

Thus `R_N=N+D` once `N>=max_l delta_l`, independent of `M`.  For two
filters, no syzygy machinery remains:

```text
R_N=2N-max(0,N-D).                                   (0.13)
```

Under fair Haar input, (0.12) is also the exact joint block entropy in
bits.  For a coprime pair,

```text
I(Y^(1)_[0,N);Y^(2)_[0,N))=max(0,N-D) log 2,         (0.14)
H(Y^(2)_[0,N)|Y^(1)_[0,N))=min(N,D) log 2.           (0.15)
```

After the gcd is removed, the resultant over `F_2` is simply `1`; its only
scalar information is coprimality.  The exact finite-window cost is the
degree boundary `D`, not a second positive-density rank.

There is a valid additive finite-dimensional entropy lemma.  If `R`
linearly independent translated checks all have mean at least `rho`, then

```text
D(check law || fair R-bit Haar)>=R delta(rho),
delta(rho)=log 2-H_2((1+rho)/2).                     (0.16)
```

Applying it to a row basis of the whole catalogue gives only

```text
(input block deficit)>=R_N delta(rho).               (0.17)
```

For every fixed family, `R_N/N->1`, not `M`.  Dividing by `N` returns the
single-filter pressure bound

```text
log 2-h(X)>=delta(rho).                              (0.18)
```

All apparent `M`-fold savings came from charging dependent syndrome rows
against product fair measure instead of Haar measure on their algebraic
image code.  Relative to the correct code Haar law, the joint relative
entropy rate is exactly `log 2-h(X)`, once.

The false universal additivity claim is therefore killed exactly.  The
stress tests agree:

* a primitive noisy `g`-recurrence realizes every finite quotient catalogue
  with biases `b^wt(q_j)` and one entropy stream;
* a positive finite-range Gibbs law simultaneously biases any prescribed
  finite catalogue with nonunit gcd, is stationary, mixing, fair, and has
  `phi>=0`;
* a flat-ideal mixture gives infinitely many uniformly biased filters at
  the price of one invariant hard phase, not additive deficits;
* unit-gcd and superlacunary catalogues are injective recodings, with large
  resultant boundaries but no rate gain;
* zero-entropy mixing names have already spent the entire one-bit deficit,
  while finite even-filter catalogues can still be highly biased in the
  exact `phi>=0` normal form.

A genuine narrower theorem does survive.  If a fixed gcd syndrome
`W=Phi_gX` has mean `b` and **saturates** its one-site entropy bound,

```text
h(X)=h(W)=H_2((1+b)/2),                               (0.19)
```

then `W` is iid.  Consequently

```text
phi(ga)=b^wt(a).                                     (0.20)
```

For fixed nonunit `g`, internally separated multiples `ga_m` force
`wt(a_m)->infinity`; hence every soft `0<=b<1` attenuates, while `b=1`
is a fixed finite LFSR phase incompatible with a fair mixing source.
Near equality gives only the span-dependent estimate

```text
|E chi_a(W)-b^wt(a)|
 <=sqrt(2 L [H_2((1+b)/2)-h(W)]),                    (0.21)
```

where `a` is supported in an interval of length `L`.  It is not uniform
for moving separated quotients.

Thus entropy closes the exactly saturated stable-gcd branch, but not the
R-566 problem.  A general phase-or-additive-deficit theorem would need a
new probabilistic statement making quotient checks conditionally fresh.
Ordinary bias, stationarity, mixing, resultants, and one-`T` provenance do
not supply it.  No order descent is claimed.

---

## 1. Laurent and entropy conventions

Write a sign process as `X_n=(-1)^(xi_n)` with
`xi in F_2^Z`.  For a Laurent polynomial `p`,

```text
(Phi_p xi)_t=sum_(a in supp(p))xi_(t+a) mod 2,
chi_p(X)=(-1)^((Phi_pxi)_0).                          (1.1)
```

Then

```text
Phi_pPhi_q=Phi_(pq),
chi_q compose Phi_p=chi_(pq).                        (1.2)
```

Multiplication by a Laurent monomial is a unit and only shifts the output
process.  Entropy rates and stationary one-site biases are unchanged.

The exact finite-window calculations require a fixed one-sided convention.
For each displayed Laurent polynomial choose its lowest exponent `ell_j`
and replace it by

```text
bar P_j=u^(-ell_j)P_j in F_2[u],
bar P_j(0)=1.                                        (1.3)
```

Role-dependent shifts in (1.3) can change a finite joint block by boundary
coordinates, so every finite formula below refers to this normalization.
They do not change any rate statement.  Normalize the polynomial gcd `g`
to have constant term one and write `bar P_j=gq_j`.

All logarithms are natural unless a formula explicitly says “bits.”  Put

```text
H_2(t)=-t log t-(1-t)log(1-t).                       (1.4)
```

For a stationary finite-alphabet process `V`, `h(V)` denotes its Shannon
entropy rate.

## 2. The joint gcd factor is the whole entropy ledger

### Theorem 2.1 (exact joint fiber and code conjugacy)

For nonzero `P_1,...,P_M`, let `g` and `q_j` be as in (0.2).  Then:

1. `ker Psi=ker Phi_g`;
2. every nonempty fiber of `Psi` has exactly `2^deg(g)` points;
3. `Q` in (0.4) is injective;
4. if `sum_j b_jq_j=1`, then on `C_q=Q(F_2^Z)` its inverse is

   ```text
   Q^(-1)(y_1,...,y_M)=sum_j Phi_(b_j)y_j;           (2.1)
   ```

5. `C_q` is a shift-invariant algebraic code topologically conjugate to
   the full binary shift.

#### Proof

If `Phi_gx=0`, then `Phi_(P_j)x=Phi_(q_j)Phi_gx=0` for every `j`.  Conversely,
Bezout for the original filters gives `g=sum_ja_jP_j`, so membership in all
the kernels implies `Phi_gx=0`.  This proves (0.3).

For a normalized polynomial of degree `d`, the recurrence `Phi_gx=z`
has one solution for every choice of `d` consecutive initial bits: its two
nonzero endpoint coefficients propagate uniquely forward and backward.
Thus `Phi_g` is onto with exactly `2^d` points in every fiber.

If `Qz=0`, the quotient Bezout identity gives
`z=sum_jPhi_(b_j)Phi_(q_j)z=0`, proving injectivity.  Applying the same
identity to `Qz` proves (2.1).  Every map involved has finite Laurent
radius.  QED.

### Corollary 2.2 (all nonempty catalogue rates coincide)

For every stationary input law and every nonempty `J subset [M]`,

```text
h((Y^(j))_(j in J))=h(X).                            (2.2)
```

#### Proof

The joint map for `J` has finite fibers by Theorem 2.1, so its relative
entropy is zero.  Equivalently, on length `N` blocks the uncertainty in the
input given the complete output is bounded by the logarithm of a fixed
fiber and fixed boundary alphabets; division by `N` gives equality.  QED.

Since the entropy-rate set function is the constant `h(X)` on every
nonempty subset, the usual entropy identities immediately give (0.6)--
(0.8).  In particular, a second syndrome is almost determined per site by
the first, even when the two quotient polynomials are coprime.

## 3. Exact finite-window rank for several filters

Let

```text
A_N={c in F_2[u]:deg(c)<N},
V_N=sum_(j=1)^M q_j A_N.                              (3.1)
```

The rows spanning `V_N` are exactly the `MN` normalized checks
`u^tq_j`, `0<=t<N`.

### Theorem 3.1 (truncated syzygy formula)

There is a basis `s_1,...,s_(M-1)` of `Syz(q)` such that, writing

```text
delta_l=max_j deg((s_l)_j),                          (3.2)
```

one has the predictable-degree identity

```text
deg(sum_l c_ls_l)=max_l(deg(c_l)+delta_l)             (3.3)
```

for every nonzero coefficient tuple.  For any such basis,

```text
sum_l delta_l=D                                      (3.4)
```

and the exact rank is (0.12).

#### Proof

The quotient row `q` is primitive: its entries have gcd one.  A Bezout
column splits the map

```text
F_2[u]^M -> F_2[u],       c |->sum_jq_jc_j.          (3.5)
```

Its kernel is therefore a free module of rank `M-1`.

Start from any basis.  For a polynomial vector, call the vector of leading
coefficients in its maximum-degree components its leading vector.  If the
leading vectors of the basis are dependent, align one dependence at the
largest participating degree and replace a largest-degree basis row by the
corresponding sum.  Its leading term cancels.  The replacement is
unimodular because the old largest row occurs with coefficient one.  The
sum of row degrees strictly decreases, so this process terminates with
independent leading vectors.

For the terminal basis, tied highest-degree terms in
`sum_lc_ls_l` have a nonzero linear combination of independent leading
vectors.  They cannot cancel.  This proves (3.3).

Let `S` be the `(M-1) by M` matrix of these basis rows and let `Delta_j` be
its maximal minor obtained by deleting column `j`.  The cofactor vector
`Delta` spans the one-dimensional fraction-field nullspace of `S`, so

```text
Delta=hq                                             (3.6)
```

for some polynomial `h`.  The kernel module is saturated because the
quotient in (3.5) is the torsion-free module `F_2[u]`.  Smith reduction over
the PID says equivalently that the maximal minors of `S` have unit gcd.
Since `q` is primitive, (3.6) forces `h` to be a unit.  Independent leading
row vectors make at least one maximal minor have degree
`sum_l delta_l`, while no minor has larger degree.  The largest degree on
the right side of (3.6) is `D`.  This proves (3.4).

Finally, a tuple `(c_1,...,c_M) in A_N^M` belongs to the truncated kernel
exactly when it is a syzygy vector of degree `<N`.  By (3.3), its unique
basis expansion has

```text
deg(c_l)<N-delta_l.
```

The kernel dimension is therefore
`sum_l max(0,N-delta_l)`.  Rank-nullity proves (0.12).  QED.

For `N>=max_l delta_l`, equations (0.11)--(0.12) give

```text
dim V_N=N+D.                                         (3.7)
```

The normalized input block has length

```text
L_N=N+deg(g)+D.                                      (3.8)
```

Thus its finite linear map has kernel dimension exactly `deg(g)` in this
stable range, matching the bi-infinite fiber theorem.

### Corollary 3.2 (two-filter resultant ledger)

For `M=2`, coprimality makes the syzygy module generated by

```text
s=(q_2,q_1),       delta_1=D.                        (3.9)
```

This proves (0.13).  Equivalently, the Sylvester resultant of `q_1,q_2`
is nonzero.  Over `F_2` its only nonzero value is one, so it records the
yes/no coprimality already contained in the gcd.  The quotient degrees and
Bezout radii control finitely many boundary symbols; the exact same-window
cost is `D` and supplies no positive rate.

## 4. Exact entropy and conditional-information bookkeeping

### 4.1 Haar block formulas

Let the normalized input block of length (3.8) be fair Haar.  Every linear
image is uniform on its image, so

```text
H((Y^(j)_[0,N))_(j<=M))=R_N log 2.                  (4.1)
```

Each individual output block is uniform on `F_2^N` and has entropy
`N log 2`.  For a pair, subtracting (0.13) proves (0.14)--(0.15).

These are not universal formulas for a biased source: rank determines the
support code, not the probabilities within it.  What remains universal is
the support bound

```text
H(joint N-block)<=R_N log 2,                         (4.2)
```

and the rate equality (0.5).  In the pair case, every value of the first
block has at most `2^min(N,D)` compatible second blocks, giving the
distribution-free boundary bound

```text
H(Y^(2)_[0,N)|Y^(1)_[0,N))<=min(N,D)log 2.           (4.3)
```

### 4.2 The correct relative-entropy reference

Let `lambda` be fair Bernoulli Haar on the binary full shift and

```text
kappa_q=Q_*lambda                                   (4.4)
```

be Haar measure on the algebraic image code `C_q`.  If
`nu=(Phi_g)_*mu`, the finite-radius conjugacy gives

```text
d(Q_*nu || kappa_q)=d(nu || lambda)=log 2-h(mu),      (4.5)
```

where `d` is specific relative entropy.  The second equality is the usual
binary fair-reference identity, and `h(nu)=h(mu)`.

Against `M` independent fair binary streams, the joint deficit is instead

```text
M log 2-h(mu)
 =(M-1)log 2 + [log 2-h(mu)].                        (4.6)
```

The first term is the deterministic codimension of `C_q`; the bracket is
the only probabilistic source deficit.  Charging the first term once for
each biased marginal is the false additivity step.

Against the product of the actual syndrome marginals, the specific total
correlation is

```text
sum_j h(Y^(j))-h(joint)=(M-1)h(mu).                  (4.7)
```

This dependence can be extensive even though the conditional entropy of
each new factor is zero.

## 5. What biased rows really charge

Put

```text
delta(rho)=log 2-H_2((1+rho)/2).                     (5.1)
```

### Lemma 5.1 (rank, not catalogue size, adds KL)

Let `L_1,...,L_R` be linearly independent binary characters of a finite
fair Haar source, and let a law `nu` satisfy

```text
E_nu(-1)^(L_j)>=rho>=0                 for every j.  (5.2)
```

Then (0.16) holds.

#### Proof

The character vector is uniform on `F_2^R` under Haar.  Under `nu`, its
`j`th marginal entropy is at most `H_2((1+rho)/2)`.  Entropy subadditivity
therefore gives joint entropy at most `R H_2((1+rho)/2)`.  Subtract from
`R log 2`.  No independence under `nu` is assumed.  QED.

Select a row basis from the `MN` translated checks in Section 3.  Every
selected row retains the stationary bias of its filter, so Lemma 5.1 and
data processing from the input block give

```text
[L_N log 2-H(X_[input block])]
 >=R_N delta(rho).                                   (5.3)
```

For a fixed catalogue, `R_N=N+D` and `L_N=N+deg(g)+D` eventually.  Divide
by `N` to obtain exactly (0.18).  The `D` extra independent boundary rows
arrive with `D+deg(g)` extra source sites.  No choice of `N` turns them
into an extensive surplus: for short windows the rows may be independent,
but the filter span dominates the input length; for long windows the
syzygies reduce the slope to one.

This is the exact finite-window death of the proposed “many biases exceed
one bit” argument.

## 6. Stress models

### 6.1 Primitive noisy recurrence and dependent syndromes

Fix a nonunit `g` and let `W=Phi_gX` be iid signs of mean `b`, with the
uniform lift on every `Phi_g` fiber.  This is the primitive finite-state
recurrence law.  It is fair at the `X` coordinate, mixing of all orders,
and

```text
phi(f)=0                 if f notin (g),
phi(ga)=b^wt(a)          if f=ga.                    (6.1)
```

All coefficients are nonnegative when `0<=b<1`.  Its entropy is

```text
h(X)=H_2((1+b)/2).                                   (6.2)
```

Concretely, the `deg(g)` consecutive source bits form the recurrence
state.  Each innovation sign chooses one of the two successor bits.  For
`0<=b<1` both innovation values have positive probability, so the support
is the full de Bruijn graph; it is irreducible and has the all-zero
self-loop, hence is primitive.  The stationary state is uniform because
each fixed innovation update is a permutation of the state space.  This
is exactly the Haar conditional lift on the finite cellular fibers.

For a finite quotient catalogue, let `K=max_jwt(q_j)` and choose
`b=rho^(1/K)`.  Then every `P_j=gq_j` has bias at least `rho`, while the
entire joint catalogue still has the single rate (6.2).  The syndromes are
linked by the exact Koszul relations

```text
Phi_(q_i)Y^(j)=Phi_(q_j)Y^(i).                       (6.3)
```

For the literal pair `P_1=g`, `P_2=g(1+u^L)`, one has
`Y^(2)_t=Y^(1)_tY^(1)_(t+L)`: its bias is `b^2`, but it is a deterministic
function of the first syndrome path and has zero conditional entropy.
This is the simplest dependent-syndrome counterexample to converting
unconditional biases into conditional deficits.

For one fixed `b<1`, separated multiples of fixed `g` have quotient weight
tending to infinity and therefore attenuate.  Letting `b` approach one as
the finite catalogue grows changes the process and converges toward a hard
nonmixing endpoint.  This is a finite-prefix stress, not an infinite
mixing counterexample.

### 6.2 One finite Gibbs law biases the whole prescribed catalogue

Fix `P_1,...,P_M` of finite range and `lambda>0`.  Consider the translation-
invariant one-dimensional potential

```text
lambda sum_(j=1)^M chi_(P_j).                        (6.4)
```

Its transfer matrix is a positive weighting of the full de Bruijn graph.
The graph is irreducible and has a self-loop, so the matrix is primitive.
The unique equilibrium law `mu_lambda` is stationary and mixing.

Put `theta=tanh(lambda)`.  On a finite cycle its density relative to fair
Haar is proportional to

```text
product_(t,j)[1+theta chi_(u^tP_j)].                 (6.5)
```

Expanding (6.5), every Fourier coefficient is a sum of nonnegative powers
of `theta`.  Cyclic thermodynamic limits and uniqueness therefore give

```text
phi_(mu_lambda)(f)>=0                  for every f.   (6.6)
```

The all-zero configuration makes every interaction `+1`.  The variational
principle gives

```text
lambda sum_j[1-E chi_(P_j)]<=h(mu_lambda)<=log 2.    (6.7)
```

Hence every displayed catalogue bias is at least

```text
1-(log 2)/lambda.                                    (6.8)
```

Indeed every summand `1-E chi_(P_j)` is nonnegative, so the sum bound
(6.7) bounds each summand separately.  The conclusion is for the entire
fixed catalogue at once, not one potential at a time.

If the common gcd is nonunit, addition by its finite recurrence kernel
preserves every interaction.  Uniqueness makes `mu_lambda` invariant under
these additions, and a kernel element can flip coordinate zero.  Thus

```text
E X_0=0.                                             (6.9)
```

So for every finite nonunit-gcd catalogue—including finite Frobenius or
widely separated trinomial catalogues—one law simultaneously has
stationarity, mixing, fairness, global `phi>=0`, and every requested bias.
Its range and mixing modulus deteriorate with the moving catalogue.

When the finite gcd is a unit, the same Gibbs construction still proves
finite mixing realizability and `phi>=0`, but it need not be coordinate
fair: the common kernel symmetry is absent.  The exact rank and entropy
no-go remains valid in the fair normal form, but this particular Gibbs
stress is not claimed there.  This distinction is essential.

### 6.3 Flat ideal: one invariant phase pays for infinitely many biases

Let `K_g=ker Phi_g`, let `lambda` be fair Bernoulli Haar, and let `kappa_g`
be Haar on the finite group `K_g`.  For `0<a<1`, put

```text
mu_(g,a)=(1-a)lambda+a kappa_g.                      (6.10)
```

Then

```text
phi_(g,a)(f)=
 a,   0!=f in (g),
 0,   f notin (g),                                   (6.11)

h(mu_(g,a))=(1-a)log 2.                              (6.12)
```

The annihilator convention in (6.11) is exact: Haar averaging on `K_g`
kills a character unless it is constant on `K_g`, and
`chi_a compose Phi_g=chi_(ga)` identifies that annihilator with the
Laurent ideal `(g)`.

Thus every separated family contained in `(g)` has the same soft bias
`a`, while the entire entropy deficit is only `a log 2`.  The event that
the sample lies in `K_g` is invariant with probability `a`; the law is not
ergodic.  This is exactly the fixed-phase branch of the proposed dichotomy,
and it shows that even infinitely many biases need not add after a phase is
present.

For

```text
g=1+u+u^2,
P_m=g^(2^m)=1+u^(2^m)+u^(2^(m+1)),                  (6.13)
```

the rows are trinomials with diverging internal gaps and the tail gcd is
`P_M`, not a stabilized filter.  Formula (6.11) applies to the fixed ideal
`(g)` and gives all biases at once, but the invariant component label is
literal.

### 6.4 Unit gcd, nonunit gcd, and superlacunary rows

If a finite or tail gcd is nonunit, Theorem 2.1 identifies the common
finite kernel and the single quotient source.  A stable `g` supports the
primitive and saturation analyses.  A strict Frobenius or squarefree gcd
chain merely changes the finite chart; entropy is preserved at every link.

If the gcd is a unit, `Psi` itself is injective.  The joint syndromes are a
finite-radius recoding of the whole source, not several copies of it.
For superlacunary trinomials, Bezout/resultant radii can diverge faster than
the number of filters.  Formula (0.12) still has slope one after the finite
family is fixed.  Taking the catalogue size with the window size makes the
boundary move and abandons the entropy-rate limit; ordinary mixing gives no
uniform control over that diagonal regime.

All `N->infinity` rank and entropy-rate statements here fix `M`, every
filter, and hence `D` first.  No estimate is asserted uniformly when
`M=M(N)` or `D=D(N)` moves with the entropy window.

Resultants therefore separate “common algebraic factor” from “finite
inverse after quotient.”  They do not separate the probabilistic entropy
carried by the outputs.

### 6.5 Zero-entropy mixing names

At `h(X)=0`, every nonzero cellular factor and every joint syndrome
catalogue also has rate zero.  Relative to code Haar, the full one-bit
deficit `log 2` is already spent, so additional biased factors cannot add
another positive rate.

This is not merely formal for finite catalogues.  Let `T` be a mixing
zero-entropy automorphism.  For any finite lag set and `epsilon>0`, a tall
Rokhlin tower gives a half-measure set `A` satisfying

```text
mu(A triangle T^(-n)A)<epsilon                       (6.14)
```

for every displayed lag `n`.  The centered name

```text
G_n=2 1_A(T^n x)-1                                   (6.15)
```

has every displayed even-weight parity check arbitrarily close to one.
Take two independent copies and put `Z_n=G_nG'_n`.  Then

```text
E Z_0=0,
E chi_f(Z)=[E chi_f(G)]^2>=0                         (6.16)
```

for every `f`; the process is mixing and has entropy zero.  Hence even the
full R-566 positivity/fairness normal form has no finite-catalogue entropy
contradiction.  The process changes with the catalogue, so this again does
not realize one infinite bad family.

## 7. The exact saturation theorem and its nonuniform stability

### Theorem 7.1 (entropy saturation forces iid quotient attenuation)

Let `g` be fixed, put `W=Phi_gX`, and suppose

```text
E(-1)^W_0=b,       0<=b<=1,
h(X)=H_2((1+b)/2).                                  (7.1)
```

Then `W` is iid with that one-site law.  Consequently (0.20) holds for
every Laurent polynomial `a`.

If `g` is nonmonomial, `P_m=ga_m` are internally separated, and
`phi(P_m)>=rho>0`, then either `b=1` or a contradiction follows.

#### Proof

Finite-to-one entropy preservation gives `h(W)=h(X)`.  Always

```text
h(W)<=H(W_0)=H_2((1+b)/2).                           (7.2)
```

Equality means `H(W_0|W_(-1),W_(-2),...)=H(W_0)`, so the present is
independent of the past.  Stationarity makes all coordinates iid.  The
expectation of a product over `supp(a)` is then `b^wt(a)`, proving (0.20).

For fixed nonmonomial `g`, the elementary component argument gives

```text
sep(ga)<=deg(g) wt(a).                               (7.3)
```

Thus separated `ga_m` force `wt(a_m)->infinity`.  If `b<1`, (0.20) tends
to zero.  If `b=1`, every translated `g`-syndrome is deterministic; `X`
lies in one finite affine LFSR fiber.  A fair nontrivial mixing law cannot
do so.  QED.

### Proposition 7.2 (the only available near-equality estimate)

Let `pi_b` be the one-site law of `W`, and put

```text
epsilon=H(pi_b)-h(W).                                 (7.4)
```

For every interval of length `L`,

```text
D(Law(W_[0,L)) || pi_b^L)
 =L H(pi_b)-H(W_[0,L))
 <=L epsilon.                                        (7.5)
```

Hence every character supported in that interval satisfies (0.21).

#### Proof

Stationary block entropy obeys `H(W_[0,L))>=Lh(W)`, proving (7.5).
Pinsker gives total variation at most `sqrt(L epsilon/2)`.  A sign character
is bounded by one, so its expectation differs from the iid value by at
most twice that distance.  QED.

For a moving separated quotient, `L->infinity`.  A fixed positive entropy
slack makes (0.21) vacuous.  Thus Theorem 7.1 has exact, but not
span-uniform, stability.  The R-566 assumptions do not assert saturation
or a slack decaying as `o(1/L)`.

## 8. Final no-go and redirect

The proposed proof schema would need the implication

```text
many unconditional syndrome biases
  => many positive conditional entropy deficits after the common ideal.
                                                               (8.1)
```

Equations (0.5)--(0.8) give the opposite universal fact: after any one
nonzero syndrome is known, all remaining syndrome factors have zero
conditional entropy **rate**.  Finite-window resultants expose only the
boundary in (0.12).  The rank-KL lemma already extracts every independent
biased row, and its density is one.

Accordingly, a true continuation must add one of the following genuinely
new inputs.

1. Exact or span-uniform near-saturation for a fixed tail gcd syndrome,
   allowing Theorem 7.1 or Proposition 7.2 to apply.
2. A conditional-bias theorem showing that a positive-density independent
   row basis retains bias after conditioning on the previously exposed
   syndrome code.  Unconditional `phi(P_m)>=rho` does not say this.
3. A fixed measurable phase selected compatibly through a moving tail-gcd
   tower.  The flat plateau has such a phase; mixing alone does not produce
   it, and the factors may be the whole source in moving charts.
4. A rate-free one-transformation compactness statement controlling a
   catalogue whose filters and resultant radii grow with the entropy
   window.  This is the same forbidden moving-observable uniformity seen in
   the original multiple-mixing problem.

Without one of these, entropy rate, relative entropy rate, conditional
mutual information, gcd, and resultants cannot distinguish the hypothetical
least-order obstruction from the finite-prefix stresses.  No unrestricted
order descent is claimed.

## 9. Verification artifact

`verify_r592_joint_syndrome_entropy.py` checks:

1. the exact coprime-pair rank, mutual-information, conditional-entropy,
   and gcd-fiber boundary formulas exhaustively through degree four;
2. a genuinely three-filter, no-coprime-pair reduced-syzygy example and
   the predictable-degree rank formula;
3. joint/code/product relative-entropy-rate bookkeeping;
4. the rank-KL inequality on a dependent finite law;
5. primitive-recurrence quotient biases and saturation attenuation;
6. the exact flat-ideal Fourier plateau;
7. a finite cyclic Gibbs catalogue with stationarity, fairness, every
   Fourier coefficient nonnegative, and all selected biases positive;
8. primitivity of the associated de Bruijn transfer support;
9. the span dependence in the near-saturation KL estimate.

Run:

```text
python3 verify_r592_joint_syndrome_entropy.py
```

It prints

```text
R-592 joint syndrome entropy ledgers: PASS
```

No exact-problem web search was used.
