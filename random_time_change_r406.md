# R-406: random time-change smoothing and the deconvolution boundary

## 0. Outcome

Let `T` be an invertible probability-preserving transformation, let
`(Omega,beta,sigma)` be a two-sided Bernoulli shift, and let

```text
S(x,omega)=(T^(xi(omega))x,sigma omega),              (0.1)
```

where `xi(omega)` is an integer-valued function of the coordinate at zero.
Write `nu` for its law.  If `nu` is not a point mass and

```text
d=gcd{a-b:a,b in supp(nu)},                           (0.2)
```

then the exact result is

```text
S is twofold mixing
  iff T^d is ergodic
  iff S is mixing of every finite order.              (0.3)
```

Thus twofold mixing of `T` is more than enough for every nondegenerate iid
signed clock.  Mere ergodicity of `T` is enough when `d=1`; in particular it
is enough for the `{0,1}` marker clock.  The proof uses only strong random-gap
averaging of one fiber observable at a time.  It never invokes a higher
correlation of `T`.  A quantitative cylinder estimate is given in (3.5).

The same mechanism applies to finite-state Markov-additive clocks.  For a
stationary renewal process with a finite nonconstant roof alphabet `A`, put

```text
g=gcd A,                 d=gcd(A-A).                   (0.4)
```

If `g=1`, the unit-time renewal skew product is mixing exactly when `T^d` is
ergodic, and it is then mixing of all orders.  If `g>1`, the renewal base is
periodic and the skew product is not mixing.  The finite-state twisted-kernel
proof also identifies the right conditional Reiter hypothesis for more
general regenerative clocks.

This strong forward theorem does **not** return to deterministic time.  For
the iid `{0,1}` clock and the marker section

```text
C=X times {omega_0=1},                                (0.5)
```

the exact first-return map is

```text
S_C isomorphic to T times the Bernoulli shift on iid geometric gaps. (0.6)
```

Consequently `S_C` is mixing of all orders if and only if `T` is.  But `S`
itself is mixing of all orders for every ergodic `T`.  Taking an irrational
rotation for `T` shows that inducing can destroy even twofold mixing here,
despite the section depending only on an independent Bernoulli marker.  The
same example can be made with return times bounded by two.  Hence no general
factor/inducing transfer is available; adding the hypothesis that `T` is
twofold mixing makes the desired special transfer exactly the original
Rokhlin problem.

There are two legitimate positive deconvolution mechanisms, but both demand
information absent from qualitative mixing.

1. Fixed-`p` binomial convolution has an exact inverse.  If its randomized
   defects decay exponentially at rate `rho<2p-1` for some `p>1/2`, then the
   deterministic defects decay exponentially as well; see (6.15)--(6.18).
2. If `p_n` tends to one with `n(1-p_n)->0`, then the all-one path has
   probability tending to one, so triangular randomized correlations recover
   the deterministic correlation; see (6.19).  In this regime the random-gap
   smoothing multiplier has modulus tending to one and the forward proof no
   longer gives mixing.

For a fixed genuinely smoothing clock every target atom vanishes.  At a
central binomial target its reciprocal normalization grows like `sqrt n` per
gap, and at the all-one endpoint it grows exponentially.  Even the positive
shared-clock average of the **squared** deterministic defect gives only
`o(1)`, not the `o(n^(-1/2))` or exponential rate needed to isolate one cell.
Sparse delta arrays pass all random-time tests while retaining unit spikes.
More generally, R-296 proves that a persistent finite-window atom for a
mixing integer cocycle forces the cocycle to be cohomologous to a constant.
After conjugacy the skew product is just `T^c times sigma`, so the only
nonvanishing-atom regime removes the smoothing and returns the original
problem.

Finally, as `p->1` the finite-name laws of the `{0,1}` skew products converge
weakly to the ordinary `T`-name.  This gives explicit all-orders-mixing weak
approximants to every ergodic process.  It does not give `bar d` convergence.
If a partition witnesses an order-`r` defect `delta`, every stationary
coupling to any one of these all-orders-mixing approximants has one-site
mismatch at least `delta/r`; this is the R-401 closure obstruction in an
explicit form.

---

## 1. Signed cocycles and ordering of arbitrary tuples

Let `Omega=A^Z` with product law and left shift `sigma`.  Put

```text
xi_j(omega)=xi(sigma^j omega).
```

For every signed integer `n`, define

```text
Z_n(omega)= sum_(j=0)^(n-1) xi_j(omega),       n>0,
Z_0=0,
Z_n(omega)=-sum_(j=n)^(-1) xi_j(omega),        n<0.    (1.1)
```

Then

```text
Z_(m+n)(omega)=Z_m(omega)+Z_n(sigma^m omega),          (1.2)

S^n(x,omega)=(T^(Z_n(omega))x,sigma^n omega)           (1.3)
```

for all signed `m,n`.  Hence (0.1) is invertible, with

```text
S^(-1)(x,omega)
 =(T^(-xi(sigma^(-1)omega))x,sigma^(-1)omega).         (1.4)
```

Consider an arbitrary sequence of `r`-tuples
`(n_0^(m),...,n_(r-1)^(m))` such that

```text
min_(i<j)|n_i^(m)-n_j^(m)| -> infinity.                (1.5)
```

There are only finitely many ordering permutations.  On each subsequence
with a fixed ordering, invariance under a common power of `S` translates the
least time to zero and gives

```text
0=q_0^(m)<q_1^(m)<...<q_(r-1)^(m),
q_j^(m)-q_(j-1)^(m)->infinity.                         (1.6)
```

Proving the limit on every such fixed-order subsequence proves it on the
original sequence.  Thus no positivity assumption on the original times and
no loss of signed configurations is hidden below.

---

## 2. The exact one-gap smoothing criterion

Let `U` be the Koopman unitary

```text
Uf=f o T
```

on `L2(X,mu)`.  For a probability `lambda` on `Z`, write

```text
A_lambda f=sum_(k in Z)lambda(k)U^k f.                 (2.1)
```

For the iid increment law `nu`, put

```text
R_m=A_(nu^(*m)).                                       (2.2)
```

### Lemma 2.1 (spectral random-gap lemma)

Suppose `nu` is not a point mass and let `d` be (0.2).  If `f_0=f-int f`,
then

```text
||R_m f_0||_2^2
 =integral_T |phi(z)|^(2m) dsigma_(f_0)(z),

phi(z)=sum_k nu(k)z^k,                                 (2.3)
```

and

```text
{z in T:|phi(z)|=1}={z:z^d=1}.                         (2.4)
```

Consequently

```text
R_m f -> int f strongly for every f in L2
  iff T^d is ergodic.                                  (2.5)
```

#### Proof

Equation (2.3) is the spectral theorem applied to the normal contraction
`phi(U)`.  Equality in the triangle inequality for `phi(z)` holds exactly
when all `z^k`, `k in supp(nu)`, have the same phase.  This is equivalent to
`z^(k-l)=1` for all support differences, hence to `z^d=1`.

The spectral projection on the finite set in (2.4) is the direct sum of the
root-of-unity eigenspaces of `U`.  It is constant-only exactly when `U^d`
has only constants as fixed vectors.  Dominated convergence in (2.3) proves
the forward implication in (2.5), and an eigenvector at a nontrivial root in
(2.4) proves the reverse implication.  QED.

Two useful specializations are immediate.

```text
T weakly mixing and nu non-Dirac       => (2.5),
T ergodic and d=1                      => (2.5).        (2.6)
```

In particular, only weak mixing, not twofold mixing with a rate, is needed
for a general nondegenerate clock.

### Lemma 2.2 (explicit use of twofold mixing)

Let `f` be centered and let

```text
alpha_f(R)=sup_(|h|>R)|<f,U^h f>|.                     (2.7)
```

For every probability `lambda` on `Z`,

```text
||A_lambda f||_2^2
 <=alpha_f(R)+(2R+1)||lambda||_infinity ||f||_2^2.     (2.8)
```

If `nu` is non-Dirac, there is a constant `C_nu` such that

```text
||nu^(*m)||_infinity <= C_nu m^(-1/2).                 (2.9)
```

Thus ordinary twofold mixing of `T`, through
`alpha_f(R)->0`, implies `R_m f->0` without using a higher correlation.

#### Proof

For independent `W,W'` of law `lambda`,

```text
||A_lambda f||_2^2=E <f,U^(W'-W)f>.                   (2.10)
```

On `|W'-W|>R` use (2.7); on the complement use `||f||_2^2` and

```text
P(|W'-W|<=R)<=(2R+1)||lambda||_infinity.
```

This gives (2.8).  For (2.9), choose two distinct atoms of `nu`.  Among `m`
independent increments, a fixed positive fraction are, with exponentially
high probability, draws from this two-atom sublaw.  Conditional on all other
information their contribution is a nondegenerate binomial sum, whose largest
atom is `O(m^(-1/2))`.  The exponentially small exceptional event is absorbed
in the constant.  QED.

### Lemma 2.3 (relative Reiter form)

Choose `a_0 in supp(nu)`.  The law `nu^(*m)` is supported on
`ma_0+dZ`, and for every fixed `h in Z`,

```text
||tau_(dh)nu^(*m)-nu^(*m)||_1
 <=C_nu |h|m^(-1/2).                                  (2.11)
```

Translations, reflections, and convolution by an arbitrary independent law
preserve or decrease this Reiter defect.

#### Proof

After subtracting `a_0` and dividing by `d`, the support differences generate
`Z`.  A Bezout identity can be written as the difference of two equal-length
multisets of support points; after taking one fixed convolution power, its
law therefore has two adjacent atoms of positive mass.  Splitting a long
convolution into blocks and extracting the corresponding adjacent Bernoulli
component gives the standard binomial shift estimate `O(|h|m^(-1/2))`.
Translation and reflection preserve total variation, and convolution is an
`l1` contraction.  QED.

Equation (2.11) makes `nu^(*m)` a Reiter sequence on the subgroup `dZ` after
removing its deterministic coset.  The mean ergodic theorem then gives the
projection onto `Fix(T^d)`.  This is a second proof of (2.5).  The displayed
`m^(-1/2)` rate holds on explicit `T^d`-coboundaries; approximating an
arbitrary centered function by coboundaries gives only qualitative
convergence.  There is no universal `m^(-1/2)` correlation rate for an
arbitrary mixing `T` and arbitrary fixed observables.

---

## 3. Peeling independent gap cores: all orders

The next lemma isolates the whole order upgrade.

### Lemma 3.1 (uniform triangular averaging)

Let `W_1,...,W_s` be independent integer random variables with laws
`lambda_1,...,lambda_s`, let `c_1,...,c_s` be arbitrary integers, and put

```text
P_j=sum_(i=1)^j(c_i+W_i).                              (3.1)
```

For bounded `f_0,...,f_s`,

```text
| E integral f_0 product_(j=1)^s U^(P_j)f_j dmu
       -product_(j=0)^s int f_j dmu |

 <=sum_(j=1)^s
    ||A_(lambda_j)(f_j-int f_j)||_2
    product_(i!=j)||f_i||_infinity.                    (3.2)
```

The same estimate holds if a diagonal occurrence of `W_j` is replaced by
`-W_j`, using the reflected law.  It also holds conditionally when the
`c_j` are arbitrary functions of a boundary sigma-field independent of all
the `W_j`.

#### Proof

Average `W_s` first.  Conditional on everything else, its contribution is a
translate of `A_(lambda_s)f_s`.  Replace this by the constant `int f_s`.
Cauchy--Schwarz and unitarity bound the error by the `j=s` summand in (3.2),
uniformly in all offsets.  Repeat with `W_(s-1),...,W_1`.  Reflection only
replaces `A_lambda` by `A_(check lambda)`, which has the same strong
convergence property.  QED.

The independence in this lemma is essential.  Reusing the same long block
with opposite signs can cancel it exactly.

### Theorem 3.2 (exact iid skew-product theorem)

For (0.1) with a non-Dirac coordinate increment law `nu` and difference span
`d`, the following are equivalent:

```text
(i)   T^d is ergodic;
(ii)  S is twofold mixing;
(iii) S is mixing of every finite order.               (3.3)
```

#### Proof of `(i) => (iii)`

It is enough first to treat

```text
F_j(x,omega)=f_j(x)h_j(omega),                         (3.4)
```

where `f_j,h_j` are bounded and each `h_j` depends only on coordinates
`[-L,L]`.  Order and translate the times as in (1.6), and write
`q_j=n_j-n_(j-1)`.  In the `j`-th clock gap delete the `2L+1` coordinates
touching the two endpoint windows.  The remaining core has length

```text
m_j=q_j-(2L+1) -> infinity.
```

Its increment sum `W_j` has law `nu^(*m_j)`.  The core sums are mutually
independent and independent of every `h_i`; all deleted clock increments
form arbitrary boundary offsets `c_j`.

Condition on the boundary coordinates and apply Lemma 3.1.  If all factors
are bounded by one, the exact estimate is

```text
| integral product_(j=0)^s F_j o S^(n_j) d(mu times beta)
       -product_(j=0)^s integral F_j d(mu times beta) |

 <=sum_(j=1)^s ||R_(m_j)(f_j-int f_j)||_2.             (3.5)
```

Indeed, after a fiber factor is replaced by its mean, the remote Bernoulli
cylinder window is disjoint from all remaining data and factors exactly.
Lemma 2.1 sends every term on the right to zero.

Finite sums of functions (3.4), with cylinder `h_j`, are dense in the
bounded rectangle algebra.  For arbitrary measurable sets, approximate each
one by a finite union of such rectangles.  Invariance and the union bound
make the symmetric-difference error at most the sum of the approximation
errors, uniformly in the entire time tuple.  This proves every finite order.

#### Proof of `(iii) => (ii) => (i)`

Only the last implication needs proof.  If `T^d` is not ergodic, the finite
dimensional space `Fix(U^d)` contains a nonconstant eigenvector `h` with

```text
Uh=zeta h,                    zeta^d=1.                (3.6)
```

Because all points in `supp(nu)` are congruent modulo `d`,

```text
|sum_k nu(k)zeta^k|=1.
```

For `F(x,omega)=h(x)`,

```text
<F,F o S^n>
 =||h||_2^2 (sum_k nu(k)zeta^k)^n,                    (3.7)
```

whose modulus does not tend to zero.  Thus `S` is not mixing.  QED.

The theorem is an annealed statement for the deterministic p.m.p. skew
product.  It does not assert a quenched multiple-mixing limit for almost
every fixed clock environment.

---

## 4. Conditional regeneration and finite-state Markov-additive clocks

For dependent clocks, an unconditional diffuse law of `Z_n` is not enough.
The required property is a fresh conditional core in each long gap.

### Proposition 4.1 (conditional regenerative criterion)

After deleting fixed endpoint neighborhoods from each of `s` long gaps,
suppose there is a good event `G_N` and a boundary sigma-field such that:

1. conditional on the boundary and `G_N`, the remaining gap sums are
   independent and enter in triangular form as in Lemma 3.1;
2. for every centered `f`,

   ```text
   e_(j,N)(f)=ess sup_(boundary,G_N) max_(epsilon=+-1)
      ||sum_k lambda_(j,N,b)(k)U^(epsilon k)f||_2 ->0; (4.1)
   ```

3. `P(G_N^c)=delta_N->0`, and the base local-cylinder correlation error is
   `beta_N->0`.

Then, for unit-bounded tensor cylinders,

```text
|Corr_S-product|
 <=beta_N+2delta_N+sum_j e_(j,N)(f_j).                 (4.2)
```

The proof is conditional Lemma 3.1 on `G_N`, followed by the trivial bound
on its complement.  Conditional relative-Reiter averaging plus ergodicity of
the relevant subgroup action verifies (4.1).  Conditional diffuseness plus
the twofold-mixing estimate (2.8) is another sufficient condition.

### Proposition 4.2 (finite Markov-additive criterion)

Let `(Y_n)` be a stationary primitive finite-state Markov chain with
transition matrix `Q`, and label every allowed edge by an integer `a(u,v)`.
Put

```text
M_z(u,v)=Q(u,v)z^(a(u,v)),                              (4.3)

E={z in T: spectral_radius(M_z)=1}.                    (4.4)
```

If the spectral measure of every centered `T`-observable gives `E` mass
zero, then the associated Markov-additive skew product is mixing of all
orders.

Indeed, for endpoint states `u,v`, the long-gap fiber kernel is

```text
K_m^(u,v)(U)=[M_U^m](u,v).                             (4.5)
```

The spectral theorem gives

```text
||K_m^(u,v)(U)f||_2^2
 =integral |[M_z^m](u,v)|^2 dsigma_f(z).               (4.6)
```

Off `E` the integrand tends to zero, and it is bounded by one.  There are
only finitely many endpoint pairs, so dominated convergence is uniform in
them.  Strip the fixed cylinder neighborhoods, condition on endpoint states,
and peel the last gap.  The constant part is handled by
`Q^m(u,v)->pi(v)`, and recursion proves all orders.

Equality in Perron--Frobenius's triangle inequality says that `z in E`
exactly when there are phases `gamma(u)` and `lambda` such that

```text
z^(a(u,v))=lambda gamma(u)^(-1)gamma(v)                (4.7)
```

on every allowed edge.  In particular, if two allowed paths of the same
length and with the same endpoints have label sums differing by `Delta`,
then every `z in E` satisfies `z^Delta=1`.  Thus one nonzero such difference
makes `E` finite, and weak mixing of `T` is sufficient.  If the gcd of all
such differences is one, ergodicity of `T` is sufficient.  If there are no
differences, the edge label has the affine-coboundary form

```text
a(u,v)=c+b(u)-b(v),                                    (4.8)
```

and the skew product is conjugate to `T^c times sigma`; there is then no
random-time upgrade.

### Theorem 4.3 (finite-roof stationary renewal clock)

Let `(tau_j)_(j in Z)` be iid with a finite nonconstant support
`A subset N`.  Form the probability tower

```text
Y={(omega,r):0<=r<tau_0(omega)}                       (4.9)
```

with normalized counting measure along the roof and unit-time map

```text
sigma_tau(omega,r)=
  (omega,r+1),             r+1<tau_0(omega),
  (shift omega,0),         r+1=tau_0(omega).           (4.10)
```

Let `eta(omega,r)=1` on a top crossing and zero otherwise, and define

```text
S_tau(x,y)=(T^(eta(y))x,sigma_tau y).                  (4.11)
```

Put `g=gcd A` and `d=gcd(A-A)`.  Then:

```text
g>1  => sigma_tau, and hence S_tau, is not mixing;

g=1  => [S_tau mixing iff T^d ergodic],
         and in this case S_tau mixes of all orders.   (4.12)
```

#### Proof

Use states `(a,r)`, `a in A`, `0<=r<a`.  This is a finite Markov chain; it
is primitive exactly when `g=1`.  Its additive label is the top-crossing
indicator.  A unit-circle twisted transition matrix has spectral radius one
exactly when there is `lambda in T` with

```text
lambda^a=z for every a in A.                           (4.13)
```

When `g=1`, this is equivalent to `z^d=1`.  Proposition 4.2 and the spectral
argument of Lemma 2.1 prove sufficiency and all orders.  If `T^d` is not
ergodic, the corresponding root-of-unity eigenvector, multiplied by the
appropriate level phase `lambda^r`, is an eigenfunction of `S_tau`, proving
necessity.  If `g>1`, the level modulo `g` is already a base eigenfunction.
QED.

For an infinite roof alphabet, a safe extension is: assume finite mean so
that the stationary renewal probability exists, assume the renewal base is
mixing, and verify the conditional bridge-Reiter estimates in Proposition
4.1.  Suitable uniform lattice local-limit hypotheses do this.  The word
"renewal" alone is insufficient: an infinite-mean roof need not have a
stationary probability, and a periodic roof has an immediate eigenvalue.

If instead the clock base shifts the iid **list** of positive gaps and the
increment is `xi=tau_0`, this is simply Theorem 3.2.  Its relevant lattice is
`gcd(A-A)`, not `gcd A`.

---

## 5. The `{0,1}` marker section and the failure of inducing

Fix `0<p<1`, let `omega_j` be iid Bernoulli-`p`, and put

```text
S_p(x,omega)=(T^(omega_0)x,sigma omega).               (5.1)
```

The increment difference span is one, so Theorem 3.2 gives

```text
T ergodic => S_p mixes of all orders.                  (5.2)
```

Let

```text
C=X times {omega_0=1},
r(omega)=min{n>=1:omega_n=1}.                          (5.3)
```

On `C`,

```text
omega_0=1, omega_1=...=omega_(r-1)=0,
sum_(j=0)^(r-1)omega_j=1.                              (5.4)
```

Therefore the first-return map is exactly

```text
(S_p)_C(x,omega)=(Tx,sigma^(r(omega))omega).           (5.5)
```

Under the conditional measure `beta_p(.|omega_0=1)`, the successive forward
and backward inter-marker gaps are independent with

```text
P(L=n)=p(1-p)^(n-1),             n>=1.                 (5.6)
```

Coding by the two-sided gap sequence conjugates the second coordinate in
(5.5) to the Bernoulli shift `theta` on `N^Z`.  Hence

```text
(S_p)_C isomorphic to T times theta.                   (5.7)
```

Since `T` is a factor of (5.7),

```text
(S_p)_C mixes of order r iff T mixes of order r.       (5.8)
```

The reverse implication uses that a product of two order-`r` mixing systems
is order-`r` mixing.

Take `T` to be an irrational circle rotation.  It is ergodic, so `S_p` is
mixing of all orders by (5.2), while `(S_p)_C` is not even twofold mixing by
(5.7).  Thus no theorem transfers mixing, let alone multiple mixing, from
`S_p` to this independent marker section.

Unbounded geometric returns are not the issue.  In Theorem 4.3 take roofs
`A={1,2}` with both probabilities positive.  Then `g=d=1`, so the unit-time
renewal skew product is all-orders mixing for the same irrational rotation.
Its zero-level section has return time in `{1,2}` and induced map
`T times theta`, where `theta` is the Bernoulli shift on the iid roof list.
It is again nonmixing.  Inducing fails even for a base-only section with a
uniformly bounded return time.

For a twofold mixing `T`, (5.2) is automatic and (5.7) is twofold mixing.
Asserting that the special independent-marker structure upgrades (5.7) to
all orders would assert that `T` is mixing of all orders.  It is therefore
equivalent in strength to the target, not a consequence of the forward
randomization theorem.

There is also a quantifier mismatch.  If

```text
R_k=L_0+...+L_(k-1),                                  (5.9)
```

then

```text
S_p^(R_k(omega))(x,omega)=(T^k x,sigma^(R_k)omega).   (5.10)
```

But (5.10) uses a stopping time depending on `omega`.  Multiple mixing of
`S_p` controls fixed deterministic times, not the random tuple
`(R_(k_i)(omega))`.  Decomposing (5.10) over cells `R_(k_i)=m_i` introduces
moving cell indicators and the vanishing normalizations computed next.

---

## 6. What deterministic-time information the random clock really gives

Let `0=n_0<n_1<...<n_s`, put `q_j=n_j-n_(j-1)`, and for the marker clock let

```text
K_j=sum_(t=n_(j-1))^(n_j-1)omega_t.
```

Then the `K_j` are independent `Bin(q_j,p)` variables.  For bounded fiber
functions define

```text
c(k_1,...,k_s)
 =integral f_0(x) product_(j=1)^s
    f_j(T^(k_1+...+k_j)x) dmu(x).                      (6.1)
```

The exact randomized correlation is

```text
integral product_(j=0)^s f_j o S_p^(n_j)
 =sum_(k_1=0)^q_1 ... sum_(k_s=0)^q_s
    product_j [C(q_j,k_j)p^(k_j)(1-p)^(q_j-k_j)]
    c(k_1,...,k_s).                                    (6.2)
```

Thus all-orders mixing of `S_p` gives a product-binomial average, not a
pointwise deterministic correlation.

### 6.1 The strongest automatic positivity: a square average

Assume the `f_j` are centered.  On `X times X`, use

```text
F_j(x,y)=f_j(x) conjugate(f_j(y)).                     (6.3)
```

The transformation `T times T` is mixing when `T` is twofold mixing, so the
same random-gap theorem applied with one **shared** clock gives

```text
A(q_1,...,q_s)
 :=sum_(k_1,...,k_s) product_j Bin_(q_j,p)(k_j)
      |c(k_1,...,k_s)|^2
 ->0                                                   (6.4)
```

as every `q_j->infinity`.  This removes cancellation completely.

For a target `k*` of positive weight `w_q(k*)`, positivity yields only

```text
|c(k*)|^2 <= A(q)/w_q(k*).                             (6.5)
```

If `k_j*=pq_j+O(1)`, Stirling's formula gives

```text
w_q(k*) asymp_p product_j q_j^(-1/2).                 (6.6)
```

Thus (6.5) needs

```text
A(q)=o(product_j q_j^(-1/2)),                          (6.7)
```

whereas (6.4) supplies only `o(1)`.  At the endpoint `k_j*=q_j`,

```text
w_q(k*)=p^(sum_j q_j),                                (6.8)
```

and an exponential rate is necessary.  Positivity is genuine but does not
repair the normalization.

For return times, (5.6) gives

```text
P(R_k=m)=C(m-1,k-1)p^k(1-p)^(m-k),       m>=k.        (6.9)
```

Its maximal atom is `asymp_p k^(-1/2)`.  Conditioning a deterministic
`S_p`-time on exactly the `k`-th return therefore has the same square-root
loss per independent gap.

### 6.2 Exact fixed-`p` inversion

For a bounded scalar sequence `a=(a_k)_(k>=0)`, set

```text
b_n=sum_(k=0)^n C(n,k)p^k q^(n-k)a_k,
q=1-p.                                                (6.10)
```

The binomial transform has the exact inverse

```text
a_n=p^(-n)sum_(k=0)^n C(n,k)(-q)^(n-k)b_k.            (6.11)
```

The `l1` norm of the inverse row is

```text
p^(-n)(1+q)^n=((2-p)/p)^n.                            (6.12)
```

Thus qualitative convergence `b_n->0` is far too weak: inversion is
exponentially ill-conditioned.  Fourier language says the same thing.  The
one-step multiplier

```text
phi_p(z)=q+pz                                          (6.13)
```

is raised to the `n`-th power; division by `phi_p^n` exponentially amplifies
frequencies where `|phi_p|<1`, and at `p=1/2` the multiplier even vanishes at
`z=-1`.

There is nevertheless a valid positive theorem.

### Lemma 6.1 (quantitative binomial deconvolution)

If `p>1/2` and

```text
|b_k|<=C rho^k for every k,             rho<2p-1,     (6.14)
```

then

```text
|a_n|<=C ((q+rho)/p)^n ->0.                            (6.15)
```

#### Proof

Insert (6.14) in (6.11) and sum the binomial expansion:

```text
|a_n|<=Cp^(-n)sum_k C(n,k)q^(n-k)rho^k
      =C((q+rho)/p)^n.                                (6.16)
```

The base is less than one exactly when `rho<2p-1`.  QED.

Coordinatewise inversion gives the multigap version

```text
a_nvec=p^(-|nvec|_1)
 sum_(0<=kvec<=nvec) product_j
   C(n_j,k_j)(-q)^(n_j-k_j)b_kvec.                    (6.17)
```

Consequently a bound `|b_kvec|<=C rho^(|kvec|_1)` with the same threshold
forces

```text
|a_nvec|<=C((q+rho)/p)^(|nvec|_1).                    (6.18)
```

This is a legitimate deterministic-time route, not a uniformity
restatement.  But qualitative twofold mixing gives no exponential rate for
the spectral integrals (2.3), and the all-orders conclusion for `S_p` gives
no such bound on `b`.  Boundary faces in (6.17) would additionally require
compatible quantitative lower-order estimates.

### 6.3 A second positive route: an atom tending to one

Let `p_n->1`, let `B_n` have law `Bin(n,p_n)`, and let `|a_k|<=M`.  Then

```text
|a_n-Ea_(B_n)|
 <=2M(1-p_n^n).                                       (6.19)
```

Hence

```text
n(1-p_n)->0 and Ea_(B_n)->0   =>   a_n->0.            (6.20)
```

This is another genuine deconvolution mechanism.  It uses a triangular
family of clocks whose deterministic path has asymptotic mass one.  It is
not supplied by Theorem 3.2.  In the regime of (6.20), for every `z in T`,

```text
|(1-p_n)+p_n z|^n ->1,                                (6.21)
```

so the strong random-gap annihilation in (2.3) disappears.  Conversely, a
fixed `p<1` gives enough spread for (2.3) but makes the endpoint atom `p^n`
exponentially small.  The two requirements occupy disjoint regimes.

---

## 7. Sparse stresses, dependence, and signed clocks

### 7.1 A sparse delta survives every binomial smoothing test

Let

```text
a_k=1_(k is a power of 2).                             (7.1)
```

For every fixed `0<p<1`,

```text
E a_(Bin(n,p)) ->0.                                   (7.2)
```

Indeed, a fixed proportional central interval about `pn` contains only
boundedly many powers of two.  Every binomial atom is `O_p(n^(-1/2))`, and
the probability outside that interval is exponentially small.  Yet
`a_(2^j)=1` for every `j`.

Products of (7.1) give multigap arrays with unit values on separated tuples
and vanishing product-binomial averages, including the positive square
average (6.4).  This is a scalar stress, not an alleged correlation array of
a mixing transformation.  It proves that convolution averaging, positivity,
and local limits alone cannot exclude the sparse geometry at issue in the
Rokhlin problem.

### 7.2 Signed increments and the exact lattice obstruction

Take `T` to be the flip on two points and let `nu` be fair on `{-1,1}`.
Then `T` is ergodic but `d=2` and `T^2` is not ergodic.  If `h` is the sign
eigenfunction,

```text
h(T^(Z_n)x)=(-1)^n h(x),                              (7.3)
```

so the skew product is not mixing.  This shows why mere ergodicity is not
enough for a parity-supported signed clock.  A twofold mixing `T` has no such
finite eigenvalue, so all signed nondegenerate iid laws are covered by
Theorem 3.2.

The proof handles arbitrary signed **time tuples** by Section 1 and arbitrary
signed **increments** by the spectral/Reiter lemmas.  What it does not allow
is a dependent construction in which the same fresh block enters twice with
opposite signs and cancels.

### 7.3 A nondegenerate marginal is not conditional regeneration

On a Bernoulli base choose a nonconstant integer-valued `b` and set

```text
xi=b o sigma-b.                                       (7.4)
```

The one-step marginal can be highly spread out, but

```text
Z_n=b o sigma^n-b.                                    (7.5)
```

The map

```text
Phi(x,omega)=(T^(-b(omega))x,omega)                   (7.6)
```

conjugates the skew product to `id_X times sigma`.  It is not even ergodic
when `X` is nontrivial, regardless of how mixing `T` is.  Thus unconditional
diffuseness of the cocycle law cannot replace the conditional fresh-core
hypothesis in Proposition 4.1.

### 7.4 The degenerate clock is exactly the original problem

If `nu=delta_c`, then

```text
S=T^c times sigma.                                    (7.7)
```

For `c=1`, an assertion that twofold mixing of `T` makes `S` mixing of all
orders is precisely the unrestricted Rokhlin multiple-mixing assertion for
`T`.  The non-Dirac assumption in Theorem 3.2 is therefore essential, not a
technical omission.

---

## 8. Persistent atoms force the nonsmoothing branch

R-296 supplies a useful global dichotomy.  Let a mixing probability base
carry an arbitrary measurable integer cocycle `Z_n`.  If for some fixed
finite `K subset Z`, some `t_m in Z`, and `|n_m|->infinity`,

```text
P{Z_(n_m)-t_m in K}>=delta>0,                          (8.1)
```

then the increment is cohomologous to a constant:

```text
xi=c+b o sigma-b.                                     (8.2)
```

Conversely (8.2) produces a persistent atom whenever `b` has an atom.  In
the complementary case every translate of every fixed finite window has
mass tending uniformly to zero.

For (8.2), the conjugacy (7.6) sends the scenery skew product to

```text
T^c times sigma.                                      (8.3)
```

Therefore the only stationary mixing-clock mechanism that could keep a
uniformly positive conditioning atom is precisely the branch in which
random smoothing has disappeared.  If the cocycle is genuinely smoothing,
the selector normalization must diverge.  If it is tight enough for stable
conditioning, all-orders mixing of the skew product already requires the
corresponding all-orders property of `T^c`.

This dichotomy also explains why renewal atoms and local limits do not give a
third regime.  Local limits quantify the vanishing atom, normally at
`n^(-1/2)` scale.  A nonvanishing finite-window atom triggers (8.2), not a
better deconvolution theorem.

---

## 9. Weak finite-name approximation versus `bar d`

Fix a finite measurable partition `P` of `X`.  Let

```text
X_n=P(T^n x),
Y_n^(p)=P(T^(Z_n(omega))x)                            (9.1)
```

be respectively the ordinary `T`-name and the fiber name in the marker skew
product.  For a fixed finite interval `[-L,L]`, if every marker increment
used in that interval equals one, then the two names agree throughout the
interval.  Hence their block laws satisfy

```text
d_TV(Law(Y_[-L,L]^(p)),Law(X_[-L,L]))
 <=1-p^(2L) <=2L(1-p).                                (9.2)
```

Thus `Y^(p)` converges weakly, in all finite-name distributions, to the
ordinary `T` process as `p->1`.  Every `Y^(p)` is all-orders mixing whenever
`T` is ergodic.  This is an explicit realization of the weak-topology
phenomenon audited in R-401.

The obvious common-`x`, common-clock finite-window coupling is not a
stationary joining of the two processes.  Under a one-step diagonal shift,
the ordinary name advances by one while the random name advances by
`omega_0`; the relative displacement changes by `omega_0-1`.  The centered
block couplings used in (9.2) therefore do not form a consistent stationary
coupling.

There is also an exact lower bound if `P` witnesses a failure of order `r`.
Suppose atoms `A_1,...,A_r` of `P` and separated tuples `n^(m)` satisfy

```text
|P(X_(n_1^(m)) in A_1,...,X_(n_r^(m)) in A_r)
   -product_i P(X_0 in A_i)| >=delta                  (9.3)
```

along a subsequence.  Fix `p<1`.  Since `Y^(p)` mixes of all orders, its
corresponding correlation along the same tuples tends to the product.  If
`J` is any stationary joining of `X` and `Y^(p)` and

```text
epsilon=J{X_0!=Y_0^(p)},                              (9.4)
```

then stationarity and a union bound give, for every tuple,

```text
|P_X(intersection_i{X_(n_i) in A_i})
 -P_Y(intersection_i{Y_(n_i) in A_i})|
 <=r epsilon.                                         (9.5)
```

Letting `m->infinity` in (9.3)--(9.5) yields

```text
epsilon>=delta/r.                                     (9.6)
```

Taking the infimum over stationary joinings proves

```text
bar_d(X,Y^(p))>=delta/r                               (9.7)
```

for every `p<1`.  Thus, conditional on a genuine defect, these weak
approximants stay a fixed positive `bar d` distance away.  This is the
concrete R-401 closure obstruction.  Producing stationary couplings with
`bar d->0` would itself force the missing multiple-mixing conclusion.

---

## 10. Registry verdict

1. **Forward theorem.**  A nondegenerate iid integer time change upgrades
   `T^d`-ergodicity to all-orders mixing of the skew product.  The exact
   cylinder error is the sum of one-gap spectral norms in (3.5).  No higher
   correlation, drift, moment, or local-limit hypothesis on `T` is used.
2. **Regeneration theorem.**  Conditional fresh gap cores satisfying (4.1)
   give the same upgrade.  Finite-state Markov-additive and finite-roof
   renewal clocks have a complete twisted-matrix criterion; periodic roofs,
   affine cocycles, and dependent cancellations are explicit obstructions.
3. **Inducing/factor frontier.**  The `{0,1}` marker return map is exactly
   `T times` a Bernoulli shift.  Ambient multiple mixing does not transfer to
   it, even with an independent section and bounded return times.  A transfer
   restricted to twofold mixing induced factors is target-equivalent.
4. **Strongest positive information.**  Shared-clock randomization gives the
   nonnegative mean-square average (6.4).  A target cell can be recovered if
   that average beats its local-limit mass, if fixed-`p` randomized defects
   obey the exponential threshold in Lemma 6.1, or if a triangular endpoint
   atom tends to one.  None follows from qualitative twofold mixing.
5. **Exact obstruction.**  Genuine smoothing makes every fixed target atom
   vanish and permits sparse delta spikes.  Persistent atoms force an affine
   coboundary and conjugate the skew product to `T^c times sigma`, returning
   the original problem.
6. **Topology audit.**  The all-orders random-time systems converge to the
   original finite-name laws only weakly.  A genuine order-`r` defect gives
   the explicit stationary-coupling lower bound `bar d>=delta/r`.

Status: completed as a forward randomization theorem and a quantified
deconvolution/inducing obstruction.  No unrestricted deterministic-time
order descent is claimed.
