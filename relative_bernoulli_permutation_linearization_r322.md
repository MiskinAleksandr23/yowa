# R-322: relative-Bernoulli and permutation-cocycle linearization

## 0. Scope and verdict

Fix one bad separated `r`-correlation of a mixing automorphism `T`.  This
round asks whether a standard probability extension can turn that nonlinear
correlation into a coefficient of **two fixed** observables, while mixing of
the extension is proved using only twofold mixing of `T` and an explicit
mixing fiber.

For the requested conclusion the answer is no.  There is a short absolute
obstruction, and the explicit architectures show exactly where it enters.

1. A relative Bernoulli phase extension reproduces every row exactly as an
   `r`-linear moment of fixed role observables.  It is mixing exactly when
   `T` is mixing.  The two blocks obtained by splitting that moment still
   depend on the row.
2. An iid row selector gives an exact weighted row average at time zero.  At
   remote time `k` its coefficient is one ordinary coefficient
   `<f_0,U_T^k Q_pi>`, so it vanishes by twofold mixing.
3. A finite permutation clock routes prescribed rows exactly only in a
   periodic, hence nonmixing, fiber.  Adding an aperiodic Markov refresh gives
   a mixing invertible fiber, but the coherent route has the exact multiplier
   `(1-epsilon)^k`.
4. On `N` disjoint destination cells, a one-anchor `L^2` encoder has a sharp
   `N^(-1/2)` mass budget.  If both endpoints are separately tagged, the
   budget is `N^(-1)`.  Countably many escaping cells therefore cannot carry
   a uniform positive multiplier.
5. In an integer clock skew, exact row alignment is the zero-displacement
   event.  The exact skew mixing criterion forces the displacement to escape
   in probability, so the mass of every fixed alignment window tends to
   zero.  Making alignment a coboundary exposes an invariant copy of the
   source.
6. A Gaussian fiber gives the same Hilbert-space alternative: its Gaussian
   automorphism is mixing exactly when the first-chaos representation is
   `C_0`; a nonvanishing fixed coefficient along the proposed lags says
   precisely that it is not `C_0`.

The Bernoulli construction is a genuine positive nonlinear lift, but none of
these mechanisms is a linearization into two fixed vectors with an
unattenuated top-order defect.  This is a narrow relative-fiber and clock
audit; it does not attempt the broad architecture classification reserved in
R-318.

---

## 1. Input and the absolute two-point obstruction

Let `(X,mu,T)` be an invertible probability system, write `U h=h o T`, and
take bounded functions `f_0,...,f_(r-1)`.  After a common translation of each
row put

```text
n_0(m)=0,
q_m=product_(i=1)^(r-1) U^(n_i(m))f_i,
c_m=<f_0,q_m>.                                        (1.1)
```

Here `<a,b>=int conjugate(a)b dmu`.  At a least failed order, multilinear
centering and mixing of every proper subfamily reduce the failure to bounded
centered `f_i` for which (1.1) itself is the top-order defect.  We use that
standard reduction and, on a bad subsequence, assume

```text
|c_m|>=delta>0.                                       (1.2)
```

The row times are pairwise separated, but the first theorem does not need
that fact.

**Theorem 1.1 (fixed-coefficient obstruction).**  Let `S` be any mixing
probability automorphism, let `F,G in L^2(S)`, and let `|k_m|->infinity`.
Then

```text
Cov(F,U_S^(k_m)G)
=<F-int F,U_S^(k_m)(G-int G)> ->0.                    (1.3)
```

Consequently there are no fixed `F,G`, no `eta>0`, and no such lags for
which

```text
|Cov(F,U_S^(k_m)G)| >= eta |c_m|                     (1.4)
```

on infinitely many `m`.  In particular equality with `c_m`, or equality up
to a fixed nonzero multiplier, is impossible.

**Proof.**  Equation (1.3) is the definition of twofold mixing, extended
from bounded functions to `L^2` by truncation.  Equations (1.2)--(1.4) are
incompatible.  QED.

If raw, uncentered correlations are used, a constant coefficient can merely
reproduce the product of the means.  It does not encode the defect.  Thus
covariance is the type-correct formulation of the proposed linearization.
Notice also that Theorem 1.1 does not use the extension property: it applies
to every candidate mixing `S`.

---

## 2. The exact relative-Bernoulli lift is nonlinear

Normalize first so that `|f_i|<=1`.  For `z` in the closed complex unit disk
and `u` uniform on `[0,1]`, define

```text
Phi(z,u)= exp(i arg z),   0<=u<=(1+|z|)/2,
          -exp(i arg z), otherwise,                    (2.1)
```

with `arg 0=0`.  Then

```text
|Phi(z,u)|=1,             int_0^1 Phi(z,u)du=z.         (2.2)
```

Let

```text
Omega=[0,1]^(Z times {0,...,r-1}),
S_B=T times sigma,                                       (2.3)
v_i(x,omega)=Phi(f_i(x),omega_(0,i)).                    (2.4)
```

The role coordinate makes all fiber variables used below independent, even
if two source times accidentally coincide.

**Proposition 2.1 (exact phase lift).**  For every integer tuple
`t_0,...,t_(r-1)`,

```text
int product_i U_(S_B)^(t_i)v_i d(mu times lambda)
 =int product_i U_T^(t_i)f_i dmu.                       (2.5)
```

Moreover `S_B` is mixing if and only if `T` is mixing.

**Proof.**  Condition on `x` and integrate the independent role-time fiber
coordinates using (2.2); this gives (2.5).  The Bernoulli shift is mixing,
so the product is mixing when `T` is.  Conversely `T` is a factor of `S_B`.
QED.

Thus every bad row is retained with no attenuation.  However, after singling
out role zero, its Hilbert form is

```text
c_m=<conjugate(v_0),
        product_(i=1)^(r-1)U_(S_B)^(n_i(m))v_i>.        (2.6)
```

The right vector in (2.6) depends on `m`.  Any split of the roles gives two
bounded vectors of fixed norm, and at least one contains moving internal
gaps.  If a
stationarization made them `F` and `U_(S_B)^(k_m)G` with fixed `F,G`,
Theorem 1.1 would force (2.6) to zero.  The relative Bernoulli extension
therefore solves the multilinear lift and not the fixed two-point problem.

There is an equally explicit selector calculation.  Let `pi` be a
probability law on a countable row set, let `L_j` be iid with law `pi`, and
put

```text
Q(omega,x)=q_(L_0(omega))(x),
Q_pi=sum_m pi_m q_m.                                   (2.7)
```

On the product extension `T times sigma`, for every integer `k`,

```text
<f_0,U_(T times sigma)^k Q>
 =<f_0,U_T^k Q_pi>.                                    (2.8)
```

At `k=0` this is `sum_m pi_m c_m`.  At remote times its centered version
tends to zero by twofold mixing of `T`.  Independent scenery remembers the
row distribution, not the absolute row which the lag is supposed to select.

---

## 3. An invertible permutation/Markov fiber and its exact criterion

Let `K` be a finite set, let `q` be a probability law on `Sym(K)`, and let
`eta=(eta_j)_(j in Z)` be iid with law `q`.  On
`Sym(K)^Z times K`, with counting probability on `K`, define

```text
R_q(eta,a)=(sigma eta,eta_0 a).                         (3.1)
```

This map is invertible:

```text
R_q^(-1)(eta,a)=(sigma^(-1)eta,eta_(-1)^(-1)a).         (3.2)
```

The state coordinate has doubly stochastic transition matrix

```text
P(a,b)=q{p:p a=b}.                                     (3.3)
```

**Proposition 3.1 (finite permutation criterion).**  The system `R_q` is
mixing if and only if

```text
P^k(a,b)->1/|K|       for every a,b,                    (3.4)
```

equivalently, `P` is primitive.  Hence the genuine extension

```text
S=T times R_q                                           (3.5)
```

is mixing if and only if `T` is mixing and `P` is primitive.

**Proof.**  Functions of the state give necessity of (3.4).  For two fiber
cylinders separated by `k`, all permutation coordinates away from the two
ends are independent; their only common datum is the Markov state bridge,
whose kernel is `P^(k-O(1))`.  Equation (3.4) gives mixing on a dense
cylinder algebra.  The product criterion in (3.5) is then immediate, and
each factor supplies necessity.  QED.

For observables depending only on the current state and on `x`, write
`F(a,x)=F_a(x)` and `G(a,x)=G_a(x)`.  The complete coefficient formula is

```text
<F,U_S^kG>
 =1/|K| sum_(a,b in K)P^k(a,b)<F_a,U_T^kG_b>,          (3.6)
```

for `k>=0`; negative times have the reversed stationary kernel.  Formula
(3.6) displays both losses: a route has Markov mass, and every destination
function receives the common base translate `U_T^k`.

For a deterministic finite cocycle over `T`,

```text
S_p(x,a)=(Tx,p(x)a),                                   (3.7)
```

there is a similarly exact criterion.  If
`p_k(x)=p(T^(k-1)x)...p(x)` and `rho(p)h(a)=h(pa)`, then `S_p` is mixing if
and only if `T` is mixing and

```text
int_X <A(x),rho(p_k(x))B(T^kx)>_(l^2_0(K)) dmu(x)->0   (3.8)
```

for every `A,B in L^2(X;l^2_0(K))`.  This follows by decomposing the finite
fiber into constants and `l^2_0(K)`.  Thus twofold mixing of `T` alone does
not make an arbitrary permutation cocycle mixing; condition (3.8) is the
additional relative weak-mixing requirement.

---

## 4. Finite adversarial model: cycle, refresh, and exact attenuation

Take `K=Z/NZ`, let `C(a)=a+1`, and prescribe `N` bounded row products
`q_0,...,q_(N-1)`.  In the deterministic cycle fiber put

```text
F_N(a,x)=sqrt(N) 1_{a=0} f_0(x),
G_N(a,x)=U_T^(-a)q_a(x).                               (4.1)
```

Then

```text
||F_N||_2=||f_0||_2,
||G_N||_2^2=N^(-1)sum_a||q_a||_2^2,                   (4.2)
```

and (3.6) gives, for `0<=m<N`,

```text
<F_N,U_(T times C)^mG_N>=N^(-1/2)c_m.                 (4.3)
```

Multiplying `G_N` by `sqrt(N)` removes the attenuation, but its squared norm
becomes `sum_a||q_a||_2^2`, which is at least of order `N` when
`|c_a|>=delta`.  The unscaled `N^(-1/2)` is attained and is therefore the
sharp one-anchor tag budget.  The cycle itself is periodic and nonmixing.

Now choose at each step the permutation `C` with probability `1-epsilon`
and a uniformly random power `C^j` with total probability `epsilon`.  Its
state transition is

```text
P_epsilon=(1-epsilon)C+epsilon J,
J(a,b)=1/N.                                            (4.4)
```

For every `epsilon>0` it is primitive, and

```text
P_epsilon^k=(1-epsilon)^k C^k
 +(1-(1-epsilon)^k)J.                                  (4.5)
```

Consequently the same fixed observables have the exact coefficient

```text
<F_N,U_(T times R_q)^mG_N>
=N^(-1/2)[
   (1-epsilon)^m c_m
  +(1-(1-epsilon)^m)N^(-1)
      sum_a <f_0,U_T^(m-a)q_a>].                       (4.6)
```

The first term is the coherent cyclic route.  Its excess mass is exactly
`(1-epsilon)^m`.  The second term has forgotten the requested destination;
for fixed `N` it tends to zero by twofold mixing of `T`.  Thus

```text
epsilon=0: exact persistent routing, periodic nonmixing fiber;
epsilon>0: invertible mixing fiber, route survival ->0.                 (4.7)
```

Taking `epsilon` small can imitate the clock on any fixed finite horizon,
but the system or its mixing modulus then depends on that horizon.  It does
not give one mixing extension at lags tending to infinity.

---

## 5. The `L^2` and stationary-mass ledger

The preceding `N^(-1/2)` loss is not an artifact of equal atoms.  Let a
stationary Markov/permutation label have law `pi`, fix a source cell `i`,
and let `j_1,...,j_N` be distinct destination cells.  Suppose the intended
row sector of the observables is

```text
F=alpha 1_{L_0=i}f_0,
G|_{L_0=j_m}=beta_m U_T^(-k_m)q_m.                    (5.1)
```

Its routed contribution at time `k_m` is

```text
R_m=pi_i P^(k_m)(i,j_m) conjugate(alpha) beta_m c_m.  (5.2)
```

Stationarity gives

```text
pi_i P^k(i,j)<=min(pi_i,pi_j)<=sqrt(pi_i pi_j).        (5.3)
```

Put

```text
A=sqrt(pi_i)|alpha| ||f_0||_2,
B_m=sqrt(pi_(j_m))|beta_m| ||q_m||_2.                  (5.4)
```

By Cauchy--Schwarz and (5.3),

```text
|R_m|<=A B_m,
sum_(m=1)^N B_m^2<=||G||_2^2.                         (5.5)
```

Therefore

```text
min_(1<=m<=N)|R_m| <= A||G||_2/sqrt(N).               (5.6)
```

If every `|c_m|>=delta` and the routed term is required to dominate
`eta|c_m|`, then

```text
||G||_2 >= eta delta sqrt(N)/A.                        (5.7)
```

For countably many distinct destination cells, `B_m->0`; no fixed `L^2`
decoder has a uniform routed signal.  If row `m` also uses a distinct source
cell with component norm `A_m`, then

```text
min_m A_mB_m
 <=N^(-1)(sum_m A_m^2)^(1/2)(sum_m B_m^2)^(1/2),      (5.8)
```

which is the two-tag `N^(-1)` budget.  Equal tags attain both finite bounds.

The mass statement is equally simple: in a probability law, distinct atoms
have `pi_(j_m)->0`.  Compensating them by `pi_(j_m)^(-1/2)` spends a constant
amount of squared norm per row; compensating by `pi_(j_m)^(-1)` is worse.
This is the standard probability version of the rare-tag barrier.

---

## 6. Clock skews: the exact displacement alternative

The only elementary way to cancel the common translate in (3.6) is to let a
clock apply variable powers of `T`.  This construction uses `T` as a fiber
action; unless the clock is identically one, it is not literally an
extension having `T` as a factor.  It is included because it is the natural
permutation/Markov routing repair.

Let `R` preserve `(Omega,P)`, let `a:Omega->Z`, and define

```text
S_a(omega,x)=(Romega,T^(a(omega))x),
A_k(omega)=sum_(j=0)^(k-1)a(R^jomega)                 (6.1)
```

for `k>0`, with the analogous signed sum for negative `k`.

**Proposition 6.1 (exact skew mixing criterion).**  If `T` is nontrivial
and mixing, then `S_a` is mixing if and only if

```text
R is mixing and |A_k|->infinity in probability        (6.2)
```

in both time directions.

Sufficiency follows by testing base/fiber simple tensors: outside a fixed
finite set of powers, twofold mixing of `T` makes the fiber coefficient
small, while (6.2) removes the finite set.  Necessity of base mixing follows
from the base factor.  If `A_k` has positive mass in a fixed finite set, a
Rokhlin-set test in the nontrivial source gives a nonvanishing centered
coefficient.  This is the standard integer-skew criterion recorded in
R-100.

For a row selector `J`, a potential `b:Omega->Z`, and bounded scalars
`alpha,beta`, put

```text
calF(omega,x)=alpha(omega)U_T^(b(omega))f_0(x),
calG(omega,x)=beta(omega)
 product_(i=1)^(r-1)U_T^(b(omega)+n_i(J(omega)))f_i(x),
Gamma_m(d)=<f_0,product_(i=1)^(r-1)
                    U_T^(d+n_i(m))f_i>.               (6.3)
```

Direct substitution gives the complete formula

```text
<calF,U_(S_a)^kcalG>
=int conjugate(alpha(omega))beta(R^komega)
 Gamma_(J(R^komega))(D_k(omega))dP(omega),
D_k=A_k+b o R^k-b.                                    (6.4)
```

Exact row alignment is `D_k=0`.  But the endpoint difference
`b o R^k-b` is uniformly tight:

```text
P(|b o R^k-b|>2L)<=2P(|b|>L).                         (6.5)
```

Combining (6.2) and (6.5) yields, for every fixed `K`,

```text
P(|D_k|<=K)
 <=P(|A_k|<=K+2L)+2P(|b|>L) -> 2P(|b|>L),             (6.6)
```

and then `L->infinity` gives

```text
P(|D_k|<=K)->0.                                       (6.7)
```

In particular the exact aligned route has mass tending to zero in every
mixing clock skew.  At the opposite endpoint,

```text
a=b-b o R                                              (6.8)
```

makes `D_k=0` for all `k`, but the gauge change
`(omega,x)|->(omega,T^(b(omega))x)` conjugates `S_a` to
`R times Id_X`.  The retained row lives in an invariant, nonmixing core.

---

## 7. Gaussian fibers do not alter the dichotomy

Let `V` be an orthogonal operator on a real Hilbert space `H`, and let
`Gamma(V)` be its Gaussian automorphism.  Its exact mixing criterion is

```text
Gamma(V) is mixing
 iff <h,V^kg>_H->0 for all h,g in H.                   (7.1)
```

Indeed, on first chaos

```text
<W(h),U_(Gamma(V))^kW(g)>=<h,V^kg>_H,                 (7.2)
```

so the condition is necessary.  Wick's formula proves mixing on every
finite chaos, and chaos approximation proves sufficiency.  Consequently

```text
T times Gamma(V) is mixing
 iff T is mixing and V is C_0.                         (7.3)
```

If the desired defect is inserted as a first-chaos coefficient along
`k_m`, equations (1.2), (7.1), and (7.2) say immediately that the Gaussian
fiber is not mixing.  Putting the rows into orthogonal Gaussian tag vectors
instead gives coefficients `conjugate(alpha_m)beta_m c_m` with
`alpha,beta in l^2`; the finite bounds (5.6)--(5.8) apply verbatim.  Higher
chaoses only replace `V` by symmetric tensor powers, whose fixed
coefficients also vanish under (7.1).  Gaussianization supplies Hilbert
pairings, not a bounded diagonal multiplication map that turns the moving
products `q_m` into one fixed orbit vector.

---

## 8. Final conclusion

The requested package

```text
one invertible probability extension S of T,
mixing of S from twofold mixing of T,
fixed F,G in L^2(S),
|k_m|->infinity,
a fixed positive fraction of the bad defect in
Cov(F,U_S^(k_m)G)                                     (8.1)
```

is internally inconsistent by Theorem 1.1.  The architecture audit is still
useful because it locates the concrete failure:

```text
relative Bernoulli: exact signal remains r-linear;
iid labels:         absolute row identity is averaged;
permutation clock:  exact routing is periodic;
Markov refresh:     coherent route mass decays;
integer skew:       mixing forces displacement escape;
Gaussian fiber:     nondecaying coefficient violates C_0;
countable tags:     compensation exhausts L^2 mass.                  (8.2)
```

Thus this route cannot prove that twofold mixing implies higher-order
mixing.  One must relax at least one of fixedness, a uniform nonzero
multiplier, standard probability `L^2`, or mixing of the constructed
system; relaxing any of them removes the proposed contradiction.
