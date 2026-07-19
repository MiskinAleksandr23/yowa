# R-420: analytic clock interpolation and the moving Bernstein endpoint

## 0. Outcome and theorem-strength verdict

Let `T` be an invertible probability-preserving transformation and let

```text
S_theta(x,omega)=(T^(xi(omega))x,sigma omega)          (0.1)
```

be an iid finite-support clock.  For every arbitrarily signed, pairwise
separated tuple of `S_theta`-times, first pass to a fixed ordering
subsequence and translate its least time to zero.  If the successive gaps
are `q_1,...,q_s`, the correlation of fiber observables is exactly a tensor
Bernstein polynomial in the clock probabilities.  For the `{0,1}` clock,

```text
C_q(p)=sum_(0<=k_j<=q_j)
  product_j [C(q_j,k_j)p^(k_j)(1-p)^(q_j-k_j)] c_q(k), (0.2)
```

where `c_q(k)` is the corresponding deterministic `T`-correlation at
successive increments `k_1,...,k_s`.  The original deterministic tuple is
the all-one vertex:

```text
C_q(1)=c_q(q_1,...,q_s).                              (0.3)
```

For a general finite support the same statement is a multi-homogeneous
simplex-Bernstein identity.  Odds coordinates give an ordinary polynomial;
an exponential tilt of a signed support gives a Laurent-polynomial
numerator.  These are exact identities, not asymptotic approximations.

R-406 says that every fixed genuinely smoothing `{0,1}` parameter
`0<p<1` makes `S_p` mixing of all finite orders whenever `T` is ergodic.
For an arbitrary non-Dirac finite-support clock, twofold mixing of `T` is
more than enough.  Therefore (0.2) converges to the product correlation for
every fixed interior parameter.  This does **not** recover (0.3).  The
Bernstein degree

```text
Q=q_1+...+q_s -> infinity                              (0.4)
```

moves with the row, and the desired coefficient is the moving endpoint
coefficient.  The elementary family

```text
L+delta p^Q                                           (0.5)
```

has bounded nonnegative Bernstein coefficients, converges to `L` for every
`p<1`, is completely monotone after `p=e^(-t)`, and retains endpoint value
`L+delta`.  Tensor products give the same obstruction for finitely many
independent gap parameters.  Total positivity of the Bernstein basis does
not help: (0.5) is one of its positive extreme columns.

There are two exact rate-free endpoint theorems, but neither is supplied by
the stationary iid construction.

1. If the polynomial family is normal on one fixed complex neighborhood
   which contains both an interior uniqueness set and the vertex `p=1`,
   Montel plus uniqueness gives locally uniform convergence through the
   vertex and hence (0.3).  Bounded Bernstein coefficients give no such
   neighborhood; their natural complex bound grows exponentially in `Q`.
2. If one is allowed one independent parameter for every clock trial and
   convergence is known for every fixed parameter array with summable total
   defect from one, then the all-one path has uniformly near-one mass.  A
   two-limit argument recovers the endpoint without a mixing rate.  Such a
   parameter array is spatially inhomogeneous and cannot be the iid law of
   one stationary clock.

Rare-defect triangular clocks make the incompatibility quantitative.  Put
`epsilon_m=1-p_m`.  If `Q_m epsilon_m->0`, the endpoint path has mass tending
to one and the randomized correlation recovers the deterministic one.  If
each gap satisfies `q_j(m)epsilon_m->infinity`, the spectral smoothing from
R-406 still works, but the endpoint mass tends to zero.  If
`q_j(m)epsilon_m` stays bounded, the one-gap averaging operator is bounded
below on every nonzero vector and the strong smoothing needed for the
all-orders peeling proof disappears.

The failure is dynamically realizable by one fixed ergodic system: an
irrational rotation has exact character-correlation polynomials which tend
to zero for every interior clock parameter while their deterministic
endpoint has modulus one.  Along rigidity denominators, interval events
give the same phenomenon with honest coefficients in `[0,1]`.  That system
is not twofold mixing.  Realizing a persistent order-at-least-three endpoint
defect by one fixed twofold-mixing `T` would itself be a counterexample to
the Rokhlin multiple-mixing conjecture.  R-414's regenerative construction
does realize arbitrarily slow but vanishing signed endpoint defects inside
one all-orders-mixing system, so no universal rate can be imported to close
the endpoint gap.

Finally, putting all parameters into one direct-integral extension leaves
the parameter invariant and destroys ergodicity.  A stationary mixing
clock with a persistent finite-window endpoint atom falls under the
persistent-atom dichotomy recorded in R-406: its cocycle is affine
cohomologous to a constant and the scenery extension is conjugate to a
product `T^c times sigma`.  Thus a single stationary clock either genuinely
smooths and loses the endpoint atom, or retains it only in the branch which
returns to the original deterministic problem.

Status: the exact polynomial ledger, two conditional endpoint theorems, and
sharp analytic/dynamical obstructions are proved.  No unrestricted multiple-
mixing conclusion is claimed.

---

## 1. Signed tuples and the exact clock polynomials

### 1.1 Ordering loses no signed configuration

Fix `r=s+1>=2`, bounded functions `f_0,...,f_s`, and a sequence of signed
integer tuples

```text
(n_0(m),...,n_s(m)),
min_(i!=j)|n_i(m)-n_j(m)| -> infinity.                (1.1)
```

There are only finitely many ordering permutations.  On each subsequence
with one fixed permutation `pi`, write

```text
n_(pi(0))(m)<...<n_(pi(s))(m).                        (1.2)
```

Invariance under a common power of `S_theta` translates the least time to
zero.  Relabeling the functions by `pi`, the translated times are

```text
0=t_0(m)<t_1(m)<...<t_s(m),
q_j(m)=t_j(m)-t_(j-1)(m) -> infinity.                 (1.3)
```

Every subsequence of the original row has a further fixed-order
subsequence.  A limit proved for every ordering therefore holds along the
original arbitrary signed row.  All formulas below are written for (1.3),
but their quantifiers are those of (1.1).

For signed integer clock increments, define the gap sums

```text
K_j=sum_(u=t_(j-1))^(t_j-1) xi_u.                     (1.4)
```

The disjoint gap blocks make `K_1,...,K_s` independent.  Put

```text
c_q(k_1,...,k_s)
 =int_X product_(i=0)^s
    f_i(T^(k_1+...+k_i)x)dmu(x),                      (1.5)
```

where the empty sum for `i=0` is zero, and put

```text
M=product_(i=0)^s ||f_i||_infinity.                   (1.6)
```

Then `|c_q(k)|<=M`.  The subscript `q` only records which row and which
ordered/relabelled observables are being used; the displayed function of
`k` is a deterministic correlation of the one fixed `T`.

### Proposition 1.1 (Bernoulli and two-point clocks)

Let the increment take the values `a,b in Z`, `a!=b`, with probabilities
`1-p,p`.  Then the fiber correlation at the ordered `S_p`-tuple is

```text
C_q(p)
 :=int_(X times Omega) product_(i=0)^s
       f_i o S_p^(t_i) d(mu times beta_p)

 =sum_(0<=h_j<=q_j) product_(j=1)^s
    [C(q_j,h_j)p^(h_j)(1-p)^(q_j-h_j)]
    c_q(aq_1+(b-a)h_1,...,aq_s+(b-a)h_s).             (1.7)
```

It is a Bernstein polynomial of total degree `Q=sum_jq_j`.  For the
`{0,1}` clock,

```text
C_q(1)=c_q(q_1,...,q_s)
       =int_X product_(i=0)^s f_i o T^(t_i)dmu.        (1.8)
```

If a separate parameter `p_j` is used in gap `j`, the exact tensor form is

```text
C_q(p_1,...,p_s)
 =sum_h product_j [C(q_j,h_j)p_j^(h_j)(1-p_j)^(q_j-h_j)]
          c_q(h_1,...,h_s),                           (1.9)
```

and the deterministic target is the corner `(1,...,1)`.

#### Proof

In gap `j`, the number `h_j` of `b`-increments is `Bin(q_j,p)`, and (1.4)
equals `aq_j+(b-a)h_j`.  The gap blocks are independent.  Conditioning on
their counts and integrating first in `x` gives (1.7).  With `a=0,b=1`,
the unique clock name at `p=1` has every increment equal to one, which gives
(1.8).  Independent gap parameters give (1.9).  QED.

In odds coordinates `u=p/(1-p)`, (1.7) becomes

```text
(1+u)^Q C_q(u/(1+u))
 =sum_h product_j C(q_j,h_j)
     c_q(aq_j+(b-a)h_j:1<=j<=s) u^(sum_jh_j).         (1.10)
```

Thus the endpoint is also the top coefficient of the odds polynomial.
The top degree changes with `q`; this is the first place where the fixed-
coefficient theorem from R-414 ceases to apply.

### Proposition 1.2 (finite-support simplex and Laurent ledger)

Let `A subset Z` be finite and let the clock probabilities be
`theta=(theta_a)_(a in A)` in the simplex.  For each gap let

```text
N_j=(N_(j,a))_(a in A),
sum_a N_(j,a)=q_j,
k(N_j)=sum_a aN_(j,a).                                (1.11)
```

Then

```text
C_q(theta)
 =sum_(N_1,...,N_s)
   product_(j=1)^s [q_j!/product_a N_(j,a)!]
   product_(j,a) theta_a^(N_(j,a))
   c_q(k(N_1),...,k(N_s)).                            (1.12)
```

This is multi-homogeneous of degree `q_j` in the copy of the simplex
variables belonging to gap `j`, or homogeneous of total degree `Q` when
one common `theta` is used.  If `1 in A`, its Bernstein coefficient at the
vertex `theta=delta_1` is the original deterministic correlation:

```text
C_q(delta_1)=c_q(q_1,...,q_s).                        (1.13)
```

For positive weights `w_a` and a nonzero scalar fugacity `z`, set

```text
L(z)=sum_(a in A)w_a z^a,
theta_a(z)=w_a z^a/L(z).                              (1.14)
```

For real `z>0` this is a probability law, while algebraically

```text
L(z)^Q C_q(theta(z))
 =sum_(N_1,...,N_s)
   product_j [q_j!/product_aN_(j,a)!]
   product_(j,a)w_a^(N_(j,a))
   c_q(k(N_1),...,k(N_s)) z^(sum_j k(N_j))            (1.15)
```

is a Laurent polynomial because the signed support may contain negative
integers.

#### Proof

The vector of support counts in gap `j` is multinomial with the coefficient
and monomial displayed in (1.12), independently between gaps.  Its clock
sum is `k(N_j)`.  Conditioning gives (1.12), and the vertex statement is
immediate.  Substitution of (1.14) and multiplication by `L(z)^Q` gives
(1.15).  QED.

Separate simplex parameters for the gaps retain the full tensor Bernstein
array.  A common parameter can merge different count arrays into one
ordinary monomial coefficient, but the target vertex remains unique.
Likewise, the Laurent reparametrization changes coordinates but creates no
new endpoint information.

---

## 2. What all-parameter random-clock mixing actually gives

For the `{0,1}` law, the support-difference gcd is one.  The exact theorem
of R-406 therefore gives

```text
T ergodic and 0<p<1
  ==> S_p is mixing of every finite order.             (2.1)
```

For an arbitrary non-Dirac finite support `A`, let

```text
d=gcd{a-b:a,b in A}.                                  (2.2)
```

R-406 gives all-orders mixing exactly when `T^d` is ergodic.  In
particular, a twofold-mixing `T` works for every non-Dirac signed finite-
support law.  Applying the definition of mixing to the fixed fiber
observables in Section 1 yields, for every fixed genuinely smoothing
parameter,

```text
C_(q(m))(theta) -> L:=product_(i=0)^s int f_i dmu
whenever min_j q_j(m)->infinity.                       (2.3)
```

The quantifiers in (2.3) are

```text
for every fixed theta, then m->infinity.               (2.4)
```

They do not include `theta=delta_1`, and they do not permit a parameter
`theta_m` chosen after the row index.  Formula (1.13) shows that including
the deterministic vertex would simply assume the desired conclusion.

### 2.1 The strongest automatic positivity

Suppose now that `T` is twofold mixing and, for simplicity, all `f_i` are
centered.  On `X times X`, use

```text
F_i(x,y)=f_i(x) conjugate(f_i(y)).                     (2.5)
```

Since `T times T` is mixing, the shared-clock theorem from R-406 gives

```text
A_q(p)
 :=sum_(0<=k_j<=q_j) product_j
      [C(q_j,k_j)p^(k_j)(1-p)^(q_j-k_j)]
      |c_q(k_1,...,k_s)|^2
 ->0                                                  (2.6)
```

for every fixed `0<p<1`.  There is no cancellation in (2.6).  Nevertheless
the endpoint estimate is only

```text
|c_q(q_1,...,q_s)|^2 <= p^(-Q) A_q(p).                (2.7)
```

The factor `p^(-Q)` is exponential.  Pointwise `o(1)` in (2.6) supplies no
rate with which to absorb it.  Varying `p` through every fixed interior
value does not change this quantifier mismatch.

---

## 3. Fixed analytic coefficients versus a moving endpoint

R-414 proves a rate-free fixed-coefficient theorem for Poisson series.  The
factorial denominator gives a row-independent bound `exp(|z|)`, Montel
gives local uniformity on the whole plane, and a derivative of one fixed
order recovers the desired coefficient.  Clock interpolation differs in
both italicized respects: its degree tends to infinity and its target is at
that moving top degree.

There is nonetheless a precise conditional Montel theorem.

### Theorem 3.1 (normal-family bridge through the deterministic vertex)

Let `U subset C` be a connected open set containing `1`, and let
`E subset U` have a finite accumulation point in `U`.  Suppose `F_m` is
holomorphic on `U`, the family is locally bounded there, and

```text
F_m(z)->L for every z in E.                            (3.1)
```

Then

```text
F_m -> L locally uniformly on U,
F_m(1)->L.                                            (3.2)
```

The same holds in several complex variables when the pointwise convergence
set is a uniqueness set, for example a real open box in a polydisc, and the
target corner lies in the same connected normality domain.

#### Proof

Local boundedness makes `(F_m)` a normal family.  Every subsequence has a
further subsequence converging locally uniformly to a holomorphic function
`F`.  Equation (3.1) forces `F=L` on `E`; the identity theorem forces
`F=L` on `U`.  Every subsequential limit is therefore the same, so the full
sequence converges locally uniformly.  Evaluation at `1` gives (3.2).
For a real box in several variables, apply the one-variable identity theorem
successively in each coordinate.  QED.

For the clock polynomial, Theorem 3.1 would be a genuine no-rate moving-
endpoint theorem because `F_m(1)` is (1.8), even though its Bernstein index
moves.  Its missing hypothesis is exactly local boundedness across the
vertex.  Bounded deterministic correlations only give, for complex `z`,

```text
|C_q(z)|
 <=M(|z|+|1-z|)^Q.                                   (3.3)
```

Every complex neighborhood of `1` contains points with
`|z|+|1-z|>1`, so (3.3) grows exponentially.  It supplies no normal family
there.  Normality strictly inside the unit disc is also insufficient because
the vertex is a boundary point.

In odds coordinates, write the defect coefficients as

```text
D_q(u)=(1+u)^Q[C_q(u/(1+u))-L]
      =sum_h product_j C(q_j,h_j)d_q(h)u^(sum_jh_j),   (3.4)
```

where `d_q(h)=c_q(h)-L`.  The desired `d_q(q)` is the top coefficient.
Cauchy's formula can bound it only from a circle whose radius and supremum
beat the growing order `Q`.  Qualitative pointwise convergence of the
normalized expression gives neither datum.  This is the clock analogue of
R-414's escaping rare coefficient, with polynomial degree replacing rare
tag weight.

---

## 4. Sharp endpoint stresses

### Proposition 4.1 (bounded positive Bernstein escape)

Let `q_j(m)->infinity`, put `Q_m=sum_jq_j(m)`, and choose

```text
0<=L<=1,       0<delta<=1-L.                          (4.1)
```

Define a tensor Bernstein array by setting every coefficient equal to `L`
except the all-one endpoint, which is `L+delta`.  Its polynomial is

```text
F_m(p_1,...,p_s)
 =L+delta product_(j=1)^s p_j^(q_j(m)).               (4.2)
```

Consequently

```text
F_m(p_1,...,p_s)->L                                   (4.3)
```

at every fixed point of `[0,1]^s` other than the target corner
`(1,...,1)`, while

```text
F_m(1,...,1)=L+delta.                                 (4.4)
```

For a common parameter this is `L+delta p^(Q_m)`.  In logarithmic defect
coordinates `p_j=e^(-t_j)`, the family

```text
L+delta exp(-sum_jq_j(m)t_j)                          (4.5)
```

is completely monotone on `[0,infinity)^s`.

#### Proof

The probability that every Bernoulli trial in gap `j` succeeds is
`p_j^(q_j)`.  All nonendpoint coefficients contribute the constant `L`,
so (4.2) follows.  Away from the target corner at least one fixed `p_j<1`,
and its exponent tends to infinity, proving (4.3).  For every multi-index
`alpha`, differentiation of the nonconstant term in (4.5) gives

```text
(-1)^|alpha| partial^alpha
 exp(-sum_jq_jt_j)
 =product_jq_j^(alpha_j) exp(-sum_jq_jt_j)>=0.         (4.6)
```

This is complete monotonicity.  QED.

This single example disposes of the following proposed upgrades.

* Pointwise convergence for every interior parameter, even for the full
  continuum, does not control the corner.
* Positivity and boundedness of every Bernstein coefficient do not control
  it.
* Complete monotonicity, log-convexity, and Laplace-transform structure do
  not control it.  In (4.5), a point mass escapes to Laplace frequency
  `Q_m`.
* Finitely many separate parameters do not control it.  The tensor product
  merely replaces `p^Q` by `product_jp_j^(q_j)`.
* Total positivity of the Bernstein kernel does not control it.  The
  function `p^Q` is itself its last nonnegative column, and tensor products
  of that column give (4.2).  Variation-diminishing statements do not imply
  tightness of a column whose index escapes.

Exactly the same stress works on a finite-support simplex.  If the target
support value is `1`, replace the last term of (4.2) by

```text
delta product_j (theta_1^(j))^(q_j).                  (4.7)
```

It vanishes at every fixed parameter tuple except the all-`delta_1` corner,
including every proper face not containing that corner.

### 4.2 Full Boolean positivity permits either sign

The nonnegative stress above only needs one sign.  The pure-top laws from
R-414 show that even the full ledger of Boolean inequalities permits both.
For `r=s+1` and `-1<=eta<=1`, let

```text
P_eta(Y=y)=2^(-r)[1+eta product_(i=0)^s y_i],
y_i in {+1,-1}.                                      (4.8)
```

Every proper subfamily is iid uniform, while

```text
P_eta(Y_0=...=Y_s=+1)=2^(-r)(1+eta).                  (4.9)
```

Every Boolean membership-pattern atom is nonnegative.  Assign the law
`P_eta` to the endpoint clock cell and `P_0` to every other cell.  The
all-plus correlation polynomial is exactly

```text
2^(-r)[1+eta product_jp_j^(q_j)].                     (4.10)
```

Thus all Boolean positivity and complete-monotonicity tests inherited by
Poisson void functions leave a signed interval of endpoint defects.  This
is a sharp bounded correlation-polynomial stress.  It is not yet an
assertion that one fixed twofold-mixing transformation realizes all its
triangular coefficient arrays; that provenance question is audited in
Section 5.

---

## 5. Realizability by one fixed transformation

Abstract triangular arrays can conceal consistency requirements.  The
following example shows that the endpoint escape is nevertheless a genuine
one-system phenomenon before the twofold-mixing hypothesis is imposed.

### Theorem 5.1 (one irrational rotation realizes the analytic escape)

Let `T=R_alpha` be rotation by an irrational `alpha` on the circle, let
`r=s+1`, and use the characters

```text
f_0(x)=exp(-2pi i s x),
f_i(x)=exp(2pi i x),       1<=i<=s.                   (5.1)
```

For arbitrary positive gap sequences `q_j(m)->infinity`, put

```text
z_j=exp(2pi i alpha(s-j+1)).                          (5.2)
```

Then the `{0,1}` clock correlation is exactly

```text
C_(q(m))(p)=product_(j=1)^s (1-p+pz_j)^(q_j(m)).      (5.3)
```

For every fixed `0<p<1`,

```text
C_(q(m))(p)->0,                                       (5.4)
```

whereas

```text
|C_(q(m))(1)|=1                                       (5.5)
```

for every `m`.  Moreover every `S_p`, `0<p<1`, is mixing of all finite
orders.

For a finite-support clock with law `theta`, the corresponding exact formula
is

```text
C_(q(m))(theta)
 =product_(j=1)^s [sum_(a in A)theta_a z_j^a]^(q_j(m)). (5.6)
```

Every non-Dirac `theta` makes each bracket have modulus strictly below one,
while `theta=delta_1` gives (5.5).

#### Proof

For deterministic gap increments `k_1,...,k_s`, cancellation of the circle
coordinate in the product of (5.1) gives

```text
c_q(k_1,...,k_s)=product_(j=1)^s z_j^(k_j).           (5.7)
```

Taking independent binomial moments proves (5.3).  Irrationality and
`s-j+1!=0` give `z_j!=1`, so strict convexity of the unit disc gives
`|1-p+pz_j|<1` for `0<p<1`; (5.4) follows.  At `p=1`, every factor has
modulus one.

The rotation is ergodic, and the `{0,1}` support-difference gcd is one, so
the all-orders assertion is exactly the R-406 theorem.  For (5.6), take the
moment of `z_j` under one clock increment.  If a non-Dirac support contains
distinct `a,b`, then `z_j^(a-b)!=1` by irrationality, so equality in the
triangle inequality is impossible and the bracket has modulus below one.
Also `T^d` is ergodic for every nonzero integer `d`, consistently with
R-406.  QED.

Theorem 5.1 preserves every row quantifier: the gaps may be arbitrary and
unequal, and Section 1.1 transfers it to arbitrary signed tuples after a
fixed-order subsequence.  It also shows that consistency with one `T` and
all-orders mixing of every genuinely randomized `S_p` do not themselves
create endpoint normality.

### Proposition 5.2 (one-system positive event realization)

For the same irrational rotation, fix an interval `A` of measure
`0<a<1`.  Choose integers `N_m->infinity` with

```text
||N_m alpha||_(R/Z)->0                                (5.8)
```

and use the ordered row

```text
0,N_m,2N_m,...,sN_m.                                  (5.9)
```

Every deterministic coefficient in (1.7) is an intersection probability
in `[0,1]`.  At the endpoint,

```text
int product_(i=0)^s 1_A o T^(iN_m)dmu -> a,           (5.10)
```

but for every fixed `0<p<1` its random-clock Bernstein polynomial tends to

```text
a^r.                                                  (5.11)
```

#### Proof

Integers satisfying (5.8) exist by recurrence of the irrational rotation.
For every fixed `i`, translation by `iN_m alpha` tends to the identity in
measure on `A`.  The symmetric difference between the intersection in
(5.10) and `A` is bounded by the sum of these `s` translation errors, which
tends to zero.  This proves (5.10).  Equation (5.11) follows from all-orders
mixing of `S_p` in (2.1).  QED.

This is the requested positive, fixed-`T` correlation-polynomial test.  Its
base rotation is not twofold mixing.  Under the actual Rokhlin hypothesis,
the realizability boundary is exact:

```text
a fixed twofold-mixing T with a persistent separated r-fold endpoint defect
for some r>=3
  = a counterexample to multiple mixing.              (5.12)
```

Thus claiming such a realization would settle the main conjecture
negatively, not merely refute an interpolation lemma.

There is still a useful rate stress within the intended class.  R-414
constructs one stationary process which is mixing of every order, whose
proper coordinate subfamilies are exactly independent, and whose signed
top correlations at prescribed arithmetic rows equal arbitrary numbers
`a_k` with `sum_k|a_k|<infinity`.  By placing the rows sufficiently far
apart, `a_k` can dominate any proposed universal decay profile.  Applying
R-406 to that one transformation gives pointwise interior clock mixing as
well.  Its endpoint defects do tend to zero, as multiple mixing requires,
so it is not a counterexample; it proves that no rate needed for an
ill-conditioned Bernstein inversion can be inferred from even perfect
proper-coordinate independence.

---

## 6. Rare-defect triangular clocks

Let `p_m=1-epsilon_m->1`, let the total number of clock trials in the row be
`Q_m=sum_jq_j(m)`, and let

```text
W_m=p_m^(Q_m)                                         (6.1)
```

be the probability of the all-one path.

### Proposition 6.1 (endpoint comparison and positive extraction)

For every bounded coefficient array `|c_q(k)|<=M`,

```text
|C_(q(m))(p_m)-c_(q(m))(q_1(m),...,q_s(m))|
 <=2M(1-W_m).                                         (6.2)
```

Consequently

```text
Q_m epsilon_m->0 and C_(q(m))(p_m)->L
  ==> c_(q(m))(q(m))->L.                              (6.3)
```

For the nonnegative square average of (2.6), one has the more general
bound

```text
W_m |c_(q(m))(q(m))|^2 <= A_(q(m))(p_m).              (6.4)
```

Thus `inf_mW_m>0` and diagonal convergence `A_(q(m))(p_m)->0` also recover
the endpoint, without a rate of convergence.

#### Proof

Split the expectation defining `C` according to the all-one path.  On that
path the coefficient is the endpoint; on its complement both the
conditional mean and the endpoint have modulus at most `M`.  This gives
(6.2).  Since

```text
1-W_m<=Q_m(1-p_m)=Q_m epsilon_m,                      (6.5)
```

(6.3) follows.  In the nonnegative average, retain only the endpoint cell to
obtain (6.4).  QED.

The hypotheses in (6.3) and (6.4) concern the **diagonal** parameter `p_m`.
Pointwise convergence for every fixed `p<1` does not imply either one, as
Proposition 4.1 shows.

### Proposition 6.2 (sharp smoothing/endpoint phase separation)

Let `U` be the Koopman operator of an ergodic `T`, and define the one-gap
averaging operator

```text
R_(q,p)=((1-p)I+pU)^q.                                (6.6)
```

If `p_m=1-epsilon_m->1`, then for every centered `f`,

```text
q_m epsilon_m->infinity
  ==> ||R_(q_m,p_m)f||_2->0.                          (6.7)
```

On the other hand, if `q_m epsilon_m<=C`, then for all sufficiently large
`m` and every `f`,

```text
||R_(q_m,p_m)f||_2
 >=(1-2epsilon_m)^(q_m)||f||_2
 >=e^(-4C)||f||_2.                                   (6.8)
```

In particular, the strong random-gap annihilation does not occur in the
bounded-defect regime.

#### Proof

For `z` on the unit circle,

```text
|epsilon+(1-epsilon)z|^2
 =1-2epsilon(1-epsilon)(1-Re z).                      (6.9)
```

If `z!=1` and `q_mepsilon_m->infinity`, the `q_m`th power of (6.9) tends to
zero.  The spectral measure of a centered vector has no atom at `1` under
ergodicity, so dominated convergence proves (6.7).

The reverse triangle inequality gives

```text
|epsilon+(1-epsilon)z|>=1-2epsilon.                  (6.10)
```

Integrating its `2q_m`th power against the spectral measure gives the first
inequality in (6.8).  For small `epsilon`,
`log(1-2epsilon)>=-4epsilon`, proving the second.  QED.

For a fixed number of gaps, the peeling proof of R-406 applies triangularly
when

```text
q_j(m)epsilon_m->infinity for every j.                (6.11)
```

Indeed, (6.7) supplies exactly the strong one-gap convergence used at every
peeling step.  But (6.11) implies

```text
Q_m epsilon_m->infinity,
W_m<=exp(-Q_m epsilon_m)->0.                          (6.12)
```

Conversely, the endpoint-retaining regime `Q_m epsilon_m=O(1)` makes every
`q_j(m)epsilon_m` bounded and (6.8) blocks the strong smoothing proof.  The
two useful mechanisms therefore occupy disjoint phases:

```text
many defects:     random-gap smoothing, endpoint mass ->0;
bounded defects:  endpoint visible, no strong smoothing.             (6.13)
```

Proving higher-order triangular mixing in the second phase from twofold
mixing alone would have to use deterministic large translations left after
only finitely many defects; it is not a consequence of the R-406 smoothing
argument and is target-strength.

---

## 7. Several parameters and the stationarity boundary

Finitely many parameters were already ruled out by (4.2).  There is a
genuine endpoint theorem if the number of parameters grows all the way to
one per trial.

### Theorem 7.1 (countably polarized, rate-free endpoint recovery)

For gap `j`, give its `u`th trial an independent Bernoulli parameter
`p_(j,u)`, where `1<=j<=s` and `u>=1`.  Let
`C_m((p_(j,u)))` denote the resulting inhomogeneous randomized correlation,
using the first `q_j(m)` trials in gap `j`.  Suppose that, for every fixed
array with

```text
0<p_(j,u)<1,
D:=sum_(j,u)(1-p_(j,u))<infinity,                     (7.1)
```

one has

```text
C_m((p_(j,u)))->L.                                   (7.2)
```

Then the deterministic endpoint correlations satisfy

```text
c_(q(m))(q_1(m),...,q_s(m))->L.                       (7.3)
```

No rate in (7.2) is required.

#### Proof

Fix `eta>0` and choose one array in (7.1) with `D<eta`.  For every `m`, the
all-one path has probability

```text
W_m=product_(j=1)^s product_(u=1)^(q_j(m))p_(j,u)
    >=1-sum_(j,u)(1-p_(j,u))
    >1-eta.                                           (7.4)
```

The comparison proof of (6.2) therefore gives

```text
|C_m((p_(j,u)))-c_(q(m))(q(m))|<=2M eta.              (7.5)
```

First let `m->infinity` and use (7.2), then let `eta->0`.  This proves
(7.3).  QED.

For nonnegative square averages, even one array with `inf_mW_m>0` is enough,
by (6.4).  Theorem 7.1 is stronger in that it needs no positivity; the
availability of arrays with arbitrarily small total defect makes the whole
randomized law uniformly close to the endpoint law.

This affirmative theorem also identifies why ordinary multi-parameter
polarization fails.  A fixed finite list repeats a defect probability a
number of times tending to infinity, so its endpoint mass vanishes.  A
summable trialwise list spends only a finite total defect budget over the
whole infinite row and keeps the endpoint mass.

### 7.2 A common coupling gives only the shrinking `1/Q` scale

One can couple the usual family by iid uniforms:

```text
xi_t(p)=1_{U_t<=p}.                                   (7.6)
```

If `p,p'` are used on the same row, the two clock names differ with
probability at most `Q|p-p'|`.  Hence

```text
|C_q(p)-C_q(p')|<=2M Q|p-p'|.                         (7.7)
```

This coupling proves continuity for each fixed row but no equicontinuity at
`p=1`.  The endpoint column `p^Q` has derivative `Qp^(Q-1)` and exhibits the
same scale sharply.  Thus a common probability space for all `p` does not
provide the missing local uniformity.

### 7.3 Why the affirmative polarization is not one stationary clock

The parameters in Theorem 7.1 depend on the trial's location relative to a
gap and have summable defects.  Translating the row changes the parameter
field.  A stationary iid clock has one repeated marginal parameter, for
which the total defect is either zero or infinite.

There are three tempting master constructions, and each has an exact
failure.

1. Put `p` itself into the state space and define

   ```text
   S(p,x,U)=(p,T^(1_{U_0<=p})x,sigma U).              (7.8)
   ```

   The coordinate `p` is invariant.  Any nontrivial distribution of it
   makes the master system nonergodic, even though almost every fixed fiber
   `S_p` is mixing of all orders.
2. Resample an iid parameter at every time.  After also sampling the uniform
   threshold, the increments are simply iid Bernoulli with the averaged
   success probability.  The analytic family has collapsed to one fixed
   genuinely smoothing clock, whose endpoint atom decays exponentially.
3. Use a stationary dependent parameter environment designed to retain a
   positive all-one probability.  Then the resulting stationary cocycle has
   a persistent moving atom `P{Z_n=n}` along an unbounded sequence.

The persistent-atom dichotomy recorded in R-406 applies to the third case.
On a mixing clock base, if for a finite `K`, moving centers `t_m`, and
`|n_m|->infinity`,

```text
P{Z_(n_m)-t_m in K}>=delta>0,                         (7.9)
```

then the increment is affine cohomologous to a constant:

```text
xi=c+b o sigma-b.                                    (7.10)
```

After the fiber coordinate change, the scenery skew product is

```text
T^c times sigma.                                     (7.11)
```

For the original deterministic endpoint the affine slope must match that
endpoint (or merely reindexes it by a fixed power).  In either case the
random smoothing has disappeared, and all-orders mixing of (7.11) requires
the corresponding all-orders property of `T^c`.

Thus a single stationary parameterized extension does not turn the
trialwise theorem into a new route.  If it stores the parameter, it has an
invariant factor.  If it genuinely randomizes stationarily, it loses the
endpoint atom.  If it keeps a persistent atom, it enters the affine/product
branch.

---

## 8. Final classification

1. **Exact polynomial identity.**  Every arbitrary signed separated row can
   be ordered on finitely many subsequences and translated to positive
   independent gaps.  Bernoulli clocks give (1.7), finite-support clocks
   give the simplex-Bernstein formula (1.12), and signed exponential tilts
   give the Laurent numerator (1.15).  The original `T`-tuple is exactly the
   all-one vertex coefficient.

2. **Exact all-parameter information.**  R-406 supplies convergence of these
   correlations at every fixed genuinely smoothing parameter, at all finite
   orders.  For a twofold-mixing base, a shared clock also supplies the
   positive square average (2.6).  Neither statement is uniform at the
   deterministic vertex.

3. **Montel boundary.**  R-414's normal-family method does recover fixed
   coefficients.  It recovers this moving endpoint as well under the
   additional hypothesis of a common normality domain crossing the vertex,
   by Theorem 3.1.  Bounded Bernstein coefficients have only the
   degree-dependent complex estimate (3.3), so the required hypothesis is
   not automatic.

4. **Sharp analytic obstruction.**  The endpoint column `p^Q` survives
   bounded positivity, complete monotonicity, Boolean pattern positivity,
   total positivity of the basis, convergence at every interior parameter,
   and every fixed finite collection of independent parameters.  The
   finite-support simplex has the identical vertex stress.

5. **Sharp provenance audit.**  One irrational rotation realizes both exact
   character polynomials with unit endpoint and positive event polynomials
   with a persistent endpoint defect, while all its nondegenerate random
   clocks are all-orders mixing.  It is not twofold mixing.  A persistent
   realization by a fixed twofold-mixing `T` at order at least three is
   exactly the unresolved counterexample problem.  R-414 realizes arbitrary
   slow **vanishing** signed defects in one all-orders-mixing `T`, excluding
   a universal quantitative repair without claiming a bad system.

6. **Rare-clock phase diagram.**  A triangular diagonal with
   `Q(1-p)->0` recovers the endpoint if its randomized correlation is known
   to converge.  Strong random-gap smoothing requires
   `q_j(1-p)->infinity` in every gap and then forces the endpoint mass to
   zero.  Pointwise fixed-parameter mixing does not control the recovering
   diagonal.

7. **Only further rate-free mechanism.**  Countably many independent
   trialwise parameters with summable total defect recover the endpoint by
   Theorem 7.1.  That hypothesis is inhomogeneous and near-deterministic;
   it is not the law of one stationary iid clock.  Stationary persistent
   atoms force the affine/product branch described in R-406.

The moving deterministic endpoint is therefore not recovered from
pointwise all-parameter all-order clock mixing plus the listed positivity or
analytic properties.  The two valid endpoint theorems require precisely the
missing boundary uniformity or a nonstationary finite total defect budget.
No claim on the Rokhlin multiple-mixing conjecture is made.
