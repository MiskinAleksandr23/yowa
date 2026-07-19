# R-377 — One-dimensional interval-cut cocycles and the rank-one boundary ledger

## 0. Outcome

This note tests the most literal one-dimensional version of an order descent.
Start with an arbitrary signed separated tuple, put its entries in numerical
order, cut the resulting orbit word at its `r-1` adjacent gaps, and telescope
the mean-zero boundary transfer from the future end to the past end.

There is a strong exact identity, but it does not prove the induction.  Its
content is as follows.

Let `r>=3` be a least failed mixing order, normalize a bad row to

```text
0=t_0(m)<t_1(m)<...<t_(r-1)(m),
g_j(m)=t_j(m)-t_(j-1)(m),
D_m=min_j g_j(m)->infinity,                            (0.1)
```

and let `f_0,...,f_(r-1)` be fixed centered bounded observables.  If `P` is
projection onto the constants, `Q=I-P`, and

```text
V_n=U^n-P=U^nQ=QU^n,
```

then the ordered correlation has the exact interval-partition expansion

```text
int product_i U^(t_i)f_i dmu
 =sum_(pi interval partition of [0,r-1])
      product_(I in pi) kappa_I,                       (0.2)
```

where

```text
kappa_[a,b]
 =<1,M_(f_a)V_(g_(a+1))M_(f_(a+1))...
                   V_(g_b)M_(f_b)1>.                  (0.3)
```

Thus, under all lower mixing orders, every proper `kappa_I` tends to zero
and the bad moment differs from the one all-`V` word `kappa_[0,r-1]` by
`o(1)`.  This is an exact telescoping over the ordered adjacent cuts; it
uses no rates, comparable-gap assumption, Cesaro average, or moving-joining
uniformity.

After an exact Bernoulli sign lift, all `f_i` may moreover be taken to be
centered signs.  Put

```text
z_(r-1)=f_(r-1),
b_j=int f_j U^(g_(j+1))z_(j+1)dmu,
z_j=Q(f_j U^(g_(j+1))z_(j+1)),       0<=j<=r-2.       (0.4)
```

Then `b_j=kappa_[j,r-1]` and the boundary energy has the exact telescope

```text
||z_j||_2^2=||z_(j+1)||_2^2-|b_j|^2,
1=||z_0||_2^2+sum_(j=0)^(r-2)|b_j|^2.                 (0.5)
```

At a least failure,

```text
b_j->0                    (1<=j<=r-2),
||z_j||_2->1              (1<=j<=r-1),
z_1 weakly ->0,
liminf |<f_0,U^(g_1)z_1>|>0.                          (0.6)
```

So the exact telescope does not force one nonzero proper boundary term.
It gives the opposite picture: all proper scalar boundary charges vanish,
while a norm-one moving boundary state transports the top charge across the
first long gap.  The inference needed to finish,

```text
z_m weakly ->0, |n_m|->infinity
       implies <f,U^(n_m)z_m>->0,                     (0.7)
```

is false for every mixing bilateral shift at the Hilbert-space level.  For
the special states in (0.4), its first instance at `r=3` is exactly
threefold mixing, not a lower-order consequence.

Past/future names make the same obstruction even more explicit.  If a cut
is slid through an empty gap, the Doob predictor changes, but every
martingale increment is orthogonal to the already exposed left word.  The
correlation is exactly constant at every cut; there are no scalar per-site
fluxes to add.  At the last gap, reverse-martingale convergence replaces the
last observable by one fixed remote-past-tail projection with an ordinary
`o(1)` error.  A least failure forces that projection to be nonzero.  Strong
mixing does not kill it: in a finite-generator zero-entropy system the
remote past tail can be the whole algebra.

The hard/noisy parity laws saturate (0.5), reusing one secret across every
interval cut.  A Rokhlin-tower painting realizes such a law, up to an
arbitrarily small tower-boundary error, at any one prescribed separated
tuple inside any aperiodic system.  This is not an infinite fixed-observable
realization by powers of one mixing `T`; it proves precisely that a tower
boundary estimate or a finite proper-product law which forgets cross-scale
fixed-observable provenance cannot close the argument.

The strongest theorem here is therefore the exact Boolean/energy boundary
lemma (0.2)--(0.6) and the pointwise tail-cut lemma below.  The first failed
step already has full `M_2 => M_3` theorem strength.  No order descent is
claimed.

---

## 1. Ordinary least-failure normalization, including signed times

Write

```text
U^n f=f o T^n,
```

for every signed integer `n`.  Let `(M_s)` denote ordinary mixing of order
`s`: for fixed bounded observables and every tuple sequence whose minimum
pairwise separation tends to infinity, the joint moment tends to the
product of the means.

Assume `r` is least such that `(M_r)` fails.  Expanding a bad rectangle into
centered indicators and using the finitely many lower-order terms gives
fixed real functions

```text
int f_i dmu=0,              ||f_i||_infinity<=1,
```

a number `eta>0`, and a separated tuple sequence such that, after a
subsequence and a possible sign change of one function,

```text
C_m=int product_(i=0)^(r-1) U^(s_i(m))f_i dmu,
|C_m|>=eta.                                             (1.1)
```

There are only `r!` temporal order types.  Pass to one order type, permute
the functions once, and subtract the least time from every entry.  This
gives (0.1).  Every original negative time has been accounted for by the
common-translation identity

```text
int product_i U^(s_i)f_i dmu
 =int product_i U^(s_i-a)f_i dmu.                       (1.2)
```

There is no positive-time assumption on the original row.  After ordering,
pairwise separation is equivalent to divergence of every adjacent positive
gap.  The gaps may have completely unequal growth.

The use of a bad subsequence is only the standard negation of ordinary
convergence.  Every conclusion below is pointwise along that actual
subsequence; no density-one or Cesaro replacement occurs.

### 1.1 Exact reduction to centered signs

For the energy identity it is useful, and harmless, to make the observables
unit modulus.  Let `(Omega,P,sigma)` be the iid shift on `[0,1]^Z`, put

```text
S=T times sigma,
F_i(x,omega)=
  { +1, omega_0<=(1+f_i(x))/2,
    -1, otherwise.                                      (1.3)
```

Then `F_i` is a centered sign.  Whenever the times `n_i` are distinct, the
iid coordinates `omega_(n_i)` are conditionally independent over `x`, and
hence, for every subset `J`,

```text
int product_(i in J) F_i o S^(n_i) d(mu times P)
 =int product_(i in J) U^(n_i)f_i dmu.                 (1.4)
```

Finite-order mixing of `T` passes to its product with a Bernoulli shift:
first check product cylinder functions and then use fixed `L1`
approximations.  Consequently a least-order counterexample lifts without
changing any full or proper moment in the rows under discussion.  A proof
by the sign boundary ledger would therefore prove the original assertion.
From Section 3 through Section 5 we may, and do, write `T,f_i` again for
this lifted system and its centered signs.

No approximation uniformity is hidden here: (1.4) is an equality at every
finite distinct tuple.

---

## 2. The exact interval-partition telescope

Let `M_f` be multiplication by `f` on `L2(mu)`, let

```text
Ph=(int h dmu)1,            Q=I-P,
V_n=U^n-P=U^nQ=QU^n.                                  (2.1)
```

For a consecutive role interval `I=[a,b]`, set

```text
c_[a,b]
 =int product_(i=a)^b U^(t_i-t_a)f_i dmu,              (2.2)

kappa_[a,b]
 =<1,M_(f_a)V_(g_(a+1))M_(f_(a+1))...
                   V_(g_b)M_(f_b)1>.                  (2.3)
```

For a singleton, both quantities equal `int f_a=0`.  An interval partition
of `[a,b]` is obtained by selecting any subset of its `b-a` internal cuts.

### Theorem 2.1 (Boolean interval-cumulant identity)

For every finite ordered tuple, with no limiting hypothesis,

```text
c_[a,b]
 =sum_(pi in IntPart([a,b])) product_(I in pi)kappa_I. (2.4)
```

Equivalently,

```text
kappa_[a,b]
 =sum_(pi in IntPart([a,b]))
      (-1)^(|pi|-1) product_(I in pi)c_I.              (2.5)
```

#### Proof

In the word for `c_[a,b]`, replace every gap operator by

```text
U^(g_j)=P+V_(g_j).                                     (2.6)
```

If `P` is chosen at the cut between roles `j-1` and `j`, it integrates the
word on its right to a scalar and leaves the word on its left.  Thus a set
of chosen `P` cuts factors the scalar exactly into the all-`V` coefficients
of the consecutive blocks which those cuts create.  Summing the `2^(b-a)`
operator-expansion terms gives (2.4).  Mobius inversion on the Boolean set
of internal cuts gives (2.5).  QED.

This is the literal algebraic telescope special to a linearly ordered
orbit.  General set partitions never appear; only cuts between consecutive
times do.

### 2.1 Quantification with no assumed rate

For the fixed finite family `f_0,...,f_(r-1)`, define

```text
epsilon(D)=max over proper consecutive I, |I|>=2,
 sup_{all adjacent gaps in I >=D}|c_I|.                (2.7)
```

Because every `f_i` is centered and `(M_s)` holds for `s<r`, the sequential
definition of mixing gives

```text
epsilon(D)->0.                                         (2.8)
```

Indeed, failure of (2.8) would select one bad tuple for each increasing
`D`, contradicting ordinary lower-order mixing.  This is uniformity only
over tuples for one fixed finite list of standard observables.  It is not
uniform mixing for moving joins or moving tests.

Since all moments have absolute value at most one, (2.5) gives

```text
|kappa_[0,r-1]-c_[0,r-1]|
 <=(2^(r-1)-1)epsilon(D),                              (2.9)
```

because every nontrivial surviving interval partition consists of proper
blocks; a partition containing a singleton contributes zero.  Likewise,
for every proper interval of length `s`,

```text
|kappa_I|<=2^(s-1)epsilon(D).                          (2.10)
```

Therefore the bad row (1.1) satisfies

```text
liminf_m |kappa_[0,r-1](m)|>=eta.                      (2.11)
```

Equations (2.4)--(2.11) are a fully quantified removal of every lower
interval interaction.  What remains is exactly the all-mean-zero gap word,
not a sum containing a forced proper term.

---

## 3. The rank-one boundary cocycle and exact energy telescope

Continue with centered real signs.  Starting at the future endpoint, define
`z_j,b_j` by (0.4).  Repeated substitution gives

```text
b_j=kappa_[j,r-1].                                     (3.1)
```

The centering projection has a particularly rigid action after
multiplication by a sign.

### Lemma 3.1 (one-cut rank-one scattering)

On `H_0=L2_0(mu)`, put

```text
A_(f,g)z=Q(f U^g z),        v=U^(-g)f.                (3.2)
```

If `f` is a centered real sign, then

```text
A_(f,g)^*A_(f,g)=I-|v><v|,
A_(f,g)A_(f,g)^*=I-|f><f|.                            (3.3)
```

Thus `A_(f,g)` is a partial isometry from `v^perp` onto `f^perp`, with
one-dimensional kernel `span{v}`.  For every `z in H_0`,

```text
||A_(f,g)z||_2^2
 =||z||_2^2-|int f U^g z dmu|^2.                      (3.4)
```

#### Proof

Multiplication by `f` and `U^g` are unitaries.  Projecting their output onto
`H_0` removes exactly its constant coefficient, proving (3.4).  Also

```text
M_f Q M_f=I-|f><f|,
```

because `f^2=1` and `f` is centered.  Conjugating this identity by `U^g`
gives the first formula in (3.3), and the un-conjugated calculation gives
the second.  QED.

Applying (3.4) successively proves the promised exact ledger.

### Theorem 3.2 (boundary-energy telescope)

For every finite ordered tuple of centered signs,

```text
||z_j||_2^2=||z_(j+1)||_2^2-|b_j|^2,
1=||z_0||_2^2+sum_(j=0)^(r-2)|b_j|^2.                 (3.5)
```

If `r` is least failed and the row is as in Section 1, then

```text
b_j(m)->0                         (1<=j<=r-2),
||z_j(m)||_2->1                   (1<=j<=r-1),
liminf_m |b_0(m)|>=eta.                               (3.6)
```

Moreover,

```text
z_1(m) weakly ->0.                                    (3.7)
```

#### Proof

The telescope and the first two limits follow from (3.1), (2.10), and
`||z_(r-1)||_2=1`.

To prove (3.7), test `z_1(m)` against one fixed bounded `h`.  Expand its
internal `Q=I-P` operators.  The term with no `P` is a separated
correlation whose first fixed letter is `h f_1` and whose remaining
letters are the centered `f_2,...,f_(r-1)`.  It has at most `r-1` temporal
roles, so lower-order mixing sends it to zero.  Every term containing a
`P` factors into proper consecutive moments, and at least one factor
containing a centered remote letter tends to zero; singleton factors are
zero exactly.  Approximation of a general `h in L2` by bounded functions
and the uniform norm bound `||z_1||_2<=1` completes the proof.  QED.

The theorem gives an exact answer to the hoped-for boundary pigeonhole.
There is no nonzero proper `b_j` to select.  The proper scalar charges all
vanish, while the boundary state carrying them has asymptotic norm one and
escapes weakly.  The top defect is

```text
b_0(m)=<f_0,U^(g_1(m))z_1(m)>.                        (3.8)
```

It is the single rank-one loss when the moving state finally meets the
left endpoint.

### 3.1 Why closing the orbit word does not sum the losses

Set

```text
g_r=t_0-t_(r-1)=-sum_(j=1)^(r-1)g_j.                 (3.9)
```

The closed Koopman-multiplication word satisfies the exact identity

```text
M_(f_0)U^(g_1)M_(f_1)...U^(g_(r-1))M_(f_(r-1))U^(g_r)
 =M_(product_i U^(t_i-t_0)f_i).                       (3.10)
```

The shifts cancel, but the full product multiplier remains; the word is
not the identity.  More importantly, the product of the compressed maps
`Q M_(f_j)U^(g_(j+1))Q` is not the compression of (3.10).  Removing the
internal `Q`'s requires control of their rank-one `P` terms against moving
partial words.  Scalar lower-order mixing controls the finitely many fully
closed proper words in (2.4), not that operator-norm replacement.

One may start (3.5) at each of the `r` cyclic cuts, using the one large
negative wrap gap in (3.9).  This produces `r` separately normalized unit
energy ledgers, not one common unit budget.  Summing them gives only the
tautology `r|b_0|^2<=r+o(1)`.  The hard parity stress in Section 6 attains
`|b_0|=1` from every cyclic starting point simultaneously.  Thus neither
negative-time closure nor cyclic summation creates an additive boundary
charge.

---

## 4. Conditional expectations at literal cuts of the orbit

The same phenomenon can be stated without operator words.  Let `alpha` be
the finite partition generated by the sign observables and define the
natural name filtration

```text
F_c=sigma(U^n alpha:n<=c),             c in Z.         (4.1)
```

For the ordered tuple, cut between `t_j` and `t_(j+1)` and put

```text
L_j=product_(i=0)^j U^(t_i)f_i,
R_j=product_(i=j+1)^(r-1)U^(t_i)f_i,
M_c^(j)=E(R_j|F_c).                                    (4.2)
```

### Lemma 4.1 (zero flux through an empty gap)

For every integer `c` with `t_j<=c<t_(j+1)`, one has

```text
C_m=int L_j M_c^(j)dmu.                               (4.3)
```

If `c<c'<t_(j+1)`, then

```text
int L_j(M_(c')^(j)-M_c^(j))dmu=0.                     (4.4)
```

#### Proof

The left word is `F_c`-measurable, so (4.3) is the defining property of
conditional expectation.  The difference in (4.4) is a martingale
increment orthogonal to `F_c`, which contains `L_j`.  QED.

Thus sliding the cut through a long empty interval does not decompose the
top correlation into per-site contributions.  The predictor changes, but
its change is invisible to the already exposed word.  The same scalar is
represented at every cut.  When the cut crosses the next selected role,
both `L_j` and `R_j` are changed by multiplication/removal of that role;
that nonlinear update is exactly where the top interaction can persist.

If one nevertheless writes a Doob sum

```text
M_b-M_a=sum_(n=a+1)^b (M_n-M_(n-1)),                  (4.5)
```

the increments are orthogonal in `L2`.  A nonzero norm spread over a gap
of length `G` forces at best one scalar of size `O(G^(-1/2))` by an energy
argument, or `O(G^(-1))` by a raw triangle pigeonhole.  Both vanish as the
gap grows.  In the actual pairing (4.4), every such scalar is zero exactly.

### 4.2 The last-cut tail replacement is pointwise

Translate the last time to zero.  Then

```text
s_0(m)<...<s_(r-2)(m)<=-D_m,
s_(r-1)(m)=0.                                         (4.6)
```

Let

```text
P_N=F_(-N),
P_infinity=intersection_(N>=1)P_N,
h=E(f_(r-1)|P_infinity),
G_m=product_(i=0)^(r-2)U^(s_i(m))f_i.                 (4.7)
```

Then `G_m` is `P_(D_m)`-measurable and

```text
C_m=int G_m E(f_(r-1)|P_(D_m))dmu,                    (4.8)

|C_m-int G_m h dmu|
 <=||E(f_(r-1)|P_(D_m))-h||_1 ->0.                    (4.9)
```

This is reverse-martingale convergence evaluated at the actual minimum
gap.  It is ordinary convergence with no rate.  In particular a bad row
forces

```text
||h||_1>=eta.                                         (4.10)
```

The conclusion is a fixed tail witness, but not an order descent: (4.9)
still correlates the fixed `h` with `r-1` separated moving letters.  If
`alpha` is a finite generator of a zero-entropy invertible process, its
remote past tail is the full algebra.  Indeed zero entropy makes the
present symbol measurable from the whole past; applying the same statement
successively at times `-1,-2,...,-N+1` makes it measurable from the past
before `-N`, for every `N`.  Hence `h=f_(r-1)` in that case.  Mixing
zero-entropy finite-generator systems are available, so strong mixing
cannot replace (4.10) by `h=0`.

---

## 5. The exact first failed step and its theorem strength

At `r=3`, write the ordered times as `(0,g,g+h)`.  The boundary state is

```text
z_h=Q(f_1 U^h f_2),
||z_h||_2^2=1-|int f_1U^h f_2 dmu|^2 ->1,
z_h weakly ->0.                                       (5.1)
```

Because `f_0` is centered,

```text
<f_0,U^g z_h>
 =int f_0 U^g f_1 U^(g+h)f_2 dmu.                    (5.2)
```

Therefore the assertion

```text
sup_(g,h>=D)|<f_0,U^g Q(f_1U^h f_2)>| ->0             (5.3)
```

for every fixed triple of centered signs is exactly ordered threefold
mixing.  Arbitrary signed separated triples reduce to (5.3) by the ordering
and common-shift normalization of Section 1.  Thus the first moving-boundary
estimate needed by the proposed induction is already the full Rokhlin step
`M_2=>M_3`.

At general least order `r`, (2.9) says that decay of the special scalar

```text
<f_0,U^(g_1)z_1(g_2,...,g_(r-1))>                     (5.4)
```

is equivalent, modulo an explicitly vanishing lower-order error, to
`(M_r)`.  Calling (5.4) a boundary compactness lemma does not lower its
strength.

The abstract Hilbert obstruction is exact.  On `ell2(Z)`, let `W` be the
bilateral shift, take `e=e_0`, and put

```text
z_m=W^(-n_m)e,          |n_m|->infinity.              (5.5)
```

Then `W` is mixing in the matrix-coefficient sense, `z_m` is a norm-one
weakly-null sequence, but

```text
<e,W^(n_m)z_m>=1.                                    (5.6)
```

Koopman mixing supplies exactly this fixed-vector matrix-coefficient
decay, not decay against moving `z_m`.  To obtain a fixed lower-order
witness from (3.8), one would need norm precompactness, a fixed finite-rank
localization, or another origin identity for the special boundary states.
But (3.7) and `||z_1||_2->1` rule out norm precompactness.  The assertion
that their special multiplication/one-orbit provenance prevents the
alignment (5.6) is just the unresolved theorem.

---

## 6. Stress tests

### 6.1 Abstract XOR and noisy proper-product laws

For `-1<=rho<=1`, put on `{+1,-1}^r`

```text
nu_rho(x)=2^(-r)(1+rho product_i x_i).                (6.1)
```

Every proper marginal is the fair product law, while

```text
E_(nu_rho) product_i X_i=rho.                         (6.2)
```

Equivalently, take independent fair `X_0,...,X_(r-2)`, an independent sign
`B` with `E B=rho`, and set

```text
X_(r-1)=B product_(i=0)^(r-2)X_i.                    (6.3)
```

Across every nontrivial interval cut the two sides have uniform product
marginals, and their mutual information is the same single quantity

```text
delta(rho)=1-h_2((1+rho)/2) bits.                     (6.4)
```

It is not `(r-1)delta(rho)` units of independent information.  In the
boundary ledger all proper suffix scalars are zero, the top scalar is
`rho`, and the final residual energy is `1-rho^2`.  At `rho=1`, every
cyclically rooted ledger spends a full unit of energy.  This disproves any
universal inequality which bounds the top boundary scalar by a sum of
proper scalar defects, or which adds the same cut secret across the
`r-1` gaps.

The laws (6.1) are finite probability models.  They are not asserted to be
off-diagonal cluster laws of powers of one fixed mixing automorphism.  That
distinction is exactly the only possible place for a successful theorem.

### 6.2 Rokhlin towers: exact boundary error and finite-scale parity painting

Let `T` be any aperiodic p.m.p. automorphism.  Take a Rokhlin tower

```text
B,TB,...,T^(H-1)B
```

whose union has measure at least `1-epsilon`.  Define a periodic tower map
`R_H` by moving upward on non-top levels, sending the top level back to the
base by `T^(-(H-1))`, and acting as the identity on the remainder.  Then

```text
mu({T!=R_H})<=1/H+epsilon.                            (6.5)
```

For `n>=0`, first-disagreement and invariance give

```text
mu({T^n!=R_H^n})<=n(1/H+epsilon).                     (6.6)
```

Equivalently, at the operator level one has the exact noncommutative power
telescope

```text
U_T^n-U_(R_H)^n
 =sum_(q=0)^(n-1) U_T^(n-1-q)(U_T-U_(R_H))U_(R_H)^q. (6.7)
```

Normalize a tuple to `0=t_0<...<t_(r-1)` and put
`S=t_(r-1)`.  For signs,

```text
|int product_i f_i o T^(t_i)
 -int product_i f_i o R_H^(t_i)|
 <=2 sum_i t_i(1/H+epsilon)
 <=2rS(1/H+epsilon).                                  (6.8)
```

Thus the literal tower-boundary cocycle can be made negligible by taking
`H` much larger than the entire tuple span and then taking `epsilon` small.
The interior periodic word still admits the full parity obstruction.

Indeed, choose `H` divisible by the denominator of a rational law
approximating `nu_rho`.  Assign to each starting level `ell in Z/HZ` a
label vector `x(ell)` with that empirical law, and define the role-specific
level functions by

```text
f_i(level k)=x_i(k-t_i mod H).                         (6.9)
```

For each fixed role `i`, the map `ell -> ell+t_i` is a bijection, so there
is no consistency conflict in (6.9).  Conditioned on the tower, the vector

```text
(f_0, f_1 o R_H^(t_1),...,f_(r-1)o R_H^(t_(r-1)))
```

has exactly the prescribed empirical proper-product law.  Equations
(6.8)--(6.9) therefore realize top correlation arbitrarily close to `rho`,
all proper moments arbitrarily close to zero, and arbitrarily small tower
boundary error at one prescribed tuple.

This can be done inside a Bernoulli transformation, which is mixing of all
orders.  There is no contradiction because the painted functions and the
tower depend on the prescribed tuple.  In the conjecture the observables
are fixed while infinitely many tuple spans escape.  A boundary argument
must use that cross-scale consistency; tower geometry and boundary mass by
themselves contain no such information.

### 6.3 Finite-memory Bernoulli systems

For an iid shift, first take each fixed `f_i` to depend on a finite
coordinate window.  Once the translated windows are disjoint, their joint
law is product exactly, for arbitrary unequal gaps.  For general bounded
fixed observables choose finite-window approximants `f_i^(L)`.  The
tuple-uniform product estimate

```text
|int product_i U^(t_i)f_i-int product_i U^(t_i)f_i^(L)|
 <=sum_i ||f_i-f_i^(L)||_1
       product_(j!=i)max(||f_j||_infinity,
                         ||f_j^(L)||_infinity)          (6.10)
```

allows `L` to be fixed before the tuple is sent to infinity.  This proves
ordinary multiple mixing with no rate.  The same proof applies to a fixed
finite-block factor of an iid shift after enlarging the windows.

For a finite-state irreducible aperiodic Markov chain, the finite-dimensional
transition operator satisfies `P^n->Pi` in operator norm.  In that setting
the word (2.3) is bounded by any one of the vanishing norms
`||P^(g_j)-Pi||` times fixed multiplier norms.  This is precisely the
compact finite-memory input absent from a general measure-theoretic mixing
system.

### 6.4 Arbitrarily slow mixing Gaussian processes

Let `(X_n)` be a centered stationary Gaussian process with covariance
`gamma(n)->0`.  For centered linear coordinates, Wick's formula gives

```text
E product_(i=1)^r X_(t_i)=0                         (r odd),
E product_(i=1)^r X_(t_i)
 =sum_(pairings p) product_({i,j} in p)gamma(t_i-t_j)
                                                        (r even).       (6.11)
```

Every factor in every pairing is evaluated at an escaping difference, so
the finite sum tends to zero without a rate.  Fixed finite Gaussian blocks
are handled by convergence of their cross-covariance matrices to zero, and
arbitrary fixed observables by one fixed finite-block `L2` approximation.
Thus the same fixed-approximation mechanism as in (6.10) proves all orders.

There is no usable `gap times mixing-error` estimate hidden here.  For
example, choose positive summable `a_k` with `2 sum_k a_k<1` and very rapidly
growing `n_k`, and take spectral density

```text
w(theta)=1+2 sum_k a_k cos(n_k theta).                (6.12)
```

It is positive, its Fourier coefficients tend to zero, and
`gamma(n_k)=a_k`; the `n_k` may be chosen so that `n_k a_k->infinity` or
to violate any prescribed rate ledger.  The Gaussian shift is still
mixing, and (6.11) still gives ordinary multiple mixing.  Therefore a
telescoping proof which sums `O(g_j)` boundary terms and controls each only
by an unspecified two-point mixing error cannot work, even in this benign
class.

### 6.5 Slow/tower memory versus a fixed tail

The last-cut identity (4.9) is sharp on bilaterally deterministic processes.
In a zero-entropy finite-generator system the remote tail is full, so its
conditional predictor has no decay at all even if the transformation is
mixing.  On the other hand, the Gaussian and Bernoulli examples above have
enough fixed local approximation to prove all orders.  The distinction is
not the numerical rate of twofold mixing.  It is whether the moving
boundary states admit one fixed local/compact approximation before all gaps
are sent to infinity.

---

## 7. Approximation and convergence audit

1. **Negative times.**  A finite-permutation subsequence fixes the order;
   one common translation makes the adjacent gaps positive.  The cyclic
   wrap gap in (3.9) is retained as a negative integer and causes no
   problem because invertible mixing treats both signs.
2. **Normalization.**  Rectangle failure is reduced to real centered
   contractions.  The Bernoulli extension (1.3) turns them into centered
   signs with exact equality of every distinct-time subset moment.
3. **Unequal gaps.**  All estimates use only
   `D=min_j g_j`.  No ratio, common scale, arithmetic progression, or span
   comparison is assumed, except in the deliberately tuple-dependent tower
   audit.
4. **Fixed approximations.**  For bounded products the telescoping `L1`
   inequality (6.10) is invariant under all translates.  Indicator
   approximation has the analogous symmetric-difference bound.  Thus
   extension from a fixed finite algebra is uniform in the tuple.  What is
   forbidden is choosing the approximant after seeing the moving join or
   using weak convergence against the boundary state `z_1(m)`.
5. **Ordinary convergence.**  The modulus `epsilon(D)` in (2.7) follows by
   contradiction from the sequential definition for fixed tests.  Tail
   error (4.9) is evaluated at the actual `D_m`.  Neither step passes to an
   average or asserts a merely subsequential good conclusion.

---

## 8. Exact frontier

The one-dimensional order yields more than an abstract proper-product
joining:

* a canonical chain of `r-1` adjacent gaps;
* the Boolean interval-cumulant formula (2.4);
* rank-one-defect boundary transfer maps (3.3);
* the exact energy ledger (3.5);
* zero martingale flux through every empty interval (4.4); and
* a pointwise fixed tail replacement at the last gap (4.9).

These conclusions still do not produce a fixed lower-order correlation.
At the exact first failed step the boundary vector is weakly null with norm
one, and its compensating Koopman shift brings it back to a fixed endpoint.
Abstract mixing unitaries allow this maximally; parity laws and tower
paintings show that all finite cut and boundary ledgers allow it as well.

A successful reopening must prove an origin-sensitive statement of the
following kind: boundary states generated recursively by fixed
multiplication operators and powers of one fixed mixing Koopman operator
cannot exhibit the alignment (3.8) when all internal gaps escape.  At
`r=3` that statement is exactly (5.3), hence exactly the desired theorem.
For higher `r`, Theorem 2.1 identifies it with the least-order induction
step up to the explicit lower-order error (2.9).

Accordingly, exact interval telescoping closes all bookkeeping issues but
does not lower the theorem strength of the remaining assertion.  No
minimal-failed-order descent from twofold mixing is obtained.
