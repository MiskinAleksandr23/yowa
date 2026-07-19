# R-600 — Independent audit of the Laurent leash discontinuity lemma

## 0. Verdict

The proposed Laurent example is valid, including the nontrivial common-space
and leash-topology claim, after the construction is stated at the level of an
increasing **full cylinder algebra** rather than only three time-zero tests.

Put

```text
R=F_2[u,u^(-1)],
p_0=1+u,
p_1=1+u^2+u^5,
p_(2,n)=u^(-2n)p_0+u^(-n)p_1.                         (0.1)
```

The exact conclusions are as follows.

1. The polynomials `p_0,p_1` are coprime.  For every positive integer `n`,

   ```text
   ker[p_0,p_1,p_(2,n)]
    =R(p_1,p_0,0)+R(1,u^n,u^(2n)).                    (0.2)
   ```

   The two displayed generators are independent, so this is a free rank-two
   syzygy module.

2. The limiting process has relation module

   ```text
   K_infinity=R(p_1,p_0,0).                           (0.3)
   ```

   For every fixed Laurent window radius `L`, there is `N_L` such that for
   every `n>=N_L` and **every** separation `k in Z`,

   ```text
   K_n intersect (V_L+u^kV_L)
    =K_infinity intersect (V_L+u^kV_L),               (0.4)
   ```

   where `V_L` consists of triples whose three components are supported in
   `[-L,L]`.  Thus all fixed one-block laws and all fixed two-block laws agree
   exactly with the limit, uniformly over the time separation.  The proof is
   a six-packet support calculation; it is stronger than pointwise local weak
   convergence.

3. Every finite process is continuously conjugate to the fair binary
   Bernoulli shift.  The limit is conjugate to the product of two fair binary
   Bernoulli shifts.  Hence every finite process and the limiting process is
   mixing of every finite order.

4. All systems can be transported to one standard nonatomic probability
   space so that their transformations converge in the Alpern--Tikhonov
   leash metric.  The transport maps are chosen to agree exactly on an
   increasing full cylinder partition.  This makes the weak part of the
   metric converge on a countable generating algebra, while (0.4) controls
   the correlation part uniformly over every power.  Aligning only the
   time-zero partition would not prove this statement.

5. For three fixed half-cylinder sets `A_0,A_1,A_2`, the finite systems have
   the moving identity

   ```text
   (2 1_(A_0)-1)
   (2 1_(T_n^(-n)A_1)-1)
   (2 1_(T_n^(-2n)A_2)-1)=1               a.s.,       (0.5)
   ```

   whereas the limiting expectation is zero.  Equivalently,

   ```text
   mu(A_0 intersect T_n^(-n)A_1 intersect T_n^(-2n)A_2)=1/4,
   mu(A_0 intersect T_infinity^(-n)A_1
                   intersect T_infinity^(-2n)A_2)=1/8. (0.6)
   ```

   Reversing every exponent gives the same statement under the opposite
   shift convention.  The sets are fixed; only the transformations and the
   two displayed times move.

6. A separate cross-scale rigidity statement is exact.  If one fixed
   Laurent triple `(a,b,c)` obeys

   ```text
   a+u^n b+u^(2n)c=0
   ```

   at two distinct signed integer scales `n,m`, then it is necessarily a
   multiple of `(u^(n+m),u^n+u^m,1)`.  If it obeys the identity at three
   distinct scales, then `(a,b,c)=0`.  This is an identity theorem, not a
   quantitative stability theorem: a uniformly positive Fourier
   coefficient in a general mixing process need not come from any Laurent
   relation.

Consequently the first discontinuous correlation datum is genuinely
three-block.  No fixed one- or two-block cylinder statistic spikes, even
when the two-block separation is allowed to depend arbitrarily on `n`.
This proves discontinuity of the moving threefold-correlation functional in
the leash topology.  It does not produce a transformation which itself
fails mixing of order three: for each fixed `n`, the exceptional gaps
`n,2n` are finite.

---

## 1. Laurent and character conventions

For a finite Laurent polynomial

```text
p=sum_j p_j u^j,
```

let `Phi_p:F_2^Z->F_2^Z` be the cellular homomorphism

```text
(Phi_p x)_t=sum_j p_j x_(t+j)             in F_2.     (1.1)
```

Changing `t+j` to `t-j` reflects every exponent and changes none of the
claims.  Multiplication of Laurent polynomials corresponds to composition of
the cellular maps.

Characters of `(F_2^3)^Z` are indexed by triples
`q=(q_0,q_1,q_2) in R^3` of finite Laurent polynomials:

```text
chi_q(y)=(-1)^[sum_(i,t) q_(i,t)y_(i,t)].              (1.2)
```

If `X` is Haar Bernoulli, then

```text
E chi_a(X)=1_(a=0).                                   (1.3)
```

Therefore every finite distribution below is determined exactly by its
Laurent relation module.  There is no limiting-moment approximation hidden
in the algebraic part of the argument.

---

## 2. Coprimality and the complete syzygy module

The claimed coprimality has an explicit Bezout certificate.  In `F_2[u]`,

```text
1=p_1+(u^2+u^3+u^4)p_0.                              (2.1)
```

Indeed `(u^2+u^3+u^4)(1+u)=u^2+u^5`, which cancels the
two nonconstant terms of `p_1`.  Thus `(p_0,p_1)=R`.

### Theorem 2.1 (exact kernel)

For every `n>=1`, put

```text
s_1=(p_1,p_0,0),
s_(2,n)=(1,u^n,u^(2n)).                                (2.2)
```

Then

```text
K_n:=ker[(a,b,c)|->ap_0+bp_1+cp_(2,n)]
    =Rs_1 direct-sum Rs_(2,n).                         (2.3)
```

#### Proof

Both displayed vectors are relations.  For the moving vector,

```text
p_0+u^n p_1+u^(2n)p_(2,n)
 =p_0+u^n p_1+p_0+u^n p_1=0.                          (2.4)
```

Conversely, suppose `(a,b,c) in K_n`.  Expanding `p_(2,n)` gives

```text
(a+u^(-2n)c)p_0+(b+u^(-n)c)p_1=0.                    (2.5)
```

Since `p_0,p_1` are coprime in the Laurent PID, there is `h in R` with

```text
a+u^(-2n)c=h p_1,
b+u^(-n)c=h p_0.                                      (2.6)
```

Set `g=u^(-2n)c`.  Equations (2.6) become

```text
(a,b,c)=h(p_1,p_0,0)+g(1,u^n,u^(2n)).                 (2.7)
```

The third component makes `g` unique, after which the first two make `h`
unique.  Hence the sum is direct.  QED.

No finite-window or asymptotic assumption is used in Theorem 2.1.

---

## 3. The finite and limiting Haar processes

Let `(F_2^Z,m,S)` be the fair binary Bernoulli shift and define

```text
Gamma_n(x)=(Phi_(p_0)x,Phi_(p_1)x,Phi_(p_(2,n))x),
lambda_n=(Gamma_n)_*m.                                 (3.1)
```

On two independent Bernoulli streams put

```text
Gamma_infinity(x,z)=(Phi_(p_0)x,Phi_(p_1)x,z),
lambda_infinity=(Gamma_infinity)_*(m tensor m).        (3.2)
```

All measures are invariant Haar measures on closed shift subgroups of
`(F_2^3)^Z`.  By (1.3),

```text
E_(lambda_n)chi_q=1_(q in K_n),
E_(lambda_infinity)chi_q=1_(q in K_infinity),          (3.3)
```

where

```text
K_infinity=R(p_1,p_0,0).                              (3.4)
```

The second equality in (3.3) requires both `q_2=0` and
`q_0p_0+q_1p_1=0`; Bezout then gives (3.4).

### 3.1 All-orders mixing

The same Bezout identity recovers the source stream from the first two
tracks:

```text
x=y_1+Phi_(u^2+u^3+u^4)y_0.                          (3.5)
```

when `y_0=Phi_(p_0)x` and `y_1=Phi_(p_1)x`.  Thus
`Gamma_n` is a continuous group isomorphism from the binary Bernoulli shift
onto its image, with continuous inverse (3.5).  Every
`((F_2^3)^Z,lambda_n,S)` is therefore a fair one-bit Bernoulli system.

For the limit, (3.5) recovers `x` and the third track recovers the independent
stream `z`.  Hence the limiting system is the fair two-bit Bernoulli shift.
All finite systems and the limit are mixing of every finite order.  Their
entropy rates are respectively `log 2` and `2 log 2`; this entropy jump is
compatible with the leash convergence proved below.

---

## 4. Uniform bounded one- and two-block relations

Let

```text
V_L={q in R^3:supp(q_i) subset [-L,L] for i=0,1,2}.   (4.1)
```

### Theorem 4.1 (uniform two-block stabilization)

For every `L>=0`, if

```text
n>4(L+5),                                              (4.2)
```

then, simultaneously for every `k in Z`,

```text
K_n intersect (V_L+u^kV_L)
 =K_infinity intersect (V_L+u^kV_L).                  (4.3)
```

Taking the second block to be zero gives the identical one-block statement.

#### Proof

Let `q,r in V_L` and put

```text
A=q_0p_0+q_1p_1,       B=q_2,
C=r_0p_0+r_1p_1,       D=r_2.                         (4.4)
```

The condition `q+u^k r in K_n` is

```text
A+u^kC
 +u^(-2n)p_0B+u^(-n)p_1B
 +u^(k-2n)p_0D+u^(k-n)p_1D=0.                        (4.5)
```

These are six Laurent packets centered at

```text
0, k, -2n, -n, k-2n, k-n.                            (4.6)
```

Every packet is supported inside an interval of radius `L+5` around its
listed center.  Packets within each of the two translated triples are
disjoint under (4.2).  A packet from one triple can meet a packet from the
other only if

```text
|k-jn|<=2(L+5)              for some j in {-2,-1,0,1,2}. (4.7)
```

The five regimes in (4.7) are disjoint.  If none occurs, every packet in
(4.5) vanishes separately, giving

```text
A=B=C=D=0.                                             (4.8)
```

If `k=s` is in the `j=0` regime, the three isolated packet groups give

```text
A+u^sC=0,
p_0(B+u^sD)=0,
p_1(B+u^sD)=0.                                        (4.9)
```

The Laurent ring is a domain, so `B+u^sD=0`.  Equations (4.9) say exactly
that `q+u^kr in K_infinity`.

For completeness, the other four regimes force both blocks separately into
the limiting kernel.  Write `k=jn+s` with `|s|<=2(L+5)`.

```text
j= 1:  C=0, p_0B=0,
       p_1B+u^s p_0D=0  => B=D=0 => A=0;

j= 2:  C=0, p_1D=0, p_0B=0, p_1B=0
       => B=D=0 => A=0;

j=-1:  A=0, p_0D=0,
       p_0B+u^s p_1D=0 => B=D=0 => C=0;

j=-2:  A=0, p_1B=0, p_0D=0, p_1D=0
       => B=D=0 => C=0.                               (4.10)
```

Each displayed singleton or packet group is isolated from the others by
(4.2).  Hence (4.8) holds in all four cases.  We have proved the inclusion
from left to right in (4.3).  The reverse inclusion is immediate from
`K_infinity=Rs_1 subset K_n`.  QED.

### 4.1 Exact block-law consequence

Let `D_L` be the finite partition of `(F_2^3)^Z` by every coordinate

```text
y_i(t),             i=0,1,2, |t|<=L.                  (4.11)
```

Finite Fourier inversion on `F_2` and (3.3)--(4.3) give

```text
lambda_n|D_L=lambda_infinity|D_L,

Law_(lambda_n)(D_L,S^kD_L)
 =Law_(lambda_infinity)(D_L,S^kD_L)       for every k (4.12)
```

whenever (4.2) holds.  Here the second equality means equality of the whole
two-partition cell table, including overlapping blocks.  Consequently, for
arbitrary `D_L`-measurable bounded functions `F,G`,

```text
E_(lambda_n)[F (G o S^k)]
 =E_(lambda_infinity)[F (G o S^k)]        for every k. (4.13)
```

The supremum over `k` is therefore exactly zero, not merely small.

---

## 5. The leash metric, independently stated

Fix a standard nonatomic probability space `(M,B,mu)` and a countable
generating family `{A_i:i>=1}`.  For invertible measure-preserving
transformations define

```text
d(T,Q)=sum_i 2^(-i)[mu(TA_i triangle QA_i)
                    +mu(T^(-1)A_i triangle Q^(-1)A_i)],

a(T,Q)=sum_(i,j)2^(-i-j)
       |mu(TA_i intersect A_j)-mu(QA_i intersect A_j)|,

m(T,Q)=d(T,Q)+sup_(k in Z)a(T^k,Q^k).                 (5.1)
```

This is the complete leash metric on mixing transformations introduced by
Tikhonov; changing the particular countable generating family gives the same
topology.  Formula (5.1), rather than any R-598 assertion, is the definition
used in this audit.  See S. V. Tikhonov,
[A complete metric in the set of mixing transformations](https://www.mathnet.ru/php/getFT.phtml?jrnid=sm&paperid=3743&what=fullteng).

Local process convergence alone controls neither the `d` term on a fixed
probability space nor the supremum in (5.1).  Both are addressed explicitly
next.

---

## 6. One standard-space realization and full leash convergence

### Theorem 6.1 (common realization)

There are mixing transformations `T_n,T_infinity` on one standard nonatomic
probability space and one fixed countable generating algebra such that

```text
m(T_n,T_infinity)->0.                                 (6.1)
```

Under these realizations the fixed coordinate partition has process laws
`lambda_n` and `lambda_infinity`, respectively.

#### Proof

Choose integers `L_n->infinity` so slowly that

```text
n>4(L_n+5).                                            (6.2)
```

For example, `L_n=max(0,floor(n/8)-3)` works after discarding finitely many
initial `n`.  Equation (4.12) says that the atoms of `D_(L_n)` have exactly
the same probabilities under `lambda_n` and `lambda_infinity`.

Fix a measure-space isomorphism

```text
J_infinity:(M,mu)->((F_2^3)^Z,lambda_infinity).        (6.3)
```

For every atom `C` of `D_(L_n)`, the two standard conditional probability
spaces `(C,lambda_n(.|C))` and
`(J_infinity^(-1)C,mu(.|J_infinity^(-1)C))` are
nonatomic and isomorphic.  Choose such an isomorphism on every positive atom
and glue them.  This gives

```text
J_n:(M,mu)->((F_2^3)^Z,lambda_n),
J_n^(-1)C=J_infinity^(-1)C       (C in D_(L_n)).       (6.4)
```

Null atoms may be discarded.  Define

```text
T_n=J_n^(-1) S J_n,
T_infinity=J_infinity^(-1) S J_infinity.              (6.5)
```

These transformations are mixing of all orders by Section 3.

Enumerate all cylinder sets in `(F_2^3)^Z` as `C_1,C_2,...` and put

```text
A_i=J_infinity^(-1)C_i.                               (6.6)
```

They form a fixed countable generating algebra of `B`.  Given `I`, for all
large `n`, the partition `D_(L_n)` contains every `C_i`, `SC_i`, and
`S^(-1)C_i` with `i<=I`.  Equations (6.4)--(6.5) then give

```text
T_n^(+-1)A_i=T_infinity^(+-1)A_i       (i<=I).         (6.7)
```

The first `I` summands of `d(T_n,T_infinity)` are zero.  The weighted tail is
uniformly bounded by a constant times `sum_(i>I)2^(-i)`, so

```text
d(T_n,T_infinity)->0.                                 (6.8)
```

For the correlation term, fix `I` and choose `L` containing the supports of
`C_1,...,C_I`.  For all sufficiently large `n`, (4.12) and (6.4) give,
simultaneously for every `k in Z`,

```text
mu(T_n^k A_i intersect A_j)
 =lambda_n(S^k C_i intersect C_j)
 =lambda_infinity(S^k C_i intersect C_j)
 =mu(T_infinity^k A_i intersect A_j)       (i,j<=I).  (6.9)
```

The weighted sum of terms with `i>I` or `j>I` tends to zero uniformly in
`k`.  Hence

```text
sup_(k in Z)a(T_n^k,T_infinity^k)->0.                 (6.10)
```

Equations (6.8) and (6.10) prove (6.1).  QED.

The alignment in (6.4) is the essential full-algebra step.  If one aligned
only the three time-zero coordinate sets, (6.7) for a generating family and
the weak term `d` would be unproved.

---

## 7. The exact moving three-block spike

For `j=0,1,2`, let

```text
C_j={y:y_j(0)=0},
A_j=J_infinity^(-1)C_j.                               (7.1)
```

The partition alignment (6.4) ensures that, for all large `n`,

```text
A_j=J_n^(-1)C_j.                                      (7.2)
```

The moving generator `s_(2,n)` gives, pointwise under `lambda_n`,

```text
(-1)^(y_0(0)+y_1(n)+y_2(2n))=1.                      (7.3)
```

No proper subcollection of these three bits has a relation, so their law is
uniform on the four even-parity triples.  Under `lambda_infinity` the third
track is independent, and the first two displayed linear functionals are
distinct and hence independent under Haar Bernoulli.  The limiting three
bits are fully independent.  Transporting by (7.2) proves (0.5)--(0.6).

In particular, for the fixed centered signs

```text
F_j=2 1_(A_j)-1,
```

one has

```text
int F_0 (F_1 o T_n^n)(F_2 o T_n^(2n))dmu=1,
int F_0 (F_1 o T_infinity^n)
        (F_2 o T_infinity^(2n))dmu=0,                 (7.4)
```

up to simultaneous reversal of all exponents according to the image/preimage
convention.  The raw all-zero cell differs by exactly `1/8`.

Every one-block law of fixed cylinders and every two-block law at every
possibly moving separation has already stabilized by Theorem 4.1.  Therefore
(7.4) is the first exact correlation spike in arity.  It is invisible to the
leash metric by design: (5.1) contains only one-step weak convergence and a
uniform two-point correlation table.

For each fixed transformation `T_n`, the gaps in (7.4) are the fixed numbers
`n,2n`.  Sending a new tuple of gaps to infinity inside that same Bernoulli
system gives product by all-orders mixing.  The discontinuity arises only
because the transformation and the testing times move together.

---

## 8. Exact two- and three-scale rigidity for one fixed triple

This auxiliary lemma is independent of the special filters in (0.1).  Let
`(a,b,c) in R^3` be fixed and suppose that, for two distinct signed integers
`n,m`,

```text
a+u^n b+u^(2n)c=0,
a+u^m b+u^(2m)c=0.                                   (8.1)
```

Adding the equations (the same operation as subtracting in characteristic
two) and using Frobenius gives

```text
0=(u^n+u^m)b+(u^(2n)+u^(2m))c
 =(u^n+u^m)[b+(u^n+u^m)c].                           (8.2)
```

The Laurent ring is an integral domain, and `u^n+u^m` is nonzero because
`n!=m`.  Hence

```text
b=(u^n+u^m)c.                                        (8.3)
```

Substitution in the first equation cancels the two copies of `u^(2n)c` and
yields `a=u^(n+m)c`.  Thus the complete two-scale solution module is

```text
{h(u^(n+m),u^n+u^m,1):h in R}.                       (8.4)
```

In particular, two scales do not force the triple to vanish.  If a third
distinct scale `ell` also obeys the identity, applying (8.3) to the pairs
`(n,m)` and `(n,ell)` gives

```text
(u^m+u^ell)c=0.                                      (8.5)
```

Again the first factor is nonzero in a domain, so `c=0`, followed by `b=0`
and `a=0`.  This proves the three-scale claim for all Laurent polynomials,
not merely for bounded support.  Negative scales cause no change because
every monomial `u^j` is a unit.  There is also no hidden minus-sign issue:
`-1=1` in `F_2`.

---

## 9. Why a biased Fourier coefficient has no such stability

The exact lemma must not be softened into the assertion that

```text
|E chi_(a+u^n b+u^(2n)c)(X)|>=rho>0                 (9.1)
```

at infinitely many scales forces an exact or approximately recurrent
Laurent relation.  There are two elementary all-orders-mixing
counterstresses.

First, let the signs `X_t` be iid with `E X_t=beta`, where `0<beta<1`.  Once
the three fixed supports are disjoint after translation, the coefficient in
(9.1) is

```text
beta^W,
W=|supp(a)|+|supp(b)|+|supp(c)|,                     (9.2)
```

for every sufficiently separated scale.  Choosing `beta` close enough to
one makes (9.2) at least any prescribed `rho<1`.  This process is Bernoulli
and hence mixing of every order; the retained value is merely one-site
bias.

Even fair one-site marginals do not repair the claim.  Let `X_0` be a fair
sign, let `(E_t)_(t in Z)` be iid signs of mean `theta` with `0<|theta|<1`,
and define the stationary two-state Markov chain by

```text
X_(t+1)=X_t E_t.                                     (9.3)
```

It is primitive, therefore mixing of every order, and every `X_t` is fair.
For the fixed nonzero triple

```text
a=b=c=1+u,
```

the block character at time `t` is `X_tX_(t+1)=E_t`.  Consequently, for
every positive `n`,

```text
E[(X_0X_1)(X_nX_(n+1))(X_(2n)X_(2n+1))]=theta^3.    (9.4)
```

Thus a fixed positive lower bound persists at infinitely many scales even
with fair coordinates and with no zero Laurent polynomial.  If the three
fixed block characters are centered and one assumes threefold mixing, their
separated coefficient instead tends to zero; that is precisely a mixing
statement, not algebraic stability.  In the Haar-linear models of Sections
1--3 the Fourier coefficients happen to lie in `{0,1}`, so positivity is
equivalent there to an exact kernel relation.  Outside that special Haar
setting, even modulus one says only that a character is constant on the
measure's support, not that its indexing Laurent polynomial vanishes.

---

## 10. Exhaustive finite algebra audit

The companion script `verify_r600_laurent_leash.py` uses exact `F_2`
polynomial arithmetic and binary matrix ranks.

For a bounded two-block parameter space it compares two linear maps:

```text
finite:   (v_0,v_1,v_2) |->p_0v_0+p_1v_1+p_(2,n)v_2,
limit:    (v_0,v_1,v_2) |->(p_0v_0+p_1v_1,v_2).      (10.1)
```

The limit kernel is contained in the finite kernel.  Equality of the two
matrix ranks is therefore equivalent to equality of the bounded relation
spaces.  The checker exhausts

```text
L=0,...,6,
n in {12L+25,12L+26,12L+30},
|k|<=3n+4L+16,                                       (10.2)
```

and finds no counterrelation.  Outside the displayed `k` range the two
three-packet families in (4.5) are separated, so the support proof already
forces the limit relation.  The script also records expected pre-asymptotic
mismatches when `n` is too small relative to `L`; the uniform theorem is not
claimed there.

It separately verifies the Bezout identity, both proposed generators,
random generated-module elements, the limiting character test, and the
`1/8` raw-cell spike.  It also computes exact nullspaces for every pair and
triple of distinct signed scales in `{-3,...,4}`, through coefficient window
radius six: all 196 pair cases have precisely the classification (8.4), and
all 392 triple cases have zero kernel.  Finally it checks the two soft-bias
formulas (9.2)--(9.4) with exact rational arithmetic.  The checker passes.

---

## 11. Adversarial scope audit

1. **No reliance on R-598.**  The Laurent proof, common-space construction,
   and metric calculation are given here.  The only external input is the
   primary definition (5.1) of the leash metric.
2. **Full generating algebra.**  The isomorphisms align every atom of an
   increasing full cylinder partition.  Aligning only the three spike sets
   would be insufficient.
3. **Uniform time quantifier.**  Theorem 4.1 holds for every `k in Z` after
   fixing `L`; the supremum in the leash metric is not exchanged with a
   pointwise limit.
4. **Fixed versus moving objects.**  The sets `A_0,A_1,A_2` and the whole
   generating algebra are fixed.  The index `n`, transformation `T_n`, and
   times `n,2n` move.
5. **Mixing scope.**  Every system is Bernoulli and mixes in all orders.  The
   moving finite-lag relation does not contradict that statement.
6. **Entropy.**  The finite systems have entropy `log 2` and the limit has
   entropy `2 log 2`.  No entropy continuity is assumed for the leash
   topology.
7. **Null atoms.**  The finite partition alignment is made only on positive
   atoms.  Null atoms are common by equality of the finite laws and are
   discarded.
8. **Small `n`.**  Bounded relation spaces can differ before the packets
   separate.  Only the asymptotic statement (4.2) is used for convergence.
9. **Shift signs.**  The choice in (1.1) fixes the signs in (7.3).  The
   opposite cellular convention reverses all three times and leaves the
   leash and mixing claims unchanged.
10. **First spike.**  There is no one- or two-block discontinuity on fixed
    cylinders.  The first one is the threefold centered value `1` versus `0`,
    equivalently the raw intersection `1/4` versus `1/8`.
11. **Exact versus soft cross-scale data.**  Three exact polynomial
    identities force the fixed triple to vanish, while two leave the full
    rank-one module (8.4).  A lower bound on a Fourier coefficient is not an
    approximate identity; the iid and fair Markov examples in Section 9
    rule out that inference even under all-orders mixing.

The Laurent leash lemma is therefore accepted in its full common-space
form.  Its exact lesson is topological: uniform control of all fixed
two-point correlations does not control higher correlations tested at times
which move with the transformation.
