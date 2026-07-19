# R-815: a persistent current response is not hard Markov equality

## 0. Verdict

The hard-response route does not follow from the presently frozen packet
normalization.

R-804 retains a fixed marked scalar

```text
Re <m_0,B_X> >= delta > 0,                          (0.1)
```

and R-810 identifies the complete current barycenter as

```text
B_X=P_0[Diag S_X^0+c_X].                            (0.2)
```

These statements give a nonzero lower frame.  They do not say that any
Markov contraction is saturated.  In particular, after the R-791 top-channel
reduction the unconditional quantitative conclusion has the form

```text
||Q P_top|| >= kappa(delta,B,r) > 0,                 (0.3)
```

where the proved value is generally strictly below one.  Neither (0.1) nor
(0.2) bounds the averaged conditional-variance defect from above.  The
current response can live entirely in the same-fiber covariance `c_X`, with
no crossed linear term at all.

There are two distinct hard thresholds which must not be conflated:

```text
||Q P_top||=1                                      operator norm one;

exists h!=0 in Ran(P_top) with ||Qh||=||h||        attained equality.
                                                               (0.4)
```

Only the second statement gives a deterministic common variable.  The first
can hold with scalar multiplicative domain.

This note gives two sharp firewalls.

1. For every `0<rho<1`, an iid-time, mixing, full-cylinder-support
   proper-independent joining has

   ```text
   ||Q P_top||=rho,
   B=rho u,             <u,B>=rho,
   ||B||_2^2=rho^2,
   int Gamma_Q(h)=1-rho^2.                          (0.5)
   ```

   Thus an arbitrary strictly positive response, with the exact R-810
   same-fiber covariance typing and unit normalization, does not force a
   hard mode.
2. A countable-palette version with parameters `rho_k` increasing to one
   has `||Q P_top||=1` but no nonzero equality vector and scalar
   multiplicative domain.  Norm one without norm attainment still does not
   produce a secret.

Both firewalls are abstract invariant PI joinings.  They do not reproduce
the literal long current packet: under the iid-time law the response of
`F o W^x` and `G o W^(C-x)` vanishes unless `2x=C`, so a packet of `N`
distinct leaves has response at most `rho/N`.  They are also not separated
scalar-power clusters of the Bernoulli marginal.  Hence they refute the
Markov/proper-face inference, not the Rokhlin theorem.

Conditionally, an attained hard equality does have the desired consequence.
For an invariant proper-product joining, it gives a nontrivial deterministic
equivariant factor which is measurable from the full remote coalition and
independent of every proper remote coalition.  Its centered pullback is a
pure-top multiplicative subalgebra.  After the already licensed Pinsker
localization of R-658/R-597, the base has zero entropy, so this lands exactly
on the R-487 mixing zero-entropy perfect-secret/PID frontier.  R-487 records
that frontier as open.  Before Pinsker localization, positive entropy does
not contradict the hard secret: coordinatewise XOR on a Bernoulli group
shift is an explicit mixing example.

Thus the hard-response route currently requires two new origin-sensitive
gates:

```text
G_current-hard-saturation:
  the literal phase-persistent current graph packets force
  int Gamma_Q(h_n) -> 0 for normalized pure-top h_n;            (0.6)

G_hard-mode-attainment:
  the resulting approximate modes yield one nonzero attained
  equality vector, rather than escaping weakly.                 (0.7)
```

Even after (0.6)--(0.7), the unrestricted zero-entropy conclusion is the
R-487 deterministic top-factor/PID problem unless the one-`T` provenance
supplies an additional excluded Latin, medial, finite-width, or spectrally
singular structure.  No theorem claim is made.

---

## 1. What the frozen mark actually gives

On a phase-good R-804 subcube, (0.1) and Cauchy--Schwarz give only

```text
||B_X||_2 >= delta/||m_0||_2.                       (1.1)
```

The exact convex lower-frame identity is

```text
E_Z ||B_Z||_2^2 >= ||E_ZB_Z||_2^2
                 >= delta^2/||m_0||_2^2.            (1.2)
```

It is a lower bound, not an equality case.  R-804's phase-persistence bound

```text
P(Re<m_0,B_Z> >= delta/2) >= delta/(2B-delta)        (1.3)
```

also records only a positive frequency.  No term on its right tends to the
upper envelope `B`.

R-810 makes the obstruction more explicit.  For one polarized payload,

```text
a_x=J A_x,              b_x=J B_x,
r_x=J(A_xB_x),

S_X=1/(2N) sum_x(a_x tensor b_x+b_x tensor a_x),
c_X=1/N sum_x[r_x-a_xb_x],

B_X=P_0[Diag S_X^0+c_X].                            (1.4)
```

A phase can therefore be supported by any of the following:

```text
P_0 Diag S_X^0,
P_0 c_X,
or their signed combination.                        (1.5)
```

In particular, (1.4) need not be the image `Qh` of one normalized linear
top input.  Before asking for equality, one must first produce such an input
and control its conditional variance.

R-791 supplies the exact available estimate.  If all leaf inputs are bounded
by `B` and `||B_X||_2>=delta`, then some top leaf has a nonzero image and

```text
||Q P_top|| >= delta/(6*2^(r-1)B^2).                (1.6)
```

The right side is a positive constant; it has no mechanism tending to one.
The additional hypothesis which would change the conclusion is precisely

```text
average_x int Gamma_Q(h_x) -> 0,                    (1.7)
```

on the same phase-persistent leaves.  Positivity does not prove (1.7),
because the centered term `P_0 Gamma_Q(h_x)` has no sign against the fixed
mark.

---

## 2. Equality, multiplicative domain, and the secret factor

Let `lambda` be an invariant joining of a source system `(X,mu,T)` and
remote systems `(Y_i,nu_i,R_i)`, `1<=i<=s`.  Assume the remote marginal is
the product `nu=product_i nu_i`.  Disintegrate over the source and define

```text
(Qg)(x)=E_lambda(g(Y_1,...,Y_s)|X=x).                (2.1)
```

For `g in L2(nu)`, conditional variance gives

```text
Gamma_Q(g)=Q|g|^2-|Qg|^2 >=0,

int Gamma_Q(g)dmu
  =||g||_(L2(nu))^2-||Qg||_(L2(mu))^2.              (2.2)
```

### Lemma 2.1 (attained equality is deterministic common data)

If `g` is nonconstant and

```text
||Qg||_2=||g||_2,                                    (2.3)
```

then, with `f=Qg`,

```text
g(Y_1,...,Y_s)=f(X)             lambda-a.s.          (2.4)
```

Indeed the left side of (2.2) is

```text
E_lambda |g(Y)-Qg(X)|^2,
```

so (2.3) makes it zero.  Bounded functional calculus in `g` is then common
data as well.  Since the joining is invariant, every orbit translate obeys

```text
g o (product_i R_i)^n=f o T^n        lambda-a.s.     (2.5)
```

The countable orbit algebra therefore defines a standard equivariant common
factor `(Z,zeta,S)`.

Now assume the full `(s+1)`-role joining is proper-product: the marginal on
every strict set of roles is the corresponding product.  Then the source
role, and hence its factor `sigma(f o T^n:n in Z)`, is independent of every
proper remote coalition.  By (2.4)--(2.5), the same factor is measurable
from all remote roles together.  It is a perfect-secret factor.  Equivalently,
for every centered output observable `phi`, its remote pullback satisfies

```text
E(phi(g_orbit)|Y_i:i in I)=0
               for every I proper subset [s],        (2.6)
```

so it lies in the pure top Hoeffding sector.  Pullback is unital and
multiplicative on bounded functions; hence this is exactly the nonzero
invariant multiplicative top subalgebra of R-487.

This lemma uses an attained equality.  The statement

```text
||Q P_top||=1                                        (2.7)
```

only supplies normalized approximate equality vectors.  In an
infinite-dimensional top space they may converge weakly to zero.  Norm
attainment or another compactness/algebra extraction is an additional
step.

---

## 3. The finite-palette mixing noisy PI firewall

Fix `s>=2` and `0<rho<1`.  At every time `t`, let

```text
U_t,A_(1,t),...,A_(s,t) in {+1,-1}
```

have the one-letter law

```text
P(u,a_1,...,a_s)
 =2^(-(s+1))[1+rho u product_i a_i].                (3.1)
```

Take these letters independently over `t in Z` and let every role action be
the bilateral shift.

### 3.1 Positivity, mixing, and proper faces

Every one-letter atom has probability

```text
2^(-(s+1))(1+rho)  or  2^(-(s+1))(1-rho),           (3.2)
```

so the law has full support and a strictly positive density with respect to
the one-letter product law.  Every finite process cylinder is positive.
The process joining is Bernoulli, hence mixing.

If any one of the `s+1` roles is summed out, the interaction character in
(3.1) sums to zero.  The same is true after omitting any larger nonempty set
of roles.  Thus every proper one-letter marginal is uniform product.  The
iid-time construction upgrades this to product of the complete role
processes for every strict role set.

### 3.2 Exact top-channel norm

Put

```text
H_t=product_(i=1)^s A_(i,t).                         (3.3)
```

For the conditional Markov operator from all remote role processes to the
source process,

```text
QH_t=rho U_t.                                        (3.4)
```

More generally, expand remote functions in the process Walsh basis.  A
Walsh character has nonzero conditional expectation only when, at each time
it uses, it contains either no remote role or all `s` remote roles.  For a
nonempty finite time set `K`,

```text
Q product_(t in K)H_t
  =rho^|K| product_(t in K)U_t.                      (3.5)
```

All other nonconstant Walsh characters map to zero.  Consequently

```text
||Q||_(L2_0(remote)->L2_0(source))
 =||Q P_top||=rho,                                   (3.6)
```

with equality on `H_0`.  Since `rho<1`, the multiplicative domain is scalar.
For the unit top input `H_0`, the exact defect is

```text
Gamma_Q(H_0)=1-rho^2,
int Gamma_Q(H_0)=1-rho^2.                            (3.7)
```

### 3.3 Exact R-810 current-covariance constants

Choose a nonempty proper set `I subset [s]` and at one time put

```text
F=product_(i in I)A_i,
G=product_(i notin I)A_i.                            (3.8)
```

Every factor in (3.8) is a proper remote Walsh character, whereas `FG=H`.
Thus

```text
QF=0,             QG=0,             Q(FG)=rho U.    (3.9)
```

For the one-leaf R-810 catalogue this is exactly

```text
a=b=0,
S^0=0,
c=rho U,
B=P_0c=rho U.                                        (3.10)
```

With the unit frozen mark `m_0=U`,

```text
Re<m_0,B>=rho,
||B||_2^2=rho^2,
||m_0||_2=||F||_2=||G||_2=1.                         (3.11)
```

Thus any desired response constant `delta in (0,1)` is realized by
`rho=delta`, with no normalization slack hidden in the inputs.  In R-804's
notation the scalar envelope is one; its general lower bound in (1.3) is
`rho/(2-rho)`, while this fixed local catalogue is phase-good with
probability one.  Nevertheless the Markov defect is the positive constant
`1-rho^2`.

This improves the static noisy stress in R-791 in exactly two ways: the
actions here are mixing and the response is the literal R-810 fiber
covariance `Q(FG)-(QF)(QG)`.

---

## 4. Norm one can still have no equality vector

The distinction in (0.4) has a proper-independent mixing realization.
Let the one-time alphabet of every role be the compact product group

```text
G={+1,-1}^N
```

with Haar product measure.  For each palette coordinate `k`, independently
use (3.1) with a parameter

```text
0<rho_k<1,                 sup_k rho_k=1.            (4.1)
```

Then take the time letters iid and shift them.  Every finite cylinder is
positive, every proper role-process marginal is product, and the joining is
mixing.  It need not have a globally bounded density relative to the full
infinite product; only the stated full-cylinder support is used.

Let

```text
H_(k,t)=product_i A_(i,k,t).
```

Then

```text
QH_(k,t)=rho_k U_(k,t).                              (4.2)
```

The finite Walsh characters form an orthonormal basis.  Every surviving
nonconstant character has a multiplier

```text
product_((k,t) in E) rho_k <1.                       (4.3)
```

Therefore

```text
||Q P_top||=sup_k rho_k=1,                           (4.4)
```

but for every nonzero centered `g`, its Walsh expansion gives

```text
||g||_2^2-||Qg||_2^2
 =sum_(E nonempty)[1-(product_((k,t) in E)rho_k)^2]
                   |g_hat(E)|^2
   +sum_(killed E)|g_hat(E)|^2
 >0.                                                  (4.5)
```

Hence there is no nonzero equality vector and `MD(Q)=C1`.  Approximate hard
modes simply move to palette coordinates `k->infinity`; they have no
nonzero strong or weak limit.  This is the sharp firewall against replacing
attained equality by the scalar assertion `||Q P_top||=1`.

---

## 5. The hard endpoint and the R-487 frontier

At `rho=1`, (3.1) becomes the hard parity law

```text
U_t=product_i A_(i,t)                  a.s.          (5.1)
```

All proper role marginals remain product, but half of the full atoms now
have probability zero.  The top character satisfies

```text
QH_t=U_t,
Gamma_Q(H_t)=0,                                      (5.2)
```

and its orbit generates a deterministic equivariant perfect-secret factor.
This is exactly the transition from the noisy firewall to Lemma 2.1.

The entropy ledger has two different scopes.

### 5.1 Before Pinsker localization

For the Bernoulli shift, (5.1) is a genuine mixing positive-entropy perfect
secret.  More generally R-487 proves only

```text
h(S)<=h(T).                                          (5.3)
```

When `h(T)>0`, this does not force `S` to be trivial or to have zero entropy.
Thus neither mixing nor the fact that all roles have the same marginal law
excludes an attained hard top algebra.

### 5.2 After the licensed least-order Pinsker localization

R-658 and R-597 first pass the least-order defect to the completed Pinsker
factor and choose all subsequent readers afresh there.  From that point the
base `T` is mixing and

```text
h(T)=0.                                              (5.4)
```

If Lemma 2.1 were reached while retaining that provenance, (5.3) would give
`h(S)=0`.  The output is also mixing as a factor of `T` and diffuse if
nontrivial.  This is precisely the unrestricted mixing zero-entropy
perfect-secret problem of R-487.  Cross-splicing gives a nonproduct
pairwise-independent self-joining after a finite-power change of base, and
the binary invariant-factor formulation is the recorded PID/Ryzhikov
frontier.  It is not currently an available contradiction.

The literal one-`T` graph origin does not by itself add Latin divisions,
mediality, a finite-window decoder, or convolution singularity.  R-487
excludes several such strengthened sectors, but none has been extracted
from the current packet chronology.

---

## 6. Exact chronology and provenance ledger

The finite-palette firewall deliberately keeps the distinction between an
abstract invariant joining and a current graph packet visible.  For the
split functions in (3.8), let

```text
F_p=F o W^p,                    G_q=G o W^q.
```

Independence over time and proper-face cancellation give

```text
Q(F_pG_q)=0                  if p!=q,
Q(F_pG_p)=rho U_p.                                      (6.1)
```

The R-810 current chronology uses

```text
p=x,                         q=C-x.                    (6.2)
```

Among distinct packet leaves, (6.1) can be nonzero only at `2x=C`, hence at
most once.  For an `N`-leaf normalized packet, even a moving optimally
aligned unit mark sees at most

```text
rho/N.                                                   (6.3)
```

With the genuinely frozen mark it sees no more.  Thus the firewall cannot
produce the phase-persistent large packets of R-804.

Likewise, with Bernoulli marginal `T`, separated scalar-power graph joinings
converge to product by mixing of all orders.  The nonproduct laws (3.1) and
(5.1) are equivariant self-joinings of copies of the same marginal system,
but they are not limits of the licensed separated graph rows.  Calling them
graph-origin counterexamples would be false.

What remains potentially useful is exactly the information discarded by
the abstract Markov reduction:

```text
same fixed cofinal scalar-power sequence,
literal current pairing x with C-x,
one frozen phase and mark,
triangular graph-row chronology,
and zero-entropy Pinsker provenance.                  (6.4)
```

To force hard equality, these tags must prove the diagonal/offdiagonal
conditional-variance release left open in R-791 and the current
diagonal/covariance release left open in R-810.  A positive lower frame
alone cannot do so.

---

## 7. Final implication table

```text
R-804 fixed phase/mark
 -> nonzero current norm;                                      PROVED

R-810 current identity
 -> B=P_0[Diag S^0+c];                                        PROVED

nonzero marked current response
 -> ||Q P_top|| bounded away from zero (after R-791 typing);   PROVED

nonzero marked current response + PI + mixing
 -> ||Q P_top||=1;                                             FALSE
                                      finite noisy parity (3.1)

||Q P_top||=1
 -> attained equality / nontrivial MD;                          FALSE
                                      escaping palette (4.1)

attained nonconstant equality + invariant proper-product law
 -> deterministic equivariant perfect-secret factor;           PROVED

the same after frozen Pinsker localization
 -> mixing zero-entropy multiplicative top factor;              PROVED

mixing zero-entropy multiplicative top factor
 -> contradiction;                                             OPEN
                                      R-487/PID frontier

literal current graph chronology
 -> hard saturation and norm attainment;                        OPEN
                                      gates (0.6)--(0.7)
```

The hard-response strategy is therefore a valid conditional reduction, but
it neither closes the current-energy gate nor bypasses the recognized
zero-entropy deterministic-secret frontier.
