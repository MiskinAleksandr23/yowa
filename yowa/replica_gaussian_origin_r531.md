# R-531: fixed-witness replica amplification versus the finite Gaussian window

## 0. Verdict

Let `r=s+1` be a least failed mixing order, let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),             y in Y=X^s,          (0.1)
```

be its nonproduct proper-product off-diagonal cluster, and let

```text
QF(x)=int F(y)kappa_x(dy).                                      (0.2)
```

R-425/R-522 realizes every finite conditional-replica law by one ordinary
tuple of pairwise-separated powers of the original transformation.  R-520
now gives Gaussian moments through degree `2r+1` in every compatible marked
proper-product hierarchy.  This report tests whether these two facts force
the top response in (0.2) to vanish.

They do not combine into a contradiction with the currently licensed
quantifiers.  The strongest new positive statement is instead an explicit
origin-preserving singularity rate.

Choose one fixed bounded centered top witness `F` and put

```text
q=QF,             a=||q||_2>0,             M=||F||_infinity.     (0.3)
```

There is one fixed nonzero integer `h`, chosen from mixing of this same
`q`, such that the R-522 one-row affinity `c_h` satisfies

```text
c_h<=sqrt(1-a^2/(4M^2)),                                      (0.4)

Hel(nu,(R_(N,h))_*nu)=c_h^N
 <=exp[-N a^2/(8M^2)].                                        (0.5)
```

If the witness comes from bounded normalized coordinate tests with original
top correlation `t`, then `a>=t` and the right side of (0.5) may be replaced
by `exp[-Nt^2/(8M^2)]`.  Every finite comparison in (0.5), and a concrete
prefix-versus-tail empirical detector using only this fixed `F`, has
ordinary one-`T` separated-tuple provenance.

Thus a nonzero response makes partial shifts **exponentially singular**.
To contradict it, origin would have to supply a lower bound such as

```text
Hel(nu,(R_(N,h))_*nu)>=exp[-o(N)].                              (0.6)
```

Neither the degree-`(2r+1)` Gaussian theorem nor ordinary finite graph
origin supplies (0.6).  The Gaussian theorem is for a fixed finite family
in one fixed compatible complete-grid hierarchy.  The replica decoder uses
a number of blocks tending to infinity.  Its exact tail/Fock decomposition
is

```text
N^(-1/2)sum_(j=1)^N F(y^j)=sqrt(N)q(K)+Z_N,                    (0.7)
E(Z_N|Tail)=0,          sup_N||Z_N||_2<infinity.               (0.8)
```

The directing term in (0.7) has norm `sqrt(N)a`; it is not a bounded
Gaussian fluctuation which R-520 controls.

Finally, a Bernoulli noisy-parity conditional kernel, followed by ordinary
iid Cartesian cell averaging, realizes all abstract replica, equivariance,
proper-face, fixed-shift, tail, and positivity identities, has joint
Gaussian convergence of **all** fixed moments, and still has a nonzero fixed
response and singular partial shifts.  It is not asserted to be an
off-diagonal cluster of the Bernoulli shift.  The missing ingredient is
therefore exactly an origin-sensitive subexponential affinity lower bound
across the shifted-prefix/unshifted-tail interface, not more fixed Gaussian
moments.

---

## 1. One fixed top witness

Because `lambda!=mu^r` and every proper marginal of `lambda` is product,
bounded rectangles and coordinatewise centering give real functions

```text
f_i in L_infinity(mu),       int f_i dmu=0,
||f_i||_2=1,                 0<=i<=s,                         (1.1)
```

such that

```text
t=|int product_(i=0)^s f_i(x_i)d lambda|>0.                    (1.2)
```

Fix these functions once and for all.  Put

```text
F(y)=product_(i=1)^s f_i(y_i),
q(x)=QF(x),
M=||F||_infinity=product_(i=1)^s||f_i||_infinity.              (1.3)
```

The remote marginal is `mu^s`, so `F` and `q` are centered.  Moreover

```text
t=|<f_0,q>|<=||q||_2=:a.                                      (1.4)
```

In particular `a>0`.  No witness changes with the replica number, row
parameter, or partial shift below.

For every fixed `k`, R-522 constructs ordinary integer rows

```text
Y_j^L(x)
 =(T^d_1(m_(L,j))x,...,T^d_s(m_(L,j))x),       1<=j<=k,        (1.5)
```

such that all `1+ks` displayed times are pairwise separated and

```text
Law(x,Y_1^L,...,Y_k^L)
 ->mu(dx)product_(j=1)^k kappa_x(dy^j).                        (1.6)
```

Adding one fixed integer `h` to all `s` times in any prescribed finite set
of complete blocks preserves separation and gives conditional kernels
`kappa_(T^h x)` in exactly those blocks.  These are ordinary unweighted
one-orbit limits, not abstract copies substituted for the original system.

---

## 2. A quantitative witness-to-Hellinger theorem

Let

```text
c_h=Hel(kappa_x,kappa_(T^h x)).                                (2.1)
```

R-522 proves that this is almost surely constant for every fixed `h` and
that, for the row-only infinite replica law `nu`,

```text
Hel(nu,(R_(N,h))_*nu)=c_h^N.                                  (2.2)
```

The following gives a numerical gap from the one fixed witness.

### Theorem 2.1 (fixed-witness affinity exponent)

There is an integer `h!=0` for which

```text
c_h^N<=exp[-N a^2/(8M^2)]
     <=exp[-N t^2/(8M^2)]                         for every N. (2.3)
```

Consequently

```text
||nu-(R_(N,h))_*nu||_TV
 >=1-exp[-N t^2/(8M^2)].                              (2.4)
```

Here total variation is `sup_A|P(A)-Q(A)|`.

#### Proof

Mixing gives

```text
<q,U_T^h q> ->0                                      as |h|->infinity. (2.5)
```

Choose one fixed nonzero `h` such that

```text
|<q,U_T^h q>|<=a^2/2.                                (2.6)
```

Then

```text
||q-q o T^h||_2^2
 =2a^2-2 <q,U_T^h q> >=a^2.                          (2.7)
```

For probability laws `P,Q`, Hellinger affinity and total variation obey

```text
||P-Q||_TV<=sqrt(1-Hel(P,Q)^2).                       (2.8)
```

Therefore, for any real `G` with `||G||_infinity<=M`,

```text
|int GdP-int GdQ|
 <=2M sqrt(1-Hel(P,Q)^2).                             (2.9)
```

Apply (2.9) pointwise with

```text
P=kappa_x,              Q=kappa_(T^h x),              G=F.    (2.10)
```

The affinity is the constant `c_h`, so (2.7) gives

```text
a^2
 <=4M^2(1-c_h^2),
c_h<=sqrt(1-a^2/(4M^2))
    <=exp[-a^2/(8M^2)].                               (2.11)
```

Combine (2.2), (2.11), and `a>=t`.  Finally

```text
1-||P-Q||_TV<=Hel(P,Q)                                (2.12)
```

gives (2.4).  QED

The estimate is intentionally rate-free with respect to the original
mixing row.  Mixing is used only to choose one fixed `h`; the exponential
replica rate then depends solely on the already fixed response witness.

### Corollary 2.2 (the exact quantitative origin target)

Any theorem deriving, from ordinary off-diagonal origin, the lower bound

```text
Hel(nu,(R_(N,h))_*nu)>=exp[-o(N)]                    (2.13)
```

for the fixed shift chosen above would force `t=0`, contradicting (1.2).
It would therefore exclude the least failed order.  A uniform positive
lower bound is more than necessary; any zero Hellinger exponent suffices.

At finite graph stages the unshifted and partially shifted full-state graph
laws are mutually singular unless their time vectors differ by one common
translation.  Their affinity is exactly zero.  Hence (2.13) cannot be
obtained by lower semicontinuity from the ordinary approximants.

---

## 3. A finite empirical detector with ordinary one-`T` provenance

The Hellinger formula uses an infinite untouched tail to identify the
directing kernel.  The same fixed witness gives a completely finite
detector.

For integers `N,L>=1`, put

```text
A_N=N^(-1)sum_(j=1)^N F(y^j),
B_L=L^(-1)sum_(j=N+1)^(N+L)F(y^j),
D_(N,L)=(A_N-B_L)^2.                                  (3.1)
```

Under the unshifted replica law, conditional iid gives

```text
E D_(N,L)
 =int Var_(kappa_x)(F)dmu(x)(N^(-1)+L^(-1))
 <=M^2(N^(-1)+L^(-1)).                                (3.2)
```

Shift the first `N` blocks by the fixed `h` of Theorem 2.1 and leave the
next `L` blocks unshifted.  Conditional independence now gives

```text
E_h D_(N,L)
 =||q o T^h-q||_2^2
  +N^(-1)int Var_(kappa_(T^h x))(F)dmu
  +L^(-1)int Var_(kappa_x)(F)dmu
 >=a^2.                                                (3.3)
```

Since `0<=D_(N,L)<=4M^2`, the total-variation distance of these two finite
`(N+L)`-row marginals is at least

```text
[a^2-M^2(N^(-1)+L^(-1))]/(8M^2).                     (3.4)
```

For `N=L` large this is at least `a^2/(16M^2)>0`.

For each fixed pair `(N,L)`, both laws in (3.2)--(3.3) are limits of
ordinary graph laws whose `1+s(N+L)` times are pairwise separated.  To make
one sequence with `N=L->infinity`, carry out the R-522 backwards selection
at stage `N` with the single cylinder test `D_(N,N)`, error `o(N^-2)`, and
minimum separation at least `N`.  This produces one triangular sequence of
ordinary separated tuples realizing the gap (3.2)--(3.4).

The number of cells in those tuples grows with `N`.  This is precisely why
the construction is not a fixed-order mixing test, even though the witness
inside every block is the same fixed `F`.

---

## 4. The exact directing/Fock decomposition

Let `Tail=sigma(kappa_x)` be the replica tail from R-522 and write

```text
S_N=N^(-1/2)sum_(j=1)^N F(y^j).                       (4.1)
```

Conditional iid gives the orthogonal decomposition

```text
S_N=sqrt(N)q(K)+Z_N,                                  (4.2)
E(Z_N|Tail)=0,                                        (4.3)
||Z_N||_2^2=int Var_(kappa_x)(F)dmu(x).               (4.4)
```

In particular,

```text
E(S_N|Tail)=sqrt(N)q(K),                              (4.5)

||S_N||_2^2
 =N||q||_2^2+int Var_(kappa_x)(F)dmu
 =int F^2dmu^s+(N-1)a^2.                              (4.6)
```

Equation (4.2) is the relevant Fock ledger.  `Z_N` is the conditionally
centered fluctuation sector and may have a Gaussian or Gaussian-mixture
limit.  The nonzero response is a directing-mode displacement of norm
`sqrt(N)a`; Gaussianizing the fluctuation does not remove it.

If one had a theorem asserting a uniform `O(1)` second moment for the
replica sums `S_N`, (4.6) would force `a=0`.  No high Gaussian degree would
be needed.  The issue is that `S_N` is not the complete-grid average to
which R-520 applies.

The normalized law-of-large-numbers average makes the same point in the
opposite scaling:

```text
N^(-1)sum_(j=1)^N F(y^j)->q(K)              in L2.     (4.7)
```

Recovering `q` is an increasing-replica tail operation, not a fixed-chaos
identity in the original hierarchy.

---

## 5. Exact scope of the degree-`(2r+1)` Gaussian theorem

Let `F_d` denote the common complete-grid average of a fixed top payload in
one compatible marked physical hierarchy, and let `G_(j,d)(g)` be finitely
many individual-role averages.  R-520 upgrades the R-521 ledger by one
degree: joint moments are Gaussian through total degree `2r+1`.  Hence for
every fixed polynomial `P` of degree at most `2r`,

```text
int F_d P((G_(j,d)(g))) ->0.                           (5.1)
```

This has three consequences for the replica proposal.

1. **Fixed family, not growing replicas.**  Equation (5.1) permits any
   finite collection fixed before `d->infinity`.  The tail decoder in
   (3.1) or (4.7) uses `N->infinity`.  Although its polynomial degree is
   only one or two, the number of coordinate blocks and the test itself
   grow.  No uniform-in-`N` estimate follows from (5.1).

2. **Complete-grid addresses, not conditional rows.**  An occurrence
   `F(Y_j^L(x))` is a fixed `F` evaluated on an internally moving `s`-tuple
   of powers.  Treating different `j` as independent hierarchy cells would
   require uniform mixing for these moving composite functions.  Their
   covariance actually converges to `a^2`, as (4.6) records.  This is the
   ordered weak-product operation which the replica construction was
   designed not to assume.

3. **Projection cannot lower Hellinger information.**  Hellinger affinity
   increases under a measurable projection.  A fixed finite Gaussian
   statistic may have asymptotically identical laws under the unshifted and
   prefix-shifted arrays while the full arrays have affinity `c_h^N`.  The
   discrepancy lives across the shifted-prefix/unshifted-tail interface,
   which no prefix-only complete-grid statistic sees.

Indeed, (5.1) points away from a measurability contradiction: the Gaussian
coordinate corresponding to the common response is asymptotically
independent of every fixed individual Gaussian field.  It does not say the
response is measurable from that field or from finitely many replicas.

---

## 6. Why R-425 amplification does not repair the quantifiers

R-425 supplies genuine one-`T` proper-product defects at

```text
r_(n+1)=2(r_n-1),
r_n=2^n(r_0-2)+2.                                      (6.1)
```

The inherited fixed coordinate tests satisfy the exact response recursion

```text
t_(n+1)=||Q_nF_n||_2^2,
t_n^2<=t_(n+1),
t_n>=t_0^(2^n).                                       (6.2)
```

This does not turn R-520 into one all-degree theorem for the original
witness.

First, the joining, arity, remote product space, inherited payload, and
compatible hierarchy all change with `n`.  The output defect is not a
marginal extension from which the original response can be recovered.

Second, R-425 proves a high-arity base cluster but not the newest-outer-face
product compatibility needed to iterate the literal complete-grid hierarchy.
That compatibility would exchange the two ordered row limits in R-425
Section 6.2.  The finite Gaussian theorem cannot be applied to the amplified
cluster until this separate hypothesis is supplied.

Third, even if compatible hierarchies are granted at every amplified arity,
the quantitative witness may weaken.  If the inherited remote witness is
duplicated at every square step, then

```text
||F_n||_infinity=M_0^(2^n).                            (6.3)
```

The inherited data provide the following lower certificate for the
Hellinger exponent in Theorem 2.1:

```text
t_n^2/(8||F_n||_infinity^2)
 >=(t_0/M_0)^(2^(n+1))/8,                              (6.4)
```

which need not be uniform when `t_0<M_0`.  The shift selected from mixing
may also depend on `n`.  Larger Gaussian degree in these different
hierarchies therefore gives no fixed lower-affinity comparison for the
original `q`.

---

## 7. An all-moment Gaussian replica stress

The following standard probability model shows that even all fixed Gaussian
moments do not imply the missing affinity lower bound.

Let

```text
X={-1,1}^Z,
mu=(fair sign)^Z,
T=the Bernoulli shift.                                  (7.1)
```

Write the anchor as `A=(A_t)`.  Conditional on `A`, independently over
replica labels `j` and times `t`, choose fair signs
`U_(j,1,t),...,U_(j,s-1,t)` and signs `E_(j,t)` with mean
`epsilon in (0,1]`, and put

```text
U_(j,s,t)=A_t E_(j,t) product_(i=1)^(s-1)U_(j,i,t).    (7.2)
```

Let `kappa_A` be the law of the full remote row `U^j`.  Then

```text
(kappa_A)_I=mu^I             for every proper I subset [s],
int kappa_A dmu(A)=mu^s,
kappa_(TA)=(T^s)_*kappa_A.                              (7.3)
```

For the one fixed witness

```text
F(y)=product_(i=1)^s y_i(0),                            (7.4)
```

one has

```text
QF(A)=epsilon A_0,
||QF||_2=epsilon.                                      (7.5)
```

The replica tail recovers the anchor path by empirical parities.  For every
`h!=0`, `kappa_A` and `kappa_(T^hA)` are mutually singular almost surely by
the product likelihood/Kakutani criterion, so

```text
c_h=0.                                                 (7.6)
```

The time action on the complete row array and on its directing tail is
Bernoulli and mixing of all orders.

Now take `L` iid Cartesian cell copies of the whole joining.  With

```text
H_L=L^(-1/2)sum_(ell=1)^L
       product_(i=1)^s U_(i,0)^(ell),                  (7.7)
```

and any fixed finite family of individual-role empirical averages, the
summand vectors are iid and bounded.  The multivariate iid CLT, with uniform
integrability of every fixed power, gives joint Gaussian convergence of
**all** moments.  Topness makes the limiting `H_L` coordinate independent
of every individual-role Gaussian coordinate.

Nevertheless its conditional response is

```text
E(H_L|A^1,...,A^L)
 =epsilon L^(-1/2)sum_(ell=1)^L A_0^ell,               (7.8)
```

whose `L2` norm is exactly `epsilon` for every `L`.  Conditional replicas
still recover all the anchor copies, and partial shifts remain singular.
Thus even an all-moment Gaussian Cartesian hierarchy coexists with a fixed
nonzero response norm and the strongest possible Hellinger failure.

The model is an honest standard Bernoulli dynamical/cochannel system and
realizes conditional iid, proper faces, equivariance, fixed separate-shift
identities, tail recovery, and Gaussian cell averages.  It is **not** an
off-diagonal cluster of the Bernoulli shift, which is mixing of all orders.
Asserting such a realization would be asserting a counterexample to the
target theorem.  The stress proves that the abstract Gaussian/replica
package, without the missing origin comparison (2.13), is insufficient.

For a calibrated nonzero affinity, R-522's common-component kernel

```text
kappa_A^c=c mu^s+(1-c)eta_A,
0<=c<1,                                                (7.9)
```

has the same fixed-response and Gaussian-cell conclusions and satisfies

```text
Hel(nu^c,(R_(N,h))_*nu^c)=c^N.                        (7.10)
```

This realizes every possible positive exponential rate; the soft model
(7.2) additionally keeps the full row dynamics Bernoulli and gives rate
zero in one step.

---

## 8. The precise reopen criterion

The exact logical chain is

```text
nonzero fixed top response t
  => fixed q with ||q||_2>=t
  => one fixed h and Hel(prefix shift)<=exp[-Nt^2/(8M^2)]
  => finite growing-replica tests distinguish shifted prefix from tail;

degree-(2r+1) hierarchy
  => Gaussian moments for every fixed finite complete-grid family
  !=> a comparison of the growing-replica prefix/tail laws.      (8.1)
```

A successful continuation must prove an original-one-`T` statement which
is not present in the abstract stress, for example

```text
lim_(N->infinity)-N^(-1)
 log Hel(nu,(R_(N,h))_*nu)=0                           (8.2)
```

for one nonzero fixed `h`, or any equivalent uniform contiguity/nonsingularity
statement.  By Theorem 2.1 this would annihilate the fixed witness and hence
the whole top response.

The statement must compare the shifted prefix with an unshifted tail before
taking an infinite-replica decoder.  Fixed Gaussian moments, Fock
fluctuations, separate finite shifts, ergodicity of the tail factor, and
finite graph provenance do not provide it.

## 9. Registered status

Completed/registered.  A nonzero fixed top response yields the explicit
one-`T` Hellinger upper rate (2.3), the finite ordinary separated detector
(3.1)--(3.4), and the directing/Fock decomposition (4.2)--(4.6).  The newly
certified degree-`(2r+1)` Gaussian window supplies no reverse affinity bound.
The Bernoulli noisy-parity/Cartesian model is a realizable abstract stress,
not an off-diagonal counterexample.  No K4 or profile-entropy issue is used.
