# R-794: direct adaptive physical averaging stops at a relative-square invariant

## 0. Verdict

Fix the post-cluster endpoint system, its conditional reader, and one
finite-projective payload.  Choosing the next superincreasing spacer after
seeing this fixed data has an exact physical formulation, with no passage
through the unbounded Hilbert diagonal.

For one polarized term put

```text
Y_(s,t)=P_0J[(W^sF)(W^tG)],
b_d=2^(-d)sum_(x in X_d)Y_(x,C_d-x).              (0.1)
```

If a new digit `a` is appended, define

```text
H_d(a)=2^(-d)sum_(x in X_d)Y_(x,C_d-x+a).          (0.2)
```

Then exactly

```text
b_(d+1)(a)=1/2[H_d(a)+V^aH_d(-a)],                (0.3)

4||b_(d+1)(a)||_2^2
 =||H_d(a)||_2^2+||H_d(-a)||_2^2
   +2 Re <H_d(a),V^aH_d(-a)>.                    (0.4)
```

There is also a single-orbit formula.  On a finite direct sum of copies of
`L2(rho_A)`, a fixed bounded reader `K_d` and a fixed vector `Psi_d` satisfy

```text
b_(d+1)(a)=K_d mathcal W^a Psi_d.                 (0.5)
```

The Cesaro average of the squared norm in (0.5) has a genuine mean-ergodic
formula after spatializing the output norm on the relative square over the
source.  It is a finite sum of pairings with

```text
P_(I_(W times W)),                                 (0.6)
```

computed once under the source-relative endpoint square and once under the
independent endpoint product.  Their difference is the exact invariant
full-top obstruction.  It need not be zero.  Even if both invariant
projections consist only of constants, the two constant coefficients can
differ because they are computed under two different invariant measures.

There is a complete conditional positive result.  If this invariant
difference is zero at every recursively reached finite stage, then for
every prescribed lower bound and error one can choose an arbitrarily large
new spacer with `||b_(d+1)||_2` below that error.  Hence a superincreasing
adaptive packet with `b_d->0` exists.  This is direct physical contraction;
it does not use the R-790 Hilbert-tensor diagonal transfer.

Source mixing does not prove the premise.  The automatic endpoint
ergodic-component reduction from R-787 says that, once all three relevant
pair products are present, conditioning on endpoint component labels is
legal and creates no extra gate.  Here the comparison between the two
terms in (0.6) is precisely the missing endpoint/full-top product.  The
automatic lemma cannot manufacture its own premise.

An exact positive pairwise-independent stress makes the failure
quantitative.  On a Bernoulli mixing source, take two remote sign processes
whose time-`t` conditional correlation is

```text
r_t=alpha epsilon_t sqrt(1+delta h_t).             (0.7)
```

The source and both remote roles are pairwise independent.  For the fixed
full-top remote observable `p=A_0C_0`, every `a!=0` satisfies

```text
S(Q[p_0p_a])
 =alpha^4[delta(h_0+h_a)+delta^2h_0h_a],

||S(Q[p_0p_a])||_2^2
 =alpha^8(2delta^2+delta^4)>0.                    (0.8)
```

At depth zero the response is zero, while after appending any positive
first spacer the two orientations give the same nonzero vector (0.8).
Thus no universal one-step physical contraction, and no theorem that the
Cesaro invariant in (0.6) vanishes, follows from mixing, positivity,
pairwise independence, fixed data, or full-top typing alone.

The stress is an invariant PI joining, not a pairwise-separated graph
cluster of one transformation.  It is a firewall against the proposed
analytic inference, not a counterexample to multiple mixing.  The remaining
gate is `G_direct-adaptive-relative-square-invariant-release`: use literal
same-row graph provenance to identify the two invariant pairings in (0.6),
or otherwise prove their finite summed difference is zero.  This gate is
open.  No universal multiple-mixing theorem and no graph-origin
counterexample is claimed.

---

## 1. Exact one-step recursion

Let `(Z,mu,T)` be the mixing source and let `V` be its Koopman operator.
Let `(A,rho_A,W)` be the fixed endpoint relative-square system from R-787,
let

```text
rho(dz,dA)=mu(dz)rho_z(dA),
(JH)(z)=int H(A)drho_z(A),       JW=VJ,             (1.1)
```

and let `P_0` subtract the source mean.  For bounded endpoint tests `F,G`,
define `Y_(s,t)` by (0.1).  A finite-projective conditional square is a
fixed finite sum of these polarized terms, and everything below is applied
to the complete sum, including its cross terms.

Let

```text
X_d={sum_(j<d)theta_ja_j:theta_j in {0,1}},
C_d=sum_(j<d)a_j,                 N_d=2^d.          (1.2)
```

After appending `a`,

```text
X_(d+1)=X_d disjoint_union (X_d+a),
C_(d+1)=C_d+a.                                      (1.3)
```

The zero child contributes `Y_(x,C_d-x+a)`.  The one child contributes
`Y_(x+a,C_d-x)`.  Common covariance gives

```text
Y_(s+a,t+a)=V^aY_(s,t),                              (1.4)
```

and hence

```text
Y_(x+a,C_d-x)=V^aY_(x,C_d-x-a).                     (1.5)
```

Averaging (1.5) proves (0.3), and expanding its squared norm proves (0.4).
No limiting argument occurs here.

For the orbit form put

```text
A_x=W^xF,                  B_x=W^(C_d-x)G.           (1.6)
```

On

```text
mathcal H_d=direct_sum_(x in X_d)(H direct_sum H),
H=L2(rho_A),
mathcal W=direct_sum_(x in X_d)(W direct_sum W),    (1.7)
```

take

```text
Psi_d=((B_x,A_x))_(x in X_d),

K_d((u_x,v_x)_x)
 =1/(2N_d) P_0J sum_x[A_xu_x+B_xv_x].              (1.8)
```

All multipliers in (1.8) are bounded, so `K_d` is a bounded operator at
each fixed finite depth.  Direct substitution proves (0.5).  Notice that
`K_d` changes with the already selected prefix; only the new exponent `a`
is averaged.

---

## 2. Exact Cesaro invariant formula

Form the relatively independent square of `rho` over the source and take
its endpoint marginal:

```text
eta(dA,dA')=int rho_z(dA)rho_z(dA')dmu(z),
m=rho_A tensor rho_A.                                  (2.1)
```

Both `eta` and `m` are invariant under

```text
widehat W=W times W.                                  (2.2)
```

For every bounded `h` on `A`, conditional independence gives

```text
||P_0Jh||_2^2
 =int h(A)conjugate(h(A'))deta
  -int h(A)conjugate(h(A'))dm.                       (2.3)
```

Index the `2N_d` summands in (1.8) by `i=(x,tau)` and set

```text
(K_i,H_i)=(A_x,B_x)  if tau=0,
(K_i,H_i)=(B_x,A_x)  if tau=1.                      (2.4)
```

Thus the endpoint input read by `K_d mathcal W^aPsi_d` is

```text
h_a=1/(2N_d)sum_i K_i W^aH_i.                       (2.5)
```

On `A times A'` put

```text
D_(i,j)=K_i(A)conjugate(K_j(A')),
E_(i,j)=H_i(A)conjugate(H_j(A')).                   (2.6)
```

Let `P_eta` and `P_m` be conditional expectation onto the invariant
sigma algebras of `widehat W` in `L2(eta)` and `L2(m)`, respectively.
Expanding (2.3), applying the ordinary mean ergodic theorem separately
under the two invariant measures, and summing the fixed finite catalogue
gives

```text
lim_(M->infinity) 1/M sum_(a=1)^M ||b_(d+1)(a)||_2^2
 =E_d^inv,                                             (2.7)

E_d^inv
 =1/(4N_d^2)sum_(i,j)
   [int D_(i,j) P_eta E_(i,j)deta
    -int D_(i,j) P_m   E_(i,j)dm].                    (2.8)
```

Although the individual summands in (2.8) are complex, their complete sum
is real and nonnegative by (2.7).  Formula (2.8) is the promised exact
characteristic-factor answer.  It is not legitimate to replace `P_eta` or
`P_m` by constants unless the corresponding diagonal action is ergodic.
Even when both are constants, their constants are integrals under different
measures and need not agree.

### Proposition 2.1 (conditional direct adaptive closure)

Suppose that for the complete finite polarized catalogue reached at every
stage,

```text
E_d^inv=0.                                             (2.9)
```

Then, for arbitrary lower bounds `L_d` and errors `epsilon_d->0`, spacers
can be chosen recursively so that

```text
a_d>max(L_d,4sum_(j<d)a_j),
||b_(d+1)(a_d)||_2<epsilon_d.                         (2.10)
```

**Proof.**  The terms in the Cesaro average in (2.7) are nonnegative.  If
their average tends to zero, every sufficiently long tail contains an
`a` with squared norm below `epsilon_d^2`; otherwise the tail averages
would have a positive lower bound.  Start the tail beyond the right side of
(2.10) and choose such an `a`.  Iterate.  `QED`

This proposition is stronger than an abstract tensor statement once its
premise is known.  Its premise is not a consequence of source mixing.

---

## 3. What automatic component reduction does and does not do

The R-787 component lemma is fully available here.  A mixing source is
weakly mixing, so its product with every ergodic endpoint component is
ergodic.  Consequently, in a three-system invariant joining whose three
pair marginals are product, the two endpoint component labels are
independent of the source together with the opposite endpoint.  Host's
local identity may then be applied componentwise without an extra
ergodicity hypothesis.

That lemma does not identify the two expressions in (2.8).  The measure
`eta` remembers that the two endpoint replicas share the same source,
whereas `m` makes them independent.  Equality on the finite determining
catalogue is exactly a relative-square/full-top product assertion.  If it
is proved, automatic component reduction prevents endpoint nonergodicity
from creating a secondary obstruction.  Before it is proved, applying the
component lemma assumes the missing pair product.

Thus

```text
all required endpoint/source pair products
 -> componentwise reduction is automatic;                    PROVED

source mixing alone
 -> the eta and m invariant pairings in (2.8) agree;          FALSE

arithmetic superincrease
 -> E_d^inv=0;                                                 NO ARROW.
```

---

## 4. Positive PI full-top stress

Let the source be two independent fair Bernoulli sign lanes
`(epsilon_t,h_t)_(t in Z)` with the shift.  It is mixing.  Fix

```text
0<delta<1,
0<alpha<(1+delta)^(-1/2),
r_t=alpha epsilon_t sqrt(1+delta h_t).             (4.1)
```

Conditional on the source, independently for every `t`, choose fair signs
`A_t,C_t` with

```text
P(A_t=a,C_t=c | source)=1/4(1+ac r_t).             (4.2)
```

The bound in (4.1) makes this a positive probability kernel.  Each remote
role is conditionally fair, hence independent of the source.  The two
complete remote processes are also independent.  Indeed, a mixed character
with different `A`- and `C`-index sets has an unmatched conditionally fair
sign and vanishes.  If the two sets coincide in a nonempty set `K`, its
conditional expectation is `product_(t in K)r_t`; its source expectation
vanishes because it contains the product of the distinct centered
independent signs `epsilon_t`.  Character density proves the full remote
pair product.  Unused independent lanes may be added so that all three
roles are copies of one common Bernoulli system.

On the grouped two-role remote system take the fixed full-top function

```text
p=A_0C_0.                                             (4.3)
```

For `a!=0`, conditional independence between time slices gives

```text
q_(0,a)=Q[p(U^ap)]=r_0r_a.                           (4.4)
```

To match exactly the Section 1 typing, now form the relative square of this
source--grouped-remote joining over the source.  Its endpoint variable is
`mathcal A=(x,x')`; put

```text
F(mathcal A)=p(x)conjugate(p(x')),       G=F,        (4.4a)
```

and let `W` be the diagonal grouped-remote action on `mathcal A`.  The
relative-square identity is

```text
J[(W^sF)(W^tG)]
 =|Q[(U^sp)(U^tp)]|^2.                              (4.4b)
```

Consequently `P_0J[(W^sF)(W^tG)]=S(q_(s,t))`, exactly the `Y_(s,t)` of
(0.1).  Thus the stress is at the physical centered-square level, not an
amplitude/relative-square conflation.

Therefore

```text
|q_(0,a)|^2
 =alpha^4(1+delta h_0)(1+delta h_a),

Y_(0,a)=S(q_(0,a))
 =alpha^4[delta(h_0+h_a)+delta^2h_0h_a].            (4.5)
```

The three displayed Bernoulli characters are orthonormal, proving (0.8).
Symmetry gives `Y_(a,0)=Y_(0,a)`.  At depth zero,

```text
q_(0,0)=Q[p^2]=1,                 b_0=S(1)=0.        (4.6)
```

After adding any `a>0`, the packet has the two leaves `(0,a)` and `(a,0)`,
so

```text
b_1(a)=Y_(0,a),
lim_M 1/M sum_(a=1)^M||b_1(a)||_2^2
 =alpha^8(2delta^2+delta^4)>0.                      (4.7)
```

This is a fixed system, fixed positive kernel, and fixed bounded full-top
payload; `a` is chosen only afterward.  It proves that the invariant number
in (2.8) can be positive and that no universal one-step contraction follows
from the abstract post-`Q` assumptions.

The example is not claimed to be a cluster of a pairwise-separated graph
sequence.  Nor does (4.7) show that every later adaptive packet in this PI
model stays nonzero.  Its exact scope is to refute the proposed general
Cesaro-zero lemma.  A graph-origin proof may still force cancellation in
(2.8), but it must use that provenance explicitly.

---

## 5. Final ledger and gate

```text
binary child split + covariance
 -> recursions (0.3)--(0.4);                              PROVED

fixed finite physical reader
 -> one-orbit formula (0.5);                              PROVED

source-relative square + mean ergodic theorem
 -> exact invariant formula (2.7)--(2.8);                 PROVED

E_d^inv=0 at every reached stage
 -> adaptive superincreasing b_d->0;                      PROVED

source mixing + endpoint component decomposition
 -> E_d^inv=0;                                             FALSE

automatic R-787 component lemma
 -> no extra component gate after all pair products;      PROVED

mixing + positivity + pairwise-independent PI origin
 -> direct one-step physical contraction;                  FALSE
                                      stress (4.1)--(4.7)

literal same-row graph origin
 -> cancellation of E_d^inv;                               OPEN

actual theorem
 -> G_direct-adaptive-relative-square-invariant-release;    OPEN.
```

### `G_direct-adaptive-relative-square-invariant-release`

For every finite polarized catalogue arising from the literal fixed
same-row graph compiler, prove that the complete `eta` and `m` invariant
pairing difference (2.8) is zero, or release every surviving invariant term
to a registered proper face, collision, common-root, reader-last/Bessel,
compact-secret, or typed mirror endpoint before taking separate graph WOT
limits.  Proposition 2.1 then chooses the spacers directly in physical
`L2`.

## Frozen inputs

```text
r790_adaptive_superincreasing_riesz_diagonal_attack.md
r787_cantor_common_secret_spectral_attack.md
```
