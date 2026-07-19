# R-782: invariant reroots do not identify the midpoint mirror tails

## 0. Verdict

The R-779 residual

```text
n_0n_1-t_0t_1=D(n_0-t_1)                           (0.1)
```

does not vanish merely because the `P` and `Q` charts are genuine
rerootings of one stationary, diagonally invariant, proper-product
self-joining.  A single explicit Bernoulli-in-time joining below has all of
the following properties simultaneously:

```text
every proper role marginal is the product marginal;
the full diagonal action on the joining is mixing of all orders;
the two conditional operators Q_0,Q_1 are fixed before s and intertwine;
the P and Q readers are full-remote-role, orthonormal packets;
Q_0 p_s=rho(V^sF)H,       Q_1 q_s=rho(V^sG)eta;
E[m(|Q_1q_s|^2-|Q_0p_s|^2)]=-rho^2c=-6/25.        (0.2)
```

Here `rho=1/2`, `c=24/25`, and both operators are disintegrations of the
same joining, at roles `0` and `1`.  Thus R-779's static two-kernel stress
can be promoted through the invariance, Koopman-covariance and common-
reroot consistency firewalls.  The private moving phase and fixed tail do
not violate R-780, because the inputs `p_s,q_s` are not Koopman orbits: a
diagonal shift moves the fixed tail as well as the phase.

This promotion deliberately stops one tag short of the theorem.  The
joining is **not** a cofinal pairwise-separated off-diagonal graph cluster
of the Bernoulli shift.  That shift is mixing of all orders, so every such
graph row converges to the product joining, whereas the displayed joining
has nonzero full-role parity moments.  Nor are `D=m`, the two readers, the
occurrence offsets and the unit weights produced by the literal R-767
compiler on one nested graph sequence.

Consequently one sharp sufficient surviving gate is no longer an equality
of two abstract invariant reroot kernels.  It is a **same-sequence
transfer**:
before the two nested limits are taken, the `P` and `Q` mirror summands must
be kept as two retelescopings of the same finite graph row, and their
difference must either remain paired with all complementary vertices of an
exact finite zero-loop which are legal in the target order, or be
transferred, with its readers, tails, offsets and weights intact, to a
licensed release sector.  Separate weak convergence of the two reroot
charts loses exactly this joint row identity.

R-782 therefore closes the proposed soft route

```text
one invariant PI joining + genuine reroots
 -> equality/cancellation of the P/Q mirror tails               FALSE,
```

and exhibits the following concrete open route:

```text
one cofinal graph sequence + literal R-767 retelescope
 -> same-row mirror zero-loop or same-order release.            OPEN. (0.3)
```

No universal multiple-mixing theorem and no graph counterexample is
claimed.

---

## 1. What one actual mixed-anchor origin does, and does not, give

Let `lambda` be one diagonally invariant joining of three copies of
`(X,mu,T)`.  Disintegrating it at role `i` gives

```text
lambda(dx_i,dx_(-i))=mu(dx_i)kappa_x^[i](dx_(-i)),
(Q_i a)(x)=int a(y)kappa_x^[i](dy).                 (1.1)
```

Diagonal invariance gives the exact covariance

```text
Q_i U_i=VQ_i,                                       (1.2)
```

where `U_i` shifts all remote roles and `Vf=f o T` shifts the anchor.
It does not give `kappa^[0]=kappa^[1]`.

R-724 records the stronger statement available when `lambda` really comes
from one licensed off-diagonal graph chronology.  The mixed-anchor cell has
law

```text
mu(dx)kappa_x^[a](dy_column)kappa_x^[b](dy_row),    (1.3)
```

and its scalar crossing is `<h_a,h_b>`.  The two arms are conditionally
independent over the common full anchor state, but their kernels and
responses can differ.  The resulting Gram identities do not supply
response purity or exchange the two complete tail laws.

Thus even actual graph provenance at the level of the limiting mixed star
does not by itself identify the `P/Q` tails in R-779.  Any further identity
has to use information discarded by the two separate weak limits: the
fact that both summands came from the same finite row and from the same
finite natural-versus-transported polynomial.

The next construction makes this distinction exact.  It satisfies every
property in (1.1)--(1.2) and makes both reroots part of one joining, while
retaining a nonzero mirror residual.

---

## 2. One four-channel proper-product time slice

Take three labelled roles `0,1,2`.  At every integer time, each role carries
independent fair signs on the lanes

```text
F,A,xi,m,B,G,C,eta,E.                               (2.1)
```

All roles have the same lane space and the same product marginal.  Put

```text
alpha=4/5,       beta=3/5,       c=2alpha beta=24/25,
H=xi(alpha+beta m).                                 (2.2)
```

Only the lanes displayed for a given role in (2.4) enter the density.
Every role still carries all nine lanes; the unused ones remain independent
fair signs.  They factor out of every calculation below.  Thus the finite
enumeration in the checker has `2^13=8192` active states rather than
enumerating the irrelevant uniform lanes.

Then

```text
EH=0,       EH^2=1,       H^2=1+cm,       |H|<=7/5. (2.3)
```

Use four disjoint secret-sharing channels.  Their full-role characters are

```text
Phi_F = F_0 A_1 A_2,
Phi_H = H_0 B_1 B_2,
Phi_G = C_0 G_1 C_2,
Phi_E = E_0 eta_1 E_2.                              (2.4)
```

Here the subscript is the role, not time.  Relative to the product
one-time marginal, define

```text
W=(1+Phi_F)(1+(1/2)Phi_H)
  (1+Phi_G)(1+(1/2)Phi_E).                          (2.5)
```

Every factor is nonnegative.  The two sign factors lie in `{0,2}`; the
`H` factor is at least `1-7/10=3/10`; and the last factor is at least
`1/2`.  The four channels use disjoint lanes.  Each `Phi` is centered and
has squared mean one, so

```text
E_product W=1.                                     (2.6)
```

This gives a probability law `nu` on one triple time slice.

### 2.1 Every proper role marginal is exactly product

Expand (2.5) over subsets of the four channels.  Integrate out any one
role.  In each nonconstant expansion term and in every selected channel,
that role contributes one centered variable.  The variables contributed
by different channels lie on disjoint lanes, so their expectation factors
and vanishes.  Only the constant term survives.

Therefore the marginal on every proper subset of `{0,1,2}` has density
one relative to its product marginal.  This proves more than pairwise
independence: deleting any role destroys every nonconstant coalition
coefficient.  The full law is nevertheless nonproduct, for example

```text
E_nu Phi_F=1,       E_nu Phi_H=1/2.                 (2.7)
```

This is the finite secret-sharing mechanism behind the two mirror charts.

---

## 3. The full joining is diagonally mixing

Let

```text
Lambda=nu^(tensor Z)                                (3.1)
```

on the three two-sided lane processes, and let the diagonal action shift
all three role processes by one time unit.  Equation (3.1) is a definition
as an iid product of the one-time law `nu`; it is not an illicit infinite
density with respect to the three independent path measures.

By Section 2.1, each role marginal, and every proper set of role marginals,
is the corresponding Bernoulli product law.  More importantly, the **full
joining system** `(X^3,Lambda,T^(times 3))` is itself the Bernoulli shift
with one-time alphabet law `nu`.  Cylinder events supported on disjoint
time sets are independent.  Hence for any finite collection of cylinder
functions, sufficiently separated diagonal translates factor exactly.
Approximation by cylinders gives mixing of every order for the full
diagonal action, not merely for its coordinate marginals.

The disintegrations of this single fixed `Lambda` at roles `0` and `1`
define two fixed Markov operators

```text
Q_0:L2(roles 1,2)->L2(role 0),
Q_1:L2(roles 0,2)->L2(role 1).                      (3.2)
```

They are chosen once and for all, before any packet index `s`.  Stationarity
of `Lambda` proves the exact intertwining identities

```text
Q_0U_0=VQ_0,             Q_1U_1=VQ_1.              (3.3)
```

Thus neither an `s`-dependent kernel nor failure of invariance is available
to explain the residual below.

---

## 4. Two genuine reroot responses with fixed tails

Write lane values at time `s` with an additional argument `(s)`.  On the
remote roles of root `0`, take

```text
p_s=A_1(s)A_2(s) B_1(0)B_2(0).                    (4.1)
```

On the remote roles of root `1`, take

```text
q_s=C_0(s)C_2(s) E_0(0)E_2(0).                    (4.2)
```

Each reader uses every remote role in both its moving channel and its
fixed-tail channel.  Since every proper role marginal of `Lambda` is
product, `(p_s)_s` and `(q_s)_s` are orthonormal families in their
respective remote `L2` spaces.

The conditional law factors over time and over the four channel lanes.
The full-parity coefficients in (2.5) therefore give, including at `s=0`,

```text
Q_0p_s=(1)(1/2)F_0(s)H_0
      =rho(V^sF)H,

Q_1q_s=(1)(1/2)G_1(s)eta_1
      =rho(V^sG)eta,                rho=1/2.        (4.3)
```

After identifying each role's copy of the common marginal space `X`, both
right sides are fixed functions on the same abstract anchor model.  They
are precisely the `P` and `Q` response types used in the R-779 stress.
Their squared responses are

```text
H_P(s)=|Q_0p_s|^2=rho^2(1+cm),
H_Q(s)=|Q_1q_s|^2=rho^2.                            (4.4)
```

The functions `H_P,H_Q` do not depend on `s` in physical gauge.
Conditionally independent repetitions of the two fixed kernels turn
(4.3) into the two conditional squares in (4.4); deleting any remote role
from a displayed parity kills its coefficient.

### 4.1 Why R-780's orbit no-go does not apply

Let `U_0` be the simultaneous remote shift for root `0`.  For `h!=0`,

```text
U_0^h p_s=A_1(s+h)A_2(s+h)B_1(h)B_2(h)
          !=p_(s+h),                                (4.5)
```

because `p_(s+h)` retains the `B` tail at time zero.  The same statement
holds for `q_s`.  Thus (4.3) is fully compatible with (3.3).  R-780's
contradiction required a packet `P_s=U^(-s)P_0`; that premise is false
here.  Orthogonality is carried by a moving phase while a second channel
pins the tail.

---

## 5. The exact nonzero R-779 residual

In the common physical anchor chart take

```text
D=m,
n_0=H_Q,          t_0=H_Q+D,
t_1=H_P,          n_1=H_P+D.                       (5.1)
```

Then

```text
n_0-t_0=-D,              n_1-t_1=D,                (5.2)
```

and the complete adjacent two-factor telescope is exactly

```text
n_0n_1-t_0t_1=D(H_Q-H_P).                          (5.3)
```

Using (4.4),

```text
E_mu[D(H_Q-H_P)]
 =E[m(rho^2-rho^2(1+cm))]
 =-rho^2c=-6/25.                                   (5.4)
```

Unit readers and unit response weights already give a nonzero value; no
weight mismatch is needed.  On a complement matching `S_d` with
`|S_d|=N_d/2`, the normalized constant packet has magnitude factor

```text
(N_d/2)/sqrt(binomial(N_d,2))
 ->1/sqrt(2),                                      (5.5)
```

so the formal post-Hoeffding critical trace tends `-rho^2c/sqrt(2)`.

Equations (5.1)--(5.5) are deliberately a **post-Hoeffding scalar
telescope**.  They do not assert that `m` is the particular divided
difference emitted by an R-767 side occurrence, or that the four entries
in (5.1) are the literal natural and transported colors of one finite
graph polynomial.  That distinction is binding.

---

## 6. Why this is not a Bernoulli off-diagonal graph cluster

For integers `a_d,b_d` with all pairwise gaps tending to infinity, the
off-diagonal graph law of the Bernoulli shift is tested by

```text
int f_0(x)f_1(T^(a_d)x)f_2(T^(b_d)x)dmu(x).         (6.1)
```

Fixed cylinder approximations occupy finite time windows.  Once the three
translated windows are disjoint, their integrals factor exactly.  Passing
through the cylinder approximation shows that every pairwise-separated
three-role graph row converges to `mu^(tensor 3)`.

The joining `Lambda` cannot be such a limit, because its full-role moment
`E_Lambda Phi_F=1` is nonzero whereas the same centered moment is zero
under `mu^(tensor 3)`.  This is not a defect of stationarity or mixing:
`Lambda` itself is diagonally Bernoulli.  It is specifically the missing
**off-diagonal graph-origin** tag.

Nor may one transplant `Lambda` into an unknown merely two-mixing system
and call it a bad graph cluster.  Realizing a nonproduct pairwise-separated
graph limit is exactly the unresolved multiple-mixing issue.

---

## 7. The minimal extra same-sequence identity

At a finite R-767 row the natural and transported full products satisfy
one literal polynomial identity

```text
N_r-T_r=sum_a N_(<a,r)(n_(a,r)-t_(a,r))T_(>a,r).   (7.1)
```

For a midpoint-paired `00/11` pair, the two selected terms combine to

```text
A_rD_rC_r(n_(0,r)B_(N,r)-t_(1,r)B_(T,r)).         (7.2)
```

The two mirror sorting paths also form a finite zero-loop when **all** of
their intermediate vertices are retained.  One lemma that would suffice
is a statement that survives the target nested limits without replacing
the row-coupled tuple

```text
(D_r,A_r,C_r,n_(0,r),B_(N,r),t_(1,r),B_(T,r),
 reader_P,r,reader_Q,r,omega_P,r,omega_Q,r)         (7.3)
```

by separate weak limits of its components.

In the adjacent notation the loop is

```text
[-D_rt_(1,r)+n_(0,r)D_r]
 -[t_(0,r)D_r-D_rn_(1,r)]=0.                       (7.4)
```

Each bracket separately equals the generally nonzero residual.  Therefore
the desired lemma cannot say merely that the two sorting paths agree.  It
must retain the complementary vertices in (7.4) until they cancel in the
target order, or route those vertices to a proved endpoint.

One sharp sufficient formulation exposed by R-782 is:

### `G_same-row-midpoint-mirror-transfer`

For one previsible complement packet and one cofinal nested graph sequence,
keep the two `P/Q` midpoint summands in their common finite-row chronology.
Then their fully weighted difference, including all intervening hybrid
colors, readers, occurrence offsets and normalized tails, is either

```text
(i) part of one exact finite sorting zero-loop whose remaining vertices
    are legal in the same target nested order; or

(ii) a finite sum of terms with positive inherited response in an already
     licensed proper-face, collision, common-root/root-lock, reader-last,
     or WAP endpoint sector.                         (7.5)
```

This is stronger than covariance of each limiting `Q_i`, and weaker than
termwise equality `H_P=H_Q`.  It asks only for the finite identity already
present before limiting to remain jointly visible, or for its failure to
be registered in a known release sector.  R-782 does **not** prove that
this gate is necessary, minimal, or exhaustive; another graph-origin
property not represented by the abstract joining could also close the
residual.

The R-782 joining violates the conclusion one would obtain from separate
reroot limits, but it does not test (7.5): it has no common graph row,
literal R-767 readers or compiler chronology.  Therefore (7.5) is one
narrow sufficient target for the same-row route; the construction does
not exclude other routes using stronger graph-origin information.

---

## 8. Frozen ledger

The exact checker `verify_r782_invariant_reroot_mirror_tail_attack.py`
verifies with rational arithmetic:

```text
the 8192 active one-time states and nonnegativity/normalization of W;
every one of the seven proper role marginals;
the nonproduct full-role moments;
the two genuine conditional expectations at roots 0 and 1;
the fixed-before-s and Koopman-orbit typing;
orthonormality of the two reader packets;
the square and signed telescope identities;
the complement normalization;
the full diagonal Bernoulli/mixing cylinder argument;
the scope and graph-origin firewalls.               (8.1)
```

The dependency hashes and the final report/checker hashes are frozen in
`invariant_reroot_mirror_tail_attack_r782.sha256`.

Final ledger:

```text
one common invariant proper-product joining;                    REALIZED
full diagonal action on that joining mixing of all orders;      REALIZED
two fixed genuine reroot conditional operators;                 REALIZED
exact nonzero midpoint P/Q square residual;                      REALIZED
one-orbit premise required by the R-780 no-go;                   FALSE HERE
pairwise-separated off-diagonal graph origin;                    NOT REALIZED
literal R-767 divided difference/readers/weights/chronology;     NOT REALIZED
G_same-row-midpoint-mirror-transfer;                             OPEN
universal multiple mixing or a graph counterexample;            NOT CLAIMED
```
