# Hostile audit of R-779 midpoint mirror-tail transfer

## 0. Verdict

**PASS WITH BINDING SCOPE QUALIFICATIONS.**

The finite `00/11` algebra in R-779 is correct.  In the
natural-minus-exactly-transported orientation,

```text
n_0-t_0=-D,                 n_1-t_1=+D
```

gives

```text
n_0n_1-t_0t_1=D(n_0-t_1).                          (0.1)
```

For nonadjacent occurrences `a<b`, with the R-779 hybrid prefixes and
suffixes retained, the sum of just those two telescope summands is

```text
A D C(n_0B_N-t_1B_T).                              (0.2)
```

Changing the sorting order gives a second decomposition of the same
generally nonzero endpoint.  The difference of the two decompositions is
zero; the endpoint itself need not be zero.  Thus opposite insertion signs
do not supply a finite cancellation.

The weighted operator ledger also has the right obstruction: even after
one grants a literal common inserted multiplier, the `P` and `Q` terms
retain different readers, kernels, tails, weak inputs and response weights.
No algebra in R-767, R-775 or the complement midpoint identity identifies
those data.

The static two-chart parity calculation is internally correct.  It gives
positive Markov blocks, exact proper occurrence marginals, full doubled
top parity, Bessel output packets, the inverse-start square identity and
the marked value `-6/25`.  It is a valid obstruction to every proposed
proof which uses only the two signs, proper-face deletion and a Bessel
bound.

Three qualifications are binding:

```text
common insertion:
  D'_e=D_e is a granted fully marked pairing hypothesis; midpoint
  arithmetic alone aligns exponents, not base colors or response marks;

special insertion:
  the stress chooses D=m.  On the Bernoulli source this coordinate is not
  a bounded (or L2) U^k-coboundary for any nonzero k, so the stress does
  not realize the literal R-767 divided difference U^L f-U^R f;

global origin:
  the P and Q blocks are separately manufactured conditional charts.
  They are not proved to be two rerootings of one diagonally invariant
  cofinal graph cluster, and their one-index tables are not equivariant.
```

Consequently `G_midpoint-mirror-tail-transfer` is a narrow **sufficient
gate**, not a proved exhaustive/minimal classification and not an
available lemma.  The hostile audit found no fatal error after these
qualifications.  It found no proof or counterexample to universal multiple
mixing.

---

## 1. Frozen primary state and integrity

The audited primary bundle is

```text
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119
  r779_midpoint_mirror_tail_transfer_attack.md

44c6cac834dd8e46610aeffd80b8e93ce20e7fd917b3c00a336f9d00f58dffb1
  verify_r779_midpoint_mirror_tail_transfer_attack.py
```

Its two-entry manifest passes.  The primary checker pins R-767, R-775 and
R-776, but deliberately checks only the existence of R-778.  R-778 is now
frozen, so this hostile bundle additionally pins its audited hash

```text
b554f801ce843fb7436be19bcc650e9d1884ba3ce6d9c83d489b5a8747cfcab4
  r778_midpoint_origin_release_attack.md.
```

The missing R-778 pin in the primary checker is an integrity weakness, not
a mathematical failure of R-779.  The hostile checker does not import the
primary checker and independently recomputes the claims used below.

---

## 2. Exact signed telescope

For a commutative product with natural colors `n_j` and transported colors
`t_j`,

```text
product_j n_j-product_j t_j
 =sum_a (product_(j<a)n_j)(n_a-t_a)(product_(j>a)t_j). (2.1)
```

Take `a<b`, let the `a` insertion be `-D` and the `b` insertion be `+D`,
and set

```text
A=product_(j<a)n_j,            C=product_(j>b)t_j,
B_N=product_(a<j<b)n_j,        B_T=product_(a<j<b)t_j.
```

The two selected summands are exactly

```text
-A D B_T t_b C + A n_a B_N D C
 =A D C(n_aB_N-t_bB_T).                             (2.2)
```

No assumption about the other telescope summands was made.  In particular,
if intervening colors differ, retelescoping the bracket only reallocates
those other differences.

In the adjacent two-factor case, put `n_a=n_0` and `t_b=t_1`.  Then (2.2)
reduces to (0.1).  Conversely, arbitrary bounded commuting `D,H_Q,H_P`
can be embedded by

```text
n_0=H_Q,       t_0=H_Q+D,
t_1=H_P,       n_1=H_P+D,
```

and the endpoint is `D(H_Q-H_P)`.  This is enough to refute a sign-only
identity.

The two sorting paths are

```text
(-D)t_1+n_0D,                    t_0D-Dn_1.          (2.3)
```

Both equal `D(n_0-t_1)`.  Their difference vanishes because
`n_0+n_1=t_0+t_1`; neither path vanishes in general.  The primary report is
therefore right to call this a zero loop rather than a termwise
cancellation.

---

## 3. Midpoint gauge and what it does not identify

For the ternary complement packet,

```text
t=C_d-s,              g=C_d-2s,
-s=(g-C_d)/2.                                         (3.1)
```

With `epsilon_d=C_d mod 2`, `B_d=floor(C_d/2)` and `k=B_d-s`,

```text
s=B_d-k,              t=B_d+k+epsilon_d,
g=2k+epsilon_d.                                        (3.2)
```

The hostile checker enumerates the complete matching through depth ten.
There is no parity or half-Koopman-power error.

Equations (3.1)--(3.2) can place already matched translated copies of one
insertion in a common integer gauge.  They do not prove that a `00` base
color and a `11` base color are equal, nor that their frozen response
marks, role indices or conjugation flags match.  Therefore the step

```text
D'_e=D_e                                               (3.3)
```

in R-779 Section 3 must be read exactly as it is introduced there: the
strongest conclusion *granted* on a fully marked resonant packet.  It is
not a consequence of midpoint arithmetic alone.

Even after (3.3), the two operator terms have the schematic form

```text
+omega_11 <u_11,P_0 M_D V_(kappa_Q)P_top h^P_11>
-omega_00 <u_00,P_0 M_D V_(kappa_P)P_top h^Q_00>.  (3.4)
```

The common `M_D` does not identify

```text
u_11 and u_00,
kappa_Q and kappa_P,
h^P_11 and h^Q_00,
omega_11 and omega_00,
or their occurrence offsets and inverse shifts.                  (3.5)
```

An independent two-dimensional contraction example gives values `-1` and
`+1` for the two charts while keeping the multiplier and outer test fixed.
Thus common insertion is strictly weaker than common weighted chart.

The formula (3.4) is a type ledger, not a construction of the required
pairing in an actual response catalogue.  In particular, R-779 does not
prove that every critical `00` occurrence has a response-retaining `11`
partner with (3.3), or that the inherited weights pair.  Its conclusion is
the conditional one: **if** that strongest insertion pairing is available,
the mirror-tail problem still remains.

---

## 4. Static two-chart parity stress

Take independent Bernoulli sign processes `m,xi,eta,F,G` and

```text
H=xi(4/5+(3/5)m),        c=24/25,        rho=1/2.
```

Then

```text
E H=0,        E H^2=1,        H^2=1+cm,        |rho H|<=7/10.
```

For distinct starts `s`, set

```text
z^P_s=rho(V^sF)H,              z^Q_s=rho(V^sG)eta. (4.1)
```

Independence of the phase tracks gives

```text
<z^P_s,z^P_t>=rho^2 1_(s=t),
<z^Q_s,z^Q_t>=rho^2 1_(s=t).                         (4.2)
```

Thus both packets have depth-independent Bessel constant `rho^2` on their
spans.  Their squares are

```text
(z^P_s)^2=rho^2(1+cm),        (z^Q_s)^2=rho^2.      (4.3)
```

For one chart, one replica and `2r` fair remote signs with full parity
`Pi`, the conditional density

```text
2^(-2r)(1+z Pi)                                      (4.4)
```

is nonnegative and normalized because `|z|<1`.  Every proper occurrence
marginal is fair.  For two conditionally independent replicas with the
same `z`, integrating the private phases while retaining `m` gives

```text
P: 2^(-4r)[1+rho^2(1+cm)Pi_0Pi_1],
Q: 2^(-4r)[1+rho^2 Pi_0Pi_1].                       (4.5)
```

Every proper marginal of each doubled occurrence set is uniform, and its
only nonconstant Walsh coefficient is top in both replicas.  The hostile
checker enumerates all atoms at `r=3`, all codimension-one marginals and
the marked full-top coefficient.

With `D=m`, the source algebra gives

```text
E[D(H_Q-H_P)]=-rho^2c=-6/25.                        (4.6)
```

The inverse-start readers

```text
r^P_s=rho F V^(-s)H,       r^Q_s=rho G V^(-s)eta
```

satisfy `V^s r^X_s=z^X_s` and

```text
<V^(-s)m, |r^Q_s|^2-|r^P_s|^2>=-6/25.              (4.7)
```

For a complement matching of size `N_d/2`, division by
`sqrt(binomial(N_d,2))` therefore tends to `-6/(25sqrt(2))`.  The primary
normalization is correct.

These claims concern one doubled occurrence packet at a time.  They do
not assert that arbitrary unions of full-top blocks from both charts are
proper faces of one compiled term.  That stronger cross-chart typing is
not needed for the stated static obstruction and is not proved.

---

## 5. Two provenance failures are real, not cosmetic

### 5.1 The chosen insertion is not the R-767 coboundary

The actual R-767 side insertion has the form

```text
U^L f-U^R f=U^R(U^(L-R)f-f).                        (5.1)
```

R-779's stress instead sets `D=m`, one Bernoulli coordinate.  For every
nonzero integer `k`, `m` is not an `L^2` `U^k`-coboundary.  Indeed, if
`m=U^k f-f`, then

```text
sum_(j=0)^(n-1) U^(jk)m=U^(nk)f-f
```

has uniformly bounded `L^2` norm, while the left side is a sum of `n`
independent signs and has squared norm `n`.  Hence no such `f` exists.

This does not invalidate the finite sign/tail stress.  It sharply limits
its force: (4.6) cannot be inserted as a literal R-767 response term
without a further compiler argument or a different special-coboundary
realization.

### 5.2 The two charts are not one invariant rerooting

The one-index `P` coefficient table is

```text
z^P_s=rho(V^sF)H.                                    (5.2)
```

Track relabeling sends it to `z^P_(s+1)=rho(V^(s+1)F)H`, whereas a diagonal
source shift gives

```text
V z^P_s=rho(V^(s+1)F)(VH).                          (5.3)
```

Their difference has squared `L^2` norm `2rho^2=1/2`.  The same defect is
present in the `Q` table with `G,eta`.  Thus the displayed conditional
stars do not satisfy the covariance required of a diagonal graph joining.

Moreover, the `P` and `Q` charts use separate remote coordinate families
and separate parity kernels.  Taking their conditional product over the
same source makes one static probability space, but it does not make them
two rootings of one physical R-767 cluster.  No equality of their readers,
conditional operators, normalized tails or response weights follows.

The primary report explicitly disclaims this global consistency.  Its
stress is therefore not a graph joining and not a counterexample.

---

## 6. Exact-anchor claim

For `P_H=E[. | sigma(H)]`, independence and centering of the moving phase
give

```text
P_H z^P_s=rho H E[V^sF | H]=0.                     (6.1)
```

At the same time `(z^P_s)^2` retains the marked term `rho^2cm`.  The common
physical factor `H` is therefore not a common linear vector feature.  This
is a correct warning against a rank-one projection argument.

Projection onto the whole source recovers `z^P_s` but merely restores the
exact anchor.  Deleting one remote parity coordinate creates a proper
face.  Neither operation is a response-retaining root-lock release.  Also,
the identity `Phi(I-P_H)=-Phi(P_H)` applies only to one completed
functional `Phi`; applying it separately to the unpaired `P` and `Q`
charts would assume the missing identification.

---

## 7. Status of the proposed gate

The surviving conditional problem is accurately exposed by the weighted
difference

```text
omega_11 T^Q_11-omega_00 T^P_00.                   (7.1)
```

To close this sector, it is sufficient either to transport the two terms
into one response-retaining same-order chart and prove decay/cancellation,
or to decompose the difference into already licensed vanishing endpoints.
That is the useful content of `G_midpoint-mirror-tail-transfer`.

Nothing audited proves that those alternatives are exhaustive for every
actual compiler term, that every residual admits the stated pairing, or
that the gate is minimal.  The zero-loop identity does not provide the
same-order transfer through nested limits.  Therefore the words “exact”
and “minimal” in the primary must be read as describing the desired
sufficient interface, not as a proved classification theorem.

The gate remains open.

---

## 8. Audit ledger

```text
R767 natural-minus-transported signs
 -> 00 insertion -D and 11 insertion +D;                    CONFIRMED

adjacent two-factor endpoint
 -> D(n_0-t_1);                                             CONFIRMED

nonadjacent selected pair
 -> A D C(n_0B_N-t_1B_T);                                  CONFIRMED

two complete sorting paths
 -> equal decompositions / zero difference loop;            CONFIRMED

zero loop
 -> zero endpoint or termwise cancellation;                 FALSE

complement midpoint arithmetic
 -> integral inverse-start identity;                         CONFIRMED

midpoint arithmetic alone
 -> equality of fully marked inserted colors D'_e=D_e;       NOT PROVED
                                                        must be granted

common inserted multiplier
 -> equality of P/Q readers, kernels, tails and weights;      FALSE

static doubled parity blocks
 -> positivity, proper marginals and full-top coefficient;   CONFIRMED

private phases
 -> Bessel outputs and marked residual -6/25;                 CONFIRMED

D=m in the Bernoulli stress
 -> literal R767 bounded special coboundary;                  FALSE

one-index P/Q conditional tables
 -> diagonal covariance / one graph-origin rerooting;         FALSE

G_midpoint-mirror-tail-transfer
 -> narrow sufficient interface;                             CONFIRMED
 -> proved exhaustive/minimal lemma;                         NOT PROVED,
                                                               OPEN.
```

No universal multiple-mixing theorem and no counterexample is obtained.
