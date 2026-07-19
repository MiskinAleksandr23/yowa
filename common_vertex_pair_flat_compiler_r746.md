# R-746: From a positive common-vertex response to the pair-flat compiler

## 0. Verdict

R-745 supplies more physical provenance than was available in R-744: after
choosing one fixed clipping level and one fixed finite top-tensor
approximation, the actual completed response has a uniformly positive
coefficient on a finite-payload **common-vertex** flat.  This note audits the
next operation.

There are three distinct missing transitions.

```text
positive completed common-vertex coefficient
  -> positive external grouped all-common-edge coefficient;     PROVED

external response-weighted square
  -> R425 deleted-square arm coefficient;                        G_anchor OPEN

grouped old-hierarchy edge coefficient
  -> physical interleaved edge coefficient;                       G_chron OPEN

physical edge coefficient
  -> normalized pair-flat/CI coefficient;                         G_split OPEN
```

The first two open transitions are earlier than the `sqrt(M)` partition
ledger.
Algebraically, squaring the unit common-vertex vector and deleting its
diagonal produces the unit unordered-edge flat with only an asymptotically
constant factor.  More precisely, squaring the scalar response pairing
produces the external rank-one operator `K_d^*|g_d><g_d|K_d`.  R-425 instead
produces the unweighted arm Gram operator `K_d^*K_d`.  Positivity compares
their total quadratic forms, but deletion of the vertex diagonal is a
nonpositive mask and does not preserve that comparison.  Even if the external
grouped coefficient is granted, it squares a **completed old hierarchy** and
hence groups the replica histories, while the hierarchy of the R-425 squared
row interleaves them level by level.  Identifying the two swaps moving
ordinary limits and is not licensed by the registered one-`T` identities.

Even after `G_anchor+G_chron` are granted, every adjacent normalized address
split requires a
raw `sqrt(M)` amplification.  The all-common-edge to protected-pair path
requires `M^((t-1)/2)` in total, and the protected-pair to discrete path
requires `M^(t/2)`.  Conditional-square positivity supplies no such factor.

There is a sharp stationary implication stress.  For every odd address size
`N`, one iid Bernoulli proper-product joining has

* a nonzero cochannel and a bounded full-top common-word test with a
  depth-independent positive pairing;
* the literal R-425 conditional square;
* but **zero coefficient against every symmetric pure two-cell protected
  pair payload**, including every bounded moving R-733-class choice.

The stress is stationary but is not an off-diagonal graph cluster; its law
varies with `N`.  It therefore does not disprove an origin-specific compiler.
It proves that stationarity, proper marginals, positivity, clipping, finite
payload approximation, and the bare conditional-square identity do not imply
any of the three open gates.

The sharp remaining lemma must use the completed one-`T` graph origin twice:
first to retain the response-weighted rank-one lower frame inside the
unweighted R-425 arm operator after diagonal deletion, and then to transport
that grouped square into the physical **interleaved even two-cell sector**,
while paying every required normalized partition factor.  R-746 proves no
full multiple-mixing theorem and constructs no counterexample.

---

## 1. The exact positive common-vertex coefficient

Keep the R-745 notation

```text
tau=||y||_2>0,
a_-<=a_d<=A,
Z_d=the actual centered full remote response,
Q_(d,K)=Pi_top clip_K(a_dB_[d]y).
```

For fixed `K`, let

```text
delta_K=A^2 sqrt(3)||y||_4^2/K.
```

R-745 proves, on every depth,

```text
<Z_d,Q_(d,K)> >=a_-^2tau^2/2                         (1.1)
```
Choose one bounded finite top tensor

```text
y^(eta)=sum_(alpha=1)^J c_alpha
          tensor_(j=1)^t h_(j,alpha),                (1.2)
```

where `t` is the number of remote roles and
`||y-y^(eta)||_2<=eta`.  R-745 gives

```text
||Q_(d,K)-a_dB_[d]y^(eta)||_2<=delta_K+Aeta.         (1.3)
```

Take `K,eta` once and for all so that

```text
delta_K+Aeta<=a_-^2tau^2/(4sigma),
sigma=||f||_2.                                      (1.4)
```

Since `||Z_d||_2<=sigma`, (1.1)--(1.4) give

```text
Re <Z_d,B_[d]y^(eta)>
 >=a_-^2tau^2/(4A)>0.                               (1.5)
```

This is an exact completed-origin coefficient with one fixed finite payload.
If `W_d=[r]^d` and `N=|W_d|=r^d`, then

```text
B_[d]y^(eta)
 =N^(-1/2)sum_(w in W_d)sum_alpha c_alpha
    product_(j=1)^t J_w^(j)h_(j,alpha).             (1.6)
```

Thus its address vector is

```text
b_V=N^(-1/2)sum_(w in W_d)delta_w^(tensor t).        (1.7)
```

It is the unit all-role common-**vertex** flat.  Its overlap with the
rolewise-independent vertex flat is `N^((1-t)/2)`.  It is not yet one of the
R-737/R-738 partitions, whose slots carry unordered **edges** in an amplified
two-arm hierarchy.

---

## 2. The formal square has the correct edge normalization

In an abstract product of two completed old address spaces,

```text
b_V tensor b_V
 =N^(-1)sum_(u,v in W_d)delta_u^(tensor t)
                              tensor delta_v^(tensor t).       (2.1)
```

The vertex-diagonal part `u=v` has norm

```text
||N^(-1)sum_u delta_(u,u)||_2=N^(-1/2).              (2.2)
```

For a symmetric two-cell payload, keep separate the unit Hilbert vector and
the later scalar grouping of its two orientations.  For `e={u,v}`, put

```text
M=binom(N,2),
s_e=2^(-1/2)(delta_u tensor delta_v
                  +delta_v tensor delta_u),
v_E^sym=M^(-1/2)sum_(e in E_d)s_e.                  (2.3)
```

The off-diagonal Hilbert vector in (2.1) is therefore

```text
(sqrt(2)/N)sum_(e in E_d)s_e
 =tilde(c_N) v_E^sym,
tilde(c_N)=sqrt(2M)/N=sqrt((N-1)/N).                 (2.4)
```

Thus no polynomial loss occurs in the purely algebraic vertex-to-edge
conversion.  The obstruction is not counting.  There are two physical
operator/type failures.

### 2.1 The external response-weighted square is not the R-425 square

For the fixed payload in (1.6), write

```text
F_w=J_w^(tensor t)y^(eta),
alpha_w=<Z_d,F_w>,
c_d=<Z_d,B_[d]y^(eta)>.
```

The distinct `F_w` are orthogonal and have the same norm.  Bessel therefore
gives

```text
N^(-1)sum_w |alpha_w|^2
 <=N^(-1)||y^(eta)||_2^2||Z_d||_2^2=o(1).            (2.5)
```

Consequently the scalar square has the positive external grouped
off-diagonal coefficient

```text
|c_d|^2-N^(-1)sum_w|alpha_w|^2
 =N^(-1)sum_(w!=w')alpha_w conjugate(alpha_(w'))
 >=|c_d|^2-o(1).                                     (2.6)
```

For the scalar coefficient, write

```text
gamma_e=Re(alpha_u conjugate(alpha_v)),
N^(-1)sum_(u!=v)alpha_u conjugate(alpha_v)
 =(2/N)sum_(e in E_d)gamma_e
 =c_N M^(-1/2)sum_(e in E_d)gamma_e,
c_N=2sqrt(M)/N=sqrt(2(N-1)/N).                      (2.6a)
```

Thus the scalar coefficient grouping has the extra `sqrt(2)` relative to
the unit symmetric Hilbert vector (2.4).  Both constants are bounded away
from zero and infinity, so neither creates a polynomial loss.
The finite tensor expansion (1.2) creates at most `J^2` squared payload
choices, and finite polarization handles orientations with depth-independent
rank, coefficient mass and factor bounds.  Thus the **external grouped**
payload ledger is tame.

Let `K_d` be the conditional operator from the completed remote configuration
to the deleted anchor and let `g_d` be the bounded target test.  Then

```text
Z_d=K_d^*g_d,
c_d=<g_d,K_dB_[d]y^(eta)>.                           (2.7)
```

The external square (2.6) is the coefficient matrix

```text
K_d^*|g_d><g_d|K_d.                                  (2.8)
```

The literal R-425 deleted conditional square instead produces

```text
K_d^*K_d.                                            (2.9)
```

Cauchy--Schwarz gives a positive **total** arm energy,

```text
||K_dB_[d]y^(eta)||_2^2
 >=|c_d|^2/||g_d||_2^2,                              (2.10)
```

but its literal word diagonal is

```text
N^(-1)sum_w||K_dF_w||_2^2,                          (2.11)
```

which need only be `O(1)`, not `o(1)`.  Subtracting (2.11) from the total is
not a positive operation.  The finite contraction `K_d=I` on the word span
has total flat energy one, diagonal one and off-diagonal zero.  Therefore
operator domination of (2.8) by (2.9) supplies no off-diagonal edge lower
frame.  Retaining `|g_d><g_d|` would require an external anchor weight or
projection not present in the unweighted R-425 row.  This is the first open
gate `G_anchor`.

### 2.2 Grouped histories are not the physical interleaved hierarchy

Let the two replica indices at hierarchy level `q` be `a_q,b_q`.  Squaring
the already completed depth-`d` coefficient in (1.5) gives grouped histories

```text
(a_1,...,a_d), (b_1,...,b_d).                        (2.12)
```

The literal depth-`d` hierarchy of the R-425 squared row has levelwise
interleaved histories

```text
(a_1,b_1),...,(a_d,b_d).                             (2.13)
```

Passing from (2.12) to (2.13) already at depth two swaps `b_1` past `a_2`.
The test at that swap depends on the other moving row index.  The ordinary
weak convergence used to choose the R-425 subsequence is only for fixed
tests; finite Koopman powers commute, but multiplication of WOT limits is
not continuous.  This is exactly the R-519 (6.3)--(6.6) firewall.

The R-438 complete-grid commutation exception does not exchange these
histories.  It applies only to complete uniform scalar-grid moments, or to
coefficient tensors with the required axis symmetry.  Here the moving marked array
is `K_d^*|g_d><g_d|K_d` (or `K_d^*K_d`) together with a diagonal mask;
it has no such axis symmetry.  Hence R-438 cannot move `b_1` past `a_2`.

There is also a finite support loss.  For amplified alphabet
`{0,1} times [t]`, the physical depth-`d` word set has `(2t)^d` cells.  Two
grouped old grids occupy only the constant-replica-bit subset of size
`2t^d`, a fraction `2^(1-d)`.  Its unit unordered-edge flat has overlap
`2^(1-d)(1+o(1))` with the physical global edge flat.  Thus even an
optimistic support embedding loses the lower frame.

Consequently (2.4)--(2.8) prove only

```text
grouped square of the completed common-vertex coefficient
 -> grouped all-common-edge coefficient.                       (2.14)
```

After `G_anchor`, the missing `G_chron` statement is a response-weighted
grouped-to-interleaved identity or lower frame in the actual amplified
hierarchy.  R-732's pure-power alignment and fixed-depth compact swap theorem
do not supply the required all-depth physical compact envelope or summable
moving-test modulus.

---

## 3. Exact normalization after an edge compiler is granted

Now grant `G_anchor+G_chron` only for the purpose of displaying the next
loss.  Let the
amplified arity be `R=2t`, let its depth-`d` word set have size `N_R`, and put

```text
M_R=binom(N_R,2).
```

For a partition `pi` of the `R` edge-role slots, R-738 gives the relation
between the unit-normalized coefficient `Q_d(pi)` and the literal raw
R-519-weighted sum `S_d(pi)`:

```text
Q_d(pi)=M_R^((R-|pi|)/2)S_d(pi).                    (3.1)
```

Let `pi_all` be the one-block all-common-edge partition,
`pi_pair={{(0,i),(1,i)}:1<=i<=t}`, and `pi_disc` the discrete partition.
Then

```text
Q_d(pi_all)=M_R^((R-1)/2)S_d(pi_all),
Q_d(pi_pair)=M_R^(t/2)S_d(pi_pair),
Q_d(pi_disc)=S_d(pi_disc).                           (3.2)
```

Hence a normalized adjacent split requires

```text
S_d(new)=sqrt(M_R) S_d(old)+normalized error.        (3.3)
```

The cumulative requirements are

```text
pi_all -> pi_pair:    M_R^((t-1)/2),
pi_pair -> pi_disc:   M_R^(t/2),
pi_all -> pi_disc:    M_R^((R-1)/2).                 (3.4)
```

These factors are not estimates to be optimized away; they are exact changes
of unit-vector normalization.  Conditional-square positivity supplies a
scalar box energy, PSD/Gram structure, the ket/bra equality pattern, and a
nonnegative flat completion.  It supplies neither `G_anchor`, `G_chron`, a
positive normalized P0 coefficient, one factor `sqrt(M_R)`, nor P1.

The direct R-730 entrance `O_A` is separate.  It asks immediately for an
epsilon-positive physically normalized canonical pair-flat arm at the
R-519/CI scale and bypasses the partition ladder.  It is not known to follow
from, or imply, P0+P1.

---

## 4. A stationary proper-product stress with zero pair sector

The following construction shows that no static completion of the preceding
inputs can prove the three open gates.

Fix `t>=2`, an odd integer `N>=3`, and `0<rho<=1`.  Give every role the same
Bernoulli shift on countably many iid sign tracks.  At one time let the target
sign be `X`, let the remote address signs be

```text
R_(i,u),       1<=i<=t, 1<=u<=N,
S_u=product_(i=1)^t R_(i,u),
G_N=N^(-1/2)sum_(u=1)^N S_u,
H_N=sign(G_N).                                      (4.1)
```

Unused tracks pad every role to the same marginal.  Relative to the product
law, define the one-time density

```text
1+rho X H_N                                          (4.2)
```

and take its iid product over time.  This gives a stationary joining
`lambda_N`.

Deleting the target integrates `X`; deleting any remote role makes the
entire parity vector `(S_u)` iid fair and independent of the retained roles,
so `E(H_N|retained roles)=0`.  Therefore every proper complete-role marginal
is product.  For `f=X`,

```text
C f=Z_N=rho H_N.                                    (4.3)
```

Let `q_K=clip_K` and

```text
Q_(N,K)=q_K(G_N).                                   (4.4)
```

It is centered, bounded and full role-top.  The exact fourth moment is

```text
E G_N^4=3-2/N.                                      (4.5)
```

The clipping inequality and `E G_N^2=1` give

```text
||Q_(N,K)-G_N||_2<=sqrt(3)/K.                       (4.6)
```

Interpolation gives `E|G_N|>=1/sqrt(3)`, while the clipping tail costs at
most `1/K`.  Hence for `K>=2sqrt(3)`,

```text
<Z_N,Q_(N,K)>
 =rho E min(|G_N|,K)>=rho/(2sqrt(3)).                (4.7)
```

This is the exact analogue of the positive bounded common-word pairing in
R-745.

The literal R-425 relative square over the target anchor has two remote arms
and one-time density

```text
1+rho^2 H_N^0 H_N^1.                                (4.8)
```

Indeed, conditional on `X`, each arm has density `1+rho XH_N^epsilon`, and
averaging their product over the fair `X` gives (4.8).

Now take arbitrary arm- and role-dependent symmetric pure two-cell payloads

```text
xi_(epsilon,i)(x_u,x_v),
E(xi|x_u)=E(xi|x_v)=0.                              (4.9)
```

Conditioning (4.9) on the two time-zero binary signs preserves both zero
conditional means.  The binary pure two-cell space is one-dimensional, so

```text
E[xi_(epsilon,i)|R_(i,u),R_(i,v)]
 =c_(epsilon,i)R_(i,u)R_(i,v).                      (4.10)
```

For an edge tuple `bold e=(e_1,...,e_t)`, the one-arm coefficient is therefore
a scalar multiple of

```text
A(bold e)=E[H_N product_(i=1)^t product_(u in e_i)R_(i,u)]. (4.11)
```

Walsh orthogonality says (4.11) can be nonzero only if all subsets `e_i` are
the same edge `{u,v}`: every Walsh character of the parity vector uses the
same address subset in every role.  In that remaining case,

```text
A(e,...,e)=E[H_NS_uS_v]=0.                          (4.12)
```

The last equality follows because global inversion `S->-S` changes the odd
majority `H_N` to `-H_N` and leaves the degree-two character `S_uS_v`
unchanged.  Odd `N` excludes a zero sum.

Every protected pair-tensor entry of (4.8) is a product of two one-arm
coefficients (4.11), so (4.12) proves

```text
entire symmetric pure two-cell protected pair sector=0.        (4.13)
```

This includes arbitrary bounded moving R-733-class pair payloads, not only
one sign character.  Thus all normalized canonical pair-flat/P0 forms vanish
despite (4.7) and the exact conditional square.

The joining `lambda_N` varies with `N`.  Although it is stationary and has
proper product marginals, a Bernoulli shift is mixing of all orders, so this
nonproduct law cannot be a pairwise-separated graph cluster.  Equations
(4.1)--(4.13) are an implication stress, not a bad one-`T` row.

---

## 5. The exact remaining compiler

The accepted and open arrows are now

```text
R745 actual response
 -> positive fixed-payload common-vertex coefficient;          PROVED

formal grouped square
 -> O(1)-normalized grouped all-common-edge coefficient;       PROVED

external response-weighted grouped square
 -> R425 deleted-square arm lower frame G_anchor;               OPEN

grouped R425 edge coefficient
 -> physical interleaved coefficient G_chron;                   OPEN

physical edge coefficient
 -> R730 O_A;                                                   OPEN

physical edge coefficient
 -> normalized P0 and P1 partition ladder;                     OPEN

either completed route
 -> CI endpoint contradiction;                                 PROVED
                                                               conditionally
```

The smallest origin-specific statement which can now close the direct route
is:

> Along infinitely many completed depths, retain the positive
> response-weighted rank-one square of (1.5) inside the unweighted R-425 arm
> Gram operator after deleting the vertex diagonal, and transport the
> resulting grouped coefficient through the levelwise grouped-to-interleaved
> permutation into an epsilon-positive, exactly `N_R^(-R)`-normalized
> canonical R-519 pair-flat arm, with one fixed cut/state and one bounded
> R-733 payload catalogue.  Both the anchor-projection loss and the chronology
> transport error must be `o(1)` in the physical normalization.

The pair-route alternative replaces the final target by a positive normalized
`pi_pair` coefficient and then requires the R-738 total normalized rematching
error P1.  Any proof must explicitly use off-diagonal graph provenance or a
new one-`T` moving-test interchange theorem: the stationary stress (4.13)
rules out a derivation from the current static identities alone.

No unrestricted implication and no counterexample is claimed.
