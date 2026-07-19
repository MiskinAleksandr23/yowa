# R-781: the fixed-payload antidiagonal midpoint residual

## 0. Verdict

The exact fixed-payload normal form sharpens the midpoint problem, but does
not close it from the registered inputs.

For a complement edge with endpoint times

```text
s=M_d-k,                 t=M_d+k+epsilon_d,          (0.1)
```

one elementary fixed pair payload becomes, after the one legal common
midpoint translation,

```text
A_k=(U^(-k)f)(U^(k+epsilon_d)g).                    (0.2)
```

If `Q` is the conditional operator of an invariant graph cluster, then
`QU=VQ`.  The exact singleton marked coefficient is

```text
a_k=<V^(-M_d)m,|QA_k|^2>.                           (0.3)
```

Thus the inverse-start reader has disappeared: every edge sees one common
midpoint mark.  The residual is now an antidiagonal family of a fixed
finite-projective payload against one fixed bounded quadratic reader.

There is a genuine positive tensor statement.  Before the two endpoint
coordinates are multiplied on the physical diagonal,

```text
U^(-k)f tensor U^(k+epsilon_d)g
 =(U^(-1) tensor U)^k(f tensor U^epsilon_d g).       (0.4)
```

For a mixing `U`, bounded-mass diffuse averages of (0.4) tend to zero by
Blum--Hanson, and the conclusion survives a fixed finite-projective sum.
It does **not** pass to (0.2): diagonal restriction

```text
L2(mu tensor mu) -> L2(mu),          F(x,y) -> F(x,x) (0.5)
```

is not a bounded Hilbert-tensor map.  More decisively, the target is the
average of the marked squares in (0.3), not the square of a coherent
average.  In physical-arm notation

```text
a_k=<A_k,B_dA_k>,
B_d=Q^*M_(V^(-M_d)m)Q,                              (0.6)
```

and the registered input says only that `B_d` is bounded.  Boundedness is
insufficient: the identity coupling `Q=I` reduces `B_d` to multiplication
by the mark, a sharp noncompact/non-Hilbert--Schmidt firewall.  An actual
graph conditional operator may instead make `B_d` compact or
Hilbert--Schmidt; that is a positive extra branch, not a consequence of the
current provenance.  A Bessel family `(A_k)` alone therefore does not give
the required square-sum.

The failure is not merely an adaptive-coordinate artifact.  Section 6
constructs one fixed positive stationary six-sign coupling on three copies
of one common two-sign alphabet, one fixed intertwining Markov operator `Q`,
and one fixed symmetric rank-two payload
such that, for identity marginal actions,

```text
Q K_(s,t)xi=beta(M)Z/2.                             (0.7)
```

On every complement depth `s+t=C_d`, all edges have the same nonzero
midpoint response and

```text
<M,|QK_(s,t)xi|^2>=3/32.                            (0.8)
```

All three dynamical roles have the same alphabet: the source is `(M,Z)` and
the two remote roles are `(X_1,X_2)` and `(Y_1,Y_2)`.  Every proper
**role** marginal is product, and the information is hidden from the proper
joining faces.  The stronger internal-variable marginal obtained after
deleting only `M` is nonproduct because `beta(M)` has nonzero mean, but
deleting `M` alone is not a role deletion.  The law is stationary, and `Q` is fixed before
any depth or `k` is selected.  Its exact defect is equally visible: all
marginal actions are the identity and hence nonmixing.  A separate slope
variant realizes all translated pair-character cycles, but shares the
slope `A` across source and remote and therefore loses the proper
source--remote face.  Neither model is a graph-WOT cluster of a mixing
transformation, and no claim combines their two strengths.

There is one exact positive release.  In an invariant joining over a mixing
source, every diagonal-invariant or compact/eigen secret is invisible to a
centered one-coordinate mark.  Conditional expectation sends a joining
eigenfunction to a source eigenfunction, while a mixing source has only
the constants in its compact part.  Hence the literal invariant-secret
mechanism of (0.7)--(0.8) cannot contribute to the centered
one-coordinate marked scalar under actual mixing provenance.  The secret
itself may still live purely in the joining relation.

That does not eliminate the weakly-mixing full-top antidiagonal residual.
A graph-cluster joining need not be ergodic, and a depth-dependent
covariant secret need not be invariant.  The remaining statement is

### `G_antidiagonal-midpoint-graph-release`

For the actual same-`T` graph-WOT conditional operator and one fixed
finite-projective symmetric pair payload, the centered squares of the
midpoint antidiagonal packet either obey a depth-uniform Bessel/square-sum
bound, or their marked mass releases to a licensed proper-face, collision,
compact-secret/common-root, reader-last, or fully typed mirror-tail
endpoint.

The gate is open.  The exact unresolved sector is fixed-payload,
full-top, antidiagonal and without a registered compact/Schatten reader
bound; the one-orbit and pure compact secret contributions to the marked
scalar are closed.  No universal multiple-mixing theorem and no
graph counterexample is claimed.

---

## 1. Full midpoint gauge ledger

Let

```text
C_d=sum_(ell<d)3^ell,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2.                              (1.1)
```

For a word start `s` and its complement endpoint `t=C_d-s`, put

```text
k=M_d-s.                                            (1.2)
```

Then all quantities are integral and

```text
s=M_d-k,
t=M_d+k+epsilon_d,
g=t-s=2k+epsilon_d.                                 (1.3)
```

Take first one elementary oriented payload `f tensor g`.  Its physical
edge restriction is

```text
K_(s,t)(f tensor g)
 =(U^s f)(U^t g)
 =U^s[f U^g g].                                    (1.4)
```

After the single common midpoint shift,

```text
U^(-M_d)K_(s,t)(f tensor g)
 =(U^(-k)f)(U^(k+epsilon_d)g)=A_k.                  (1.5)
```

For an R-733 finite-projective symmetric payload,

```text
xi=sum_(q<=K)c_q[f_q tensor g_q+g_q tensor f_q]/2,
sum_q|c_q|<=B,                                      (1.6)
```

the midpoint input is the corresponding fixed finite sum

```text
A_k^xi=sum_(q<=K)c_q[
 (U^(-k)f_q)(U^(k+epsilon_d)g_q)
 +(U^(-k)g_q)(U^(k+epsilon_d)f_q)]/2.               (1.7)
```

No factor, coefficient or track in (1.7) is selected after the edge is
seen.  The only moving datum is the literal endpoint displacement `k`.

Let `Q:L2(remote)->L2(source)` be the conditional operator of an invariant
joining.  Its covariance gives

```text
QU^n=V^nQ.                                          (1.8)
```

If `F_g=f U^g g`, then `K_(s,t)xi=U^sF_g` termwise and

```text
V^(-M_d)QK_(s,t)xi
 =Q U^(-M_d)K_(s,t)xi
 =QA_k^xi.                                         (1.9)
```

The R-774 singleton coefficient may be written either in the gap gauge or
the physical gauge:

```text
a_(s,t)
 =<V^(-s)m,|QF_g|^2>
 =<m,|QK_(s,t)xi|^2>.                              (1.10)
```

Apply the same common shift `-M_d` to both entries of the last inner
product.  Equations (1.9)--(1.10) give the exact midpoint formula

```text
a_(d,k)=<m_d^mid,|QA_k^xi|^2>,
m_d^mid=V^(-M_d)m.                                 (1.11)
```

This corrects two tempting gauge errors.

1. One may not leave the mark at `V^(-s)m` after the response has been
   moved to midpoint gauge; it becomes the one common `V^(-M_d)m`.
2. One may not apply the R-780 one-orbit identity to `A_k^xi`.  Its two
   internal factors move in opposite directions, so it is not
   `U^(-k)A_0` for one fixed `A_0`.

The chronology is favorable but not decisive: after the outer graph row
has been clustered, `Q` is fixed before the inner finite `k` packet is
read.  The stationary stress in Section 6 respects this order exactly, so
`Q first, k later` alone is not a square-sum theorem.

---

## 2. Symmetry and orientation covariance

Swapping the endpoints in (1.3) sends

```text
k ->k'=-k-epsilon_d.                                (2.1)
```

For one symmetric elementary term define

```text
S_k(f,g)=
 [(U^(-k)f)(U^(k+epsilon)g)
 +(U^(-k)g)(U^(k+epsilon)f)]/2.                    (2.2)
```

Commutativity of physical multiplication gives exactly

```text
S_(-k-epsilon)(f,g)=S_k(f,g).                       (2.3)
```

Thus the unoriented pair payload is correctly covariant under edge
reversal.  It does not acquire a minus sign.  The corresponding square and
the marked coefficient are also unchanged.  Orientation symmetry therefore
removes duplicate bookkeeping, but it supplies no cancellation of the
critical trace.

For an antisymmetric payload the vector in (2.2) would change sign, but
the protected R-519/R-733 pair sector is symmetric and, in any event, its
absolute square would still be orientation invariant.  Replacing the
actual symmetric payload by an antisymmetric one cannot close (1.11).

The `00/11` mirror is a different issue.  Formula (2.3) only reverses one
physical edge.  It does not identify the two weighted `P/Q` conditional
readers, clusters and inverse-shifted tails in R-779.  Any mirror use must
still pass `G_midpoint-mirror-tail-transfer`.

---

## 3. What tensor Blum--Hanson proves

Let `H=L2(mu)` and put

```text
W=U^(-1) tensor U
```

on `H tensor_2 H`.  If `U` is mixing, then `W` is the Koopman operator of
the mixing product action `T^(-1) times T` and is mixing.  For one elementary
payload,

```text
U^(-k)f tensor U^(k+epsilon)g
 =W^k(f tensor U^epsilon g).                       (3.1)
```

Let `K_d` be the `J_d=N_d/2` midpoint indices of the complement matching
and `P_d=binomial(N_d,2)`.  Give every index the critical coefficient

```text
alpha_d=P_d^(-1/2).                                 (3.2)
```

Then

```text
sum_(k in K_d)alpha_d=J_d/sqrt(P_d)->1/sqrt(2),
max_k alpha_d=P_d^(-1/2)->0.                        (3.3)
```

The indices in `K_d` are distinct.  The standard near/far correlation
proof of Blum--Hanson therefore gives, for every centered tensor vector
`v`,

```text
||sum_(k in K_d)alpha_d W^k v||_2->0.               (3.4)
```

For completeness, fix `L`.  Pairs with `|k-l|<=L` contribute at most
`(2L+1)(max alpha_d)(sum alpha_d)||v||^2`; all other pairs are small by
mixing of `W`.  First take `d->infinity`, then `L->infinity`.  A fixed
finite sum such as (1.7) obeys the same conclusion.

Equation (3.4) is a real gain.  It closes every branch whose physical
reader extends to one bounded linear map on this Hilbert tensor.  The
actual multiplication reader does not:

```text
Delta^*:L2(mu times mu)->L2(mu),
Delta^*F(x)=F(x,x)                                  (3.5)
```

has no bounded extension on a nonatomic space.  Formula (1.5) is exactly
`Delta^*W^kv`.  Boundedness of the individual factors in one fixed
projective expansion only bounds each displayed vector; it does not bound
`Delta^*` on their growing span.

Even granting a bounded linear reader for the coherent vectors would not
settle the target.  The trace is

```text
P_d^(-1/2)sum_k <m_d^mid,|QA_k^xi|^2>,             (3.6)
```

whereas the coherent square is

```text
|P_d^(-1/2)sum_k QA_k^xi|^2.                       (3.7)
```

Expanding (3.7) introduces all cross terms and changes every diagonal
coefficient from `P_d^(-1/2)` to `P_d^(-1)`.  No polarization identity
recovers (3.6) from (3.7).

On one arm, set

```text
B_d=Q^*M_(m_d^mid)Q.                               (3.8)
```

Then every summand is the quadratic diagonal in (0.6).  If `(A_k)` is
Bessel with synthesis `Z_d`, the un-squared trace is

```text
Tr(Z_d^*B_dZ_d).                                    (3.9)
```

A bounded `B_d` controls (3.9) only by the number of vectors.  There is no
general identity `QQ^*=I`, and `Q^*` need not identify a deterministic
factor copy, so no noncompactness conclusion about the actual `B_d` is
licensed.  What is exact is the firewall: for the admissible abstract
choice `Q=I`, `B_d=M_(m_d^mid)`, which is noncompact and not
Hilbert--Schmidt for a nonzero mark on a nonatomic space.  Therefore
boundedness of `Q` and the mark does not imply the Schatten estimate;
tensor mixing and Bessel input geometry alone do not give the required
diagonal `ell2` bound.  Centering the mark does not repair this operator
statement: split a nonatomic probability space into equal sets `E,E^c`,
take `m=1_E-1_(E^c)`, and choose an infinite orthonormal family supported
on `E`.  For `Q=I` every quadratic diagonal is one although the family is
Bessel and `<m,1>=0`.  This is an abstract reader firewall, not a claim that
the actual antidiagonal inputs have this support geometry.

---

## 4. Exact sufficient extra hypotheses

The preceding firewall also identifies clean positive branches.

### 4.1 Hilbert--Schmidt marked reader

Suppose the antidiagonal inputs `(A_k)` have Bessel bound `C_A` and

```text
sup_d ||B_d||_(S_2)<=C_B.                           (4.1)
```

Then

```text
sum_k |<A_k,B_dA_k>|^2
 <=||Z_d^*B_dZ_d||_(S_2)^2
 <=C_A^2 C_B^2.                                    (4.2)
```

This is exactly the R-774 square-sum.  The proof uses that the diagonal of
a Hilbert--Schmidt matrix is in `ell2`.  Hypothesis (4.1) is not supplied by
the ordinary Markov/conditional axioms: `Q=I` shows it can fail.  If the
actual graph-origin `Q` does supply (4.1), this branch is closed.

### 4.2 Finite mixing square-reader channels

A second conditional route is available if, after `Q` has been frozen, the
centered squares admit a fixed finite representation

```text
|QA_k|^2-int|QA_k|^2
 =sum_(nu<=L) R_nu W_nu^k v_nu,                    (4.3)
```

where every `W_nu` is a mixing unitary, the `R_nu` are bounded physical
maps, and the whole active cofinal table in `k` is represented before the
next row is selected.  In addition, the resulting family on the right of
(4.3) must have a depth-uniform Bessel bound `C_sq`.  This last requirement
does not follow from qualitative mixing on the literal fixed complement
packet: that packet contains bounded differences.  It can be obtained from
a separately licensed recursive quantitative Gram selection only when the
indices are still selectable after the finite channels have been frozen.

Since the mark in (1.11) is common over the packet, the Bessel analysis
inequality gives

```text
sum_k |<m_d^mid,|QA_k|^2>|^2<=C_sq||m||_2^2.        (4.4)
```

This proves the desired depth-uniform thin square-sum.  If only a stagewise
bound `C_d` is known, (4.4) is merely a finite-row inequality; it closes the
critically normalized complement trace only with the additional growth
condition `C_d=o(N_d)` (and gives the R-774 gate literally when `C_d=O(1)`).
An arbitrary depth-dependent `C_d` proves no asymptotic release.  A bounded
linearization of the conditional square on the ordinary fourfold Hilbert
tensor supplies (4.3), but it must still be accompanied by the stated
Bessel/Gram control.

Fixed finite-projective provenance gives the finite tensor vectors before
physical multiplication.  It does not give the maps `R_nu` after diagonal
multiplication, conditional expectation and the relative square.  The
fiber-product full-top reader is precisely the missing channel.

### 4.3 Compact-secret release

Let `lambda` be any invariant joining over a mixing source and let `E_0`
be conditional expectation onto the marked source coordinate.  If a joint
function `Z` satisfies

```text
Z o T^Delta=lambda_0 Z                              (4.5)
```

for a unit scalar `lambda_0`, covariance gives

```text
V E_0Z=lambda_0 E_0Z.                              (4.6)
```

A mixing Koopman operator has no nonconstant eigenfunctions.  Hence
`E_0Z=0` when `lambda_0!=1`, while `E_0Z` is constant when `lambda_0=1`.
For every centered source mark `m`,

```text
<m,Z>_lambda=<m,E_0Z>_mu=0.                        (4.7)
```

By closure, the same holds for the compact part of the diagonal joining
representation.  This uses only mixing of the **marginal source**; the
joining itself need not be ergodic.  If the joining is assumed ergodic,
the invariant case is even more immediate, but joining ergodicity alone
does not control the full weak part outside the compact projection.

Thus a literal invariant or eigen-slope secret has zero contribution to
this centered one-coordinate marked scalar in an actual mixing graph
cluster.  It need not be absent from the joining relation.  Singular continuous spectrum is not a
substitute for (4.1) or (4.3): its Fourier coefficients need not be in
`ell2` and can remain large on a sparse set.

---

## 5. The nested tree and the translated pair cycles

The complement geometry explains why positivity on the selected matching
does not itself force decay.

Identify `W_d` with the old half of `W_(d+1)` by appending a newest zero
digit.  At depth `d+1`, complementing all digits joins every old vertex to
one new vertex with newest digit one.  Therefore

```text
E_1 union ... union E_d                              (5.1)
```

is a tree on `2^d` vertices: it starts with one edge and every new stage
attaches one new leaf to every old vertex.  It has exactly

```text
1+2+...+2^(d-1)=2^d-1                              (5.2)
```

edges.

Put independent fair signs `X_w` on its vertices and the fixed symmetric
pair character

```text
P_{u,v}=X_uX_v.                                    (5.3)
```

On a finite tree the map from one root sign and all edge characters to all
vertex signs is a bijection.  Consequently the full family of selected
edge characters in (5.1) is jointly independent.  A positive conditional
kernel may bias them independently at all nested depths while using the
same algebraic payload (5.3).  There is no selected-edge cycle or PSD
identity which forces their biases to decay.

Diagonal invariance changes the graph.  If a gap `g` is present, every
translate `(n,n+g)` is present.  Two gaps `g,h` produce the parallelogram

```text
n -------- n+g
|            |
n+h ------ n+g+h,                                  (5.4)
```

and its four pair characters obey

```text
P_(n,n+g)P_(n+g,n+g+h)
P_(n+h,n+g+h)P_(n,n+h)=1.                          (5.5)
```

These translated cycles prevent treating every edge as a fresh independent
track in a stationary realization.  They still do not yield a scalar
decay inequality: a common slope secret satisfies every identity (5.5)
exactly.  To use the cycles against the target one must prove that the
actual graph-WOT chronology carries all four translated readers in one
licensed chart and that its compact secret part releases by Section 4.3.
That is origin information, not bare PSD.

---

## 6. Exact stationary fixed-payload secret-sharing stresses

Two separate finite models are needed.  The first keeps every proper
dynamical-role marginal product but uses identity actions; it has an
explicitly nonproduct internal-variable face inside the grouped source
role.  The second realizes the
translated slope cycles but shares the invariant slope across the two
margins and therefore fails a proper source--remote face.  Combining their
strengths would be an additional theorem and is not asserted.

### 6.1 Proper-marginal XOR coupling

Use one common role alphabet

```text
Omega_0={-1,1}^2.                                   (6.1)
```

Let the source role be `(M,Z)` and the two remote roles be
`X=(X_1,X_2)` and `Y=(Y_1,Y_2)`, all uniform on `Omega_0`.  Let all three
marginal actions be the identity.  On the two remote roles define the fixed
symmetric pair payload

```text
S(X,Y)=[X_1Y_2+X_2Y_1]/2.                           (6.2)
```

Put

```text
beta(1)=1,                 beta(-1)=1/2,
dlambda/d(uniform law)=1+beta(M)Z S(X,Y).           (6.3)
```

Since `S` takes values in `{-1,0,1}`, the density lies in `[0,2]`; it is
nonnegative and has total mass one.  Every proper subset of the three
dynamical roles is exactly product.  Deleting `X` or `Y` averages every
term of `S` to zero, while deleting the source averages the centered sign
`Z`.  This is therefore a genuinely typed pairwise-independent three-role
joining: no role-dependent observable and no dummy-coordinate
identification is being used.

The internal-variable marginal obtained by deleting only `M` retains

```text
E[beta(M)] Z S(X,Y)=(3/4) Z S(X,Y),                (6.4)
```

and is nonproduct.  Deleting `M` alone is not a dynamical-role deletion, so
no stronger every-internal-variable-face claim is made.

The elementary signs in (6.2) are orthogonal and `E[S^2]=1/2`.  Conditional
on the source,

```text
E_lambda[S(X,Y)|M,Z]=beta(M)Z/2.                   (6.5)
```

Thus

```text
Q:L2(Omega_0 times Omega_0)->L2(Omega_0)            (6.6)
```

is one fixed positive unital Markov operator.  Since all actions are the
identity, the coupling is stationary and `QU=VQ`.

Take the common centered observables

```text
f(a,b)=a,                   g(a,b)=b,
xi=[f tensor g+g tensor f]/2.                       (6.7)
```

At every pair of endpoint times, at every depth,

```text
K_(s,t)xi=S(X,Y),
QK_(s,t)xi=beta(M)Z/2.                             (6.8)
```

The midpoint and orientation identities are automatic.  With the fixed
centered mark `m=M`,

```text
a_(d,k)
 =E[M beta(M)^2/4]
 =[1/4-1/16]/2
 =3/32                                              (6.9)
```

for every complement edge and every depth.  Therefore

```text
sum_(k in K_d)|a_(d,k)|^2=(N_d/2)(3/32)^2,         (6.10)
```

and the critically normalized trace tends to

```text
3/(32sqrt(2)).                                     (6.11)
```

No depth-dependent payload, operator, track or response rule has been
used, and `Q` is fixed before every later `k` choice.  Tensoring a fixed
number of typed remote-role blocks gives analogous fixed-arity role-top
stresses.  It does not repair the source-internal marginal just noted.

The defect is exact: identity actions are maximally nonmixing, and distinct
endpoint times do not produce separated orbit coordinates.  This is a
stationary pairwise-independent three-role conditional-sign stress, not a
graph-row stress.

There is an exact every-internal-variable-face repair, and it explains why
the qualification matters.  Replace (6.3) by the full six-sign parity

```text
1+theta MZ X_1X_2Y_1Y_2,        |theta|<=1.        (6.11a)
```

Now the sole nonconstant Walsh character uses all six signs, so every
proper internal-variable marginal is product.  It is orthogonal to the
rank-two payload `S`, however, and

```text
Q(S)=0,
<M,|Q(S)|^2>=0.                                    (6.11b)
```

Thus this typed rank-two scalar mechanism does not simultaneously have all
proper internal-variable marginals and the positive marked square.  The
positive model (6.3) is retained only with its declared source-internal
marginal defect.

### 6.2 Slope-cycle variant and its proper-face defect

The translated parallelogram identities of Section 5 can also be realized
with one fixed payload and one fixed stationary operator, but not while
retaining the preceding proper source--remote marginal.

Let the source be `(A,M,B)`, the remote system `(A,R,S)`, with the sign `A`
shared literally in the coupling.  Put

```text
rho(1)=1/2,                  rho(-1)=1/4,
V(A,M,B)=(A,M,B),
U(A,R,S)=(A,RA,SA),                                (6.12)
```

and, conditional on the common `A`, use density

```text
1+rho(M)BRS.                                       (6.13)
```

The law is positive and invariant because `(RA)(SA)=RS`.  Each of `R,S`
is conditionally fair and the remote marginal on `(A,R,S)` is product.
For the same symmetric-payload syntax as (6.7), now with `f=R,g=S`,

```text
K_(s,t)xi=RS A^(s+t),
QK_(s,t)xi=rho(M)B A^(s+t).                       (6.14)
```

Hence every complement depth `s+t=C_d` lies on one common slope-secret
line, midpoint normalization leaves only `A^epsilon_d`, and the marked
square is again `3/32`.  Every translated pair-character parallelogram is
satisfied exactly.

This variant is **not** PI/proper across source and remote: both full
margins contain the same nonconstant invariant `A`.  It is recorded only
to show that stationarity, covariance, orientation symmetry and all pair
cycles do not by themselves force decay.  It must not be merged with the
proper-role XOR model of Section 6.1.

### 6.3 Exact scope

Together the models prove two separate no-go statements:

```text
stationarity + QU=VQ + positivity/Markov
+ every proper dynamical-role marginal product
+ one fixed symmetric payload and fixed Q before k
 -> antidiagonal marked square-sum;                 FALSE
                                      identity-action XOR stress

stationarity + QU=VQ + fixed symmetric payload
+ exact midpoint/orientation covariance
+ every translated pair-character cycle
 -> antidiagonal marked square-sum;                 FALSE
                                      shared-slope stress
```

Neither is a stress inside the class of mixing graph clusters.  In the
first, all source and remote variables are invariant.  In the second, the
shared `A` is an explicit improper invariant face.  Their marked responses
are compact-secret contributions killed by (4.7) when the marked marginal
is genuinely mixing.

Nor is either law asserted to be a WOT limit of pairwise-separated
off-diagonal graph rows of one transformation.  A mixing marginal may admit
nonergodic or pairwise-independent higher joinings, so one cannot replace
this missing tag merely by assuming the full joining is ergodic.  What is
known exactly is narrower: a purely invariant/eigen secret has constant or
zero projection to the mixing marked coordinate.  The secret itself may
remain in the joining relation, and a covariant weakly mixing full-top
secret is not covered by that observation.

---

## 7. The remaining graph-origin lemma

The current attacks have now removed two false versions of midpoint
resonance.

1. A genuine one-orbit packet is governed by `QU=VQ`; after the full gauge
   is carried, its fixed marked coefficient tends to zero by ordinary
   mixing (R-780).
2. A literal invariant/eigen secret in the full joining is orthogonal to a
   centered mark on a mixing marginal by (4.7).

The surviving packet is different.  It has the fixed multi-factor form
(1.7), its two endpoints move antidiagonally, its conditional square lives
in the full fiber-product top sector, and no Schatten bound for its marked
reader (3.8) is registered.  The abstract identity-reader example shows
that the available axioms permit a non-Schatten reader; it does not prove
that this actual graph-cluster reader is non-Schatten.  Neither tensor
Blum--Hanson nor the compact-secret release applies without an additional
release argument.

### `G_antidiagonal-midpoint-graph-release`

Fix one actual previsible R-767/R-774 full-top term after the depth,
finite-projective symmetric pair payload, graph cluster `kappa`, conditional
operator `Q`, mark, atom, phase, equality partition, arm and mirror chart
have been frozen.  On every complement-resonant thin packet write the exact
midpoint coefficient as

```text
a_(d,k)=<V^(-M_d)m,|Q A_(d,k)^xi|^2>.              (7.1)
```

Then at least one of the following holds, in the original target nested
order.

1. **Antidiagonal square-reader bound.**  After a finite
   response-retaining decomposition, the centered squares in (7.1) have a
   Bessel/finite mixing-channel representation of the type (4.3), or the
   marked operators have a uniform Hilbert--Schmidt bound of the type
   (4.1).  Consequently

   ```text
   sum_k|a_(d,k)|^2<=C.                             (7.2)
   ```

2. **Origin release.**  The positive marked mass transfers, with its exact
   midpoint gauge and response weight, to a registered proper-face,
   repeated-address/collision, compact-secret/common-root, or
   reader-last/Bessel endpoint.
3. **Fully typed mirror transfer.**  If the `00/11` path is used, the two
   `P/Q` readers, graph clusters, offsets, inverse shifts, conjugations and
   weights are carried through `G_midpoint-mirror-tail-transfer`; midpoint
   orientation symmetry alone is not used as a substitute.

The missing premise is genuine same-`T` graph-WOT realizability of the
conditional square, not fixed payload syntax, positivity, stationarity,
the order `Q first, k later`, or selected-edge PSD.  The stationary stress
models isolate these soft properties with the distinct defects recorded in
Section 6; no single model is claimed to combine proper dynamical-role
marginals with the nontrivial slope realization.  The tree/cycle audit shows why adding
translation covariance requires a new origin argument rather than a local
matching calculation.

The gate remains open.  Proving it closes this fixed-payload antidiagonal
midpoint sector, but no global theorem is asserted here.

---

## 8. Final ledger

```text
fixed finite-projective pair payload on a complement edge
 -> exact midpoint antidiagonal family A_k;                    PROVED

full gauge + QU=VQ
 -> a_k=<V^(-M_d)m,|QA_k|^2>;                                 PROVED

symmetric pair payload + endpoint reversal
 -> A_(-k-epsilon)=A_k, not -A_k;                             PROVED

mixing of U on the ordinary endpoint tensor
 -> bounded-mass tensor Blum--Hanson decay;                    PROVED

ordinary tensor BH decay
 -> decay after physical diagonal multiplication;             FALSE

Bessel antidiagonal vectors + bounded marked reader
 -> square-sum of quadratic diagonals;                         FALSE

Bessel vectors + uniformly Hilbert--Schmidt marked reader
 -> depth-uniform marked square-sum;                           PROVED

uniformly Bessel finite physical square-reader channels after Q is frozen
 -> depth-uniform marked square-sum;                           PROVED
                                                        conditionally

finite channels with an arbitrary stagewise Bessel constant
 -> asymptotic marked square-sum;                              NO ARROW

invariant/eigen secret in an invariant joining over mixing source
 -> zero pairing with centered source mark;                    PROVED

nested complement matchings over all depths
 -> a tree; selected pair characters jointly independent;     PROVED

translation closure of two gaps
 -> pair-character parallelogram cycles;                       PROVED

identity-action PI/proper fixed-Q XOR coupling
 -> exact positive marked residual at every depth;             PROVED
                                             nonmixing marginals, no graph WOT

shared-slope stationary fixed-payload coupling
 -> translated cycles + same marked residual;                  PROVED
                                             improper common-A face, no graph WOT

fixed payload + stationary Markov covariance + proper role faces
 -> antidiagonal square-sum;                                   FALSE

actual mixing same-T graph-WOT compiler
 -> G_antidiagonal-midpoint-graph-release;                     OPEN.
```

No proof or counterexample to universal multiple mixing is obtained.

## Frozen inputs

```text
r764_address_template_spraying_attack.md
r774_thin_gap_joint_energy_attack.md
r776_fixed_degree_thin_gap_attack.md
r779_midpoint_mirror_tail_transfer_attack.md
r780_midpoint_conditional_star_origin_attack.md
```
