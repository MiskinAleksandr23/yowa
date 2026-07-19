# R-807: the arbitrary-block append has two physical parameters but only one Riesz gap

## 0. Verdict

The exact arbitrary-pair append formula exists.  If a new original block
has total time `T`, its two chosen configurations have times `u=q_a` and
`v=q_b`, and

```text
g=v-u,                         h=T-2u,              (0.1)
```

then, after removing the common output translate `V^u`, the new physical
barycenter is

```text
tilde b_(u,v)
 =1/2[H_d(h)+V^g H_d(h-2g)].                       (0.2)
```

Thus arbitrary block pairs do give a genuine two-parameter physical
recursion.  The second branch has `h-2g=T-2v`, so the formula retains the
two original block configurations without imposing `b=1-a`.  The fixed
`P/Q` reader, weights, payload, tails, and original endpoint total remain
literal.

This does **not** create two independent spectral contraction directions.
Before the physical diagonal, put `R=W tensor W^(-1)`.  The complete
two-leaf macroblock factor is exactly

```text
1/2[W^u tensor W^(T-u)+W^v tensor W^(T-v)]
 =(I tensor W^T)R^u (I+R^g)/2.                    (0.3)
```

The apparent parameter `h` has disappeared: `T` is a fixed terminal
unitary, `u` is a base rotation, and the only Riesz contraction is the old
gap factor `(I+R^g)/2`.  For every late block of the inherited ternary
packet, `3` divides `u`, `v`, and `g`.  A primitive cube-root spectral
sector therefore survives (0.3) isometrically.  Arbitrary pairs do not
remove the R-790/R-804 torsion obstruction.

Independent averaging of `u` and `v` also has an exact nonnegative
diagonal obstruction.  Define the one-configuration physical response

```text
Z_T(q)=V^q H_d(T-2q).                              (0.4)
```

For iid uniform block configurations, with
`mu=E_q Z_T(q)` and `D=E_q||Z_T(q)||^2`,

```text
E_(u,v)||b_(u,v)||^2
 =1/2 D+1/2||mu||^2
 =||mu||^2+1/2 E_q||Z_T(q)-mu||^2.                (0.5)
```

The surviving half-diagonal is a complete physical self-energy, not a
proper face.  Even if the cross term factors perfectly, it remains.  For
sampling without replacement the analogous coefficient is
`(N-2)/(2(N-1))`, and for every fair pair law Jensen still gives

```text
E||b_(u,v)||^2>=||E b_(u,v)||^2=||mu||^2.          (0.6)
```

Here `mu` is exactly the full inherited-block barycenter whose marked
scalar R-804 preserves.  Source centering does not delete it: it is
constant only in the finite block-coordinate probability space and may be
a nonconstant full-top function of the source.

Consequently the proposed two-parameter invariant does not close packet
persistence.  Its limit contains one half of a one-configuration physical
self/relative-square invariant plus the squared norm of the vector mean.
Proper-face productness controls neither term.  R-799 kills the
corresponding **post-interchange source-tensor crossed residual**, but does
not identify it with (0.5) or with the current physical `||mu||^2`.

The honest outcome is an exact no-go for this shortcut, not a theorem
counterexample.  The R-804 positive phase bridge remains valid, while the
current-energy/marked-continuation gate and R-803 centered cofinal fusion
remain open.  No universal multiple-mixing theorem and no graph-origin
counterexample is claimed.

---

## 1. Exact physical two-parameter recursion

Retain the R-794 physical notation.  For one fixed finite polarized
payload let

```text
Y_(s,t)=P_0 J[(W^sF)(W^tG)],                       (1.1)

H_d(r)=1/N_d sum_(x in X_d)Y_(x,C_d-x+r).          (1.2)
```

The complete finite-projective response is a fixed finite sum of (1.1),
including all cross-polarizations.  All identities below are linear before
the final norm and therefore apply to that complete sum.

Append one original coordinate block `B`.  Its total time and the times of
two selected binary configurations are

```text
T=sum_(j in B)s_j,
u=sum_(j in B)a_js_j,
v=sum_(j in B)b_js_j.                              (1.3)
```

The literal two-child physical barycenter is

```text
b_(u,v)
 =1/(2N_d)sum_(x in X_d)
   [Y_(x+u,C_d+T-x-u)+Y_(x+v,C_d+T-x-v)].          (1.4)
```

Common covariance says

```text
Y_(s+q,t+q)=V^qY_(s,t).                            (1.5)
```

For either `q=u` or `q=v`, (1.5) gives

```text
1/N_d sum_x Y_(x+q,C_d+T-x-q)
 =V^q H_d(T-2q)=:Z_T(q).                           (1.6)
```

Therefore

```text
b_(u,v)=1/2[Z_T(u)+Z_T(v)].                        (1.7)
```

Set `g=v-u` and `h=T-2u`.  Then

```text
T-2v=h-2g,                                         (1.8)
```

and factoring `V^u` from (1.7) proves

```text
b_(u,v)
 =V^u/2[H_d(h)+V^gH_d(h-2g)].                     (1.9)
```

Equation (0.2) is (1.9) after the common output unitary is removed.  The
norm is unchanged.  A marked scalar is not unchanged: recentering replaces
the fixed mark by its corresponding `V`-translate.  R-804's phase
persistence is therefore kept in the unrecentered form (1.7), with the
original fixed mark.

The parameters satisfy a rigid relation.  If

```text
h_a=T-2u,                       h_b=T-2v,           (1.10)
```

then

```text
2g=h_a-h_b.                                        (1.11)
```

Thus `(g,h)` are a convenient reparametrization of the two configurations,
not two independent integer variables.  The complement case is precisely
`v=T-u`, equivalently `h_a=g` and `h_b=-g`; only then does (1.9) reduce to
the one-parameter R-793/R-794 append.

---

## 2. Endpoint tensor factorization: the second contraction is illusory

Before applying multiplication on the endpoint diagonal and the
conditional reader, one elementary leaf is represented by

```text
(W^(x+q)F) tensor (W^(C_d+T-x-q)G).                (2.1)
```

Put

```text
R=W tensor W^(-1),
A_(X_d)(R)=1/N_d sum_(x in X_d)R^x.                (2.2)
```

Direct exponent comparison gives

```text
W^(x+q) tensor W^(C_d+T-x-q)
 =(I tensor W^(C_d+T))R^(x+q).                    (2.3)
```

Average first over `x` and then over the two block configurations.  The
complete macroblock tensor operator is

```text
(I tensor W^(C_d+T)) A_(X_d)(R)
 R^u(I+R^(v-u))/2.                                 (2.4)
```

All factors commute except for the later physical reader, whose order has
not been changed.  Formula (2.4) proves three exact facts.

1. `T` is a fixed terminal unitary for the block.
2. `u` is one base orbit rotation.
3. The only two-point Riesz factor is `(I+R^g)/2`.

There is no factor indexed independently by `h`.  Moving from `(u,v)` to
`(g,h)` after the physical covariance makes the recursion look
two-parameter, but it does not manufacture a second spectral direction
before the diagonal.

This factorization is fully compatible with R-804.  Arbitrary pairs retain
the original endpoint total `C_d+T`; they do not form an internal
complement packet unless `v=T-u`.  Formula (2.4) requires no such internal
closure.

---

## 3. Exact inherited ternary torsion

Let the new block use original ternary coordinates contained in
`{ell,ell+1,...}`.  Then

```text
3^ell divides T,u,v,g.                             (3.1)
```

For every late block `ell>=1`, all four numbers are divisible by three.
Suppose the endpoint tensor unitary `R` has a vector `xi` in a primitive
cube-root spectral sector,

```text
Rxi=zeta xi,                 zeta^3=1, zeta!=1.    (3.2)
```

Then

```text
R^u(I+R^g)/2 xi=xi.                                (3.3)
```

The fixed terminal unitary in (2.4) preserves norm.  Thus the new
arbitrary-pair macroblock supplies no contraction at all on this sector.
If one block contains coordinate zero, it can contribute the single
nontrivial factor already found in R-804; disjoint later blocks cannot
repeat it.

The obstruction does not depend on `b=1-a`.  Allowing equal digits inside
the two configurations makes the distribution of `g` less sparse within
the scaled block interval, but every value is still divisible by
`3^ell`.  Averaging `h` does not help because (1.11) and (2.4) show that it
is tied to the same two configurations.

This is an endpoint spectral implication firewall.  A nontrivial endpoint
eigenvector can lie in the kernel of the conditional reader, and (3.3)
alone is not a physical or graph-origin counterexample.  Its role is to
disprove a universal contraction inference from the new algebra.

---

## 4. Independent-pair energy and its invariant sector

Let `S_B` be the finite set of all block-configuration times and let `pi`
be its uniform law.  Write

```text
mu=E_(q~pi) Z_T(q),
D=E_(q~pi)||Z_T(q)||_2^2.                          (4.1)
```

If `u,v` are independent with law `pi`, expansion of (1.7) gives

```text
E_(u,v)||b_(u,v)||_2^2
 =1/4 E[||Z_T(u)||^2+||Z_T(v)||^2
        +2 Re<Z_T(u),Z_T(v)>]
 =1/2D+1/2||mu||_2^2.                              (4.2)
```

The Hilbert variance identity

```text
D=||mu||_2^2+E_q||Z_T(q)-mu||_2^2                 (4.3)
```

turns (4.2) into (0.5).  The result is at least `||mu||^2`, not at most a
decaying error.

Conditioning on distinct endpoints changes coefficients but not the
conclusion.  If `|S_B|=N>=2` and `(u,v)` is uniform on ordered distinct
pairs, then

```text
E_(u!=v)||b_(u,v)||_2^2
 =(N-2)/(2(N-1)) D
   +N/(2(N-1))||mu||_2^2                          (4.4)

 =||mu||_2^2
   +(N-2)/(2(N-1))(D-||mu||_2^2).                 (4.5)
```

For `N=2` the pair is the whole block alphabet and equality with
`||mu||^2` holds.  As `N` grows, the unresolved self-energy coefficient
tends to `1/2`.

More generally, let any law on ordered pairs have fair selected-endpoint
marginal `pi`, namely

```text
1/2 Law(u)+1/2 Law(v)=pi.                          (4.6)
```

Then R-804 gives

```text
E b_(u,v)=mu,                                      (4.7)
```

and Jensen gives (0.6), irrespective of dependence between `u` and `v`.
Antithetic coupling can reduce the variance term, but cannot lower the
energy below the squared norm of the inherited full-block barycenter.

### Cesaro invariant form

Suppose, schematically, that the one-configuration family is spatialized
as one bounded orbit

```text
Z_T(q)=K mathcal R^q Psi.                          (4.8)
```

This is the form used at fixed finite depth in R-794 after the required
relative-square construction.  If ordinary Cesaro limits exist, put

```text
D^inv=lim_M 1/M sum_(q=1)^M||Z_T(q)||^2,
mu^inv=lim_M 1/M sum_(q=1)^M Z_T(q).               (4.9)
```

Independent two-parameter Cesaro averaging has limit

```text
1/2 D^inv+1/2||mu^inv||^2.                         (4.10)
```

The first summand is half of the one-configuration physical
self/relative-square invariant.  It comes from the selector collision
`u=u'` in the norm square and still contains every original role.  It is
the same kind of diagonal obstruction spatialized in R-794, but is not
being identified here with R-794's exact complement-pair `E_d^inv`.  The
second summand is the norm of the block-vector mean.  Neither is a newly
exposed proper face.

Even source mixing of `mathcal R` does not force `D^inv=0` for a general
bounded reader `K`: take `K=I`, when every orbit vector has constant norm.
Compactness of `K` or a graph-specific complete-energy estimate would be a
new hypothesis.  R-805 gives the corresponding moving-window firewall in
one mixing Koopman system.

The actual inherited law is even less amenable to (4.9): `T` moves with
the block, and `q` ranges over its finite Cantor configuration set rather
than an initial interval.  A fixed-`T` ordinary Cesaro limit cannot be
inserted into that triangular family without a new cofinal uniformity
statement.  The finite identities (4.2)--(4.7) require no such limit and
already expose the surviving diagonal.

---

## 5. Multi-block noise decomposition

The same diagonal survives in a transparent form across many arbitrary
blocks.  Let block `i` have a finite uniform alphabet `Omega_i`.  Choose
two iid words `(A_i,B_i)` in every block, independently across blocks, and
let `F` be any Hilbert-valued full leaf map on

```text
Omega=product_(i=1)^m Omega_i.                     (5.1)
```

Write its orthogonal Hoeffding decomposition over block coordinates as

```text
F=sum_(S subset {1,...,m})F_S,                     (5.2)
```

where `F_S` is centered in every coordinate in `S` and independent of the
remaining coordinates.  Let `B_Z` be the uniform `2^m`-vertex subcube
barycenter.  In one active block, the average of two iid samples multiplies
the centered Gram form by `1/2`.  Independence and orthogonality therefore
give the exact identity

```text
E_Z||B_Z||^2
 =sum_(S subset {1,...,m})2^(-|S|)||F_S||^2.       (5.3)
```

The empty component is

```text
F_empty=E_Omega F=B_full,                          (5.4)
```

and appears in (5.3) with coefficient one.  Hence (5.3) again contains the
R-804 Jensen lower bound exactly.  Components depending on many block
coordinates are damped, but the full packet barycenter is not.

This ledger also identifies the partial-collision problem in a two-copy
energy expansion.  Each set `S` records the block coordinates on which the
two sampled vertices have separated; the remaining coordinates retain
the same sampled endpoint.  Proper-face productness in the original
**role** variables does not imply that these block-time Hoeffding
components vanish.  A full-top source function can be constant in every
finite block coordinate and live entirely in `F_empty`.

Source centering `P_0` only removes the constant function of the source
variable.  It does not remove a block-coordinate constant such as
`B_full(z)` with zero source mean and positive `L2(mu)` norm.  Confusing
these two meanings of `constant` would assume the desired conclusion.

---

## 6. Relation to R-799 and the chronology boundary

After a licensed centered same-row interchange, R-799 applies `J tensor J`
and rewrites the complete crossed residual with

```text
R_src=V tensor V^(-1).                             (6.1)
```

On the centered source tensor, `R_src` is mixing.  Its diffuse-set estimate
makes

```text
A_X(R_src)xi ->0                                   (6.2)
```

uniformly for every large distinct packet `X`.  This genuinely removes
the cube-root sector from the **post-interchange crossed residual**.

Equations (0.5), (4.10), and (5.3) are current physical energies before
that release.  R-799 proves neither

```text
D^inv=o(1)                                         (6.3)
```

for the one-configuration self sector nor

```text
||B_full||_2^2=R^fac+o(1).                         (6.4)
```

Its exact conclusion is about the next-spacer Cesaro invariant after the
centered graph-limit/Cesaro interchange.  The two-parameter rewrite does
not reverse that order.

If (6.4), or a uniform upper bound on the full current energy, were proved,
then R-804 phase persistence and Cauchy--Schwarz would give the final
contradiction.  But deriving it from (6.2) is precisely
`G_block-subcube-current-energy-release`, not a consequence of the new
append formula.

There is an equivalent event-level statement.  If

```text
Re<m_0,B_Z>>=delta/2,                              (6.5)
```

then

```text
||B_Z||_2>=delta/(2||m_0||_2).                     (6.6)
```

Thus a phase-good event and a norm-good event below this threshold are
disjoint.  Proving that each has positive total probability would close the
theorem, but (0.5)--(0.6) show that independent two-parameter averaging
does not supply the norm-good probability.

---

## 7. Final ledger

```text
arbitrary block pair (u,v), original total T
 -> exact physical formula (1.9);                              PROVED

(g,h)=(v-u,T-2u)
 -> h-2g=T-2v and 2g=h_a-h_b;                                PROVED

arbitrary pair
 -> standard one-parameter complement recursion;              FALSE
                                      only when v=T-u

endpoint tensor macroblock
 -> terminal unitary times R^u(I+R^g)/2;                       PROVED

apparent h parameter
 -> second independent Riesz contraction;                      FALSE

late inherited ternary block
 -> 3 divides u,v,g and cube-root sector survives;             PROVED

iid arbitrary endpoints
 -> energy identity 1/2 D+1/2||mu||^2;                        PROVED

ordered distinct endpoints
 -> energy identities (4.4)--(4.5);                            PROVED

every fair selected-endpoint pair law
 -> expected energy at least ||full block barycenter||^2;      PROVED

two-parameter Cesaro invariant
 -> half one-configuration self-invariant plus vector-mean norm; PROVED

surviving self sector
 -> proper original-role face / source constant;                FALSE

iid multi-block subcube
 -> exact Hoeffding energy formula (5.3);                       PROVED

source centering
 -> removes block-coordinate barycenter component;              FALSE

R-799 source-tensor mixing after centered interchange
 -> crossed residual decays on every distinct subcube;          PROVED R-799

R-799 decay
 -> current arbitrary-subcube physical energy decays;           OPEN

G_centered-four-row-cofinal-Fejer-fusion;                        OPEN R-803
G_block-subcube-current-energy-release;                          OPEN R-804
G_complement-block-good-continuation;                            OPEN R-804

two-parameter arbitrary-pair append
 -> closes marked packet persistence;                            NO

global theorem;                                                  OPEN.
```

## Frozen inputs

```text
r790_adaptive_superincreasing_riesz_diagonal_attack.md
r793_packet_replacement_bridge_audit.md
r794_direct_adaptive_physical_diagonal_attack.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
r804_positive_block_subcube_packet_bridge_attack.md
r805_complete_energy_convexification_minimax_attack.md
```
