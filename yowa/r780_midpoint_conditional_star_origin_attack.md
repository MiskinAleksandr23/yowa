# R-780: the midpoint conditional star and the Koopman-origin covariance firewall

## 0. Verdict

R-778's inverse-start midpoint stress can be realized by one finite/static
proper-product Markov kernel, but it cannot be the conditional operator of
one invariant off-diagonal graph cluster with the displayed parity packet as
one Koopman orbit.  The obstruction is exact and precedes every mixing-rate,
compactness and cofinal-chronology question.

Let `U` be the diagonal Koopman operator on the remote roles and `V` the
Koopman operator on the anchor/source.  If `lambda` is an invariant coupling,
its conditional operator

```text
Q:L2(remote)->L2(source)
```

necessarily satisfies

```text
QU=VQ.                                                (0.1)
```

Every ordinary off-diagonal graph joining is diagonally invariant, and so is
every weak graph-cluster limit.  Thus (0.1) is mandatory for the actual
R-425 input and for every R-519 conditional arm obtained from it.

Augment the R-778 static star by placing each remote sign sequence on a
Bernoulli copy and declaring its sequence index to be Koopman time.  The
remote full-top parities can then be chosen so that

```text
P_s=U^(-s)P_0.                                       (0.2)
```

The desired physical source output is

```text
QP_s=rho z_s,
z_s=(V^sF)H,                                        (0.3)
```

where `F` is a fair Bernoulli sign on a lane independent of `H`,
`||H||_2=1`, and `|H|^2=1+cm`.  Equations (0.1)--(0.2), however, imply

```text
V^sQP_s=QP_0                                        (0.4)
```

for every `s`.  The proposed right sides do the opposite:

```text
a_s:=V^s z_s=(V^(2s)F)(V^sH)                       (0.5)
```

form an orthonormal family for distinct `s`.  Hence (0.3) is impossible
already for two indices when `rho!=0`.

The orbit declaration (0.2) is an additional R-780 stress choice.  R-778
itself treats the `P_s` as separate abstract coordinate tracks and does not
claim that they are translates of one actual endpoint observable.  Thus the
no-go below audits precisely the proposed orbit-input promotion; it does not
silently add orbit provenance to the original static star or to the R-767
compiler.

There is a sharp robust form.  For a packet `S` of size `M`, every
intertwining contraction `Q` satisfies

```text
sum_(s in S)||QP_s-rho z_s||_2^2
 >=|rho|^2(M-1).                                    (0.6)
```

Consequently the root-mean-square error is at least
`|rho|sqrt(1-1/M)`.  A growing complement packet cannot even be
approximately realized in this exact one-orbit chart.

The orbit-augmented finite/static Markov stress remains useful and is fully
typed as a coupling below.  It
has product law on every proper role marginal, a full-top parity in every
remote occurrence, one positive unital conditional expectation, orthonormal
inputs, Bessel outputs and the exact midpoint marked square

```text
<V^(-s)m,|V^(-s)QP_s|^2>=rho^2c.                   (0.7)
```

Its precise missing property is now known: the full coupling is not
diagonally invariant.  A two-cylinder test and one diagonal translate differ
by exactly `rho`.  Therefore the static law is not merely waiting for a
clever cofinal diagonalization; no invariant graph row can approximate both
tests to error below `rho/2`.

There is a natural equivariant repair of the coupling.  Replace the
private-phase outputs by the genuine orbit

```text
QP_s=rho V^(-s)(F_0H)                               (0.7a)
```

makes the same parity kernel diagonally invariant and preserves every proper
role marginal.  Its physicalized output is the one fixed vector `rho F_0H`,
but it does **not** retain (0.7).  The correct coefficient is

```text
rho^2<V^s m,|F_0H|^2>,                              (0.7b)
```

which tends to zero by ordinary mixing.  Thus covariance removes the
orthogonal private-phase escape and the fixed one-orbit marked trace, not
merely its vector presentation.

This gives an origin no-go and mixing release for the exact fixed one-orbit
R-778 operator lift.  It does **not** finish the full R-778 gate.  An actual
R-767 term has a gap-dependent multi-factor input which has not been proved
to be one orbit as in (0.2); a marked quadratic table does not determine its
vector lift.  A depth-dependent orbit base `P_(0,d)` or response `QP_(0,d)`
is not covered by pointwise mixing, but R-776's uniform Bessel mark bound
still kills its **common signed** critical sum when the exact one-orbit
typing and a uniform `L4` response bound hold.  Arbitrary edge-dependent
phases or the actual two-endpoint family remain outside that subcase.

Nor does (0.1) prove the stronger `00/11` mirror-tail transfer.  The two
retelescopes use different `P/Q` readers, conditional operators, normalized
tails, inverse shifts and occurrence offsets.  Even the adjacent algebra
leaves the exact residual

```text
n_0n_1-t_0t_1=D(n_0-t_1)                            (0.8)
```

when `n_0-t_0=-D` and `n_1-t_1=D`.  Midpoint symmetry aligns the insertion
`D`; it does not prove `n_0=t_1` or identify the two weighted tails.

Thus R-780 closes the exact static-to-invariant promotion for the proposed
one-orbit conditional star with a **no**, but leaves the genuine
multi-factor origin/release and fully typed mirror-tail gates open.  No
universal multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. Why every actual graph conditional operator intertwines

Let `(X,mu,T)` be a p.m.p. system and let the remote space be `X^k` with
diagonal action `T^(times k)`.  Use the Koopman convention

```text
Vf=f o T,
Uh=h o T^(times k).                                  (1.1)
```

For an integer row `p=(p_0,...,p_k)`, the graph law

```text
Delta_p=(x |->(T^(p_0)x,...,T^(p_k)x))_*mu          (1.2)
```

is invariant under the diagonal action: applying `T` to every coordinate
is the same as replacing the source point `x` by `Tx`.  This is exact for
every finite row; pairwise separation is irrelevant to this invariance.

Every weak limit `lambda` of such rows is therefore diagonally invariant.
Disintegrate at the anchor,

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
(Qh)(x)=int h(y)kappa_x(dy).                         (1.3)
```

Invariance gives, on one simultaneous conull set,

```text
kappa_(Tx)=(T^(times k))_*kappa_x.                  (1.4)
```

Consequently

```text
Q(Uh)(x)
 =int h(T^(times k)y)kappa_x(dy)
 =int h(y)kappa_(Tx)(dy)
 =(VQh)(x).                                         (1.5)
```

This proves (0.1).  The same identity holds after bounded approximation on
all of `L2`.

R-425's two-replica construction starts from exactly such a `Q`.  Its
ordered diagonal selection is needed to realize the conditional square by
one ordinary graph row; it does not weaken (1.5).  R-519's protected arm
operators are built from that conditional structure.  Therefore a proposed
finite kernel which fails (1.5) is not an actual R-425/R-519 origin model,
even if all of its proper marginal and positivity calculations are correct.

---

## 2. The exact midpoint/private-phase packet

Work on a two-sided Bernoulli source with three independent fair-sign lanes

```text
(F_n),(xi_n),(m_n),              n in Z.             (2.1)
```

For `0<c<1`, put

```text
alpha=(sqrt(1+c)+sqrt(1-c))/2,
beta =(sqrt(1+c)-sqrt(1-c))/2,
H=xi_0(alpha+beta m_0).                              (2.2)
```

Then

```text
alpha^2+beta^2=1,
2alpha beta=c,
EH=0,
|H|^2=1+cm_0,
||H||_2=1.                                          (2.3)
```

For the ternary complement matching,

```text
t=C_d-s,
g=C_d-2s,
-s=(g-C_d)/2.                                       (2.4)
```

The fixed two-factor inverse-start reader is

```text
r_s=F_0 V^(-s)H.                                    (2.5)
```

It has

```text
|r_s|^2=1+cV^(-s)m_0,
<V^(-s)m_0,|r_s|^2>=c.                              (2.6)
```

After translating to the physical edge start,

```text
z_s:=V^s r_s=(V^sF_0)H.                            (2.7)
```

Distinct `z_s` are orthonormal because the distinct `F` coordinates occur
once and are independent of `H`.  This is the R-778 private root phase which
evades the phase-free common-output Bessel firewall.

For the Koopman-origin audit, physicalize once more as required by (0.4):

```text
a_s=V^s z_s=(V^(2s)F_0)(V^sH).                     (2.8)
```

For `s!=t`, the independent `F` lane gives

```text
<a_s,a_t>
 =E[(V^(2s)F_0)(V^(2t)F_0)(V^sH)(V^tH)]
 =0,                                                (2.9)
```

while `||a_s||_2=1`.  Thus `(a_s)` is orthonormal on every complement
packet.  No additive-energy estimate or asymptotic mixing input is used.

### 2.1 Fixed gauge and operator convention

Throughout the operator audit, `P_s` denotes the **physical edge input** in
the remote/protected arm Hilbert space, and `QP_s` is its physical source
response at start `s`.  It is not the already root-normalized gap input.
Define

```text
h_s^gap=V^(-s)QP_s.                                  (2.10)
```

The R-773/R-774 marked coefficient has the two exactly equal gauges

```text
Gamma_s
 =<m,|QP_s|^2>
 =<V^(-s)m,|h_s^gap|^2>.                            (2.11)
```

The equality is one common source translation of both factors.  Every
`V^(+/-s)` below is checked against (2.10)--(2.11).  In particular, after
assuming `P_s=U^(-s)P_0`, covariance acts on the physical input first; one
must not drop the additional `V^(-s)` in (2.10).

---

## 3. Quantitative one-orbit covariance no-go

### Proposition 3.1

Let `Q:H_remote->H_source` be a contraction satisfying `QU=VQ`.  Let
`P_0` be a unit vector and

```text
P_s=U^(-s)P_0,                  s in S,              (3.1)
```

where `S` is a finite set of `M` distinct integers.  Let `(a_s)_(s in S)`
be orthonormal and put `z_s=V^(-s)a_s`.  Then, for every scalar `rho`,

```text
sum_s||QP_s-rho z_s||_2^2>=|rho|^2(M-1).           (3.2)
```

#### Proof

Put `q=QP_0`.  Intertwining and unitarity give

```text
V^sQP_s=q,
||QP_s-rho z_s||_2=||q-rho a_s||_2.                (3.3)
```

Let

```text
abar=M^(-1)sum_s a_s.                               (3.4)
```

Since the `a_s` are orthonormal,

```text
||abar||_2^2=1/M,
sum_s||a_s-abar||_2^2=M-1.                         (3.5)
```

The centered cross term sums to zero, so

```text
sum_s||q-rho a_s||_2^2
 =M||q-rho abar||_2^2
   +|rho|^2 sum_s||a_s-abar||_2^2
 >=|rho|^2(M-1).                                    (3.6)
```

This is (3.2).  QED.

For the R-778 target, take `a_s` from (2.8).  If (0.3) held exactly, the
left side of (3.2) would be zero, whereas the right side is positive for
`M>=2`.  More generally,

```text
max_s||QP_s-rho z_s||_2
 >=|rho|sqrt(1-1/M).                                (3.7)
```

The estimate is sharp as a Hilbert statement: the best unrestricted common
vector is `q=rho abar`.  Its norm is `|rho|/sqrt(M)`, so the contraction
constraint does not improve the minimum when `|rho|<=1`.

The important quantifier is that the same `Q`, the same Koopman actions and
the one orbit (3.1) serve the packet.  Proposition 3.1 says nothing about an
arbitrary family of unrelated inputs `P_(d,s)` or edge-dependent operators.

---

## 4. The maximally typed finite/static Markov stress

The failure above is genuinely an origin failure, not a positivity or
proper-face failure.  Here is the exact finite law.

Fix a finite set `S` and let the remote side contain `ell>=2` occurrence
roles, each a copy of the same Bernoulli system as the source.  In role `j`
use one designated fair-sign lane `Y^j_n` and put

```text
P_s(y)=product_(j=1)^ell Y^j_(-s),
P_s=U^(-s)P_0.                                       (4.1)
```

The `(P_s)_(s in S)` are orthonormal under the product remote marginal.
Let

```text
z_s=(V^sF_0)H,
0<rho<=1/||H||_infinity.                            (4.2)
```

Conditionally on the source point `x`, define the remote density

```text
d kappa_x/d(mu^ell)(y)
 =product_(s in S)[1+rho z_s(x)P_s(y)].             (4.3)
```

Every factor is nonnegative.  Orthogonality of the distinct remote parity
coordinates makes (4.3) integrate to one, and direct Fourier expansion gives

```text
QP_s=rho z_s.                                       (4.4)
```

This is a positive unital Markov conditional operator.

Every proper role marginal is product:

1. If one remote occurrence role is deleted, every nonconstant term in the
   expansion of (4.3) contains a distinct fair sign from that missing role
   and integrates to zero.
2. If the source is deleted while all remote roles are retained, then for
   every nonempty `I subset S`,

   ```text
   E product_(s in I)z_s
    =E[H^|I| product_(s in I)V^sF_0]=0,             (4.5)
   ```

   because each distinct centered `F` coordinate occurs once.

Every other proper role marginal is covered by one of these two cases.  The
full law is nonproduct, since

```text
E_lambda[z_sP_s]=rho||z_s||_2^2=rho.                (4.6)
```

Taking `ell=2r` and assigning the roles to the canonical transverse cycle
gives exactly R-778's all-occurrence full-top parity.  Conditional replicas
over the source give the anchored marked square

```text
<V^(-s)m_0,|V^(-s)QP_s|^2>
 =rho^2<V^(-s)m_0,1+cV^(-s)m_0>
 =rho^2c.                                           (4.7)
```

Thus fixed functions, proper faces, full-top occurrence syntax, a Markov
operator, orthonormal inputs, Bessel outputs and the macroscopic complement
square coexist exactly.

### 4.1 The exact diagonal-invariance defect

Choose two distinct indices `s,t in S` and put `n=t-s`.  Let

```text
Phi_t(x,y)=z_t(x)P_t(y).                            (4.8)
```

Equation (4.6) gives

```text
int Phi_t dlambda=rho.                              (4.9)
```

Under the `n`th diagonal Koopman translate,

```text
(V^n tensor U^n)Phi_t=(V^n z_t)P_s.                (4.10)
```

Using (4.4),

```text
int (V^n tensor U^n)Phi_t dlambda
 =rho<V^n z_t,z_s>=0.                               (4.11)
```

Indeed, `V^n z_t` contains the source phase coordinate
`V^(2t-s)F_0`, whereas `z_s` contains `V^sF_0`; they are distinct when
`s!=t`.

Therefore the static coupling is not diagonally invariant.  If `eta` is
any invariant coupling and both cylinder integrals of `lambda` are
approximated by those of `eta` within `epsilon`, then

```text
rho
 =|int Phi_t dlambda
     -int (V^n tensor U^n)Phi_t dlambda|
 <=2epsilon.                                        (4.12)
```

No invariant law approximates this two-test table with
`epsilon<rho/2`.  Since each finite graph joining is invariant, no cofinal
choice of pairwise-separated one-`T` rows can supply the missing tag for
this exact kernel.

This strengthens the statement that the Bernoulli shift mixes of all
orders.  The obstruction uses only graph invariance and therefore applies
before any mixing theorem is invoked.

### 4.2 An equivariant proper-product repair loses the midpoint square

The preceding defect can be repaired at the static joining level, but only
by giving up the private phase (2.7).  Put

```text
q=F_0H,
b_s=rho V^(-s)q,                  s in Z.            (4.13)
```

The variables `(V^(-s)q)_(s in Z)` are independent centered bounded
functions, and

```text
|b_s|^2=rho^2[1+cV^(-s)m_0].                       (4.14)
```

Use the same remote parity orbit `P_s=U^(-s)P_0` and define the global
conditional kernel by its consistent finite-dimensional densities

```text
product_(s in I)[1+b_s(x)P_s(y)],                  (4.15)
```

for finite `I subset Z`.  Positivity holds when
`rho||q||_infinity<=1`.  The proof in Section 4 gives every proper role
marginal product and

```text
QP_s=b_s.                                           (4.16)
```

Now

```text
Vb_s=b_(s-1),
UP_s=P_(s-1).                                       (4.17)
```

Hence the full law (4.15) is diagonally invariant and `QU=VQ`.  It retains
the raw orbit-square identity

```text
<V^(-s)m_0,|QP_s|^2>=rho^2c,                       (4.18)
```

but (4.18) is **not** the R-778 coefficient (2.11): the gap output contains
one more inverse-start translation.  The correct coefficient is

```text
Gamma_s
 =<V^(-s)m_0,|V^(-s)QP_s|^2>
 =rho^2<V^(-s)m_0,V^(-2s)|q|^2>
 =rho^2<V^s m_0,|q|^2>.                             (4.19)
```

Its physicalized response is nevertheless

```text
V^sQP_s=rho q                                      (4.20)
```

for every `s`.  Since `m_0` is centered and `|q|^2` is one fixed bounded
function, ordinary twofold mixing gives

```text
Gamma_s->0                    as |s|->infinity.     (4.21)
```

For the Bernoulli choice `q=F_0H`, (4.19) is actually zero for every
nonzero `s`.  More generally, the complement sets have `|S_d|=2^(d-1)` and
only a bounded number of starts below any fixed threshold.  Hence

```text
|S_d|^(-1)sum_(s in S_d)|Gamma_s| ->0,              (4.22)
```

and, with `N_d=2^d`,

```text
binom(N_d,2)^(-1/2)sum_(s in S_d)Gamma_s ->0,       (4.23)
```

because `|S_d|/sqrt(binomial(N_d,2))->1/sqrt(2)`.

Thus no adaptive invariant track is necessary to make the coupling
equivariant; the whole fixed feature travels as one orbit.  But covariance
then aligns the physical response while the inverse-start mark moves in the
opposite gauge, and mixing removes the macroscopic midpoint trace.
Conversely, keeping the same unshifted `H` while independently advancing
the phase as in (2.7) breaks covariance.  Making that `H` a nonconstant
globally invariant random seed would violate ergodicity, and hence mixing.

The law (4.15) is a stationary proper-product joining of copies of a
Bernoulli system, not an off-diagonal graph cluster.  Since the Bernoulli
shift mixes of all orders, every pairwise-separated graph-cluster limit is
product.  The exact last tag absent from (4.15) is therefore genuine cofinal
graph origin, not stationarity, privacy, positivity or Markov covariance.
Even before that tag is considered, however, (4.21)--(4.23) show that this
equivariant repair is not a stress against the midpoint marked trace.

---

## 5. What the covariance firewall releases, and what it does not

### 5.1 Exact one-orbit decay

For an actual conditional operator and a true orbit packet (3.1), define
the physicalized response

```text
w_s=V^sQP_s.                                        (5.1)
```

Equation (1.5) gives the exact identity

```text
w_s=QP_0                                             (5.2)
```

on the whole packet.  Thus an actual one-orbit input cannot create R-778's
orthogonal private phases.  Its response has one common root vector after
physical normalization.  In this precise algebraic sense graph origin
forces the one-orbit branch into the common-root side of
`G_midpoint-origin-release`.

For the bounded parity input, put `q=QP_0`.  The exact coefficient (2.11)
is

```text
Gamma_s=<m,|V^(-s)q|^2>=<V^s m,|q|^2>.             (5.2a)
```

If `q` is fixed across the packet, twofold mixing and the averaging argument
in (4.21)--(4.23) make the normalized complement contribution vanish.  This
closes the fixed one-orbit branch analytically; it is not necessary to call
the common Hilbert vector a literal collision.

There is also a uniform depth-moving version for the **common signed marked
sum**.  Allow `Q_d`, `P_(0,d)`, `q_d=Q_dP_(0,d)` and the inherited mark `m_d`
to move with depth, but retain

```text
P_(d,s)=U_d^(-s)P_(0,d),
Gamma_(d,s)=<V_d^s m_d,|q_d|^2>.                   (5.2b)
```

Here `S_d` must be the complement-start subset of the recursively selected
R-776 word-time family.  R-776 then supplies a depth-independent Bessel
constant `B` for `(V_d^s m_d)_(s in S_d)`; reversing every exponent
conjugates the Gram matrix and preserves the same bound.  This does not
assert a Bessel bound for a predetermined literal base-3 schedule in an
arbitrary slowly mixing system.  If `J_d=|S_d|`, then

```text
||J_d^(-1)sum_(s in S_d)V_d^s m_d||_2
 <=sqrt(B/J_d).                                     (5.2c)
```

Therefore

```text
|J_d^(-1)sum_s Gamma_(d,s)|
 <=sqrt(B/J_d)||q_d||_4^2.                          (5.2d)
```

For a Markov image of a uniformly bounded parity, `||q_d||_4` is uniformly
bounded.  Multiplication by
`J_d/sqrt(binomial(N_d,2))->1/sqrt(2)` proves decay of the critically
normalized common marked sum even when `q_d` moves.  This is not an
`ell_1` bound after arbitrary edge-dependent phase alignment; inserting
such phases generally destroys the one-orbit form (5.2b) and belongs to the
residual class below.

The common-vector identity still has occurrence-typing value, but it must
not be overread: equality of Hilbert vectors is not equality of physical
addresses.  If the orbit base or its response moves with depth, pointwise
mixing alone is not uniform over that moving family; (5.2b)--(5.2d), rather
than pointwise mixing, provide the available common-sum repair under the
registered uniform norm bound.

### 5.2 Why the full midpoint gate remains open

There are three escapes from Proposition 3.1 which the current inputs do
not exclude.

1. The actual gap reader may be a fixed multi-factor template such as

   ```text
   F_0 U^gF_1
   ```

   rather than one orbit `U^(-s)P_0`.  Covariance shifts the complete
   product but does not convert its internal gap dependence into (3.1).
   More concretely, after identifying R-764's one-`T` Koopman action with
   the protected remote-arm action `U`, its edge normal form gives, on a
   complement edge,

   ```text
   K_e xi=U^s[f U^(C_d-2s)g]
         =(U^s f)(U^(C_d-s)g).                     (5.3)
   ```

   The two endpoints move in opposite directions.  R-764 does not identify
   the family in (5.3) with one orbit `U^(-s)P_0`; in general it need not be
   one (although degenerate choices of `f` or `g` can collapse it).  Applying
   Proposition 3.1 before proving that extra orbit typing would therefore be
   an error.  The same warning applies to a full multi-occurrence
   inverse-shifted tail.
2. A marked quadratic identity specifies

   ```text
   <mark,|QP_(d,s)|^2>
   ```

   and does not determine the vectors `QP_(d,s)`.  A different vector lift
   can have the same squares without satisfying (0.3).
3. The R-425 anchor-deleted square records `Q^*Q`-type information.  The
   noninvariant private phase may disappear from an unmarked Gram matrix.
   Retaining the mark or a root tail in a remote-only graph row is exactly
   the unproved compiler/release step.

Accordingly R-780 rules out the exact R-778 static promotion, not every
possible midpoint-resonant R-767 term.

---

## 6. The stronger `00/11` mirror-tail audit

The covariance identity is within one conditional chart.  The mirror
retelescope does not stay in that chart.

For the adjacent algebra, suppose

```text
n_0-t_0=-D,
n_1-t_1= D.                                         (6.1)
```

Then exactly

```text
n_0n_1-t_0t_1
 =n_0(n_1-t_1)+(n_0-t_0)t_1
 =D(n_0-t_1).                                       (6.2)
```

The two insertions have opposite signs, but the pair leaves a weighted
residual unless `n_0=t_1`.  In a separated pair with intermediate factors,
the same calculation carries different `N`- and `T`-tails on the two sides;
there is no unweighted scalar cancellation.

After the full-top/Hoeffding lift, the two terms live schematically in

```text
+omega_11 <u_11,P_0 M_D V_(kappa_Q)P_top h_11^P>
-omega_00 <u_00,P_0 M_D V_(kappa_P)P_top h_00^Q>.  (6.3)
```

The weights in (6.3) include the conjugations, occurrence offsets, inverse
shifts, finite response coefficients, atom weights and polarization
multiplicities.  The active transpose changes all of the following:

```text
P-reader <-> Q-reader,
kappa_P <-> kappa_Q,
h^Q <-> h^P,
inverse-start shift,
Delta_00=L_i-R_i <-> Delta_11=R_k-L_k.              (6.4)
```

Each `V_(kappa_sharp)` separately intertwines with its own diagonal action,
but (1.5) gives no conjugacy or equality between the two operators and no
identity between their weighted tails.  The complement relation `s+t=C_d`
aligns the midpoint insertion `D`; it supplies neither `n_0=t_1` in (6.2)
nor the fully typed equality required in (6.3).

Therefore the one-Q no-go cannot be promoted to a `P/Q` mirror
cancellation.  The remaining sufficient statement is still the fully typed
mirror-tail transfer from R-775/R-778: preserve or pair the reader,
conditional operator, inverse-shifted full-arm tail, occurrence offsets,
conjugations and response weights in the same nested order.  That statement
is not proved here.

---

## 7. Relation to the cofinal one-`T` chronology

R-730 permits every finite relative-orbit test catalogue to be frozen before
the next graph-row index is selected.  For the present obstruction one may
place both `Phi_t` and its single diagonal translate (4.10) in that finite
catalogue.  Their equality under a graph row is exact, so no uniform mixing
rate and no moving-test compactness are needed.

There is no hidden moving-depth loophole in the ternary complement starts.
With the newest digit fixed to zero,

```text
S_d={sum_(j=0)^(d-2) epsilon_j3^j:epsilon_j in {0,1}},
S_d subset S_(d+1).                                  (7.0)
```

In particular `0,1 in S_d` for every `d>=2`.  The noninvariance witness may
therefore use the same two start labels and the same unit diagonal translate
at every larger depth.  The endpoint paired with a persistent start changes
with `C_d`, so this observation does not turn the actual complement edge
inputs into a persistent one-orbit family.

There is also no separate cross-depth Bessel contradiction.  In the private
static model the `P_s` and the outputs `z_s` are both orthogonal, so the
countable map has norm `rho`.  In the equivariant repair the raw outputs
`V^(-s)q` may likewise be Bessel, while their physicalizations all equal
`q`.  The obstruction to the private lift is covariance, not a failure of
the cross-depth Bessel bound; the Bessel estimate is instead used in
(5.2c)--(5.2d) to kill the common marked sum when its base moves with depth.

Pairwise separation only controls the proper marginals of a hypothetical
least-failure cluster.  It cannot repair a violation of diagonal invariance.
Thus the last step missing from the static law (4.3) is not

```text
choose a sufficiently sparse cofinal row.           (7.1)
```

It is the impossible promotion

```text
non-equivariant QP_s=rho(V^sF)H on one orbit
 -> invariant graph-cluster conditional operator.  (7.2)
```

After (7.2) is removed, the genuine remaining graph problem is narrower:
derive from the actual fixed-function multi-factor compiler either the
one-orbit form covered by (5.2), or a finite response-retaining decomposition
whose residual inverse-start terms enter a licensed root-lock/common-root,
collision or proper-face endpoint.  If a mirror path is used, it must also
supply the full `P/Q` transfer of Section 6.

---

## 8. Final ledger

```text
off-diagonal graph row or cluster
 -> diagonal invariance;                                      PROVED

diagonal invariance of anchor/remote coupling
 -> QU=VQ;                                                    PROVED

R780 orbit augmentation of R778 parities P_s=U^(-s)P_0
+ actual conditional Q
 -> physicalized outputs V^sQP_s are one common vector;       PROVED

Bernoulli inverse-start targets z_s=(V^sF)H
 -> (V^s z_s)_s orthonormal;                                 PROVED

one intertwining Q on an M-point orbit packet
 -> sum_s||QP_s-rho z_s||^2>=rho^2(M-1);                     PROVED

R778 finite/static parity kernel
 -> Markov Q + all proper role marginals + midpoint square;   PROVED

that finite/static kernel
 -> diagonal invariance / graph-cluster origin;               FALSE
                                             exact defect rho

cofinal pairwise-separated chronology
 -> repair of the preceding invariance defect;                FALSE

equivariant orbit repair QP_s=rho V^(-s)(F_0H)
 -> privacy + stationarity + QU=VQ;                            PROVED
 -> same R778 midpoint marked square;                          FALSE
                                           missing outer V^(-s)
 -> physicalized packet is one common-root vector;             PROVED
 -> fixed-orbit normalized midpoint trace;                     ZERO
                                           by ordinary mixing
 -> Bernoulli off-diagonal graph-cluster origin;                FALSE
                                               all-order mixing

actual one-orbit resonant term
 -> algebraic common-root response after physicalization;     PROVED
 -> common signed critical sum with uniform Bessel/L4 bounds;  ZERO

arbitrary actual multi-factor midpoint term
 -> one-orbit packet covered by Proposition 3.1;               OPEN
                                               R764 typing wall

midpoint symmetry + opposite 00/11 insertions
 -> weighted P/Q mirror-tail cancellation;                    FALSE
                                             residual D(n_0-t_1)

fully typed P/Q mirror-tail transfer;                         OPEN
full G_midpoint-origin-release;                               OPEN
universal multiple mixing or a graph counterexample;          NOT CLAIMED.
```

## Frozen inputs

```text
r778_midpoint_origin_release_attack.md
audit_r778_midpoint_origin_release_hostile.md
r779_midpoint_mirror_tail_transfer_attack.md
r775_same_order_origin_self_transpose_attack.md
r776_fixed_degree_thin_gap_attack.md
audit_r776_fixed_degree_thin_gap.md
conditional_square_arity_lift_r425.md
conditional_square_box_r519.md
one_t_interleaved_lower_frame_attack_r730.md
audit_r730_one_t_interleaved_lower_frame_attack.md
origin_secret_sharing_firewall_r749.md
audit_r749_origin_secret_sharing_firewall.md
r764_address_template_spraying_attack.md
```
