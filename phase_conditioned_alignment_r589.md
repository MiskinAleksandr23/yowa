# R-589 — Invariant-phase conditioning does not repair physical Gaussian rematching

## 0. Verdict

This report tests the most favorable version of the proposed phase-assisted
alignment.  The invariant phase may be revealed, quantized, shared between
replicas, and used to choose coordinate permutations.  The conclusion is an
exact no-go for the Gaussian route.

Let `R=s+1>=3`, and let `N` denote the number of Cartesian sites in one
physical amplification level (`N=R^d` in the literal hierarchy).  On the
proper remote-role marginal define

```text
B_N=N^(-1/2) sum_(ell<N) product_(j=1)^s xi_(j,ell),
D_N=product_(j=1)^s [N^(-1/2) sum_(ell<N) xi_(j,ell)].       (0.1)
```

The variables `xi_(j,ell)` are independent across the remote roles and
sites, centered, and normalized in `L2`.  Thus

```text
||B_N||_2=||D_N||_2=1,
<B_N,D_N>=N^((1-s)/2)=N^((2-R)/2).                         (0.2)
```

The new rigidity statement is the following.  Let `P` be **any**
state-preserving positive Markov rematcher, allowed to use an auxiliary
full-coalition phase label, whose transitions only permute sites within
the separate remote roles.  Then

```text
<P B_N,D_N>=N^((2-R)/2).                                  (0.3)
```

Consequently

```text
P B_N=N^((2-R)/2)D_N+W_N,       W_N perpendicular D_N,      (0.4)
```

and if `||P B_N-cD_N||_2<=epsilon`, then

```text
|c-N^((2-R)/2)|<=epsilon.                                 (0.5)
```

This is stronger than computing the coefficient of the uniform canonical
rematcher.  Every bistochastic phase-aware coordinate rematcher has the
same independently rematched projection.  It may retain a norm-one
shared-label or resonant remainder, but that remainder is orthogonal to the
independent tensor and cannot be inserted into the R-546 Gaussian-chaos
comparison.

If phase conditioning is allowed to change the state, put

```text
w=P^*1,             kappa=||w||_infinity.                 (0.6)
```

Jensen gives the exact operator bound

```text
||P||_(L_p->L_p)<=kappa^(1/p).                            (0.7)
```

Combining this with the R-546 moment comparison yields

```text
limsup |c_d|<=kappa^(1/p)t^(-1)||g||_p^(2-R)              (0.8)
```

for a response of rectangular size `t`, and the factor `t^(-1)` disappears
for the binary-factor pure-tensor projection.  Thus a coefficient bounded
below by `c_0>0` requires

```text
kappa >= [c_0 t ||g||_p^(R-2)]^p.                         (0.9)
```

At the audited endpoint `p=3R-4`, the logarithm of the right side is
`Theta(R^2 log R)`, even after the inherited conditional-square response is
included.  Synchronizing `q=2^n` copies of a fixed finite phase label costs
only `kappa=p_*^(1-q)=exp(O(R))`, where `p_*` is its smallest atom.  This
does not approach the cost in (0.9).  Exact synchronization of a nonatomic
label is singular, so it is not a state-preserving physical Markov
operation at all.

The label ledger also resolves a second ambiguity.  If

```text
G=E(N_0 | I),       rho=EG,       a=EG^2,                 (0.10)
```

then `q` independently rematched labels give conditional output parameter
`H_ind=product_j G_j`, whereas a shared label gives `H_sh=G^q`.  The actual
maximal output phase `K` satisfies

```text
E(K | input labels)=H_ind,
EK^2=a^q+eta,       eta>=0.                               (0.11)
```

The nonnegative `eta` is a new invariant spectral resonance.  Even if a
physical argument identifies the input and output second moments, it gives
only

```text
a=a^q+eta,                                               (0.12)
```

which is compatible with every soft `0<a<1`.  A period-four ergodic
self-joining below realizes (0.12) exactly with `a=1/4` and `eta=3/16`.
For a shared label the corresponding identity is

```text
EK_sh^2=E G^(2q)+eta_sh,                                 (0.13)
```

and even `eta_sh=0` only forces `|G| in {0,1}`; a soft erasure phase remains.

Therefore invariant-phase conditioning does not produce the missing
nonattenuating **physical independent** alignment.  The precise surviving
direction is no longer a rematching problem: prove that genuine
one-transformation off-diagonal provenance kills the resonance term, or
prove a same-stage high-overlap Laurent cancellation.  No multiple-mixing
theorem or counterexample is claimed.

---

## 1. The invariant phase is invisible to every proper physical sector

Let `F_i` be the complete process sigma-algebra of role `i`, and let `I` be
the pullback of the invariant sigma-algebra of the root graph limit.  In the
homogeneous least-order setup, every proper role collection is a product of
mixing systems.  Hence, for every proper `J subsetneq {0,...,s}`,

```text
I is independent of F_J:=join_(j in J) F_j.              (1.1)
```

If `E_I`, `E_J`, and `E_0` denote conditional expectation onto `I`, `F_J`,
and the constants, respectively, then the operator form is

```text
E_I E_J=E_J E_I=E_0.                                     (1.2)
```

In particular, for centered `h in L2(I)` and every `F_J`-measurable `F`,

```text
E(hF)=0.                                                  (1.3)
```

This applies to the complete collection of remote roles, since it omits the
marked anchor.  A phase-assisted map acting on the marked response space
therefore cannot read the phase.  A selector that does read it has retained
the full coalition (or an external label register) and is no longer a map
on the physical remote response.

For signs, conditional proper-role independence has the exact form

```text
P(X_i=e_i for all i | I)
  =2^(-R)[1+G product_i e_i].                             (1.4)
```

Mark role zero and put `rho=EG`.  Then

```text
E(X_0 | X_1,...,X_s,I)=G product_(j=1)^s X_j,
E(X_0 | X_1,...,X_s)=rho product_(j=1)^s X_j.            (1.5)
```

The invariant fluctuation `G-rho` is deleted exactly when the anchor is
projected to the proper remote sector.  Replacing `rho` by `G` in the
marked response is not a strengthening of that response; it changes its
domain.

---

## 2. Shared and independently rematched labels, including the inherited response

The distinction can be computed without asymptotics.  Given a phase value
`G`, generate a pure-top tensor code by choosing `X_1,...,X_s` independently
fair, choosing a sign `N` with `E(N|G)=G`, and setting

```text
X_0=N product_(j=1)^s X_j.                               (2.1)
```

Every proper role collection is fair product and independent of `G`.
Taking the signs independently across time conditional on one global `G`
gives a stationary realization in which every proper **complete-process**
collection is Bernoulli and independent of the label; the omitted fair role
masks the entire `N` process.

### 2.1 One conditional square

The physical conditional square takes two conditionally independent arms
over the marked coordinate `X_0`.  Since `I` is independent of the complete
anchor role, the two phase labels are independently resampled.  In the
one-time tensor code the deleted square is

```text
P(Y=y,Z=z)=2^(-2s)[1+rho^2
                    (product_j y_j)(product_j z_j)].      (2.2)
```

Its normalized top response is `rho^2`.

If one conditions instead on `(X_0,I)`, both arms share the same label and

```text
P(Y=y,Z=z | I)=2^(-2s)[1+G^2
                    (product_j y_j)(product_j z_j)],      (2.3)
```

so the unconditional response is

```text
E G^2=rho^2+Var(G).                                      (2.4)
```

The variance bonus is exact, but (2.3) is a different relative product.
The R-425 physical square conditions over the marked coordinate, not over a
new invariant label which exists only after taking the graph limit.

### 2.2 The complete label-partition ledger

Let `q` leaf replicas be partitioned into blocks `Pi`.  Leaves in one block
share a phase label and different blocks have independent labels.  The
conditional top parameter and its first two moments are

```text
H_Pi=product_(B in Pi) G_B^|B|,
E H_Pi=product_(B in Pi) E G^|B|,
E H_Pi^2=product_(B in Pi) E G^(2|B|).                    (2.5)
```

The two extreme laws are

```text
independent labels: H_ind=product_(j=1)^q G_j,
  E H_ind=rho^q,        E H_ind^2=a^q;

one shared label: H_sh=G^q,
  E H_sh=E G^q,         E H_sh^2=E G^(2q).               (2.6)
```

At conditional-square level `n`,

```text
q_n=2^n,
R_n=2^n(R_0-2)+2.                                       (2.7)
```

The inherited physical rectangle satisfies

```text
t_n>=t_0^q_n.                                            (2.8)
```

For the pure-top code with `t_0=|rho|`, equality holds and the relevant law
is the singleton partition in (2.6): `t_n=|rho|^q_n`.  Neither `E G^q_n`
nor any coarser label partition is the inherited response.  For
`G in {0,1}` with `P(G=1)=theta`, the contrast is maximal:

```text
t_n=theta^q_n,             t_n^shared=theta.             (2.9)
```

The apparent nonattenuation in (2.9) is precisely the replacement of
independently rematched labels by one common label.

---

## 3. Exact rigidity of every bistochastic phase-aware tensor rematcher

The following theorem is finite and has no limiting quantifiers.

### Theorem 3.1 (independent-tensor projection rigidity)

Let the proper remote marginal be the product array in (0.1), and allow an
arbitrary auxiliary label on the ambient probability space.  Let `P` be a
positive unital Markov operator which preserves the ambient state.  Assume
its transition kernel is supported on pairs obtained from each other by
permuting the `N` sites separately inside each remote role.  The
permutations may be randomized and may depend on the auxiliary phase, as
long as the resulting kernel is state preserving.  Then

```text
P D_N=D_N,       P^*D_N=D_N,                              (3.1)
<P B_N,D_N>=N^((1-s)/2).                                  (3.2)
```

#### Proof

The product of the role sums `D_N` is constant on every independent
row-permutation orbit.  Hence the transition kernel fixes `D_N`.  The joint
measure `dmu(omega)K(omega,domega')` is supported on
`D_N(omega)=D_N(omega')`.  State preservation says that both of its
marginals are `mu`, so the reversed kernel has the same support and also
fixes `D_N`.  This proves (3.1).

Expanding (0.1), independence and centering show that a term from `B_N` and
a term from `D_N` have nonzero expectation only when all `s` indices in the
second term equal the one common index in the first.  There are `N` such
choices.  Thus

```text
<B_N,D_N>=N^(-1/2)N^(-s/2)N=N^((1-s)/2).                (3.3)
```

Now use the adjoint:

```text
<P B_N,D_N>=<B_N,P^*D_N>=<B_N,D_N>.                     (3.4)
```

This is (3.2).  QED.

### Corollary 3.2 (orthogonal-output dichotomy)

Since `||D_N||_2=1`, every such rematcher has the unique decomposition

```text
P B_N=N^((1-s)/2)D_N+W_N,
W_N perpendicular D_N.                                  (3.5)
```

Markov contraction gives

```text
||W_N||_2^2<=1-N^(1-s).                                  (3.6)
```

Moreover,

```text
||P B_N-cD_N||_2>=|c-N^((1-s)/2)|.                       (3.7)
```

A label-aware matching may make `W_N` large.  It cannot turn `W_N` into the
independently rematched tensor.  Shared-label statistics and new output
phases live in this orthogonal remainder.

The same proof applies to the binary-factor projection `y^flat=aF`; the
scalar `a` cancels.  With `N=R^d`, (3.2) is exactly
`(R^d)^((2-R)/2)`.  Thus the vanishing coefficient in R-546 is not an
artifact of choosing uniform coordinate permutations.

### 3.1 Provenance audit

Conditional expectations, factor maps, and randomized coordinate
permutations used in a physical one-transformation construction are
state-preserving Markov operations.  At the rematching layer they preserve
the role sums and hence satisfy Theorem 3.1.  If a phase-dependent selector
fails state preservation, it has changed the physical joining; its cost is
measured in the next section.  If it preserves state but retains common
labels, its nonattenuating output is `W_N`, not `D_N`.

No assumption about the origin of the joining was used in Theorem 3.1.
Therefore genuine one-transformation off-diagonal provenance cannot evade
the conclusion; it can only supply a new theorem which annihilates or
converts the orthogonal remainder.

---

## 4. Exact cost of conditioning and the amplified Gaussian inequality

### Lemma 4.1 (state-distortion contraction)

Let `P` be a normal positive unital Markov operator on a probability
space, not necessarily state preserving, whose preadjoint density
`w=P^*1` belongs to `L_infinity`.  If `kappa=||w||_infinity`, then for every
`p>=1`,

```text
||Pf||_p<=kappa^(1/p)||f||_p.                             (4.1)
```

#### Proof

Jensen gives `|Pf|^p<=P|f|^p`.  Integrating and using the adjoint gives

```text
||Pf||_p^p<=int |f|^p w dmu<=kappa||f||_p^p.             (4.2)
```

QED.

Suppose the common first-chaos response and independent order-`s` chaos
satisfy the R-546 moment limits and

```text
||P_d(B_d z)-c_dD_dz||_p->0,
sup_d ||P_d^*1||_infinity<=kappa.                         (4.3)
```

The same conditional projection onto the detecting tensor gives

```text
limsup_d |c_d|
 <=kappa^(1/p)t^(-1)m_p^(1-s)
 =kappa^(1/p)t^(-1)m_p^(2-R),                            (4.4)
```

where `m_p=||g||_p`.  For `z=y^flat=aF`, both limiting norms contain `|a|`
and

```text
limsup_d |c_d|<=kappa^(1/p)m_p^(2-R).                    (4.5)
```

These bounds include every phase conditioning with essentially bounded
Radon--Nikodym density, not only coordinate rematching.  For an unbounded
density `kappa=infinity` and the estimate is correctly vacuous.

### 4.1 Finite-label synchronization

Let a phase label have atom probabilities `(pi_l)` and smallest positive
atom `p_*`.  The law of `q` independent labels is `pi^q`.  The law which
places one label `l` in all `q` positions with its original probability
`pi_l` has density

```text
w(l_1,...,l_q)=1_(l_1=...=l_q=l) pi_l^(1-q).             (4.6)
```

Therefore

```text
||w||_infinity=p_*^(1-q).                                (4.7)
```

Merely conditioning on equality gives label weights proportional to
`pi_l^q`, not the original shared-label law, unless the label is uniform.
For a nonatomic label the diagonal law is singular relative to `pi^q`.

At level `n`, take `q=q_n`, `R=R_n`, `p_n=3R_n-4`, and retain the inherited
hypothesis `t_0>0`.  Using `m_p>=sqrt(p/(2e))` and (2.8), (4.4) gives

```text
limsup_d |c_(n,d)|
 <=p_*^(-(q_n-1)/p_n)t_0^(-q_n)
   (2e/p_n)^((R_n-2)/2).                                 (4.8)
```

The first factor stays bounded, the second is only exponential in `R_n`,
and the last is `exp[-Theta(R_n log R_n)]`.  Hence (4.8) tends to zero
superexponentially in the arity.  For the projected response the middle
factor is absent.

Conversely, `|c_(n,d)|>=c_0` along a depth subsequence forces

```text
kappa_n >=[c_0 t_n m_(p_n)^(R_n-2)]^p_n
 >=[c_0 t_0^q_n (p_n/(2e))^((R_n-2)/2)]^p_n.             (4.9)
```

Its logarithm is `Theta(R_n^2 log R_n)`.  A fixed finite label provides
only `log kappa_n=O(q_n)=O(R_n)`.  Thus even granting direct access to that
label cannot pay for a nonattenuating Gaussian alignment.

A partition which is allowed to refine with `n` is not silently excluded.
To meet (4.9), its smallest relevant cell must be on the scale
`exp[-Theta(R_n log R_n)]` (or smaller).  Such a sequence has no uniform
absolute-continuity bound and converges toward the singular diagonal-label
operation.  The inequality records its exact cost; no state-preserving
physical rematcher supplies that cost.

---

## 5. The actual output phase and the resonance term

Let `N^(1),...,N^(q)` be independent copies of one stationary root process.
Write

```text
G_j=E(N_0^(j)|I_j),
M_t=product_(j=1)^q N_t^(j),
L=join_(j=1)^q I_j.                                      (5.1)
```

Let `K` be the maximal invariant projection of `M_0` in the output root
process, pulled back to the independent product.  Mean ergodic averaging
and conditional independence give

```text
E(K|L)=H_ind:=product_(j=1)^q G_j.                        (5.2)
```

Thus the orthogonal decomposition

```text
K=H_ind+R,
E(R|L)=0,
EK=rho^q,
EK^2=a^q+eta,       eta:=||R||_2^2>=0                    (5.3)
```

is exact.  The term `R` is invisible from all input component labels.  It
is a relative spectral resonance created by the product output.

If a separate physical theorem identifies the law of `K` with the law of
`G`, then

```text
a=a^q+eta.                                               (5.4)
```

Only the additional assertion `eta=0` gives the hard fixed point
`a in {0,1}`.  Continuity of the output second moment by itself is not
enough.

For a relative product over one common input label,

```text
E(K_sh|I)=G^q,
E K_sh^2=E G^(2q)+eta_sh,       eta_sh>=0.                (5.5)
```

Even if `eta_sh=0` and the input/output second moments agree, equality
`EG^2=EG^(2q)` only implies

```text
|G| in {0,1} almost surely.                               (5.6)
```

It permits every nonconstant erasure phase `G in {0,1}`.  Shared-label
recycling therefore cannot reach the hard endpoint used by the
one-transformation norm-one exclusion.

### Proposition 5.1 (spectral form of new resonance)

For `q=2`, put `v=N_0-G`, and let `P_inv` denote the invariant projection
for the product shift.  Then

```text
K=G_1G_2+P_inv(v_1 tensor v_2),
eta=||P_inv(v_1 tensor v_2)||_2^2.                        (5.7)
```

If `I` is trivial and, after complexifying `L2`,
`v=sum_lambda v_lambda+v_c` is its orthogonal decomposition into Koopman
eigenvectors and continuous spectrum, then

```text
eta=sum_(lambda lambda' =1)
       ||v_lambda||_2^2 ||v_lambda'||_2^2.                (5.8)
```

The sum is over ordered reciprocal eigenvalue pairs.  More generally, for
possibly nontrivial `I`, if the Koopman spectral measure of the single
residual vector `v=N_0-G` is nonatomic, then `eta=0`.  The same condition
kills every nonempty residual term in the expansion for arbitrary finite
`q`.

#### Proof

Expand

```text
N_0^(1)N_0^(2)=G_1G_2+G_1v_2+v_1G_2+v_1v_2.             (5.9)
```

The middle terms have zero invariant projection because `G_j` is invariant
and `v_j` has zero invariant projection.  This gives (5.7).  Tensor
eigenvectors have eigenvalue `lambda lambda'`; continuous spectral measure
convolved with any finite measure has no atom.  Orthogonality of the point
spectral subspaces gives (5.8).  For general `q`, expand the product.  The
spectral measure of every term containing a residual factor is a convolution
with the nonatomic spectral measure of `v`, so it has no atom at one and no
invariant component.  QED.

This identifies a precise origin-sensitive target: prove that the root
residual vector has nonatomic Koopman spectrum in a genuine off-diagonal
cluster of one mixing transformation.  Marginal mixing alone does not imply
it.

---

## 6. Exact stress models

### 6.1 Tensor-code phase secret

Take `P(G=1)=P(G=0)=1/2` in (2.1).  Every proper role collection is fair
product and independent of `G`.  For `q` square leaves,

```text
t_ind=2^(-q),         t_sh=1/2,                           (6.1)
kappa_sync=2^(q-1).                                      (6.2)
```

Thus a shared label gives a genuinely nonattenuating top coefficient, but
only after changing the independent label law by density `2^(q-1)`.  In a
state-preserving permutation realization, Theorem 3.1 places that gain in
`D_N^perp`; in an exact conditioning realization, (4.8) shows that the
density is far too small to overcome Gaussian-chaos growth.  This is an
explicit tensor secret-sharing code, not merely a scalar analogy.

### 6.2 Hard XOR and a hidden hard phase

For `G=1`, (2.1) is the hard XOR law.  There is no phase fluctuation and
every conditional square remains hard XOR with response one.  Nevertheless

```text
E B_N^4=3-2/N,
E D_N^4=(3-2/N)^s,
<B_N,D_N>=N^((1-s)/2).                                   (6.3)
```

So even the best possible response `t_n=1` does not yield a coefficient-one
physical alignment.

For a biased invariant hard sign `H in {+1,-1}`, take `G=H`.  Every proper
role marginal is still fair product.  If `rho=EH`, one physical square has
response `rho^2`, while a square sharing `H` has response `EH^2=1`.
This realizes the largest possible phase bonus and also makes its defect
plain: the shared construction has retained an invariant hard label which
the physical marked square independently resamples.

### 6.3 One-source majority/noisy-copy moving-mask stress

Use one fixed Bernoulli source with independent tracks:

```text
X_t fair,
A_t fair,
V_t in {+1,-1} iid with EV_t=theta in (0,1).             (6.4)
```

Let `M_(m,t)` be majority on `A_(t-m),...,A_(t+m)`, choose
`R_m>4m`, and put

```text
N_t^(m)=1                     if M_(m,t)=+1,
N_t^(m)=V_(t+R_m)             if M_(m,t)=-1,
Y_t^(m)=X_t N_t^(m).                                           (6.5)
```

On the full three-track source, the map
`Phi_m(X,A,V)=(XN^(m),A,V)` is a shift-commuting measure-preserving
involution.  Thus every finite-stage pair is an actual graph joining of a
commuting automorphism of the same Bernoulli system and is mixing.  Both
displayed `X`-coordinate marginals are fair Bernoulli.  At every fixed
nonzero shift, the graph laws converge to a phase mixture with

```text
P(G=1)=P(G=theta)=1/2,
rho=(1+theta)/2,
beta=(1-theta)^2/4.                                      (6.6)
```

Indeed, the two growing majority windows agree with probability tending to
one; on the negative branch the two distinct noise bits contribute
`theta^2`.  Hence

```text
lim_m Cov(N_0^(m),N_k^(m))=beta              (fixed k!=0). (6.7)
```

For every bounded `e` and all large `m`, the windows at zero and `R_m+e`
and the two noise bits are disjoint.  Therefore

```text
Cov(N_0^(m),N_(R_m+e)^(m))=0                              (6.8)
```

exactly.  This strengthens the moving-mask stress by keeping both phase
values strictly positive: the failure is not caused by a zero or hard
branch.  It has one fixed source and literal deterministic graph joinings,
but not bounded-weight homogeneous parity or powers of one transformation.

### 6.4 Period-four ergodic output resonance and soft phase recycling

Let `Theta` be uniform on `Z/4Z`, let

```text
w=(1,1,1,-1),
N_t=w_(t+Theta mod 4),                                   (6.9)
```

let `X` be independent fair Bernoulli, and put `Y_t=X_tN_t`.  Under the
diagonal shift, the pair system is the product of a Bernoulli shift and the
ergodic four-cycle, hence is ergodic.  Both marginals are fair Bernoulli and

```text
G=EN_0=1/2,        a=EG^2=1/4.                           (6.10)
```

Take two independent copies.  The relative phase
`Delta=Theta_2-Theta_1` is invariant.  The periodic autocorrelations of
`w` are

```text
C(0)=1,       C(1)=C(2)=C(3)=0.                          (6.11)
```

Thus the actual output phase is

```text
K=1_(Delta=0),
P(K=1)=1/4,
EK=1/4=G^2,
EK^2=1/4.                                                (6.12)
```

The input-label parameter is the constant `H_ind=1/4`, whose square norm is
`1/16`.  Therefore

```text
eta=1/4-1/16=3/16,
a_out=a=1/4=a^2+eta.                                     (6.13)
```

This exactly realizes second-moment phase recycling with a soft output and
a new invariant resonance.  It is a stationary ergodic self-joining of
Bernoulli marginals, not an asserted off-diagonal cluster of powers of one
mixing transformation.  Its role is sharp: it proves that output-moment
continuity without the spectral assertion `eta=0` cannot harden the phase.

### 6.5 Exact provenance boundary

An explicit nonproduct proper cluster of separated powers of one mixing
`Z`-transformation would already settle the Rokhlin problem negatively, so
none of the neutral stresses is promoted to that status.  The negative
rematching theorems do not need such a promotion.  They say that **if** a
least-order one-transformation cluster exists, every lawful
state-preserving phase-aware coordinate rematcher still has coefficient
(0.3), and every essentially bounded-density conditioning route still
obeys (0.8).  For an unbounded density the estimate is vacuous, not a
state-preserving alignment.  One-transformation provenance can help only
through a new rigidity of the orthogonal/resonant sector.

---

## 7. Redirection inside the mechanism

The phase-assisted Gaussian arrow is closed in the following precise sense.

1. A selector confined to the physical remote response is phase-blind by
   (1.2).
2. A state-preserving selector which retains the full phase has the fixed
   independent-tensor projection (3.2); any gain is orthogonal to the
   desired chaos.
3. A selector which changes independent labels into shared labels pays the
   state distortion (4.7), and every finite-label cost is too small to
   defeat the amplified moment inequality (4.8).  Exact nonatomic sharing
   is singular.
4. Replacing the independent target by the actual output invariant phase
   introduces `eta`; second-moment continuity then gives the nondescending
   identity (5.4), realized exactly by Section 6.4.

The next viable phase theorem must therefore include **both**:

```text
(i) physical identification/recycling of the output phase, and
(ii) eta=0, i.e. absence of invariant residual tensor resonances.         (7.1)
```

Proposition 5.1 gives the concrete sufficient condition that the root
residual vector have nonatomic Koopman spectrum.  This is sharper than
asking vaguely for continuity of invariant projections.  The other viable
route remains the same-stage Laurent statement from R-583: locate a positive
coefficient at a shift with overlap multiplicity large enough that
`wt((1+u^k)P_m)<R`.

No reformulation of shared labels as independent labels, and no reuse of
the inherited scalar `t_n` as a rematching coefficient, survives the exact
ledgers above.

---

## 8. Registry summary

**Mechanism tested.**  Reveal or rematch over the invariant root phase
inside conditional-square/high-arity Gaussian amplification, seeking a
nonattenuating common-to-independent physical alignment.

**New exact lemma.**  Theorem 3.1: every bistochastic phase-aware
coordinate rematcher has independently rematched coefficient
`N^((2-R)/2)`, with all additional output orthogonal to the independent
tensor.  Lemma 4.1 gives the state-distorted extension and the required
distortion lower bound (4.9) whenever the density is essentially bounded.

**Label and response audit.**  Physical square leaves carry independent
phase labels and inherit `t_n>=t_0^(2^n)`; a fully shared label instead
produces `E G^(2^n)`.  General intermediate laws are indexed by label
partitions through (2.5).  These scalars are not interchangeable.

**Output-phase audit.**  The actual invariant projection is
`K=H_ind+R`, with exact second moment `a^q+eta`.  The period-four ergodic
joining realizes `a_out=a=1/4` and `eta=3/16`, so no-resonance is logically
independent of output-moment continuity.

**Stress models.**  A finite tensor secret-sharing code; hard XOR and a
biased invariant XOR phase; a one-source majority/noisy-copy moving mask;
and a period-four ergodic self-joining with exact new output resonance.

**First surviving assertion.**  Prove that the root residual vector of a
genuine one-transformation off-diagonal cluster has nonatomic Koopman
spectrum (hence `eta=0` at every finite convolution arity), together with a
licensed phase-recycling identity; or prove same-stage high-overlap Laurent
descent.

**Strength.**  This is an exact no-go for the proposed phase-assisted
Gaussian rematching, not merely a reformulation.  It rules out every
state-preserving phase-aware permutation strategy and quantifies every
essentially bounded-density conditioning escape.  It does not prove
multiple mixing.

**Files.**  This report is `phase_conditioned_alignment_r589.md`.  Exact
finite tensor contractions, phase-square tables, label densities, XOR
moments, majority/noisy-copy covariances, and period-four resonance are
checked by `verify_r589_phase_conditioned_alignment.py`.

**Status.**  Completed and registered as a rigorous negative resolution of
the phase-conditioned Gaussian alignment branch, with relative spectral
no-resonance isolated as the origin-sensitive successor.
