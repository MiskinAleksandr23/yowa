# R-372 — all-depth soft-channel compatibility, replicated spectrum, and the uniform-positivity boundary

## 0. Scope and outcome

Fix a least failed order

```text
r=s+1>=3,
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                 (0.1)
```

and let the ordinary off-diagonal joinings along a subsequence converge to
a nonproduct joining `lambda` all of whose proper marginals are product.
Let `eta_d` be any of the genuine ordered same-row hierarchies of
R-109/R-235.  Thus `eta_0=mu`, `eta_1=lambda`, and, at each fixed depth,

```text
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d                  (0.2)
```

is an ordinary weak limit after all earlier scale variables have already
been fixed and their limits taken.  No two limits are exchanged below.

This note tests whether the complete forward and adjoint cochannel
identities, projective consistency, and positivity turn a fixed strict
soft response into a finite multiplicative-domain vector.  They do not do
so by an operator amplification.  The exact conclusion has the opposite
form.

Let

```text
C_d:H_d -> H_d^(tensor s),       H_d=L2_0(eta_d),
P_d=C_d^*C_d.                                           (0.3)
```

For every cell word `w in [r]^d`, let `K_w:H_0->H_d` be the cell
pullback.  The full forward and adjoint identities imply the exact
reducing decomposition

```text
C_d = (direct sum_(w in [r]^d) C_0) direct_sum C_d^perp, (0.4)
P_d = (direct sum_(w in [r]^d) P_0) direct_sum P_d^perp, (0.5)
```

after conjugating the displayed blocks by the cell isometries.  In
particular every strict spectral value of the base posterior `P_0` is
replicated with multiplicity at least `r^d`; it is not driven toward one.
This is stronger than R-253's conservation on the single persistent
zero-face chain: it simultaneously treats all `r^d` cell words and gives
a reducing block decomposition of the entire cochannel.

There are two quantitative probability consequences.

1. If a finite factor of `lambda` has a centered pure top coefficient
   `rho!=0`, then

   ```text
   chi^2(eta_(d+1) || eta_d^r) >= r^d |rho|^2.          (0.6)
   ```

2. If `alpha` is a finite partition, `h=H_mu(alpha)`, and

   ```text
   i= D(lambda_alpha || mu_alpha^r)
     = I_lambda(alpha(X_0);alpha(X_1),...,alpha(X_s)),  (0.7)
   ```

   then, writing `h_d=H((alpha^([r]^d))_*eta_d)`,

   ```text
   s^d h <= h_d <= r^d(h-i)+s^d i.                    (0.8)
   ```

The hard endpoint `i=h` makes the bounds meet at `s^d h`.  At every
strictly soft endpoint `i<h`, the term `r^d(h-i)` leaves exactly the
exponential private entropy capacity needed to absorb the replicated
response.  Thus this recursion does not force a multiplicative domain.

For binary noisy parity, (0.6) and (0.8) are sharp-order obstructions to a
uniformly small perturbative construction, but not to positivity itself.
They explain why the R-187 proof must be depth-local: every fixed nonzero
`rho` forces the densities to leave every bounded `L2` or `L-infinity`
neighborhood of one.  Large positive spikes can nevertheless retain full
support, as an explicit rectangular product-channel stress shows.

The exact missing axiom in that stress is the cyclic closure

```text
the r-array output law at depth d is itself eta_(d+1),
and is an off-diagonal cluster of (eta_d,S_d) by the same p_i(m). (0.9)
```

Equivalently, it does not recycle every old coordinate direction as a new
copy of the same joining and therefore fails the R-235 crossing-star law.
No fixed-soft, full-support probability tower satisfying (0.2) together
with every listed identity is constructed here.  The new result is that
all transfer, chi-square, and entropy consequences available from the
full forward/adjoint package are quantitatively compatible with strict
softness; any hardening theorem must use more of (0.2) than those
consequences.

---

## 1. Exact hierarchy and quantifier ledger

At depth `d`, coordinates are indexed by words in `[r]^d`.  Indices are
ordered from the newest outer coordinate to the oldest innermost one.  At
finite scales,

```text
G_d(m_1,...,m_d)(x)_w
 =T^(sum_(q=1)^d p_(w_q)(m_q))x.                      (1.1)
```

Choose the scale subsequences successively on a countable determining
algebra.  At each step the tests created by the preceding limits are fixed
before the next use of ordinary weak convergence.  Continuing this
induction gives nested ordinary subsequences and a projectively compatible
countable family; each displayed outer limit is ordinary in its own scale
index.  It supplies no estimate uniform in `d`, no single simultaneous
`d->infinity` limit, and no license to exchange two scale limits.

Every `eta_(d+1)`, viewed as a joining of its `r` oldest innermost slabs,
has marginal `eta_d` on each slab and product law on every proper slab
family.  Every cell line in every coordinate direction has law `lambda`.
For a newest outer face `a`, write

```text
J_(d,a):H_(d-1)->H_d.                                 (1.2)
```

The actual same-row graph identity gives, for every target orientation,

```text
C_d J_(d,a)=J_(d,a)^(tensor s) C_(d-1),
C_d^* J_(d,a)^(tensor s)=J_(d,a) C_(d-1)^*.           (1.3)
```

The second line is an independent reducing statement, not merely the
adjoint of a compression.  For a composite face word `w` of length `L`,

```text
C_(k+L)K_w=K_w^(tensor s)C_k,
C_(k+L)^*K_w^(tensor s)=K_wC_k^*.                     (1.4)
```

For distinct newest faces, put

```text
R_(ab)^[k]=J_(k+1,a)^*J_(k+1,b).
```

R-179 gives

```text
K_u^*K_v=product_(t=1)^L R_(u_t v_t)^[k]              (1.5)
```

for two face words starting at level `k`, together with the interlevel
reductions of every `R_(ab)^[k]`.  At level zero, twofold mixing and (0.1)
give

```text
R_(ab)^[0]=WOT-lim_m U_T^(p_b(m)-p_a(m))=0, a!=b.     (1.6)
```

Therefore, for cell words `u!=v`,

```text
K_u^*K_v=0.                                           (1.7)
```

This remains valid with arbitrary signs among the `p_i(m)`: only their
pairwise differences occur, and invertibility supplies the adjoints.

The following do **not** follow from the same ledger:

* complete newest faces at positive depth need not be independent;
* `R_(ab)R_(bc)=R_(ac)` is a false exchange of an iterated limit with a
  same-index limit;
* whole-cube axis exchangeability and adjacent-face conditional
  independence are not supplied;
* neither a uniform density bound nor a uniform convergence rate in depth
  is supplied;
* the channel `C_0` is not thereby a coassociative or dagger-Frobenius map.

The local R-235 star is an additional genuine consequence of (0.2): the
arms through one cell are conditionally independent given the full cell.
It is not a conditional-independence statement for complete intersecting
faces.

---

## 2. Replicated reducing-spectrum theorem

For a word `w in [r]^d`, let

```text
V_w=K_w H_0 subset H_d,
W_w=K_w^(tensor s)(H_0^(tensor s)) subset H_d^(tensor s). (2.1)
```

By (1.7), the families `(V_w)_w` and `(W_w)_w` are pairwise orthogonal.
Put

```text
V_d=direct_sum_w V_w,       W_d=direct_sum_w W_w.      (2.2)
```

### Theorem 2.1 (all-cell reducing decomposition)

For every `d>=0`,

```text
C_d K_w=K_w^(tensor s)C_0,
C_d^*K_w^(tensor s)=K_wC_0^*                         (2.3)
```

for every `w in [r]^d`.  Consequently

```text
C_d V_d subset W_d,
C_d V_d^perp subset W_d^perp,                         (2.4)
```

and, under the natural unitary identifications,

```text
C_d|V_d = direct_sum_(w in [r]^d) C_0,
P_d|V_d = direct_sum_(w in [r]^d) P_0.                (2.5)
```

#### Proof

Equation (2.3) is (1.4) with `k=0` and `L=d`.  The first inclusion in
(2.4) follows from its first line.  If `x in V_d^perp` and `y in W_w`,
write `y=K_w^(tensor s)z`.  The adjoint line of (2.3) gives

```text
<C_dx,y>=<x,K_wC_0^*z>=0.                             (2.6)
```

Thus `C_dx` is orthogonal to every `W_w`, proving the second inclusion.
The first formula in (2.5) is now (2.3) on the orthogonal sum.  Multiplying
the two orientations in (2.3) gives

```text
P_dK_w=C_d^*K_w^(tensor s)C_0=K_wP_0,                 (2.7)
```

which proves the second formula.  QED.

### Corollary 2.2 (strict softness is replicated, not hardened)

If `P_0f=tau f` with `0<tau<1`, then the `r^d` orthonormal vectors
`K_wf/||f||` are eigenvectors of `P_d` with the same eigenvalue `tau`.
More generally, for every Borel set `B subset [0,1]`, the spectral
multiplicity of `P_d` on `B` is at least `r^d` times that of `P_0` on
`B` (with the usual cardinal interpretation in infinite dimension).

In particular no iteration of (1.3) changes `tau` to `tau^n`, drives it
to one, or produces a finite multiplicative-domain vector inside `V_d`.
The residual block on `V_d^perp` may or may not contain eigenvalue one;
(1.3) gives no comparison which forces it to do so.

This locates the R-288 endpoint precisely.  A nonconstant vector in
`Fix(P_0)` is a one-line deterministic response and, after alignment in
all orientations, enters its Latin/medial closure theorem.  Theorem 2.1
shows that a strict base spectral band cannot reach that endpoint merely
by passing to deeper faces: only an additional cyclic identity acting on
the residual blocks could create the required finite-level fixed vector.

### Corollary 2.3 (Hilbert--Schmidt growth)

If the one-line cochannel is Hilbert--Schmidt, then

```text
||C_d||_HS^2 >= r^d ||C_0||_HS^2.                    (2.8)
```

For finite-state laws, or more generally when the relevant joining
density is square integrable, the two sides are chi-square energies.  This
is the operator form of the direct probability proof in the next section.

The use of both lines of (1.3) is essential.  The forward line alone puts
`C_dV_d` in `W_d`; the adjoint line is what kills the block from
`V_d^perp` back into `W_d` and makes (2.5) a reducing decomposition.

---

## 3. Chi-square amplification from all cell lines

We give a finite-factor formulation which remains meaningful when the
original standard-space joining is singular.  Let `alpha` be a finite
partition with alphabet `A` and marginal `p`.  Push all laws to the
corresponding finite arrays.  Choose centered functions

```text
f_i in L2_0(p),       ||f_i||_2=1,       0<=i<r,       (3.1)
```

such that

```text
rho=E_(lambda_alpha) product_(i<r)f_i(X_i) !=0.       (3.2)
```

Such a finite factor and a pure top tensor exist whenever `lambda` is
nonproduct: proper-product marginals kill all lower Hoeffding sectors, and
bounded finite-partition tensors are dense.

### Lemma 3.1 (pairwise independence of distinct cells)

For every `d` and distinct words `u,v in [r]^d`, the `(u,v)` marginal of
`eta_d` is `mu tensor mu`.

#### Proof

Induct on `d`.  At the first coordinate at which the two words differ,
the two cells lie in two members of a proper slab family; since `r>=3`,
that two-slab family is product.  If their current coordinates agree,
restrict to the common face and continue one level down.  QED.

For `w in [r]^d`, on the `r`-slab reference law `eta_d^r` put

```text
Psi_w(z_0,...,z_s)=product_(i<r)f_i(z_i(w)).           (3.3)
```

Lemma 3.1 and the centered normalization show that the `r^d` variables
`Psi_w` form an orthonormal family in `L2(eta_d^r)`.  Every cell line under
`eta_(d+1)` has law `lambda`, so

```text
E_(eta_(d+1))Psi_w=rho                                (3.4)
```

for every `w`.

### Theorem 3.2 (chi-square lower bound)

With the convention `chi^2=+infinity` in the singular case,

```text
chi^2(eta_(d+1),alpha || eta_(d),alpha^r)
 >= r^d |rho|^2.                                     (3.5)
```

#### Proof

In the finite factor the joint law is absolutely continuous with respect
to the product of its slab marginals.  Let its density be `D_d`.  Equations
(3.3)--(3.4) give

```text
<D_d-1,Psi_w>_(eta_d^r)=rho.                          (3.6)
```

Bessel's inequality for the orthonormal family `(Psi_w)` yields

```text
||D_d-1||_2^2 >= sum_w |rho|^2=r^d|rho|^2.            (3.7)
```

This is (3.5).  QED.

Two useful consequences are

```text
||D_d-1||_infinity >= r^(d/2)|rho|,
ess sup D_d >= 1+r^d|rho|^2.                          (3.8)
```

The second follows from `E D_d^2 <= (ess sup D_d)E D_d`.  Neither bound
forces a negative atom: the required norm can be carried by increasingly
rare positive spikes.

---

## 4. Entropy recursion on independent open cores

The chi-square proof uses all `r^d` cells but only their pairwise
independence.  Relative entropy can be added over a smaller genuinely
independent open core.

Fix a set `S subset [r]` of size `s=r-1`, and put

```text
O_d=S^d subset [r]^d,       |O_d|=s^d.                (4.1)
```

### Lemma 4.1 (open-core product law)

The restriction of `eta_d` to `O_d` is `mu^(tensor s^d)`.

#### Proof

For the oldest coordinate, `O_d` uses only the `s` slabs labelled by
`S`.  That proper slab family has law `eta_(d-1)^s`.  In each slab the
remaining coordinates form `O_(d-1)`, whose law is product by induction.
QED.

Let `alpha` be a finite partition, let

```text
h=H_mu(alpha),
i=D(lambda_alpha || p^r)=rh-H(lambda_alpha).          (4.2)
```

Write `h_d` for the entropy of the complete depth-`d` `alpha`-name under
`eta_d`, and

```text
I_d=D(eta_(d+1),alpha || eta_(d),alpha^r)
   =r h_d-h_(d+1).                                    (4.3)
```

The equality uses the common slab marginal and the fact that the
reference is the product of all `r` slab marginals.

### Theorem 4.2 (independent-core information amplification)

For every `d>=0`,

```text
I_d >= s^d i.                                         (4.4)
```

Consequently

```text
s^d h <= h_d <= r^d(h-i)+s^d i.                      (4.5)
```

#### Proof

Project `eta_(d+1)` to the `r` role arrays above the cells `w in O_d`.
By Lemma 4.1, each role array has product law `p^(tensor s^d)`, so the
product reference on all role arrays is `p^(tensor r s^d)`.  Each
`r`-tuple at one cell `w` has marginal `lambda_alpha`.  If `Q` denotes
this projected law, entropy subadditivity over the `s^d` cell lines gives

```text
D(Q || (p^r)^(tensor s^d))
 =r s^d h-H(Q)
 >=s^d[rh-H(lambda_alpha)]
 =s^d i.                                              (4.6)
```

Data processing from the complete slabs proves (4.4).

A proper family of `s` slabs in `eta_d` has law
`eta_(d-1)^s`; hence

```text
h_d>=s h_(d-1),
h_d>=s^d h.                                           (4.7)
```

On the other hand, (4.3)--(4.4) give

```text
h_(d+1)<=r h_d-s^d i.                                 (4.8)
```

Starting from `h_0=h` and summing the geometric convolution,

```text
h_d <= r^d h-i sum_(j=0)^(d-1)r^(d-1-j)s^j
     = r^d h-i(r^d-s^d),                              (4.9)
```

because `r-s=1`.  This is the upper bound in (4.5).  QED.

If `i=h`, the target `alpha`-symbol is determined by the remote
coalition, and both sides of (4.5) equal `s^d h`.  If `i<h`, then

```text
h_d-s^d h <= (r^d-s^d)(h-i).                          (4.10)
```

The conditional entropy `h-i` is not consumed by depth; it is multiplied
on the ambient `r^d` scale.  Thus the entropy calculation distinguishes
the hard endpoint exactly but supplies no tendency from `i<h` toward
`i=h`.  This is finite-block entropy, not KS entropy.  Since every finite
joining of zero-entropy process marginals again has entropy rate zero,
dividing (4.4) by temporal block length gives no additional conclusion.

---

## 5. Binary noisy-parity audit for every arity

Let the one-cell marginal be a fair sign and

```text
P_rho(x_0,...,x_s)=2^(-r)(1+rho product_i x_i),
0<|rho|<1.                                            (5.1)
```

For the sign partition,

```text
h=log 2,
i=c(rho)
 =[(1+rho)log(1+rho)+(1-rho)log(1-rho)]/2.            (5.2)
```

The all-depth bounds become

```text
chi^2(eta_(d+1)||eta_d^r)>=r^d rho^2,                 (5.3)
s^d log2 <= h_d
 <=r^d[log2-c(rho)]+s^d c(rho).                       (5.4)
```

For every soft `rho`, `c(rho)<log2`; hence (5.4) has exponentially ample
room.  At `|rho|=1`, the bounds meet at the hard tensor-code entropy
`s^d log2`.

The R-235 depth-two star gives a separate first compatibility test.  If
`P_q` and `P_l` are the two remote arm syndromes through a shared cell,
then

```text
E(P_q|X)=rho X,
E(P_qP_l)=rho^2.                                      (5.5)
```

In the iid-site-noise tensor code, with site mean
`b=|rho|^(1/r)`, cancellation of the common cell leaves `2r-2` noise
sites and gives

```text
E(P_qP_l)=|rho|^(2-2/r),                              (5.6)
```

which differs from `rho^2` throughout the open soft interval.  For
`r=3`, resolving the crossed syndrome against the normalized noncell mode
of R-201 gives exactly

```text
(|rho|^(4/3)-|rho|^2)/sqrt(1-rho^2).                  (5.7)
```

Thus the canonical uniform tensor code fails before any interlevel
cross-operator test.  The hard endpoint passes because support size no
longer attenuates characters.

---

## 6. What the R-187 radii must pay

R-186/R-187 construct, for every prescribed depth `D`, positive laws for
all sufficiently small `rho`, with corrections chosen in spaces invisible
to the single-face channels and pair-face marginals.  The allowed radius
`epsilon_D` is obtained by proving, level by level,

```text
D_d(rho)->1 in L-infinity as rho->0                   (6.1)
```

for that fixed `d`.

Theorem 3.2 shows that no version of this perturbative estimate can be
uniform in depth at fixed nonzero `rho`:

```text
sup_d ||D_d(rho)-1||_2
 =sup_d ||D_d(rho)-1||_infinity=infinity.             (6.2)
```

In particular a proof whose positivity certificate is the uniform small
ball `||D_d-1||_infinity<1` can never yield a fixed-soft tower.

This does **not** prove that `inf_D epsilon_D=0`.  A positive density may
have a lower bound close to zero and a very large positive spike.  The
face-invisible corrections can, in principle, resum the linearly growing
first-order face kernels into such spikes.  The chi-square lower bound
therefore quantifies the necessary nonperturbative behavior but is not a
positivity obstruction.

At `rho=0`, the derivative of the uncorrected additive construction is
the sum of the `r^d` orthogonal line characters.  R-187's corrections begin
by cancelling higher face defects; their finite-dimensional right-inverse
norms and pointwise values are depth-dependent.  Equation (6.2), rather
than a claimed estimate on those particular right inverses, is the
dimension-free conclusion that survives every choice of correction.

---

## 7. Exact fixed-soft positive rectangular stress

The replicated spectrum and entropy growth are fully compatible with
positivity.  For every `N`, let

```text
Q_N=P_rho^(tensor N)                                  (7.1)
```

be the product of `N` independent noisy-parity joinings, regarded as a
joining of `r` sign arrays of length `N`.  Then:

1. `Q_N` has full support for every `0<|rho|<1`;
2. every proper role-array marginal is the product fair law;
3. the family is projective under deletion of sites;
4. its forward and adjoint channels intertwine every coordinate
   injection;
5. on the Walsh character of a nonempty target set `A`, the round trip
   has eigenvalue `rho^(2|A|)`, so the multiplicative domain is scalar;
6. exactly

   ```text
   D(Q_N||uniform)=N c(rho),
   chi^2(Q_N||uniform)=(1+rho^2)^N-1.                 (7.2)
   ```

Thus arbitrary multiplicity, all-depth deletion projectivity, both
channel orientations, strict positivity, and a fixed strict contraction
coexist without a hard factor.

This is not a Hamming-cube hierarchy of the required kind.  If one puts
`N=r^d`, the slab marginal of `Q_N` is the product law on `N` signs,
whereas cyclic closure requires it to be the preceding nonproduct cube law
`eta_d`.  Equivalently, only one coordinate direction carries the
`P_rho` lines; after recycling another direction, its crossing lines are
product and (5.5) is lost.  In the genuine hierarchy the same object
`eta_d` is simultaneously

```text
the state law acted on by S_d,
the marginal law of every slab of eta_(d+1), and
the source of the next off-diagonal graph limit.       (7.3)
```

The rectangular stress deliberately separates these three roles.  Its
missing condition is therefore exactly the recursive cyclic origin (0.2),
not positivity or a channel inequality.

---

## 8. Final audit and frontier

The exact new statements which survive are:

* the all-cell reducing decomposition (2.5), using both forward and
  adjoint cochannel identities;
* replication of every strict base spectral block with multiplicity
  `r^d`;
* the universal chi-square lower bound `r^d|rho|^2`;
* the independent-open-core information bound `s^d i` and entropy
  sandwich (4.5);
* the necessity of nonperturbative, increasingly spiky densities in any
  fixed-soft positive completion.

None yields a finite multiplicative-domain vector.  The operator package
preserves strict softness exactly, and the entropy package has a positive
capacity term `r^d(h-i)` at every soft endpoint.  The positive rectangular
stress realizes those two phenomena at all sizes.

The one property not represented by that stress is the same-sequence
cyclic self-recycling equation (0.2), including its conditional-iid
crossing-star consequence.  Conversely, R-201 shows that the known
fixed-soft Hamming tensor code has the self-similar static faces but fails
the first crossing-star/cochannel coefficient, while R-187 supplies every
finite dynamic package only with a depth-dependent smallness radius.

Accordingly, the remaining fixed-soft question cannot be closed by
variance conservation, spectral replication, chi-square growth, finite
partition entropy, or small-ball positivity.  A successful next step must
derive from (0.2) an identity coupling the residual blocks
`C_d^perp` across unbounded depth, or must build a positive resummation in
which (7.3) holds.  Merely imposing the transfer equations (1.3)--(1.5)
again does not attack that missing cyclic closure.

**Status.** Completed exact all-depth transfer/entropy/positivity audit.
No unrestricted order descent is claimed.
