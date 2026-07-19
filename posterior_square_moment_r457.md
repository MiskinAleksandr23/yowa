# R-457: the posterior square at the first all-fiber-two moment

## 0. Scope and verdict

Fix

```text
r=s+1>=5
```

and the physical ordered complete-grid hierarchy `(eta_d)` of R-438 and
R-446.  Put

```text
H_d=L2_0(eta_d),       W_d=[r]^d,       N=|W_d|=r^d,
A_d=N^(-1/2)sum_(u in W_d)J_u.                         (0.1)
```

For a bounded real centered `h`, normalize only for display by
`||h||_2=sigma`, and define

```text
S_d=A_dh,
q_d=S_d^2-sigma^2.                                    (0.2)
```

At order `2r`, the first cumulant sector not classified in R-446 has two
arguments in every row role.  Its exact top coefficient is

```text
K_d=Delta_(eta_(d+1))(q_d,...,q_d)
   =<C_(a,d)q_d,q_d^(tensor s)>                       (0.3)
```

in every target orientation `a`.  This note gives a complete typed
description of (0.3).  The conclusions are the following.

1. There is an exact orthogonal cell-Hoeffding decomposition

   ```text
   q_d=N^(-1/2)A_d(h^2-sigma^2)
       +(2/N)sum_(u<v)J_uh J_vh.                     (0.4)
   ```

   Every term of (0.3) containing the first summand is
   `O_(r,h)(N^(-1/2))`.  Thus the entire unresolved content is the flat
   two-cell sector.

2. If `P_(a,d)=C_(a,d)^*C_(a,d)` is the posterior on the target block,
   then its one-cell restriction is exactly

   ```text
   P_(a,d)J_u=J_uP_(a,0).                             (0.5)
   ```

   On every matched two-cell address its known partial trace is

   ```text
   (K_e^*)^(tensor s)C_(a,d)K_e
      =C_(a,0) tensor C_(a,0),                       (0.6)

   K_e^*P_(a,d)K_e
      =P_(a,0) tensor P_(a,0)+R_e^*R_e.              (0.7)
   ```

   The positive leakage term `R_e^*R_e` and the off-diagonal pair-address
   blocks are not determined by the base posterior.

3. After normalizing the flat pair vector, (0.3) becomes one matrix
   coefficient

   ```text
   K_d=(c_N sigma^2)^r omega_d+O_(r,h)(N^(-1/2)),
   c_N=sqrt(2(N-1)/N),                               (0.8)

   omega_d=<CalC_(a,d)z_d,z_d^(tensor s)>.           (0.9)
   ```

   Here `CalC_(a,d)` is the pair-sector compression of the physical
   cochannel and `z_d` is the unit flat vector over the
   `binom(N,2)` pair addresses.  Its matched-address part is exactly

   ```text
   binom(N,2)^(1-r/2)
   {Delta_lambda(h,...,h)^2/sigma^(2r)}.             (0.10)
   ```

   All remaining summands in (0.9) are genuinely off-diagonal address
   coherences.

4. The R-425 deleted conditional square gives the exact second control

   ```text
   |omega_d|^2<=min(p_d,chi_d),                       (0.11)
   ```

   where `p_d` is the pair-flat posterior energy and `chi_d` is the full
   top coefficient of the `2s`-role conditional-square joining.  A
   nondecaying `K_d` therefore produces a nondecaying conditional-square
   response, but not a contradiction: it changes arity and remains a
   higher-order top interaction.

5. A strict soft bound `||P||<1` does not force depth decay.  It gives
   only a constant bound in (0.11).  An explicit proper-product law with
   rank-one soft posterior and `K_d` bounded away from zero is constructed
   in Section 6.  That stress is not a one-`T` hierarchy and deliberately
   identifies the missing origin-specific input.

6. If norm one is attained on a vector, equality for conditional
   expectation gives a deterministic hard common factor across the
   target/complement cut.  On that hard vector, (0.6) saturates the whole
   contraction and all pair-address leakage vanishes.  Its all-fiber-two
   coefficient consequently decays like `N^(2-r)` (up to the
   `O(N^(-1/2))` one-cell term).  Norm one need not be attained on a
   standard space.

7. In the hard-parity tensor tower the result is completely explicit:

   ```text
   K_d=2^(r-1)(N-1)/N^(r-1).                          (0.12)
   ```

   With independent cell noise whose base parity coefficient is `rho`,
   the right side is multiplied by `rho^2`.  Thus hard parity, noisy
   parity, and the countable unattained-norm-one product all decay in the
   tested mode.  Formula (0.12) is proved by a dual-code argument and was
   independently checked by exhaustive enumeration at `r=5,d=1`.

The result isolates a smaller exact frontier than the phrase “control the
`2r`-th moment.”  It is enough to prove that the physical one-`T` pair
cochannel has vanishing flat off-diagonal matrix coefficient.  Positivity,
a base posterior gap, its hard equality case, and the R-425 square do not
by themselves prove that statement.

---

## 1. The order-`2r` forcing coefficient

Let

```text
Lambda_d(f_0,...,f_(r-1))
 =int product_(i<r)f_i(x_i)deta_(d+1).               (1.1)
```

Every proper role marginal of `eta_(d+1)` is product.  Hence, when every
`f_i` is centered,

```text
Lambda_d(f_0,...,f_(r-1))
 =Delta_(eta_(d+1))(f_0,...,f_(r-1)).                (1.2)
```

The target-`a` cochannel is characterized by

```text
<C_(a,d)f_a,tensor_(i!=a)f_i>
 =Lambda_d(f_0,...,f_(r-1)).                         (1.3)
```

Apply the one-row cumulant expansion of R-446 at order `2r`.  A
surjective label map with every fiber of size two occurs

```text
(2r)!/(2!)^r                                         (1.4)
```

times and carries the row normalization `r^(-r)`.  In the
moment--cumulant expansion of its grouped joint cumulant, the only new
complete-role object is exactly (0.3); the terms with two distinct
complete-role blocks and all lower blocks are polynomials in already
classified lower top coefficients.  Thus the physical scalar cumulant
has the ledger

```text
kappa_(2r,d+1)
 =r^(1-r)kappa_(2r,d)
  +c_rK_d+E_d,

c_r=(2r)!/((2!)^r r^r),                             (1.5)
```

where the R-446 arguments for all other multiplicity patterns give

```text
E_d->0.                                               (1.6)
```

Here is the boundary check needed for the phrase “all other.”  A positive
composition of `2r` into `r` fibers which is not `(2,...,2)` has a
singleton.  If its largest fiber is at most `r-1`, the subcritical
influence theorem R-446 Lemma 3.3 applies.  The only heavy possibilities,
up to role permutation, are

```text
(r+1,1,...,1),       (r,2,1,...,1).                  (1.6a)
```

For the first, reroot at the heavy role.  All remote roles are linear, so
the exact R-442 adjoint identity supplies the coefficient `beta_d`; the
remaining scalar product contains at most `r+2` complete-grid factors.
The least even exponent at least `r+2` is at most `r+3<=2r-1`, so the
already certified moment range gives a uniform Holder bound.

For `(r,2,1,...,1)`, decompose the quadratic role by (2.5).  Its one-cell
part has the extra factor `N^(-1/2)` and leaves all remote roles linear;
R-442 again gives `beta_d` and a uniformly bounded scalar product.  For
its two-cell part, reroot at any singleton role `b`.  The forward identity
copies its word `w` into every remote leg, while the quadratic leg contains
`K_e`; equation (2.4) gives

```text
J_w^*K_e=0.                                          (1.6b)
```

Thus that part vanishes exactly.  This proves (1.6) without assuming the
degree-`2r` moment which is being sought.

Consequently `K_d->0` closes the physical Gaussian moment theorem at
degree `2r`.  Conversely, any proof of the degree-`2r` recursion must
control (0.3), not merely its matched-address subfamily.

No characteristic-function remainder and no exchange of two row limits
has been used in (1.5).  It is the finite label-partition ledger at the
actual innermost row.

---

## 2. Exact quadratic cell decomposition

Put

```text
g=h^2-sigma^2 in H_0.                                (2.1)
```

For an unordered pair `e={u,v}` of distinct words, choose once and for all
an order `u<v` and define

```text
K_e:H_0 tensor H_0 -> H_d,
K_e(f tensor k)=(J_uf)(J_vk).                        (2.2)
```

Every collection of fewer than `r` persistent cells has product law.
Since `r>=5`, this applies to the union of two unordered pairs.  It gives

```text
K_e^*K_f=1_(e=f)I,                                   (2.3)

J_w^*K_e=0                                           (2.4)
```

on the algebraic centered tensor products.  In (2.3), using unordered
pairs removes the harmless flip which occurs if both orientations of one
pair are listed.  Density extends the maps to Hilbert tensor products.

Expanding the square of the normalized sum gives the exact identity

```text
q_d
 =N^(-1)sum_u J_ug
  +N^(-1)sum_(u!=v)(J_uh)(J_vh)

 =N^(-1/2)A_dg
  +(2/N)sum_(e in E_d)K_e(h tensor h),               (2.5)
```

where

```text
E_d={{u,v}:u,v in W_d,u!=v},
M=|E_d|=binom(N,2).                                  (2.6)
```

The two terms in (2.5), denoted `q_d^(1)` and `q_d^(2)`, are orthogonal,
and

```text
||q_d^(1)||_2^2=N^(-1)||g||_2^2,

||q_d^(2)||_2^2=2(N-1)N^(-1)sigma^4.                (2.7)
```

Their sum reproduces R-438's fourth identity:

```text
||q_d||_2^2
 =2sigma^4+N^(-1)(||h||_4^4-3sigma^4).              (2.8)
```

The top form is an `L2` contraction in every role:

```text
|Lambda_d(f_0,...,f_(r-1))|
 <=product_i||f_i||_2.                               (2.9)
```

Expanding (0.3) with `q_d=q_d^(1)+q_d^(2)` and using (2.7)--(2.9) proves

```text
K_d=Lambda_d(q_d^(2),...,q_d^(2))
       +O_(r,h)(N^(-1/2)).                           (2.10)
```

This is a uniform finite-depth estimate.  It uses no unproved `2r`-th
moment bound: only the certified fourth identity controls the `L2` norms
in (2.9).

---

## 3. Pair cochannels, posterior blocks, and partial traces

### 3.1 The one-cell posterior is completely rigid

Let

```text
P_(a,d)=C_(a,d)^*C_(a,d).                            (3.1)
```

R-442 gives

```text
C_(a,d)J_u=J_u^(tensor s)C_(a,0),
C_(a,d)^*J_u^(tensor s)=J_uC_(a,0)^*.                (3.2)
```

Therefore

```text
P_(a,d)J_u=J_uP_(a,0),
P_(a,0)=C_(a,0)^*C_(a,0).                            (3.3)
```

The persistent one-cell sum is a reducing sector for the self-adjoint
posterior.  Combining (2.5) with (3.3) gives the exact energy split

```text
<q_d,P_(a,d)q_d>
 =N^(-1)<g,P_(a,0)g>
  +<q_d^(2),P_(a,d)q_d^(2)>.                         (3.4)
```

Thus no one-cell residual is hidden in the degree-`2r` obstruction.

### 3.2 The matched pair partial trace

For one edge `e={u,v}`, define the remote matched-pair isometry

```text
L_(a,e)=tensor_(i!=a)K_e,                            (3.5)
```

with the tensor legs reordered so that the two line copies are grouped by
base address when necessary.

The `2r` cells consisting of the complete role line at `u` and the
complete role line at `v` have law

```text
lambda tensor lambda.                                (3.6)
```

Indeed, before taking the newest row limit, the two cells in `eta_d` have
the product marginal `mu tensor mu`; applying the same deterministic row
of powers of `T` to the two independent coordinates gives the tensor
product of the two finite graph laws.  Passing to the selected ordinary
or ultrafilter limit gives (3.6).  Consequently

```text
L_(a,e)^*C_(a,d)K_e
 =tau_e(C_(a,0) tensor C_(a,0)),                     (3.7)
```

where `tau_e` is only the canonical reorder of the remote tensor legs.

Put

```text
R_e=(I-L_(a,e)L_(a,e)^*)C_(a,d)K_e.                 (3.8)
```

Pythagoras and (3.7) give the exact posterior compression

```text
K_e^*P_(a,d)K_e
 =P_(a,0) tensor P_(a,0)+R_e^*R_e.                  (3.9)
```

This formula is important in both directions.  The base posterior gives
a **lower**, not an upper, bound on the two-cell posterior block.  The
positive remainder is collective information about the target pair
available outside the two aligned remote lines.  Neither proper role
marginals nor the one-cell forward identity makes it zero.

For different address tuples, define the full block tensor

```text
CalC_(e_0;e_1,...,e_s)
 =(tensor_(j=1)^sK_(e_j)^*)C_(a,d)K_(e_0).           (3.10)
```

Equation (3.7) determines only the diagonal

```text
CalC_(e;e,...,e)=tau_e(C_(a,0) tensor C_(a,0)).      (3.11)
```

The blocks with at least two distinct edge addresses are the first
uncontrolled incidence coefficients.

### 3.3 Flat pair compression

Let

```text
CalK_d:ell2(E_d) tensor(H_0 tensor H_0)->H_d,
CalK_d(delta_e tensor xi)=K_exi.                     (3.12)
```

By (2.3), `CalK_d` is an isometry.  If `sigma>0`, put

```text
xi=(h tensor h)/sigma^2,
z_d=M^(-1/2)sum_e delta_e tensor xi,                 (3.13)
```

so `||z_d||=1`, and define

```text
CalC_(a,d)
 =(CalK_d^*)^(tensor s)C_(a,d)CalK_d,

CalP_(a,d)=CalK_d^*P_(a,d)CalK_d.                    (3.14)
```

Then

```text
q_d^(2)=c_N sigma^2 CalK_dz_d,
c_N=(2/N)sqrt(M)=sqrt(2(N-1)/N),                     (3.15)
```

and (2.10) becomes (0.8)--(0.9).  Expanding the flat address vector gives

```text
omega_d
 =M^(-r/2)sum_(e_0,...,e_s)
   <CalC_(e_0;e_1,...,e_s)xi,xi^(tensor s)>.         (3.16)
```

Let

```text
Phi_h=Delta_lambda(h,...,h)
     =<C_(a,0)h,h^(tensor s)>.                       (3.17)
```

The `M` diagonal summands in (3.16), using (3.11), contribute exactly

```text
omega_d^diag=M^(1-r/2)Phi_h^2/sigma^(2r).            (3.18)
```

Restoring the factor in (3.15), their contribution to `K_d` is

```text
(2/N)^r M Phi_h^2
 =2^(r-1)(N-1)N^(1-r)Phi_h^2.                        (3.19)
```

This always tends to zero for `r>=5`.  The unresolved issue is not the
matched pair posterior; it is cancellation or concentration in the
`M^r-M` off-diagonal blocks of (3.16).

Finally,

```text
|omega_d|^2
 <=||CalC_(a,d)z_d||_2^2
 <=<z_d,CalP_(a,d)z_d>.                              (3.20)
```

A posterior norm bound strictly below one therefore gives only a bound
strictly below one.  It supplies no factor tending to zero with `d`.

---

## 4. The R-425 conditional square

Disintegrate the block joining at target `a` as

```text
eta_(d+1)(dx,dy)=eta_d(dx)kappa_x(dy),
y in (X^(W_d))^s.                                    (4.1)
```

On centered spaces, `C_(a,d)^*` sends a remote test to its conditional
expectation given `x`.  Delete the anchor after taking two conditionally
independent remote arms:

```text
rho_(a,d)(dy^0,dy^1)
 =int kappa_x(dy^0)kappa_x(dy^1)deta_d(x).           (4.2)
```

This is precisely the R-425 conditional-square joining, now with each of
the `2s` roles a complete `eta_d` block.  Every proper block-role marginal
is product.

Let

```text
v_d=CalK_dz_d in H_d,
u_d=v_d^(tensor s).                                  (4.3)
```

Then

```text
chi_d
 :=int u_d(y^0)u_d(y^1)drho_(a,d)
  =||C_(a,d)^*u_d||_2^2.                             (4.4)
```

Because every factor `v_d` is centered, (4.4) is the full top
`2s`-block coefficient of `rho_(a,d)`.  Cauchy--Schwarz in the two
orientations gives the exact pair of estimates

```text
|omega_d|^2
 <=<v_d,P_(a,d)v_d>,

|omega_d|^2
 <=chi_d.                                            (4.5)
```

Equivalently, before normalizing the pair component,

```text
|Lambda_d(q_d^(2),...,q_d^(2))|^2
 <=||q_d^(2)||_2^2
   ||C_(a,d)^*(q_d^(2))^(tensor s)||_2^2.            (4.6)
```

Thus a nondecaying all-fiber-two coefficient forces a nondecaying
R-425-square top response.  This is useful structure, but it is not order
descent.  The response in (4.4) is itself a `2s`-role top interaction, and
R-448 shows that repeated conditional squares may remain nonzero while
their strength decays arbitrarily fast.  No qualitative mixing statement
gives a positive lower bound on that strength.

The two squares must not be confused:

```text
P_(a,d)=C_(a,d)^*C_(a,d)                             (4.7)
```

is the target posterior obtained by conditionally replicating the target
over the complete remote coalition, while

```text
C_(a,d)C_(a,d)^*                                    (4.8)
```

is the complete-arm operator represented by the proper-product R-425
joining (4.2).  Formula (4.5) records both orientations without identifying
them.

---

## 5. Hard, soft, and unattained norm one

### 5.1 Equality gives deterministic common data

Let `C:H->K` be any cochannel arising from conditional expectation and
`P=C^*C`.  If a unit vector `f` satisfies

```text
Pf=f,                                                 (5.1)
```

then

```text
||Cf||_2=||f||_2.                                    (5.2)
```

Equality in the conditional-expectation contraction says

```text
f(X_a)=E(f(X_a)|X_(-a))                              (5.3)
```

almost surely.  Hence `f(X_a)` is measurable from the complete remote
coalition: it is a deterministic common factor across the cut
`a|-a`.  Conversely every square-integrable common factor gives (5.1).
For a positive contraction, attainment of operator norm one also produces
a vector in the one-eigenspace, so these formulations agree.

This common datum may be a private secret of all `s` remote roles and need
not be measurable from any proper subcoalition.  Hard parity is the basic
example, so (5.3) is not by itself a contradiction to proper marginals.

There is nevertheless an exact implication for the pair sector.  Suppose
`P_(a,0)h=h` and `||h||_2=1`.  In (3.7), the matched projection of
`C_(a,d)K_e(h tensor h)` already has norm one.  Since the full cochannel is
a contraction, its orthogonal leakage must vanish:

```text
C_(a,d)K_e(h tensor h)
 =L_(a,e)(C_(a,0)h tensor C_(a,0)h).                 (5.4)
```

Different edges have orthogonal images.  Therefore

```text
Lambda_d(q_d^(2),...,q_d^(2))
 =(2/N)^r binom(N,2)Phi_h^2.                         (5.5)
```

Together with (2.10), this is `O(N^(-1/2)+N^(2-r))`.
If additionally `h^2=1`, the one-cell term in (2.5) vanishes and (5.5) is
the exact full answer.

Thus the attained hard direction does not create a persistent
all-fiber-two obstruction.  It diagonalizes the pair address instead.
This statement concerns the hard vector itself; the mere existence of one
hard vector does not decompose every other quadratic response.

### 5.2 A strict gap is only a constant estimate

If

```text
||P_(a,d)||<=theta<1,                                (5.6)
```

then (3.20) gives

```text
|omega_d|<=sqrt(theta).                              (5.7)

```

There is no `d`-dependent factor.  A gap for the base posterior is even
weaker.  Equation (3.9) says that the pair block contains
`P_(a,0) tensor P_(a,0)` plus an uncontrolled positive leakage, and the
persistent one-cell identity (3.3) implies

```text
||P_(a,d)||>=||P_(a,0)||                             (5.8)
```

at every depth.  Conditional squaring changes the joining and squares
soft singular values; it does not make (5.7) an estimate on the original
depth sequence.

### 5.3 Norm one can be unattained

Take the countable product of noisy-parity laws with coefficients

```text
0<rho_k<1,       rho_k->1.                           (5.9)
```

On a nonempty finite Walsh set `A`, the cochannel singular value is

```text
product_(k in A)rho_k,                               (5.10)
```

so `||P||=1` but no vector attains norm one and there is no deterministic
common factor.  For the fixed coordinate mode `h=e_k`, the parity-tower
calculation in Section 7 gives

```text
K_d=2^(r-1)(N-1)N^(1-r)rho_k^2 ->0.                 (5.11)
```

The convergence is even uniform over `k` in this tested mode.  Thus the
standard unattained-norm-one stress defeats a spectral-gap dichotomy but
does not defeat the address-decay mechanism.  It also does not prove that
an arbitrary physical pair cochannel has that mechanism.

---

## 6. A soft-posterior countermodel to every origin-free estimate

This section proves that a soft posterior, proper block marginals, and the
exact iid low-moment law do not imply `K_d->0`.

Let `mu` be an atomless bounded probability law carrying a real centered
unit-variance variable `h`.  On

```text
Z_N=(X^N,mu^N)                                       (6.1)
```

put

```text
S_N=N^(-1/2)sum_(u<N)h(x_u),
q_N=S_N^2-1.                                         (6.2)
```

Choose a median `m_N` of the continuous law of `q_N` and set

```text
F_N=1_(q_N>=m_N)-1_(q_N<m_N).                        (6.3)
```

Then `F_N` is centered, `F_N^2=1`, and

```text
c_N=<q_N,F_N>>0.                                     (6.4)
```

For example one may take a bounded continuous symmetric law for `h`.
The central limit theorem and uniform boundedness of `E S_N^4` give

```text
c_N->E[(G^2-1)sign(G^2-med(G^2))]>0,                (6.5)
```

where `G` is standard Gaussian.  Only this elementary stress uses a CLT;
it is not used anywhere in the physical hierarchy.

Fix `0<alpha<1` and define a law on `Z_N^r` by

```text
dlambda_N/d(mu^N)^r
 =1+alpha product_(i<r)F_N(z_i).                     (6.6)
```

It is positive and normalized.  Integrating any one role kills the top
term, so every proper role marginal is product.  On centered functions its
cochannel and posterior are exactly

```text
C_Ng=alpha<g,F_N>F_N^(tensor s),

P_N=alpha^2 |F_N><F_N|,
||P_N||=alpha^2<1.                                   (6.7)
```

Nevertheless

```text
Delta_(lambda_N)(q_N,...,q_N)
 =alpha c_N^r ->alpha c_infinity^r>0.                (6.8)
```

The marginal complete sum also has the exact iid fourth identity

```text
E S_N^4=3+N^(-1)(E h^4-3),                           (6.9)
```

the same scalar formula used in R-438.

This countermodel is deliberately not claimed to arise from powers of one
transformation.  Its collective feature `F_N` changes with `N`, and its
cochannel does not satisfy the persistent single-cell forward identity
(3.2).  It proves the precise negative statement needed here: no argument
using only proper block productness, Gaussian low moments, positivity, and
a uniform strict posterior gap can control the flat pair coefficient.

At the Hilbert level (6.7) maps the flat collective quadratic direction
directly to its `s`-fold product.  It is the off-diagonal address coherence
whose absence must be derived from one-`T` origin, not from the scalar
posterior norm.

---

## 7. Exact hard/noisy-parity tensor-tower calculation

Let

```text
W_r={x in F_2^r:sum_(i<r)x_i=0},
CalW_d=W_r^(tensor d) subset F_2^(W_d).               (7.1)
```

Give `CalW_d` Haar measure and write the cell signs as

```text
X_u=(-1)^(x_u).                                      (7.2)
```

The depth-`d+1` code is `W_r tensor CalW_d`.  Its `r`
slabs have marginal law `CalW_d`, and every proper family of slabs is
product.  The dual distance of `CalW_d` is `r`: equivalently, every set of
fewer than `r` cells is independent.  This also follows directly from the
subcritical-cell lemma.

For one slab,

```text
S_a=N^(-1/2)sum_u X_(a,u),
q_a=S_a^2-1=(2/N)sum_(e={u,v})X_(a,u)X_(a,v).        (7.3)
```

For an `r`-tuple of edges `(e_a)`, let `F` be the binary array whose
`a`th slab row is the incidence vector of `e_a`.  Haar character
orthogonality gives

```text
E product_(a<r)X_(a,e_a)
 =1_(F in (W_r tensor CalW_d)^perp).                 (7.4)
```

### Lemma 7.1 (two-point rows have only the diagonal syndrome)

If every row of `F` has weight two, then

```text
F in (W_r tensor CalW_d)^perp
iff e_0=e_1=...=e_(r-1).                             (7.5)
```

#### Proof

For `c in CalW_d`, put

```text
z_a=<1_(e_a),c> in F_2.                              (7.6)
```

Orthogonality of `F` to every `w tensor c`, `w in W_r`, says that
`z=(z_a)` lies in `W_r^perp`, hence is constant.  Therefore

```text
1_(e_a)+1_(e_b) in CalW_d^perp                       (7.7)
```

for all `a,b`.  The left side has weight at most four.  Since `r>=5` and
the dual distance is `r`, it must be zero, so all edges agree.  Conversely,
if all rows equal one edge vector, then

```text
F=1_r tensor 1_e
```

is orthogonal to `W_r tensor CalW_d` because `1_r in W_r^perp`.  QED.

Equations (7.3)--(7.5) leave exactly `M=binom(N,2)` summands and prove

```text
K_d
 =(2/N)^r binom(N,2)
 =2^(r-1)(N-1)/N^(r-1).                              (7.8)
```

This gives the exact depth recursion, for `d>=1`,

```text
K_(d+1)/K_d
 =r^(-(r-1)){(r^(d+1)-1)/(r^d-1)}
 ->r^(2-r).                                          (7.9)
```

Now multiply every hard cell by an independent sign of mean `tau`.
The base `r`-line parity coefficient is

```text
rho=tau^r.                                           (7.10)
```

Every surviving configuration in Lemma 7.1 contains `2r` distinct cells,
so its noise expectation is

```text
tau^(2r)=rho^2.                                      (7.11)
```

Thus the noisy formula is

```text
K_d(rho)
 =rho^2 2^(r-1)(N-1)/N^(r-1).                       (7.12)
```

For reference, exact values at the first arity are

```text
r=5,d=1: 64/625       =0.1024,
r=5,d=2: 384/390625   =0.00098304,
r=5,d=3: 1984/244140625=0.000008126464.              (7.13)
```

An exhaustive enumeration of the `2^16` words of
`W_5 tensor W_5` gives `0.10239999999999104`, agreeing with `64/625`.
The proof (7.5), rather than this finite check, establishes every depth.

The tensor tower is an abstract stress for the hierarchy identities.  It
is not asserted to be an off-diagonal cluster tower of one mixing
automorphism.  What it shows is exact: hard secrets, strict noisy secrets,
and unattained norm-one products all have diagonal pair-address support
and hence do not obstruct the `2r`-th moment.

---

## 8. One-transformation provenance and the exact frontier

The physical additive grid gives more than the countermodel of Section 6:

1. each persistent cell line has the same base joining `lambda`;
2. two fixed persistent cell lines have the tensor law
   `lambda tensor lambda`;
3. the one-cell cochannel has the exact forward and adjoint identities of
   R-442;
4. the complete-grid polynomial is invariant under permutations of its
   finite scale variables before the ordered limits are taken.

Items 1--3 prove every diagonal and one-cell formula in this note.  They
do not determine (3.10) when the pair addresses differ from role to role.
Item 4 proves the scalar fourth law and the R-446 moment range, but a
simultaneous permutation of scale axes preserves the equality relation
between role addresses.  It does not rematch the `M^r-M` off-diagonal
edge tuples.

### 8.1 Why the dynamic zero face does not kill pair leakage

It is tempting to apply R-151 to the two-cell factor

```text
pi_e:Omega_d->X^2,
pi_e(x)=(x_u,x_v),
K_e(f tensor g)=(f tensor g)o pi_e.                  (8.1a)
```

The exact graph calculation shows where this works and where it stops.
Write the newest outer graph map as

```text
G_mz=(S_(d-1)^(p_i(m))z)_(i<r).                     (8.1b)
```

If both endpoints lie in the literal zero face,

```text
e={(0,u'),(0,v')},                                   (8.1c)
```

then

```text
pi_e G_m=pi_(e').                                    (8.1d)
```

R-151 therefore propagates the **whole** lower pair channel into the zero
face.  In particular it propagates any lower pair leakage as well; it does
not prove `R_e=0`.  Repeating (8.1d) merely strips a common zero prefix from
the two addresses.

At their first divergent outer letter, say

```text
e={(i,u'),(j,v')},       i!=j,                        (8.1e)
```

the composition is instead

```text
pi_eG_m(z)
 =(T^(p_i(m))x_(u'),T^(p_j(m))x_(v')).               (8.1f)
```

After a common diagonal normalization this becomes

```text
(x_(u'),T^(p_j(m)-p_i(m))x_(v')),                    (8.1g)
```

not the identity on any fixed pair factor.  The exact R-151 input

```text
pi_0G_m=id                                            (8.1h)
```

has disappeared.

Mixing of `T tensor T` does not repair (8.1g).  It controls correlations of
fixed functions in the isolated product pair system.  The R-151 reduction
requires weak pullback against arbitrary tests on the **complete** source
array and an exact fixed-face pullback for the old component.  Although
`(x_(u'),x_(v'))` has marginal `mu tensor mu`, the rest of `eta_(d-1)` may
encode a top secret about that pair.  Pairwise productness supplies no
conditional independence from the complement.

One may build a separate ordered hierarchy from

```text
(X^2,mu^2,T tensor T).                                (8.1i)
```

It has a literal zero face, and its base row joining is
`lambda tensor lambda`.  This recovers exactly the matched partial trace
(3.7).  What is missing is that the isolated pair hierarchy be a reducing
factor of the full array hierarchy.  Its inclusion gives the projection
in (3.7), while the orthogonal component is precisely `R_e` in (3.8).
Declaring that component zero would assume the desired two-particle
dynamic reduction.

If `K_d` failed to decay, (4.4)--(4.6) would give a nonzero top response in
the R-425 conditional square.  At finite grid scales this response can be
written as an ordinary larger separated orbit diagram of the same `T`.
It is nevertheless a moving quadratic block test, and its arity is larger.
Applying twofold mixing to it would require a uniform moving-test estimate
not supplied by qualitative mixing.

Accordingly the new closing statement is the following.

### Physical pair-flat vanishing statement

For every bounded centered base observable `h` and every target role,

```text
<CalC_(a,d)z_d,z_d^(tensor(r-1))> ->0.               (8.2)
```

Here every symbol in (8.2) is fixed by (3.12)--(3.14) from the literal
ordered one-`T` hierarchy.  By (0.8), (1.5), and (2.10), (8.2) proves the
physical Gaussian moment theorem at degree `2r`.  It is strictly more
specific than saying that arbitrary pairwise-independent joinings are
product: it asks only for a flat quadratic coefficient of an additive
off-diagonal grid.  None of the certified identities above proves it.

The possible mechanisms are now sharply separated.

```text
matched pair addresses        exact C_0 tensor C_0, decay N^(2-r);
one-cell quadratic diagonal   exact P_0, decay N^(-1/2);
R-425 square                  exact positive upper certificate;
hard attained modes           exact address diagonalization;
off-diagonal pair addresses   first uncontrolled one-T coherence.
```

---

## 9. Quantifier and circularity audit

1. The arity hypothesis is exactly `r>=5`; it is used to make every union
   of two pair addresses a proper cell family and in the dual-distance
   argument.  R-425 can first lift a hypothetical order-three or
   order-four defect to arity six.
2. `N=r^d` is the physical word count at one fixed depth.  No estimate
   assumes a quantitative mixing rate or exchanges two moving row limits.
3. All cochannels are those of the literal `eta_(d+1)` joining.  The base
   posterior is not silently substituted for the block posterior.
4. Formula (3.9) explicitly retains the positive leakage; deleting it
   would assume the desired two-particle propagation theorem.
5. The conditional-square law in Section 4 is used only in its correct
   Markov orientation.  Its nonzero response is not called a lower-order
   correlation.
6. Attained norm one is separated from supremal norm one.  No compactness
   of a standard-space cochannel is assumed.
7. The Section 6 law is an adversarial abstract model, not a claimed
   one-`T` counterexample.  The Section 7 tower is likewise a symbolic
   stress, not temporal provenance.
8. Bounded `h` is enough for every formula.  The only depth-uniform norm
   used in reducing (0.3) is the certified fourth moment from R-438.
9. Signed integer times cause no change: finite grid unfolding uses only
   commutativity of integer powers, and invertibility permits negative
   exponents.
10. Proving (8.2) would advance one moment order, not by itself prove all
    orders or unrestricted multiple mixing.  No such stronger conclusion
    is claimed.

**Status.**  Completed exact typed reduction of the first
all-fiber-two sector, its posterior and R-425 conditional-square formulas,
the hard equality case, an origin-free soft-posterior countermodel, and the
hard/noisy-parity all-depth calculation.  The surviving step is the
one-`T` flat off-diagonal pair-address vanishing statement (8.2).
