# R-704 — one-source response tightness after majority escape

## 0. Verdict

Fix a least failed order `r` and the literal arbitrary signed row quantifier

```text
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

This note does **not** prove the missing one-source localization theorem and
does not produce a counterexample to multiple mixing.  It gives four exact
conclusions.

1. The depthwise complete injective response can be encoded as a signed
   charge on physical histories, cuts, and addressed payloads, but the
   charges are not projective merely because the joining laws are.  Deleting
   one address coordinate identifies only the constant-letter sector.  Its
   total normalized response is

   ```text
   r^(1-r) times the preceding-depth response,         (0.2)
   ```

   not the full response.  A nonconstant letter has no canonical
   lower-depth coefficient image, and coordinate deletion can destroy
   complete-address injectivity.

2. The natural signed response charges have no uniform total-variation
   bound.  The one-matrix Hilbert--Schmidt estimate permits variation of
   order `N_d`, although the scalar response is bounded.  Squared-coefficient
   probability laws discard the phase and can give asymptotically zero mass
   to a response-bearing flat field.  Thus neither Prokhorov nor
   Yosida--Hewitt can be applied before a new response-weighted uniform
   integrability estimate has been proved.

3. R-699's majority compiler can be put into **one fixed stationary mixing
   source and one fixed positive proper-product joining**.  All stage blocks
   coexist as independent payload tracks.  The finite-track factors form an
   exact equivariant projective tower; the forward and reverse conditional
   channels reduce those factors; the hard signs, one-matrix bounds, complete
   injective count, and limit `(2/pi)^r` all survive.  Nevertheless the
   depth-`d` response is exactly orthogonal to every fixed finite-track
   payload algebra.  The target cut may be kept fixed, so the escape is not
   hidden in a moving cut.

4. The compiler stops at the exact origin boundary.  Its projective maps
   drop an independent payload track; they are not the literal coordinate
   faces of an ordered address grid.  The direct majority density has a
   nonzero internal-face projection, so it cannot simply be inserted as a
   fresh face-invisible layer.  Moreover the common source is Bernoulli:
   along every signed pairwise-separated row its off-diagonal graph joining
   tends to the product, not to the hard compiler joining.  Hence the
   compiler is not an ordered one-`T` hierarchy.

The strongest conclusion is therefore a sharp frontier, not a solution:

> **One-source response-tightness frontier.**  For the particular complete
> injective pair mask produced by one fixed bad row, prove that a nonzero
> response has a uniformly positive compression to one fixed finite
> face-word/addressed-payload algebra and one fixed physical cut.  Ordinary
> face projectivity, shift covariance, qualitative mixing, separability of
> the common source, positivity, and the one-matrix budget do not themselves
> supply this assertion.

R-151 supplies an additional warning inside the genuine one-`T` hierarchy:
its cochannel has orthogonal new-layer vectors and witnesses with one fixed
nonzero matrix coefficient.  Thus literal graph origin and face reduction
do not make the whole channel compact.  What remains possible, and is not
decided here, is that the **specific normalized complete injective mask** has
an origin-sensitive compactness property unavailable to arbitrary channel
vectors.

The algebraic compiler works for every `r>=3`.  The registered physical
quadratic/rematching application remains in its established range `r>=5`.

---

## 1. The physical response as a charge

Put

```text
W_d=[r]^d,                 N_d=r^d,
E_d=binom(W_d,2),          M_d=binom(N_d,2),
O=[r] times {0,1}.                                  (1.1)
```

Fix one physical target cut and one normalized cell-pair payload `xi`.  The
pair compression of the cochannel is one contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)).             (1.2)
```

Write its scalar entries as

```text
c_d(e_0,...,e_(r-1)).                                (1.3)
```

For an oriented complete history

```text
phi:O->W_d                                             (1.4)
```

let `e_i(phi)` be the unordered pair formed by the two occurrences of role
`i`.  The physical endpoint retains only injective `phi` and has response

```text
D_d=N_d^(-r) sum_(phi injective)c_d(e(phi)).          (1.5)
```

Let `S` be any finite cut/equality/rematching state set used in the
decomposition.  Attach to `phi` its state, its address letters

```text
theta_q(phi):O->[r],             1<=q<=d,             (1.6)
```

and the addressed payload blocks selected by its role edges.  On this
finite-at-depth transcript space define the signed response charge

```text
Theta_d({phi})=N_d^(-r)c_d(e(phi)).                   (1.7)
```

If states split the coefficient table, add the state tag and the
corresponding summand.  Then

```text
Theta_d(total)=D_d.                                  (1.8)
```

This is the exact response-bearing charge.  A uniform probability on
histories, a squared-coefficient law, or an invariant occupation law is a
different object and cannot replace (1.7) without an inequality which
retains (1.8).

### 1.1 Finite cuts are not the main compactness issue

If

```text
D_d=sum_(s in S)D_(d,s),             |S|<infinity,   (1.9)
```

and `|D_d|>=epsilon` along a subsequence, then for each such `d` some state
has `|D_(d,s)|>=epsilon/|S|`.  A finite pigeonhole gives one fixed state on
a further subsequence.  This step is legitimate.

It does not fix the labeled history or payload.  A one-state automaton can
still have a nonatomic branching law, and the unit payload directions can
still be orthogonal.  This is exactly the distinction exposed by R-699.

### 1.2 The signed charges are not uniformly variation bounded

The contraction gives

```text
sum_(e_0,...,e_(r-1))|c_d(e_0,...,e_(r-1))|^2<=M_d. (1.10)
```

Every unordered edge tuple has at most `2^r` oriented lifts.  Since there
are at most `N_d^(2r)` injective maps, Cauchy--Schwarz yields only

```text
||Theta_d||_TV
 <=N_d^(-r) N_d^r (2^r M_d)^(1/2)
 <=2^((r-1)/2)N_d.                                  (1.11)
```

The right side diverges.  The scalar total in (1.8) remains bounded because
of cancellation or coherent phase alignment, but bounded scalar totals do
not compactify signed measures.

The energy measure

```text
E_d({phi}) proportional |c_d(e(phi))|^2              (1.12)
```

is positive and bounded after Hilbert--Schmidt normalization, but it has
forgotten the linear functional in (1.8).  In the majority compiler the
sum of squared selected coefficients is only order one while the permitted
Hilbert--Schmidt budget is order `N_d^2`; normalized energy therefore sees
asymptotically no mass although the linear response stays positive.

Yosida--Hewitt becomes relevant only after a uniformly variation-bounded
response charge has been obtained.  Formula (1.11) shows that this is itself
part of the missing theorem in the signed case.

---

## 2. Why face projectivity does not project the response

Let `psi:O->W_d` be injective.  For each `a in [r]`, prepend one constant
letter and put

```text
phi_a(o)=(a,psi(o)).                                  (2.1)
```

The maps `phi_a` remain injective.  Literal face projectivity and diagonal
invariance give, for the canonical pair payload and the same cut,

```text
c_(d+1)(e(phi_a))=c_d(e(psi)).                       (2.2)
```

But `N_(d+1)=rN_d`.  Summing the `r` constant extensions in the new
normalization gives

```text
sum_(a<r)N_(d+1)^(-r)c_(d+1)(e(phi_a))
 =r^(1-r)N_d^(-r)c_d(e(psi)).                        (2.3)
```

Thus the constant-letter transition has mass

```text
a_r=r^(1-r)<1.                                       (2.4)
```

This is the exact R-499 constant-coordinate factor.  It is a sub-Markov
piece, not conservation of the whole response charge.

For a nonconstant new letter, deleting that coordinate may identify two
complete occurrence words.  The truncated map can leave the injective
sector.  Even when it remains injective, its pair blocks generally belong
to a different Hoeffding grouping or occurrence matricization, and face
projectivity of the probability law supplies no equality between the two
scalar cochannel entries.  The dynamic R-151 identities control literal
face embeddings; they do not turn every rematricized exceptional history
into a lower-depth entry.

Consequently there is no map `q_d` for which the physical data currently
prove

```text
(q_d)_*Theta_(d+1)=Theta_d.                           (2.5)
```

Renormalizing the constant sector by `a_r^(-1)` does not repair (2.5); it
throws away the nonconstant sector which R-499/R-502 identify as the only
possible survivor.

### 2.1 A probability law can be projective while its tests move

For every literal face `pi`, the joining measures satisfy

```text
pi_*eta_(d+1)=eta_d.                                 (2.6)
```

This transfers a fixed bounded test `F` by pullback:

```text
int F d eta_d=int F o pi d eta_(d+1).                (2.7)
```

The complete injective selector, its normalization, its changing edge
blocks, and its rematching cut are not the pullback of one fixed `F`.
Equation (2.7) therefore does not imply tightness of (1.7).  Replacing the
moving tests by a weak limit is exactly the weak--weak pairing error: weak
convergence of measures is only useful against one fixed test family.

### 2.2 Qualitative mixing favors weak escape

On one fixed mixing source, for every centered `f,g`,

```text
<U_T^n f,g> ->0                    as |n|->infinity. (2.8)
```

Thus escaping translates are weakly null.  Every fixed finite-rank
projection kills them asymptotically, even though their norms remain one.
Qualitative mixing supplies no uniform estimate over a moving unit ball.
For products of moving readers, using (2.8) as a uniform block estimate
would already assume the higher-order conclusion under investigation.

Shift covariance says that the cochannel commutes with simultaneous time
translation.  It does not make the orbit of a centered unit vector strongly
precompact.  Hence neither covariance nor fixed-source separability is a
payload-tightness theorem.

---

## 3. Exact formulation of the missing tightness statement

Embed the physical face spaces into the ordered direct-limit Hilbert space
`H_infty`, and let `(P_k)` be increasing finite-rank projections whose
ranges are finite face-word/addressed-payload algebras and which converge
strongly to the identity.  A usable one-source localization theorem would
have to prove the following implication for the particular masks in (1.5):

```text
limsup_d |D_d|>=epsilon

 => there exist a fixed cut s, a fixed k, delta>0, and depths d_j
    such that the P_k-compressed s-sector response at d_j
    has modulus at least delta.                       (3.1)
```

Equivalently, on a countable transcript space with finite exhaustion
`K_k`, the response-bearing charges would need

```text
lim_(k->infinity) sup_j
 sum_(t notin K_k)|b(t)Theta_(d_j)(t)|=0.             (3.2)
```

for a fixed terminal response profile `b`.  Under a uniform variation
bound, (3.2) gives a fixed finite witness by the elementary localization
lemma of R-699/R-686.  Without (3.2), a generalized limit can be purely
finitely additive and still pair to one with a bounded accepting profile.

Weak compactness of the unit ball is insufficient.  If `u_d` is
orthonormal, then `u_d->0` weakly and every fixed finite-rank `P_k` satisfies

```text
||P_k u_d|| ->0,                                     (3.3)
```

while rank-one operators `|v_d><u_d|` can all have norm one.  A moving mask
paired with those operators retains unit response.  Strong compactness,
uniform integrability, a compact response operator, or an origin-specific
trace/nuclear estimate would be enough; none is registered for the full
injective sector.

---

## 4. A fixed-source projective majority tower

This section strengthens the abstract R-699 stress while retaining its
declared origin firewall.

### 4.1 One marginal system and one joining

For each sufficiently large `d`, put

```text
N_d=r^d,
L_d=largest odd integer <=N_d/2,                     (4.1)
```

and choose disjoint `U_d,V_d subset W_d`, each of size `L_d`.  Let

```text
A_d={-1,+1}^(W_d)                                    (4.2)
```

with Haar product law `mu_d`.  One time slice of the common marginal
alphabet is

```text
mathcal A=product_(d>=d_0) A_d,
mu_A=product_(d>=d_0)mu_d.                           (4.3)
```

Take

```text
X=mathcal A^Z,
mu=mu_A^(tensor Z),                                  (4.4)
```

and let `S` be the shift of the `Z` coordinate.  This is one fixed
Bernoulli, hence mixing, probability-preserving system.

For `x in A_d`, define the odd-block majorities

```text
M_(U_d)(x)=sign(sum_(u in U_d)x_u),
M_(V_d)(x)=sign(sum_(v in V_d)x_v),
A^(d)(x)=M_(U_d)(x)M_(V_d)(x).                       (4.5)
```

At one time and one track `d`, define an `r`-role law by

```text
d lambda_d/d(mu_d^r)
 =1+product_(i=0)^(r-1) A^(d)(x_i).                  (4.6)
```

Finally let `Lambda` be the product of `lambda_d` over every track `d` and
time `n in Z`.  This is one fixed joining on `X^r`.

Every `A^(d)` is a centered sign.  The density (4.6) is zero or two and
integrates to one.  Integrating any omitted role kills the interaction, so
every proper role marginal of `lambda_d`, and hence of `Lambda`, is the
corresponding product marginal.  On its support,

```text
A^(d)(x_0)=product_(i=1)^(r-1)A^(d)(x_i).            (4.7)
```

Thus the conditional expectation is hard on every track.  The joining
`Lambda` is invariant and mixing under the diagonal action of `S`, because
its time slices are iid with one-time law `product_d lambda_d`.

### 4.2 Exact factor projectivity and channel reduction

Let `X_<=k` retain only the tracks `d_0<=d<=k`, and let `Lambda_<=k` be the
corresponding joining.  Dropping track `k` gives equivariant factor maps

```text
pi_k:X_<=k->X_<k,
(pi_k^(times r))_*Lambda_<=k=Lambda_<k.              (4.8)
```

The track laws are independent.  Therefore the target conditional kernel
is the product of the track kernels, and both forward and reverse
conditional expectations reduce the old-track factor exactly.  In Hilbert
notation, with `J_k` the pullback,

```text
C_k J_k=J_k^(tensor(r-1)) C_(k-1),
C_k^* J_k^(tensor(r-1))=J_k C_(k-1)^*.              (4.9)
```

This is an exact stationary mixing, positive, proper-product projective
tower in one common source.  Its maps are payload-track factors, not the
coordinate-face maps of `[r]^d`; Section 6 audits this distinction.

### 4.3 The complete injective response survives unchanged

For odd `L`, put

```text
a_L=2^(-(L-1)) binom(L-1,(L-1)/2),
b_L=L a_L^2.                                        (4.10)
```

For every `u in U_d`, `v in V_d`,

```text
E[A^(d) x_u x_v]=a_(L_d)^2.                          (4.11)
```

All other pair coefficients vanish.  Hence the physical pair compression
on the `L_d^2` cross edges is a positive flat rank-one matrix.  Its sole
singular value is

```text
b_(L_d)^r<=1.                                        (4.12)
```

The joining is symmetric in the original roles, so (4.12) holds in every
original-role target cut.  Fix role zero once and for all below.

There are exactly

```text
2^r (L_d)_r^2                                       (4.13)
```

oriented complete injective histories with all role edges crossing
`U_d times V_d`.  Every one has coefficient `a_(L_d)^(2r)`, and every
other pair tuple has coefficient zero.  Therefore

```text
D_d
 =N_d^(-r)2^r(L_d)_r^2 a_(L_d)^(2r)
 =(2L_d/N_d)^r b_(L_d)^r [(L_d)_r/L_d^r]^2
 ->(2/pi)^r.                                        (4.14)
```

For all sufficiently large `d`, the exact lower bound

```text
D_d>2^(-(2r+2))                                     (4.15)
```

holds.  There is no signed cancellation.

### 4.4 Exact payload escape in the common source

Let

```text
v_d=L_d^(-1)sum_(u in U_d,v in V_d)x_(d,0,u)x_(d,0,v)
                                                               (4.16)
```

be the normalized flat pair direction at time zero.  Different tracks are
independent and centered, so both

```text
(A^(d))_d,             (v_d)_d                    (4.17)
```

are orthonormal sequences in the single space `L2(X,mu)`.  Their remote
hard products are likewise orthonormal in the remote tensor space.  If
`Q_k` is conditional expectation to the first `k` payload tracks, then

```text
Q_k A^(d)=Q_k v_d=0                    for d>k.       (4.18)
```

Thus every fixed finite-track algebra captures exactly zero of the later
responses.  More generally, (3.3) applies to every fixed finite-rank
payload projection.

On the positive response-charge level, all nonzero atoms at stage `d` have
the same mass

```text
w_d=N_d^(-r)a_(L_d)^(2r)=Theta(N_d^(-2r)),           (4.19)
```

while their number is of order `N_d^(2r)`.  After normalization by `D_d`,
the maximum atom tends to zero.  Tag every atom by its payload track `d`.
For the finite exhaustion by tracks at most `k`,

```text
p_d({track<=k})=0                     whenever d>k.   (4.20)
```

Every generalized limit on that countable payload sector is therefore
purely finitely additive.  The response profile is one on all accepting
atoms, so the pure component still evaluates it to one.  This is the exact
R-686 escape mechanism inside a single stationary source.

The cut is fixed throughout (role zero), and a finite history-state tag may
also be fixed or made periodic.  Neither finite-state recurrence nor cut
pigeonhole touches (4.18)--(4.20).

---

## 5. Comparison with the original R-699 compiler

The local atom formula and the response calculation are the same as R-699.
R-704 adds the following simultaneous structure:

```text
R-699 stage family                 R-704 fixed-source tower
-------------------------------   --------------------------------------
one finite joining per stage      one fixed joining Lambda on X^r
independent blocks may be joined  every block already coexists as a track
no temporal action required       one Bernoulli mixing shift S
stagewise positivity/privacy      global positivity and proper marginals
orthogonal direct sum suggested   exact finite-factor projective tower
moving hard/flat payload          exact zero projection to old track factors
same injective formula            same formula and limit (2/pi)^r.
```

This rules out an inference from “all stages live in one separable source”
or “the channels are equivariantly projective factors.”  It does not rule
out the stronger physical address-face or graph-origin theorem.

There is a useful payload-language qualification.  The cell sign inside
each finite majority block is always the same scalar function on a fair
sign.  What moves in the common Hilbert space is the addressed copy/track
and the collective majority direction.  Selecting the abstract scalar
formula `h(x)=x` is therefore not response tightness; the needed witness is
a fixed **addressed payload algebra** on which the physical cochannel mask
has nonzero mass.

---

## 6. Exact point where the compiler ceases to be a face hierarchy

### 6.1 Majority has a nonzero face projection

Let `U,V` be two odd blocks of size `L`, let

```text
A=M_U M_V,                                           (6.1)
```

and retain one cell `u in U` and one cell `v in V`.  Independence of the
blocks and the majority Fourier formula give

```text
E[A | X_u,X_v]=a_L^2 X_uX_v.                         (6.2)
```

This is nonzero.  If a literal address face contains such a cross edge in
every role, then pushing (4.6) to that face leaves the nonzero coefficient

```text
a_L^(2r) product_(i<r)X_(i,u_i)X_(i,v_i).            (6.3)
```

Thus the new majority interaction is not invisible to arbitrary internal
faces.  The independent stage/track construction does not satisfy

```text
pi_(q,a)* eta_(d+1)=eta_d                            (6.4)
```

for the physical coordinate restrictions by merely relabeling track `d`
as address depth `d`.  One would need a simultaneous recursive completion
of all the leaked coefficients.  Positivity of (4.6) and projectivity of
the track factors do not provide that completion.

Suppressing the leakage by retaining only pair monomials which are absent
from every face changes the full-entropy mask and destroys the direct
majority rank-one calculation.  No positive all-depth completion preserving
(4.14) is constructed here.

### 6.2 The joining is not an off-diagonal cluster

For fixed Bernoulli cylinder readers, a pairwise-separated signed row makes
their shifted time windows disjoint for all sufficiently large `m`.
Therefore, for every `r>=3`,

```text
(id,S^(p_1(m)),...,S^(p_(r-1)(m)))_*mu
   ->mu^r                                             (6.5)
```

along every arbitrary signed row satisfying (0.1).  Density extends the
cylinder calculation to all bounded tests.

But under `Lambda`,

```text
E_Lambda product_(i<r)A_i^(d)=1,                    (6.6)
```

whereas the product law gives zero.  Hence `Lambda` is not the cluster in
(6.5).  It is an invariant mixing joining **of** one mixing source, not a
joining generated by separated powers **from** that source.

This is the exact one-`T` firewall.  The compiler also supplies no literal
changing `P/Q` occurrence square.  It cannot be used as a dynamical
counterexample.

---

## 7. What the genuine one-`T` hierarchy already shows

R-151 works inside the actual ordered hierarchy generated by the same row.
It embeds the face Hilbert spaces into `H_infty` and constructs orthonormal
new-layer vectors `e_d` and remote witnesses `v_d` such that

```text
<C_infty e_d,v_d>=rho!=0,
<C_infty e_d,v_k>=0                    for d!=k.      (7.1)
```

The forward and adjoint face identities hold, and both sequences live in
successive orthogonal martingale layers.  Every fixed witness coefficient
vanishes by Bessel.  The positive channel has nonzero essential norm and is
not compact.

This is stronger origin evidence than an abstract track tower: even literal
one-`T` graph chronology and physical face reduction allow moving response
directions.  It is not a counterexample to (3.1), because `e_d,v_d` are
single-cell layer witnesses, not the complete injective pair aggregate
(1.5).  The original base defect also remains fixed elsewhere in that
hierarchy.

Therefore a proof of (3.1) cannot say merely that the common-source channel
or its positive square is compact.  It must exploit the exact complete
injective normalization, all simultaneous physical cuts, changing
rematching geometry, and one-row graph origin together.

---

## 8. Signed rows, arities, and exact remaining arrow

No positive-time chamber, chronological sorting, Cesaro replacement, or
density-one row is used.

* Equations (1.1)--(3.3) are combinatorial/operator statements for the
  original signed row and ordered hierarchy.
* The fixed-source compiler is algebraic for every `r>=3`.
* Equation (6.5) holds for arbitrary signed pairwise-separated rows because
  it depends only on disjointness of fixed cylinder windows.
* The R-494/R-499/R-502 physical pair-history package, and hence the intended
  use of (3.1), remains in the registered range `r>=5`.
* Nothing here closes `r=3,4` or imports the R-700 hard Walsh endpoint before
  a fixed physical hard line has been exposed.

The earliest global missing arrow after R-699 can now be stated without a
compactness euphemism:

```text
one fixed bad row + complete injective response limsup>0

  -- missing one-T response tightness -->

one fixed finite addressed-payload algebra and one fixed physical cut
carry a nonzero compressed response along one subsequence.             (8.1)
```

Only after (8.1) may finite rematching recurrence, soft/hard exposure, and
the R-700/R-697 hard contradiction be applied.  The common source, face
laws, and qualitative mixing do not make (8.1) a formal corollary; the
compiler and R-151 explain the two distinct escape mechanisms which any
proof must defeat.

---

## 9. Checker and status

The exact checker

```text
verify_r704_one_source_response_tightness.py          (9.1)
```

verifies:

* the majority Fourier coefficient for four odd block sizes;
* the exact flat pair norm, injective response rewrite, lower bound, and
  convergence samples for `r=3,...,7`;
* finite-atom positivity, every proper-role marginal, the hard relation,
  and a literal cross-edge coefficient;
* exact two-level payload-track projectivity and orthogonality;
* the oriented injective count and constant-face factor `r^(1-r)`;
* the nonzero internal-face majority projection (6.2);
* disjoint Bernoulli cylinder windows for signed/interlaced rows.

**R-704 status.**  Completed as a one-source response-tightness audit and a
strictly strengthened projective majority stress.  The generic compactness
route is rejected.  The physical origin-specific implication (8.1) remains
open; no universal multiple-mixing proof or dynamical counterexample is
claimed.
