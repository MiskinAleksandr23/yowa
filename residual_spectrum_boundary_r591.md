# R-591 — Pure-coalition residual spectrum and the singular eigenphase boundary

## 0. Verdict

This report pursues the no-new-resonance target isolated in R-589.  It
separates the invariant eigenvalue `1`, nontrivial diagonal eigenvalues,
product-density regularity, tensor rank, and genuine one-transformation
provenance.  The result is a real partial no-resonance theorem and an exact
boundary, not a full proof.

Let `r=s+1>=3` be a least failed order and let

```text
Phi_m(x)=(T^(p_0(m))x,...,T^(p_s(m))x),
lambda_m=(Phi_m)_*mu ->lambda,
delta_m=min_(i!=j)|p_i(m)-p_j(m)| ->infinity.           (0.1)
```

Write `S=T^(times r)` on `(X^r,lambda)`.  Every proper coordinate marginal
of `lambda` is product.  The exact conclusions are as follows.

1. **Every centered diagonal eigenvector is automatically a full-coalition
   secret.**  If

   ```text
   q o S=zeta q,       |zeta|=1,       Eq=0,             (0.2)
   ```

   then, for every proper role set `J`,

   ```text
   E_lambda(q | X_J)=0.                                  (0.3)
   ```

   Thus an atom cannot live in a lower face.  This is the compact-secret
   mechanism of R-098, here reproved directly for a centered eigenvector of
   the whole (possibly nonergodic) joining.  It uses lower-order mixing
   exactly, through the fact that `T^J` is mixing and has no eigenvectors.

2. **Eigenvalue one is a separate branch.**  It is the nonergodic component
   phase studied in R-123.  For the R-589 residual

   ```text
   v=N-E(N|I_lambda),                                    (0.4)
   ```

   one has `P_1v=0` identically.  New output resonance can therefore come
   only from `zeta!=1` atoms of `v` (or finite products of such atoms).

3. **Every nontrivial eigenmeasure is purely singular.**  If `zeta!=1` and
   `nu_q=q lambda`, then

   ```text
   nu_q perpendicular mu^r.                              (0.5)
   ```

   More generally, the absolutely continuous part of any diagonal
   eigenmeasure has an `L1(mu^r)` eigen-density for `T^(times r)`.  Mixing
   kills it at every `zeta!=1`; at `zeta=1` it can only be a scalar multiple
   of `mu^r`.  Consequently a nontrivial residual atom cannot have an `L2`,
   bounded, or finite algebraic-tensor **density** relative to the product
   law.

4. **Ergodic tensor rank one is completely excluded.**  Suppose `lambda`
   is ergodic and its eigenvector has an algebraic rank-one representative

   ```text
   q(x_0,...,x_s)=product_i g_i(x_i).                     (0.6)
   ```

   Ergodicity makes `|q|` constant.  The all-anchor convolution equations
   for the laws of `log|g_i|` force every factor modulus to be constant.
   After normalization, the eigenrelation gives the typed unit-phase law

   ```text
   product_i [(g_i o T)/g_i](x_i)=zeta        lambda-a.s. (0.7)
   ```

   R-105 excludes every nontrivial such relation from a genuine separated
   off-diagonal cluster; if all derivative phases are constant, mixing
   makes all `g_i` constant.  The homogeneous case is the R-099 norm-one
   theorem.  Hence an ergodic genuine cluster has no nonconstant rank-one
   diagonal eigenvector.

5. **Finite rank greater than one does not reduce to R-105.**  For every
   `M=2^k` there is an explicit ergodic proper-product joining of Bernoulli
   marginals with a unit `-1` eigenfunction having a one-time ambient
   Schmidt representative of rank `M`, with all coefficients
   `M^(-1/2)`.  It is a period-two Hadamard perfect secret.  A sharper
   period-three model has a rank-three rectangular representative but no
   nonconstant rank-one eigencharacter at all.  Exterior powers do not
   repair this: the eigenrelation holds only on the singular joining,
   while the ambient Schmidt ranges need not be shift invariant.  These
   joinings are not claimed to be off-diagonal clusters of powers of a
   mixing transformation.  They prove that rank-one collapse would have
   to use the literal one-generator origin, not finite rank or privacy
   alone.

6. **Every atom produces escaping finite-tensor approximate eigenvectors in
   the source.**  A fixed centered rank-one tensor detects the atom.  Its
   graph pullbacks have continuous Rajchman spectral measures converging to
   a measure with an atom at `zeta`.  Along a slow diagonal one obtains

   ```text
   F_j=normalize[1/L_j sum_(k<L_j) conjugate(zeta)^k
                    (product_i U^(p_i(m_j)+k)f_i-a_(m_j))],
   ||UF_j-zeta F_j||_2 ->0,
   L_j/delta_(m_j)->0.                                  (0.8)
   ```

   The diagonal can be chosen so that `F_j->0` weakly in the source.  This
   is the modulated analogue of the R-123 escape-to-one theorem; Corollary
   5.2 supplies the same legal lag ledger at every point of the circle.
   The compact-secret conclusion of R-098 supplies the zero weak shadow.
   The obstruction is norm escape: `||F_j||_2=1` but no nonzero source
   eigenvector survives.  Ordinary lower-order mixing supplies no uniform
   Rajchman bound for these moving vectors.

7. **The singularity is quantitatively necessary.**  The product tensor
   spectral measure is continuous, whereas the singular diagonal
   restriction has fixed atomic mass.  Any cyclic restriction/intertwining
   bound on arcs of radius `O(1/L)` must grow at least as

   ```text
   C_L^2 >= beta / tau({|arg(z conjugate(zeta))|<=K/L})
             ->infinity.                                  (0.9)
   ```

   A general `L2(lambda)` eigenfunction also has no canonical value on the
   product-null finite graph supports.  Only fixed finite rectangular
   approximants can be pulled back safely.

Hard and noisy parity, general period-`q` joinings, Rokhlin-tower
approximate eigenvectors in mixing zero-entropy systems, and one-fixed-source
mixing graph-factor limits all realize the surviving phenomena.  In
particular, a noisy period-`q` root has spectral law

```text
|rho|^2 delta_zeta +(1-|rho|^2)m_circle,                (0.10)
```

so its eigenphase is recovered only from the whole full-coalition process.

The full no-resonance assertion remains open.  What is now exact is that an
atom yields a rolewise norm-one phase **only after rank-one factorization**.
In general it yields a singular joint secret, outside R-099/R-105.  A
successful continuation must prove an origin-sensitive rank-one/compact
factorization theorem, or the modulated paired-row decay stated in Section
9.

---

## 1. Setup and automatic full-coalition secrecy

For `J subset {0,...,s}`, let `F_J` be the sigma-algebra generated by the
complete process coordinates in roles `J`.  If `J` is proper, its marginal
system is

```text
(X^J,mu^J,T^J),                                          (1.1)
```

which is mixing because `T` is mixing.  Conditional expectation onto
`F_J` intertwines the two Koopman actions:

```text
E_J(h o S)=(E_Jh) o T^J.                                (1.2)
```

### Theorem 1.1 (R-098 compact-secret mechanism, whole-joining form)

Let `q in L2(lambda)` satisfy (0.2).  Then (0.3) holds for every proper
`J`.

#### Proof

By (1.2), `E_Jq` is a `zeta`-eigenvector of the mixing product action
`T^J`.  If `zeta!=1`, a mixing action has no such nonzero eigenvector.  If
`zeta=1`, its invariant functions are constants, and the constant is
`Eq=0`.  Thus `E_Jq=0`.  QED.

This is stronger than time-zero Hoeffding degeneracy: no proper collection
of complete role processes has a nonzero linear prediction of `q`.
It is a direct reproof/application of R-098, not a new compact-secret
theorem.  The mild refinement in the formulation is that the argument is
recorded before ergodic decomposition and includes centered eigenvalue-one
vectors of a nonergodic joining.

If `lambda` is ergodic, every eigenvector has constant modulus.  A
normalized eigenvector therefore defines a compact rotation factor of the
diagonal joining.  Applying Theorem 1.1 to every nontrivial character of
that rotation factor shows that the entire eigenfactor is independent of
every proper role collection.  It is a perfect **joint** secret.

### 1.1 Eigenvalue one versus the R-589 residual

Let `P_1` be the invariant projection in `L2(lambda)`.  The eigenvalue-one
sector is exactly the diagonal invariant sigma-algebra.  A centered
`q=P_1q` is the nonergodic phase handled by the slow-selector theorem of
R-123; it need not be hard or rolewise factorized.

For the residual used in R-589,

```text
G=P_1N=E(N|I_lambda),       v=N-G.                      (1.3)
```

Orthogonal projection gives

```text
P_1v=0.                                                  (1.4)
```

Hence the resonance term in an independent convolution cannot be blamed on
a missed invariant component of `v`.  It is made from reciprocal or
higher product relations among nontrivial diagonal eigenvalues.

---

## 2. Exact product-density exclusion

For `q in L2(lambda)`, define the finite complex measure

```text
nu_q(A)=integral_A q dlambda.                            (2.1)
```

Use the convention `q o S=zeta q`.  Invariance of `lambda` gives

```text
S_*nu_q=conjugate(zeta) nu_q.                            (2.2)
```

### Theorem 2.1 (Lebesgue decomposition of an eigenmeasure)

Write the Lebesgue decomposition relative to the product law as

```text
nu_q=F mu^r+nu_s,       F in L1(mu^r),
nu_s perpendicular mu^r.                                (2.3)
```

Then the two terms separately satisfy (2.2).  Consequently:

```text
zeta!=1  => F=0;
zeta=1   => F is constant.                               (2.4)
```

#### Proof

The product action preserves `mu^r` and maps product-null sets to
product-null sets.  Thus the pushforwards of the absolutely continuous and
singular terms in (2.3) retain their respective types.  Uniqueness of the
Lebesgue decomposition and (2.2) make both terms eigenmeasures.

The density obeys

```text
F o S= zeta F                                           (2.5)
```

up to the harmless convention inverse.  Its modulus is invariant.  Since
`T^(times r)` is mixing and hence ergodic, `|F|` is constant.  If this
constant is positive, `F/|F|` is a unit-modulus eigenfunction of a mixing
system.  Such an eigenfunction is constant and its eigenvalue is one.
This proves (2.4).  QED.

### Corollary 2.2 (all regular nontrivial atoms close)

For `zeta!=1`, a nonzero eigenmeasure has no `L1`, `L2`, bounded, or finite
algebraic-tensor density with respect to `mu^r`.  In particular, if

```text
d(q lambda)/dmu^r
 =sum_(a=1)^M product_(i=0)^s f_(i,a)(x_i),             (2.6)
```

then the displayed density is zero `mu^r`-almost everywhere.

At eigenvalue one, the only possible absolutely continuous eigenmeasure is
`c mu^r`.  This term really can occur in a nonergodic mixture of the product
joining with a singular invariant joining, so it must not be silently set
to zero from the condition `Eq=0`: the singular part may cancel its total
mass.  If `lambda` itself is ergodic and nonproduct, however, invariance
forces `lambda perpendicular mu^r`; otherwise its absolutely continuous
component would be the ergodic product measure and ergodicity would give
`lambda=mu^r`.

There are two different meanings of “finite rank”:

```text
finite-rank density of q lambda relative to mu^r: excluded by Theorem 2.1;
finite-rank formula h=q lambda-a.s. on a singular support: not excluded. (2.7)
```

The second distinction is the subject of Sections 3--6.

---

## 3. Ergodic tensor rank one forces a typed norm-one phase

Assume in this section that `lambda` is ergodic and that a nonzero
eigenvector has the rank-one form (0.6), with measurable finite factors.
Ergodicity makes

```text
product_i |g_i(x_i)|=c>0                  lambda-a.s.   (3.1)
```

Every `g_i` is nonzero `mu`-almost surely.  Put

```text
Y_i=log|g_i|,
gamma=log c.                                             (3.2)
```

### Lemma 3.1 (all-anchor modulus rigidity)

Every `Y_i` is constant almost surely.

#### Proof

Solving (3.1) for role `k` and using the product law on the other `r-1`
roles gives the distributional equation

```text
Y_k =_law gamma-sum_(i!=k)Y_i,                           (3.3)
```

where the variables on the right are independent.  Let

```text
phi_i(t)=E exp(itY_i),       a_i(t)=|phi_i(t)|.          (3.4)
```

Taking moduli in all `r` equations gives

```text
a_k=product_(i!=k)a_i.                                   (3.5)
```

For each fixed `t`, the typed zero--one calculation applies: either all
`a_i(t)=0` or all `a_i(t)=1`.  Continuity and `a_i(0)=1` put every modulus
at one on a neighborhood of zero.  Equality in the triangle inequality
then makes `exp(itY_i)` constant almost surely for every `t` in a countable
dense subset of that neighborhood.  Hence two independent copies of
`Y_i` have difference annihilated by all those characters, so the
difference is zero.  Thus `Y_i` is constant.  QED.

Rescale the factors so that

```text
|g_i|=1,            |q|=1.                              (3.6)
```

The eigenrelation now reads

```text
product_i h_i(x_i)=zeta,
h_i=(g_i o T) conjugate(g_i).                            (3.7)
```

Diagonal invariance makes the corresponding orbit-process relation hold at
every time.

### Theorem 3.2 (rank-one eigenphase exclusion)

No ergodic nonproduct cluster in (0.1) has a nonconstant rank-one diagonal
eigenvector.

#### Proof

If the typed process relation (3.7) has a nontrivial marginal compact group,
the complete typed norm-one theorem R-105 excludes it from a separated
least-order off-diagonal cluster.  This invocation does not identify the
role codings: R-105 uses all output anchors and Pinsker localization.

If the common marginal subgroup is trivial, every complete process `h_i`
is constant.  Then `g_i o T=c_i g_i`; mixing has no nonconstant
unit-modulus eigenfunctions, so all `g_i` are constant.  The resulting `q`
is constant, contrary to being a centered nontrivial eigenvector.  QED.

When all `g_i` coincide, R-099 already gives the homogeneous closure.  The
typed theorem is needed because an eigenvector need not use the same factor
in every role.

The ergodicity assumption in Theorem 3.2 is genuine.  In a nonergodic
joining, `|q|` can be a nonconstant invariant label.  Conditioning on one
component makes the modulus constant but generally destroys proper product
marginals and unweighted off-diagonal provenance.

---

## 4. Finite rank greater than one: an exact Hadamard eigen-secret

The next construction shows why Schmidt expansion cannot extend Theorem
3.2 term by term.

Fix `k>=0`, put `V=F_2^k`, and let a role letter be

```text
a=(u,v) in {-1,1} x V                                  (4.1)
```

with uniform law.  For the `s` remote roles define

```text
h(a_1,...,a_s)
 =product_(i=1)^s u_i (-1)^(<v_1,v_2>),                (4.2)
```

omitting the bilinear factor when `k=0`.  Let the remote letter processes
be iid, let the unused anchor `v_0` process be iid, and let `Theta` be
uniform on `F_2`.  Under the diagonal shift, send `Theta` to `Theta+1` and
put

```text
Z_t=(-1)^(Theta+t),
u_(0,t)=Z_t h(a_(1,t),...,a_(s,t)).                     (4.3)
```

### Proposition 4.1 (arbitrary-rank period-two secret)

The resulting `r`-role joining has the following properties.

1. Every role marginal is the same iid uniform process on
   `{-1,1} x V`.
2. Every proper collection of complete role processes is product.
3. The diagonal joining is the product of a Bernoulli system and the
   ergodic two-cycle, hence is ergodic.
4. The unit function

   ```text
   q=u_(0,0)h(a_(1,0),...,a_(s,0))=Z_0                 (4.4)
   ```

   satisfies `q o S=-q`.
5. Its displayed one-time representative, viewed in the product of the
   role marginals across `role 1 | all other roles`, has Schmidt rank
   `M=2^k`, and all Schmidt coefficients equal `M^(-1/2)`.
6. If `k>0`, the joining has no nonconstant complete-process rolewise
   rank-one eigenfunction.

#### Proof

If the anchor is omitted, the remote roles are independent.  If the anchor
is retained and a remote role is omitted, that role's independent fair sign
`u_i(t)` masks the anchor at every time.  This proves the proper-process
claim and the anchor marginal.  The shift toggles `Theta`, proving (3)--(4).

For `a in V`, put

```text
e_a(u_1,v_1)=sqrt(M)u_1 1_(v_1=a),
phi_a(a_2,...,a_s)
 =u_2(-1)^(<a,v_2>) product_(i=3)^s u_i.               (4.5)
```

Both families are orthonormal under their product marginals and

```text
h=M^(-1/2)sum_(a in V)e_a tensor phi_a.                (4.6)
```

Multiplication of the second family by the independent anchor sign `u_0`
preserves orthonormality.  This proves the exact Schmidt ledger in (5).

It remains important not to mistake displayed one-time rank for intrinsic
rank of a `lambda`-equivalence class.  We prove (6) separately.  The
Bernoulli-times-two-cycle system has only one nonconstant eigencharacter,
namely `q`.  Suppose on the complete role processes that

```text
q=product_(i=0)^s g_i(role_i)                 lambda-a.s. (4.6a)
```

Lemma 3.1 makes all factor moduli constant, so normalize `|g_i|=1`.
Changing `Theta` by one while fixing every remote track flips the entire
anchor sign track and leaves its independent `V` track fixed.  Comparing
the two fibers in (4.6a) gives

```text
g_0(-c,v_0)=-g_0(c,v_0).                               (4.6b)
```

Expand in the Bernoulli sign-track Walsh basis, with `L2` convergence:

```text
g_0(c,v_0)=sum_(F finite, |F| odd) a_F(v_0) chi_F(c).  (4.6c)
```

At least one coefficient is nonzero.  Substitute (4.3) into (4.6c) and
divide by `q`.  For odd `F`, `product_(t in F)Z_t` is a fixed sign times
`q`, so the resulting kernel on the independent remote tracks is the
orthogonal sum

```text
sum_(F finite, |F| odd) const_F a_F(v_0)
 product_(i=1)^s chi_F(u_i)
 product_(t in F)(-1)^(<v_(1,t),v_(2,t)>).             (4.6d)
```

Across `role 1 | all remaining variables`, a nonzero `F`-summand has
Schmidt rank `M^|F|`: it is the `|F|`-fold tensor power of the Hadamard
matrix, multiplied by rank-one sign and unused-role factors.  Distinct
`F` lie in orthogonal Walsh sectors on role 1, so an infinite `L2` sum
cannot cancel that rank.  Hence (4.6d) has Schmidt rank at least `M>1`.
But (4.6a), after division by `q`, says that (4.6d) equals
`product_(i=1)^s conjugate(g_i)`, which has rank one across the same cut.
This contradiction proves (6).  QED.

For `k=0`, the secret is rank one and lies at the abstract typed boundary.
For every `k>0`, no Schmidt summand has norm-one coefficient, and the Walsh
argument proves that no alternative complete-process rank-one eigencharacter
exists.  Tensoring `n` displayed kernels gives rank `M^n` and coefficient
`M^(-n/2)`.  R-105 localizes an exact rolewise unit product; it cannot be
applied termwise to the collective sum (4.6).

This is an ergodic, finite-alphabet, finite-rank, unit-eigenphase stress.
It is not asserted to arise from powers of one mixing transformation.  It
proves that a theorem reducing finite rank to rank one would itself be a
new origin-sensitive theorem.

There is an even sharper finite-rank boundary which rules out the idea that
some other character or an exterior determinant must become rank one.
Let `w=(1,1,-1)` be periodic of period three, let `Theta` be uniform on
`Z/3Z`, and let the remote role processes `X_i`, `1<=i<=s`, be independent
iid fair signs.  Put

```text
X_(0,t)=w_(Theta+t) product_(i=1)^s X_(i,t),
N_t=product_(i=0)^s X_(i,t)=w_(Theta+t),
omega=exp(2 pi i/3),       q=omega^Theta.                (4.7)
```

### Proposition 4.2 (rank three with no rank-one eigencharacter)

This joining is Bernoulli times the ergodic three-cycle, every proper
complete-role marginal is product, and `q o S=omega q`.  Moreover

```text
q=-(1/2)[omega^2 N_0+omega N_1+N_2]       lambda-a.s.   (4.8)
```

is an ambient rectangular representative of Schmidt rank three, but neither
`q` nor `q^2` has a rolewise rank-one representative on the complete role
processes.  Consequently this system has no nonconstant rank-one
eigenfunction.

#### Proof

An omitted remote fair-sign track masks the anchor at every time, while an
omitted anchor leaves the remote tracks independent.  This proves the
proper-product assertion.  Formula (4.8) is checked on the three values of
`Theta`.  Under the product of the role marginals the three anchor
coordinates `X_(0,t)` and the three remote products
`product_(i>=1)X_(i,t)`, `0<=t<3`, form two orthonormal triples, so the
displayed representative has exact ambient Schmidt rank three.

The Bernoulli part is mixing, so the only nonconstant eigencharacters are
`q` and `q^2`.  Suppose for `k=1` or `2` that

```text
q^k=product_(i=0)^s g_i(X_i)              lambda-a.s.  (4.9)
```

Comparing the fibers `Theta=0` and `Theta=1` while holding all remote
tracks fixed changes only the anchor track, by multiplication with the
periodic sign track `d_t=w_(t+1)/w_t`.  Since the conditional anchor law on
each fiber is again iid fair sign, cancellation in (4.9) gives

```text
g_0(dy)=omega^k g_0(y)                    mu-a.s.       (4.10)
```

The multiplier `d` has order two.  Applying (4.10) twice gives
`g_0=omega^(2k)g_0`, impossible for `k=1,2`.  QED.

This also pinpoints the exterior-power error.  In `L2(lambda)` one may use
the support identity `N_(t+3)=N_t`, but there is no product-cut Schmidt
structure there.  In the ambient product-cut Hilbert space, where Schmidt
rank and exterior powers are defined, the shift sends the span of
`N_0,N_1,N_2` to the span of `N_1,N_2,N_3`, and `N_3=N_0` is false.  Thus
the top wedge is not an eigenvector.  More generally, a formal top wedge of
an `M`-term Schmidt tensor lives in
`wedge^M(H_A) tensor wedge^M(H_B)`, or in antisymmetrized replica spaces,
not in the original R-105 role types.  The `lambda`-almost-sure scalar
eigenrelation neither makes the ambient Schmidt ranges Koopman-invariant nor
licenses the cross-paired determinant identities.  The missing invariance
cannot be imported from a product-null support.

---

## 5. From any atom to escaping source approximate eigenvectors

After a common translation of every row, normalize `p_0(m)=0`; this does
not change the graph joining or any pairwise gap.  It identifies the source
with role zero and makes the weak-shadow audit literal.

Let `q` be a normalized centered `zeta`-eigenvector.  Rectangular simple
functions are dense in `L2(lambda)`, so some rectangular tensor has nonzero
inner product with `q`.  Expand its factors into means plus centered parts.
By Theorem 1.1, every term missing a role is orthogonal to `q`.  Therefore
there are fixed bounded centered `f_0,...,f_s` such that

```text
g=product_i f_i,
a=integral g dlambda,       h=g-a,
P_zeta h !=0,
beta=||P_zeta h||_(L2(lambda))^2>0.                    (5.1)
```

For `zeta!=1` subtracting a constant changes no `zeta`-projection.  For
`zeta=1`, the detecting eigenvector is centered, so the same conclusion
holds.  Define at the graph stages

```text
G_m=product_i U^(p_i(m))f_i,
a_m=int G_m dmu,
H_m=G_m-a_m.                                           (5.2)
```

### Theorem 5.1 (modulated escaping spectral mass)

There are `L_j->infinity` and `m_j->infinity` such that

```text
L_j/delta_(m_j)->0,
||A_(L_j,zeta)H_(m_j)||_2^2 ->beta,
A_(L,zeta)=1/L sum_(k=0)^(L-1) conjugate(zeta)^k U^k. (5.3)
```

After normalization,

```text
F_j=A_(L_j,zeta)H_(m_j)/||A_(L_j,zeta)H_(m_j)||_2
```

satisfies

```text
||UF_j-zeta F_j||_2<=2||H_(m_j)||_2/
                    (L_j||A_(L_j,zeta)H_(m_j)||_2)
 ->0.                                                     (5.4)
```

The same diagonal can be chosen so that

```text
F_j ->0 weakly in L2(mu).                                (5.4a)
```

Every `F_j` is a linear combination of `L_j` fixed-arity row tensors and
one constant.  Its nonconstant orbit support lies in `r` blocks of diameter
`L_j`; their mutual gaps tend to infinity and `L_j=o(delta_(m_j))`.

#### Proof

For every fixed integer `d`, graph convergence gives

```text
<H_m,U^dH_m> -> <g-a,(g-a)oS^d>_(L2(lambda)).          (5.5)
```

Thus the spectral measures of `H_m` converge weakly to that of `h=g-a`.
The latter has atom `beta` at `zeta`.  The modulated mean ergodic theorem
gives

```text
||A_(L,zeta)(g-a)||_2^2 ->beta.                         (5.6)
```

Let `(b_ell)` be a dense sequence of bounded functions in `L2(mu)`.
Theorem 1.1 gives
`E(P_zeta h|x_0)=0`, and hence

```text
<b_ell(x_0),A_(L,zeta)h>_(L2(lambda)) ->0              (5.6a)
```

for every `ell`.  Choose `L_j` first so that (5.6), (5.6a) for
`ell<=j`.  The scalar modulated Cesaro averages also obey

```text
1/L sum_(d=0)^(L-1) conjugate(zeta)^d
 <h,h o S^d> ->beta.                                    (5.6b)
```

Choose `L_j>=j^2` large enough that the real part in (5.6b) is above
`3beta/4`, all earlier requirements hold, and
`j||h||_2^2/L_j<=beta/8`.  The first `j` summands in (5.6b) contribute in
absolute value at most `beta/8`.  If every remaining real modulated
coefficient were below `beta/2`, the whole real average would be below
`5beta/8`, a contradiction.  Therefore choose, still in the limiting
joining,

```text
j<=d_j<L_j,
Re[conjugate(zeta)^d_j <h,h o S^d_j>]>=beta/2.          (5.6c)
```

Only now choose `m_j` so that all the fixed graph tests above, including
the `d_j` correlation, are accurate, `delta_(m_j)>jL_j`, and the norm in
(5.3) is accurate.  Since `p_0(m)=0`, the pullback of `b_ell(x_0)` is the
fixed source test `b_ell`.  Density and boundedness prove (5.4a); graph
convergence at (5.6c) gives (5.8) below.  This also proves (5.3).  Finally
the exact telescoping identity

```text
(U-zeta)A_(L,zeta)h
 =zeta/L [conjugate(zeta)^L U^Lh-h]                    (5.7)
```

proves (5.4).  QED.

For each fixed `m`, mixing of `T` makes the spectral measure of `H_m`
Rajchman and atomless.  Thus (5.3) is an atom created only in the changing
row limit, not a fixed source eigenfunction.

At `zeta=1`, this is exactly the R-123 fixed-tensor slow-selector theorem,
now with its weak shadow made explicit.  For `zeta!=1`, modulation is the
only new spectral step.  R-098 supplies the structural input: the compact
eigencharacter is independent of role zero (indeed of every proper role
block), so its finite-tensor pullbacks vanish against every fixed source
test.  The normalized vectors nevertheless keep norm one.  They therefore
escape weakly rather than converge to a source eigenvector; this norm
escape, not a missing lower-order mixing calculation, is the obstruction.

### Corollary 5.2 (modulated paired rows)

The slow diagonal can be chosen with integers

```text
j/L_j ->0,
j<=d_j<L_j,
Re[conjugate(zeta)^d_j <H_(m_j),U^d_jH_(m_j)>]>=beta/4, (5.8)
```

and all `2r` primitive times

```text
p_i(m_j),       p_i(m_j)+d_j                            (5.9)
```

are pairwise separated.  Equations (5.6b)--(5.6c) give the legal choice
order: first `L_j`, then the fixed lag `d_j`, and only then the graph stage
`m_j`.  Since `d_j<L_j=o(delta_(m_j))`, all within-row and cross-row gaps
diverge.  This is the modulated Cesaro version of the R-123 derivative
extraction.  Expanding the inner product yields two complete bad rows, not
a proper face.  Lower-order mixing does not control it.

### Proposition 5.3 (safe fixed-rank pullback)

Suppose, exceptionally, that the eigenvector itself has one fixed bounded
finite rectangular representative

```text
q=h=sum_(a=1)^M product_i f_(i,a)          lambda-a.s. (5.10)
```

Then `H_m=h o Phi_m` satisfies

```text
||H_m||_2 ->||q||_2,
||(U-zeta)H_m||_2 ->0,
H_m ->0 weakly in L2(mu).                               (5.11)
```

Indeed both squared norms are fixed finite rectangular tests and converge
to their `lambda` values.  For every fixed source test `b`, graph convergence
and Theorem 1.1 give
`<b,H_m> -> <b(x_0),q>_(L2(lambda))=0`; density gives weak
convergence.  Thus even a fixed-rank representative gives a weakly escaping
moving source approximate eigenvector, not a contradiction.  Theorem 3.2
closes `M=1` in the ergodic case; Propositions 4.1--4.2 show why no abstract
argument closes `M>1`.

For a general `q in L2(lambda)`, (5.10) is unavailable.  A
`lambda`-equivalence class can be modified arbitrarily on the countable
union of the product-null graph supports.  One must first choose a fixed
finite rectangular approximant, then send `m` to infinity, exactly as in
Theorem 5.1.

---

## 6. Quantifying the singular diagonal restriction

In the product Hilbert tensor space put

```text
w_m=U^(p_0(m))f_0 tensor ... tensor U^(p_s(m))f_s,
W=U^(tensor r).                                          (6.1)
```

Its spectral measure is independent of `m`:

```text
tau_hat(d)=product_i <f_i,U^df_i>.                      (6.2)
```

Every factor spectral measure is continuous because `T` is mixing, so
their convolution `tau` is continuous.  Pointwise diagonal multiplication
formally sends `w_m` to `G_m` and intertwines `W` with `U`, but this
restriction is not bounded on `L2`.

Let `I_L` be an arc of radius `K/L` about `zeta`, chosen so that the
finite-stage spectral measures in Theorem 5.1 put at least `beta/2` mass in
`I_(L_j)`.  If `C_j` is the best cyclic polynomial comparison constant

```text
||p(U)H_(m_j)||_2<=C_j||p(W)w_(m_j)||_2,                (6.3)
```

then spectral approximation to the indicator of `I_(L_j)` gives

```text
C_j^2>= (beta/2)/tau(I_(L_j)) ->infinity.               (6.4)
```

This is the quantitative reason Theorem 2.1 does not extend from product
densities to singular representatives.  Any uniform Hilbert--Schmidt,
finite-rank-density, bounded-restriction, or dominated-kernel hypothesis
would make the right side finite uniformly and would exclude the atom.
The genuine cluster supplies none of those regularities.

---

## 7. Stress models

### 7.1 Hard and noisy period-`q` parity

Let `A=Z/qZ`, let `zeta=exp(2 pi i/q)`, and let `Theta` be uniform on `A`.
Under the diagonal shift, `Theta` advances by one.  Let
`B_1,...,B_s` be independent iid Haar `A`-processes and let `E_t` be iid
`A`-valued noise, independent of everything.  Define

```text
C_t=Theta+t,
X_(0,t)=C_t+E_t-sum_(i=1)^s B_(i,t)       mod q,
X_i=B_i.                                                  (7.1)
```

Every proper collection of complete role processes is product Haar: an
omitted share is a one-time pad.  Every role marginal is iid Haar.  The
full joining is a factor of the Bernoulli-times-`q`-cycle construction.  It
recovers the cycle when `rho!=0` by (7.5), but at `rho=0` the cycle may be
lost and must not be silently treated as a factor of the observed roles.

The root character is

```text
R_t=zeta^(sum_i X_(i,t))=zeta^(C_t+E_t).                (7.2)
```

Put `rho=E zeta^E`.  For `k!=0`,

```text
E[conjugate(R_0)R_k]=|rho|^2 zeta^k,                    (7.3)
```

while the value at zero is one.  Hence the exact spectral measure is

```text
sigma_R=|rho|^2 delta_zeta+(1-|rho|^2)m_circle.         (7.4)
```

At the hard endpoint `|rho|=1`, the time-zero root itself is a rank-one
typed eigenphase.  At `0<|rho|<1`, its spectral projection is
`rho zeta^Theta`; the normalized eigenphase is recovered only by the
whole-process limit

```text
zeta^Theta=lim_(L->infinity)
  1/(rho L) sum_(t<L) conjugate(zeta)^t R_t.            (7.5)
```

It is a joint full-coalition secret, not a one-time rolewise norm-one
identity.  This model is stationary and ergodic with mixing marginals but
is not asserted to have off-diagonal power provenance.

For `q=2`, replacing the additive parity in (7.1) by the Hadamard secret
of Section 4 gives the same hard/noisy spectral ledger with arbitrarily
large displayed finite Schmidt rank.

### 7.2 Mixing zero-entropy systems have approximate eigenvectors everywhere

The following standard tower calculation uses no entropy.

### Proposition 7.1 (bounded approximate eigenvectors from a Rokhlin tower)

Let `T` be any aperiodic automorphism and `zeta in T`.  There are centered
bounded `f_H`, with norms bounded below, such that

```text
||(U-zeta)f_H||_2 ->0.                                  (7.6)
```

#### Proof

Take a Rokhlin tower `B,TB,...,T^(H-1)B` covering at least `1-epsilon_H`,
with `epsilon_H->0`.  Choose a nontrivial `H`th root `zeta_H` within
`2pi/H` of `zeta` (for `zeta=1`, take `zeta_H=exp(2pi i/H)`) and put

```text
f_H=sum_(k=0)^(H-1) zeta_H^k 1_(T^kB).                 (7.7)
```

The root sum vanishes, so `Ef_H=0`.  Away from the top and entry boundary,
`Uf_H=zeta_H f_H`.  Those boundaries have total measure `O(mu(B))=O(1/H)`,
and `|zeta_H-zeta|=O(1/H)`.  Thus the squared defect is `O(1/H)` while
`||f_H||_2^2>=1-epsilon_H`.  QED.

In particular, every mixing zero-entropy transformation has bounded
approximate eigenvectors at every point of the circle.  Therefore the mere
existence of the source vectors in (0.8), even with zero entropy, is not a
spectral contradiction.  What is special about the conjecture is their
fixed-arity moving-orbit form.

### 7.3 One fixed mixing source with graph-factor eigenvalue creation

Let `epsilon_m downarrow 0`.  For each `m`, let `C^(m)` be the stationary
Markov chain on `Z/qZ` with transition

```text
P_m(c,c')=(1-epsilon_m)1_(c'=c+1)+epsilon_m/q.          (7.8)
```

Each chain is primitive and mixing.  Put all these chains, together with
independent Haar Bernoulli mask tracks, in one countable product system.
That one product transformation is mixing.  At stage `m`, use the `m`th
clock and fresh mask tracks in (7.1).  The resulting proper-product role
joining is a mixing factor of the one fixed source, while its root
character satisfies

```text
E[conjugate(R_0)R_k]=[(1-epsilon_m)zeta]^k.             (7.9)
```

Its spectral measure is continuous (the corresponding Poisson kernel),
and it converges weakly to `delta_zeta`.

There is also a literal graph version.  On a full source containing an iid
Haar track `Y` and the clock `C^(m)`, the map

```text
Phi_m(Y,C,...)= (Y+C^(m),C,... )                       (7.10)
```

is an invertible measure-preserving shift-commuting automorphism.  Its graph
joining is mixing and the coordinate difference is the clock.  Hence even
one-fixed-source mixing graph limits can create an eigenvalue.  The missing
hypothesis is precisely that every graph map be a **power of the one fixed
generator acting on fixed observables**, not an arbitrary centralizer or
moving factor map.

---

## 8. Consequence for the R-589 resonance term

Let `v=N-P_1N` and write its point spectral decomposition as

```text
v=sum_(zeta!=1)v_zeta+v_c.                              (8.1)
```

For two independent copies, R-589 gives

```text
eta=||P_1(v tensor v)||_2^2
   =sum_(zeta zeta'=1)||v_zeta||_2^2||v_zeta'||_2^2.   (8.2)
```

The present results imply:

* every `v_zeta` is automatically a full-coalition joint secret;
* the complex eigenmeasure `v_zeta lambda` is purely singular relative to
  the product role law;
* if `lambda` is ergodic and `v_zeta` is rank one, it is excluded by R-105;
* no static argument from ergodicity, proper marginals, unit modulus, or
  finite rank `M>1` converts it to a typed phase; and
* its finite source pullbacks can be continuous-spectrum approximate
  eigenvectors with arbitrarily sharp concentration.

Thus R-589's sufficient condition “the residual spectrum is nonatomic” is
not proved.  It is now reduced to the singular tensor-rank-greater-than-one
sector (and to nonergodic variable-modulus eigenvectors).

---

## 9. The exact surviving origin-sensitive statements

Either of the following would eliminate residual resonance.

### Target A: compact-factor rank-one theorem

Every nontrivial compact diagonal factor of a genuine separated
least-order off-diagonal cluster has a nontrivial character which factors
rolewise:

```text
chi(q)(x_0,...,x_s)=product_i g_i(x_i).                 (9.1)
```

Theorem 3.2 and R-105 would then exclude it.  Propositions 4.1--4.2 prove
this is false for abstract ergodic proper-product joinings with arbitrarily
large finite ambient rank, including one with no nonconstant rank-one
eigencharacter at all.

### Target B: modulated paired-row decay

For every fixed bounded centered `f_i`, every separated base row, every
`d_m->infinity` with `d_m/delta_m->0`, and every `zeta in T`, prove

```text
R_m=product_i U^(p_i(m))f_i,
H_m=R_m-integral R_m dmu,
conjugate(zeta)^d_m <H_m,U^d_m H_m> ->0.               (9.2)
```

Theorem 5.1 shows that (9.2) rules out every diagonal atom.  It is a
uniform `2r`-point statement on two complete rows; lower-order mixing does
not imply it, and Rokhlin towers show why an unconstrained spectral version
is false.

No silent weak-mixing assumption on `lambda` is available.  Proving either
target requires a new identity peculiar to constant observables evaluated
along literal powers of one generator.

---

## 10. Quantifier and scope audit

1. Product mixing is used only on proper coordinate factors and on actual
   product densities.  It is never promoted to weak mixing of `lambda`.
2. Eigenvalue one is not conflated with nontrivial atoms.  The R-589
   residual has no invariant part by definition.
3. The density theorem concerns `q lambda`, not an arbitrary formula which
   equals `q` only on the singular support of `lambda`.
4. A fixed finite rectangular representative may be pulled through graph
   convergence.  A general `L2(lambda)` representative may not be evaluated
   on graph supports of product measure zero.
5. In Theorem 5.1, first `L_j` is fixed, then `d_j` is selected in the
   limiting joining, and only then is `m_j` chosen.  No moving Fejer or
   correlation test is inserted into an earlier graph limit.
6. The condition `L_j/j->infinity` makes removal of the first `j` lags
   legitimate; `d_j<L_j=o(delta_(m_j))` then separates all doubled sites.
7. R-105 is invoked only after a literal rolewise unit-phase relation has
   been produced.  A collective Schmidt sum is not treated termwise.
8. The period-`q`, Hadamard, tower, Markov-clock, and centralizer graph
   models are stress tests, not counterexamples with separated powers of a
   mixing `Z`-automorphism.
9. Exterior powers are not applied to a Schmidt range unless that range is
   invariant in the ambient product-cut Hilbert space.  Invariance only
   after restriction to the singular joining support is insufficient.

---

## 11. Registry summary

**Mechanism.**  Exclude nontrivial point spectrum of the diagonal action on
the pure full-coalition sector of a genuine least-order off-diagonal
cluster, thereby killing the R-589 output-resonance term.

**Exact theorems.**  The R-098 compact-secret mechanism is reproved in
whole-joining form (Theorem 1.1); every nontrivial eigenmeasure is purely
singular relative to the product role law (Theorem 2.1); every ergodic
rank-one eigenphase produces a typed norm-one relation and is excluded by
R-105 (Theorem 3.2); and every remaining atom produces the modulated
escaping finite-tensor source vectors of Theorem 5.1.

**Finite-rank/L2 audit.**  `L1` or `L2` product densities, including finite
algebraic-tensor densities, are excluded.  A fixed finite-rank
representative on a singular support merely gives fixed-rank moving source
approximate eigenvectors.  Rank one closes; arbitrarily large ambient ranks
`2^k` are realized by the Hadamard eigen-secret stress, and the period-three
stress has no nonconstant rank-one eigencharacter.

**R-099/R-105 boundary.**  An atom gives a typed norm-one phase exactly when
a nontrivial eigencharacter factors rolewise.  Without that factorization
it is only a joint secret.  Proper marginals and ergodicity do not supply
the factorization.

**Stress models.**  Hard/noisy period-`q` parity with exact atom-plus-Haar
spectrum; arbitrarily-large-rank period-two Hadamard eigen-secrets; bounded tower
approximate eigenvectors in every aperiodic, including mixing zero-entropy,
system; and continuous-spectrum mixing Markov-clock/centralizer graph laws
converging to a periodic eigenphase.

**First unresolved assertion.**  Prove either the compact-factor rank-one
theorem (9.1) or the modulated paired-row decay (9.2) from literal powers of
one fixed mixing transformation.

**Strength.**  This closes all absolutely continuous eigenmeasures and the
entire ergodic rank-one sector, but not singular high-rank joint secrets.
It does not prove multiple mixing or full residual no-resonance.

**Files.**  This report is `residual_spectrum_boundary_r591.md`.  Exact
proper-marginal tables, Hadamard ranks, noisy-parity spectra, Fejer
concentration, tower errors, and Markov-clock eigenvalues are checked by
`verify_r591_residual_spectrum.py`.  The independent scope audit is
`audit_residual_spectrum_boundary_r591.md`; all mandatory corrections and
its supplemental Walsh/Hadamard proof are incorporated here.

**Status.**  Completed with a genuine partial no-resonance theorem and an
exact singular high-rank boundary.
