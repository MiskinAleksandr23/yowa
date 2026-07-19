# R-494: polarized pair faces, the transverse `HA` corner, and Hilbert--Schmidt decay of the all-`A` tree

## 0. Scope and verdict

Fix the physical one-row ordered hierarchy at

```text
r=s+1>=5,             W_d=[r]^d,
N_d=r^d,              E_d=binom(W_d,2),
M_d=|E_d|.                                            (0.1)
```

This note tests the missing pair-sector analogue of the R-151/R-172
face reduction at the chronological `HA` term isolated in R-485 and
R-490.  The outcome has one positive part, one quantitative part, and
one exact boundary.

1. The quadratic Hoeffding embeddings admit an exact polarized face
   projection.  If `u!=v`, then for bounded centered `f,g`,

   ```text
   J_(d+1,a)^* K_((b,u),(c,v))^(d+1)(f,g)
    =1_(a=b=c) K_(u,v)^d(f,g).                       (0.2)
   ```

   The vertical case `u=v`, `b!=c`, also has zero projection.  Formula
   (0.2) is an identity in the physical one-row hierarchy, not an
   abstract consequence of face consistency.

2. Let an inner all-fiber-two letter `A` pair the occurrence set
   `O=[r] times {0,1}`, and let `theta:O->[r]` be the outer letter.  If
   one `A`-pair is monochromatic under `theta`, rerooting the top form at
   that quadratic role and using (0.2) with R-151 forces every `A`-pair
   to have the same color.  Hence a nonconstant outer letter contributes
   exactly zero in this case.  The only surviving `HA` configuration is

   ```text
   theta(x)!=theta(y) for every {x,y} in A.          (0.3)
   ```

   Every quadratic role in (0.3) lies in the transverse pair shell,
   orthogonal to every complete outer face.

3. Both R-151 identities imply that the response of a transverse target
   has zero projection to every tensor power of one complete face.  They
   do not control its projection to a tensor of transverse pair shells.
   The fully transverse compression in (2.10) below is the exact free
   operator corner.  It contains the remaining `HA` coefficient.

4. As a typing audit of the independently registered R-499 argument, if
   every address letter is all-fiber-two, the entire signed physical
   aggregate decays exponentially:

   ```text
   |D_d^(A^d)|
    <=2^((r-1)/2)||h||_2^(2r) rho_r^d,

   rho_r=sqrt((2r)!/2^r)/r^(r-1)<1.                 (0.4)
   ```

   The same estimate, with a polynomial factor, holds when a fixed
   number of address axes are arbitrary.  This uses the Hilbert--Schmidt
   norm of the single physical depth-`d` pair cochannel.  Chronology is
   already encoded in that cochannel, so no row limits are exchanged.
   R-499 additionally sums constant letters and proves a positive-density
   threshold for exceptional letters.

5. A finite-dimensional contraction model satisfies the forward and
   adjoint R-151 identities on every face, and hence the positive-channel
   identity, while its transverse pair coefficient is one.  Therefore
   the proposed full pair-face annihilation is not a consequence of the
   stated R-151 identities alone.

R-478 still removes every unfiltered one-depth `v<2r` equality kernel,
with worst power `N^(-1/2)`.  R-493 clips the complete endpoint uniformly,
but does not clip an individual class-filtered chronological commutator.
The `HHA` example below shows that the missing history masks cannot be
inserted into R-478 for free.  No physical nondecay example is constructed
here, and no decay of arbitrary `HA` histories with an unrestricted outer
prefix is claimed.

---

## 1. Polarized quadratic face projection

Write

```text
H_d=L2_0(eta_d).
```

For `u!=v in W_d` and bounded centered base functions `f,g`, put

```text
K_(u,v)^d(f,g)=(J_uf)(J_vg) in H_d.                 (1.1)
```

An orientation of `{u,v}` is fixed in (1.1).  The physical unordered
pair polynomial uses the symmetrized tensor, so changing this orientation
does not change any conclusion below.  At the next outer level define

```text
K_((b,u),(c,v))^(d+1)(f,g)
 =(J_(d+1,b)J_uf)(J_(d+1,c)J_vg).                   (1.2)
```

The two complete cells in (1.2) are distinct when `u!=v`, even if
`b=c`, and their product is centered.

### Proposition 1.1 (exact pair-face projection)

For every `a,b,c in [r]`, `u!=v`, and bounded centered `f,g`, (0.2)
holds.  If `u=v` and `b!=c`, then

```text
J_(d+1,a)^* K_((b,u),(c,u))^(d+1)(f,g)=0.           (1.3)
```

#### Proof

Test the left side of (0.2) against a bounded function `F in L2(eta_d)`.
At graph stage `m`, normalize the marked row at face `a`.  The pairing is

```text
int F(z)
    J_u(U_T^(p_b(m)-p_a(m))f)(z)
    J_v(U_T^(p_c(m)-p_a(m))g)(z) d eta_d(z).         (1.4)
```

Condition `F` on the two cells `(z_u,z_v)`.  Their law is
`mu tensor mu`, since two persistent cells are subcritical.  If
`a=b=c`, (1.4) is the pairing with `K_(u,v)^d(f,g)`.  If `b=c!=a`, it
is a matrix coefficient for the mixing product transformation
`T tensor T` applied to the centered tensor `f tensor g`, and tends to
zero.  If `b!=c`, approximate the conditional two-cell test by elementary
tensors.  The pairing then factors into two ordinary matrix coefficients,
and pairwise separation of the row makes at least one centered factor
tend to zero.  Density and the uniform `L2` bound finish the proof of
(0.2).

For (1.3), condition on the single suffix cell `z_u`.  If one of `b,c`
equals `a`, twofold mixing kills the other centered factor.  If all three
labels are distinct, the relevant three-coordinate row marginal is a
proper marginal and hence product.  This is the polarized form of
R-468 Lemmas 3.2--3.3.  QED.

The proof was written bilinearly.  Starting only from the diagonal square
formula gives the same result: substitute `tf+sg`, compare the `ts`
coefficient, and then orient the two endpoints.  Thus no identity for one
preferred sign is being promoted without polarization.

Let `mathcal P_d` be the closed two-cell Hoeffding space, the orthogonal
sum of the pair spaces in R-459:

```text
mathcal P_d=direct_sum_(e in E_d) mathcal P_(d,e).   (1.5)
```

For each outer face define the isometry

```text
I_a:mathcal P_d->mathcal P_(d+1),
I_a K_(u,v)^d(f,g)
 =K_((a,u),(a,v))^(d+1)(f,g)
 =J_(d+1,a)K_(u,v)^d(f,g).                          (1.6)
```

Let the transverse pair shell for this outer coordinate be

```text
mathcal P_(d+1)^pitchfork
 =closed span{K_((b,u),(c,v))^(d+1)(f,g):b!=c}.      (1.7)
```

Different complete pair addresses give orthogonal Hoeffding spaces, since
their union uses at most four cells and `4<r`.  Proposition 1.1 therefore
gives the exact orthogonality

```text
mathcal P_(d+1)^pitchfork perpendicular I_a mathcal P_d
                                           for every a. (1.8)
```

This is a full pair-space statement at fixed depth; moving payloads inside
the transverse shell do not invalidate it.

---

## 2. Deleting an outer letter after an inner all-two letter

Let `A` be a labeled perfect matching of

```text
O=[r] times {0,1},
A^(-1){j}={x_j,y_j}.                                (2.1)
```

For one globally injective tail assignment, the inner `A` output in role
`j` has the polarized form

```text
Z_j
 =K_((theta(x_j),u_j),(theta(y_j),v_j))^(d+1)
      (f_(x_j),f_(y_j)),
u_j!=v_j.                                            (2.2)
```

The functions include all older frozen translates.  Proposition 1.1 is
uniform in that choice because it is the exact operator identity

```text
J_(d+1,a)^*Z_j
 =1_(theta(x_j)=theta(y_j)=a)
    K_(u_j,v_j)^d(f_(x_j),f_(y_j)).                 (2.3)
```

### Proposition 2.1 (monochromatic-pair deletion)

Let

```text
Lambda_(d+1)(Z_0,...,Z_(r-1))                       (2.4)
```

be the physical top form, in any target orientation.  If one `A`-pair is
monochromatic under `theta` and `theta` is nonconstant, then (2.4) is
zero.

#### Proof

Suppose `theta(x_j0)=theta(y_j0)=a`.  Then `Z_j0=J_(d+1,a)z_j0` for a
lower pair vector `z_j0`.  Reroot the top form at role `j0`.  The R-151
forward identity on face `a` gives

```text
Lambda_(d+1)(Z_0,...,Z_(r-1))
 =<C_d z_j0,
    tensor_(j!=j0) J_(d+1,a)^*Z_j>.                 (2.5)
```

By (2.3), a remote factor in (2.5) is nonzero only if both endpoints of
its `A`-pair also have `theta`-label `a`.  If every remote factor is
nonzero, `theta` equals `a` on all of `O`, contrary to the hypothesis.
Thus one tensor factor is zero.  QED.

Consequently a nonconstant outer letter can survive after an inner `A`
only if it is fully intertwined with that matching:

```text
theta(x_j)!=theta(y_j)             for every j<r.   (2.6)
```

In this case every `Z_j` belongs to
`mathcal P_(d+1)^pitchfork` and

```text
J_(d+1,a)^*Z_j=0          for every a,j.             (2.7)
```

This is the exact conditional projection requested by the `HA` audit.
It reduces, but does not annihilate, the chronological term.

### 2.1 The exact free corner

Let `C_(j,d+1)` be the cochannel in target orientation `j`.  Taking the
adjoint of the reverse R-151 identity gives, for every outer face `a`,

```text
(J_(d+1,a)^*)^(tensor s) C_(j,d+1)
 =C_(j,d)J_(d+1,a)^*.                               (2.8)
```

Thus (2.7) implies

```text
(J_(d+1,a)^*)^(tensor s)C_(j,d+1)Z_j=0
                                      for every a.  (2.9)
```

Equation (2.9) says that the response has no component in the tensor
power of one complete face.  The remote test in (2.4), however, belongs
to a tensor product of transverse pair shells, not to one of those face
tensor powers.

To display the missing block finitely, fix the scalar payload
`xi=(h tensor h)/||h||_2^2` and use the pair isometry `CalK_(d+1)` of
R-457.  Let `P_pitchfork` be the address projection onto edges whose two
endpoints have different letters in the chosen outer coordinate.  Define

```text
mathfrak X_(j,d+1)
 =(P_pitchfork^(tensor s))(CalK_(d+1)^*)^(tensor s)
      C_(j,d+1)CalK_(d+1)P_pitchfork.               (2.10)
```

This is a finite matrix and

```text
||mathfrak X_(j,d+1)||<=1.                           (2.11)
```

The fully intertwined coefficients in (2.4) are entries of
`mathfrak X_(j,d+1)`.  Equations (2.8)--(2.9) impose no smaller bound on
this corner.  The proposed pair analogue of R-172 would have to prove

```text
mathfrak X_(j,d+1)=0
```

or a depth-decaying aggregate estimate for its specific rematching
entries.  Neither assertion follows by polarizing (2.8).

### 2.2 Conditional iteration and the first `HHA` leakage

There is a useful iteration, but only while coordinate deletion preserves
the pair shell.  Fix the current inner matching

```text
P={{x_j,y_j}:j<r}.                                   (2.12)
```

Suppose that, after deleting one outer coordinate, the remaining tail
addresses of `x_j,y_j` are still distinct for every `j`.  Proposition
1.1 then applies with those tail addresses as `u_j,v_j`.  A nonconstant
letter which is monochromatic on one `P`-edge vanishes by Proposition
2.1, while a letter which splits every `P`-edge leaves another transverse
pair vector.  Hence the argument repeats for the next coordinate as long
as no tail pair collapses.  The first transverse letter does not by
itself destroy the pair state.

The expected norm loss is exact on this pair-preserving branch.  Lift the
unordered pair cochannel to the symmetric off-diagonal subspace of the
ordered occurrence-pair space and extend it by zero on the diagonal and
antisymmetric subspaces.  This is still a contraction, while the history
masks below are symmetric; hence no orientation norm is lost in using the
coordinate factorization.  In the ordered digit-pair space
`D=ell_2([r]^2)`, put

```text
v_neq=sum_(a!=b)delta_(a,b),
||v_neq||_2^2=r(r-1),
vartheta_r=(r-1)/r.                                  (2.13)
```

Summing one coordinate over all maps which split every `P`-edge gives
the rank-one local mask

```text
r^(-r)v_neq^(tensor r),
```

whose trace norm is exactly

```text
vartheta_r^(r/2).                                    (2.14)
```

To retain only `H` letters, subtract the all-fiber-two maps which split
every `P`-edge.  Their number is the R-485/R-490 no-common-edge count

```text
z_r=K_(r,0)
 =r! sum_(j=0)^r(-1)^j binom(r,j)(2(r-j)-1)!!.       (2.15)
```

Viewed as a matrix from the target digit-pair space to the `s` remote
digit-pair spaces, this zero-one mask has Frobenius norm `sqrt(z_r)` and
rank at most `r^2`.  After the factor `r^(-r)`, its trace norm is at most

```text
delta_r=sqrt(z_r)/r^(r-1).                           (2.16)
```

Thus the class-filtered, fully split `H` slice has norm at most

```text
kappa_r=vartheta_r^(r/2)+delta_r<1.                  (2.17)
```

At `r=5`, `z_5=65280` and `kappa_5<0.982`.  For `r>=6`, use
`z_r<=n_r`, the decreasing R-499 number
`beta_r=sqrt(n_r)/r^(r-1)<=beta_6<0.352`, and
`vartheta_r^(r/2)<exp(-1/2)` to get `kappa_r<0.959`.  Therefore the induced
operator of a fixed pair-preserving run of `k` consecutive `H`
coordinates, acting on an arbitrary older prefix, has norm at most
`kappa_r^k`.

The qualification ``pair-preserving'' cannot currently be removed.  The
first finite failure already occurs in an `HHA` word.  Let `A` have the
matching (2.12), and define the two outer letters `alpha,theta` by

```text
alpha(x_j)=0                         for every j,
alpha(y_0)=1,       alpha(y_1)=2,
alpha(y_j)=1                         for 2<=j<r,      (2.18)

theta(x_0)=theta(y_0)=theta(y_1)=0,
theta(x_1)=1,
theta(x_j)=theta(y_j)=j              for 2<=j<r.     (2.19)
```

Both maps are nonconstant and not all-fiber-two.  The letter `alpha`
splits every `P`-edge.  Moreover

```text
x |->(theta(x),alpha(x))
```

is injective: in the `theta=0` fiber its three `alpha` labels are
`0,1,2`, the `theta=1` fiber is a singleton, and every remaining
`theta=j` fiber has `alpha` labels `0,1`.  Thus `theta alpha A` is a
genuine disjoint `HHA` prefix.  After the `alpha` coordinate is deleted,
however, `ker theta` has block sizes

```text
(3,1,2,...,2).                                       (2.20)
```

In particular the `P`-edge `{x_0,y_0}` has collapsed, and the output has
left the two-cell pair shell for a `v<2r` Hoeffding sector.  In operator
language, if `Pi_pair` denotes the surviving-tail pair projection and
`Slice_alpha` the finite coordinate contraction, then this example gives

```text
(I-Pi_pair)Slice_alpha Pi_disjoint !=0.              (2.21)
```

R-478 bounds the complete aggregate of (2.21), but an `H/A` history mask
is a depth-dependent multiplier on that collision sector.  The excluded-
axis calculation in R-497 shows why the unfiltered R-478 norm cannot be
inserted automatically after such a multiplier.  Consequently (2.17)
does not yet combine with R-499's positive-density reduction to prove
decay of the full endpoint.

### 2.3 Why first-leakage stopping does not yet globalize

There is a tempting stopping-time estimate.  Let `D` be the number of
outer coordinates after the innermost `A`.  If the first departure from
the pair shell occurs after `m` pair-preserving deletions and leaves
`k=D-m-1` tail coordinates, then (2.17) and the worst R-478 power would
formally give

```text
O_(r,h)(kappa_r^m r^(-k/2)).                         (2.22)
```

Summing (2.22) over the possible first-leakage positions would be at most

```text
C_(r,h)D max(kappa_r,r^(-1/2))^D,                   (2.23)
```

up to an inessential fixed factor.  Since both bases are below one, this
would close the chronological endpoint.

The hypotheses presently available do not license (2.22).  The indicator
that leakage occurs for the first time at position `m` depends jointly on
all target and remote tail addresses.  On the coefficient array it is a
cross-role Schur multiplier, not an orthogonal projection on the domain or
range of the unmasked pair cochannel.  Estimate (2.17) controls the
unmasked pair-preserving slice, whereas R-478 controls the unweighted
aggregate over one fixed collision kernel.  Neither theorem controls their
composition with this first-leakage multiplier.

The size mismatch is already visible before any limit.  One split-all
coordinate has `[r(r-1)]^r` labeled maps and normalization `r^(-r)`, so
the normalized absolute mass of its positive mask is

```text
r^(-r)[r(r-1)]^r=(r-1)^r.                           (2.24)
```

After `m` coordinates this crude mass is `(r-1)^(rm)`.  Thus the
bounded-payload uniformity used by R-478 cannot absorb the chronological
mask with a depth-independent constant.

A finite coefficient stress test makes the logical gap exact.  Take an
even number `L` of collision histories with the same `v<2r` equality
kernel, choose balanced signs `epsilon_nu in {+1,-1}`, and put

```text
c_nu=epsilon_nu/L,
chi_nu=1_(epsilon_nu=1).                             (2.25)
```

Then `sum_nu c_nu=0` and `sum_nu|c_nu|^2=1/L<=1`, so both the unweighted
aggregate and the contraction-energy test are harmless, while

```text
sum_nu chi_nu c_nu=1/2.
```

This is an abstract assigned coefficient field, not a physical
one-generator counterexample.  It proves only that contraction plus the
unfiltered R-478 estimate cannot justify first-leakage stopping.  To make
(2.22) rigorous one needs a new uniform Schur-multiplier, operator-valued
R-478, or signed masked-collision estimate for the actual chronological
coefficient field.

---

## 3. The chronological commutator and the lower-address remainder

The obstruction also has a literal finite-word form.  On a coefficient
field `c(Theta)` define the normalized right-append operators

```text
(mathcal A c)(Theta)
 =r^(-r)sum_(alpha in mathcal M_r)c(Theta alpha),

(mathcal H c)(Theta)
 =r^(-r)sum_(theta in mathcal H_r)c(Theta theta),    (3.1)
```

where `mathcal M_r` is the all-fiber-two alphabet and `mathcal H_r`
denotes the non-all-two letters after the lower-product ledger has been
separated.  At every finite word length,

```text
([mathcal H,mathcal A]c)(Theta)
 =r^(-2r)sum_(theta,alpha)
   [c(Theta theta alpha)-c(Theta alpha theta)].      (3.2)
```

R-485 controls `mathcal A mathcal H c`, because `H` is then the licensed
innermost nonconstant letter.  It does not control
`mathcal H mathcal A c`.  The exact identity

```text
mathcal H mathcal A c
 =mathcal A mathcal H c+[mathcal H,mathcal A]c       (3.3)
```

therefore isolates the missing chronological operation.  Proposition
2.1 makes every summand on the first side of (3.2) with a monochromatic
inner matching edge zero.  The remaining summands are precisely matrix
coefficients of the transverse corner (2.10).  Axis symmetry changes the
two word orders in (3.2), but does not identify their ordered limits, as
the R-495 audit emphasizes.

There is no lower-address gap hidden here.  If the tail equality kernel
has `v<2r` blocks and `t` full-degree blocks, R-478/R-485 gives

```text
O(N_tail^((v+t)/2-r)).                              (3.4)
```

The three extremal powers are

```text
-1/2,                1-r/2,                2-r.     (3.5)
```

Only finitely many equality kernels occur, so the unfiltered collision
part of a fixed two-letter transfer is
`O_(r,h)(N_tail^(-1/2))`, uniformly in a genuinely fixed older payload.
In the cumulant ledger the proper-image products cancel, while the
certified singleton/heavy terms tend to zero.  Thus, for this unfiltered
one-depth ledger, the surviving term is supported on `2r` distinct tail
addresses and on the fully intertwined condition (2.6).  Section 2.3
explains why the same reduction has not been proved after an unrestricted
chronological history mask.  The flat normalization of the injective term
is critical, so (2.11) gives only `O(1)`.

R-493 supplies, for the complete unfiltered endpoint,

```text
K_d=K_(d,B)^core
    +O_(r,h)(B^(-gamma))+O_(r,h)(B^(-r(r-2)))+o(1),
gamma=r-2-1/(r-1).                                  (3.6)
```

It does not give (3.6) separately for every signed history class in
(3.2).  Even at fixed `B`, a bounded moving test can track the same row
that defines the face.  Thus clipping does not turn weak convergence on
fixed pair payloads into operator-norm convergence on (2.10).

---

## 4. Cross-check of R-499's Hilbert--Schmidt all-two decay

The free transverse corner does not prevent a useful counting estimate
on a sufficiently thin family of histories.  The calculation is included
to audit the scalar-payload typing and orientation multiplicity of R-499;
the stronger constant-letter and density-threshold statements remain
registered there.

Assume `h!=0`, put

```text
sigma^2=||h||_2^2,
xi=(h tensor h)/sigma^2,
k_e=K_e xi,                    e in E_d.             (4.1)
```

The `k_e` are orthonormal.  In one target orientation let

```text
CalC_d=(CalK_d^*)^(tensor s)C_dCalK_d,

c_d(e_0;...;e_s)
 =<CalC_d k_(e_0),k_(e_1) tensor ... tensor k_(e_s)>.
                                                               (4.2)
```

Because `CalC_d` is a contraction with an `M_d`-dimensional domain,

```text
sum_(e_0,...,e_s)|c_d(e_0;...;e_s)|^2
 =||CalC_d||_HS^2<=M_d.                              (4.3)
```

### Proposition 4.1 (all-`A` exponential bound)

Let `mathcal F_d^A` be the oriented injective occurrence maps
`phi:O hookrightarrow W_d` for which every one of the `d` address
coordinates is all-fiber-two.  Let `D_d^(A^d)` be their contribution to
the physical disjoint pair sum.  Then (0.4) holds.

#### Proof

An all-fiber-two coordinate is a perfect matching of `O` followed by a
bijection of its `r` edges with `[r]`.  Hence its alphabet size is

```text
n_r=|mathcal M_r|=(2r)!/2^r.                         (4.4)
```

The coordinate maps of `phi` are uniquely determined by `phi`, so

```text
|mathcal F_d^A|<=n_r^d.                              (4.5)
```

Passing from an oriented occurrence map to the ordered tuple of
unordered target-role edges forgets exactly the independent orientation
of the two occurrences in each of the `r` target roles.  All `2^r`
orientations preserve injectivity and the all-`A` property.  R-485's
exact oriented normalization therefore gives

```text
D_d^(A^d)
 =sigma^(2r)N_d^(-r)2^r
   sum_(mathbf e in mathcal S_d^A)c_d(mathbf e),

|mathcal S_d^A|=|mathcal F_d^A|/2^r.                (4.6)
```

Cauchy--Schwarz and (4.3)--(4.6) yield

```text
|D_d^(A^d)|
 <=2^(r/2)sigma^(2r)N_d^(-r)
      sqrt(M_d n_r^d)
 <=2^((r-1)/2)sigma^(2r)
      [sqrt(n_r)/r^(r-1)]^d.                        (4.7)
```

It remains to check that the bracket is less than one.  Put

```text
a_r=n_r/r^(2r-2).
```

Directly,

```text
a_5=113400/5^8<1,                                   (4.8)

a_(r+1)/a_r
 =[(2r+1)/(r+1)] [r/(r+1)]^(2r-2)<1
                                             for r>=5. (4.9)
```

Thus `rho_r=sqrt(a_r)<1`.  QED.

Every coefficient in (4.6) is an entry of the one physical cochannel
`C_d`.  Its ordered row-limit history is part of the definition of
`eta_d`; (4.3) does not replace it by a coefficient from another order.
This is why the Hilbert--Schmidt proof avoids the `HA` interchange gap.

### Corollary 4.2 (a fixed number of exceptional axes)

If exactly `ell` of the `d` address axes are arbitrary and all others are
all-fiber-two, then the number of oriented histories is at most

```text
binom(d,ell) r^(2r ell)n_r^(d-ell).                  (4.10)
```

The proof of Proposition 4.1 therefore gives, for fixed `ell`,

```text
|D_(d,ell)|
 <=C_(r,h,ell)d^(ell/2)rho_r^d.                     (4.11)
```

The same holds after summing over `ell<=L` for any fixed `L`.  In
particular, the aggregate with one `H` letter and every other address
letter `A` decays exponentially, regardless of the position of `H`.

The fixed-`L` quantifier is essential.  In the operator expression
`mathcal H mathcal A c`, the outer prefix `Theta` is unrestricted and may
contain a number of arbitrary letters growing with `d`.  Summing those
prefixes replaces (4.10) by an exponentially larger family.  Therefore
(4.11) does not prove that the full chronological commutator (3.2)
decays.

---

## 5. An abstract R-151 contraction with a nonzero transverse corner

The following model shows exactly what the two face identities leave
free.  It is a Hilbert contraction model, not a probability joining.

Let the lower pair space be

```text
mathcal P_0=C k.
```

At the next level take mutually orthonormal vectors

```text
d_a,                  a in [r],
t_j,                  j in [r],                     (5.1)
```

and put

```text
mathcal P_1
 =span{d_a:a<r} direct_sum span{t_j:j<r}.
```

Define every face isometry by

```text
I_a k=d_a.                                           (5.2)
```

This pair geometry can be realized on the product of `r` fair signs:
take `d_a` to be the `a`-th coordinate character and

```text
t_j=d_jd_(j+1 mod r).                                (5.3)
```

Then the `d_a,t_j` are orthonormal, `E(t_j|d_a)=0` for every `a`, and
`t_j` is literally a transverse two-coordinate Hoeffding character.
Equivalently, on its one-dimensional endpoint spaces the polarized lift
is

```text
K_j(z,w)=zw t_j
        =[Q_j(z+w)-Q_j(z-w)]/4.                     (5.4)
```

Then `I_a^*t_j=0`, exactly as in (2.3).

Fix `0<=rho<1`.  In every target orientation `j` define contractions

```text
C_(j,0)k=rho k^(tensor s),

C_(j,1)d_a=rho d_a^(tensor s),

C_(j,1)t_j=t_0 tensor ... tensor t_(j-1)
                 tensor t_(j+1) tensor ... tensor t_(r-1),

C_(j,1)t_i=0                         if i!=j.        (5.5)
```

The displayed output tensors in (5.5) are mutually orthogonal.  Hence
`||C_(j,1)||=1`.  For every face `a`, direct substitution gives both
R-151 identities

```text
C_(j,1)I_a=I_a^(tensor s)C_(j,0),

C_(j,1)^*I_a^(tensor s)=I_aC_(j,0)^*.               (5.6)
```

Consequently

```text
C_(j,1)^*C_(j,1)I_a
 =I_a C_(j,0)^*C_(j,0).                             (5.7)
```

Thus the forward, adjoint, and positive-channel naturality statements
hold simultaneously on every face.  Nevertheless the fully transverse
top coefficient is

```text
<C_(j,1)t_j,t_0 tensor ... tensor t_(j-1)
                  tensor t_(j+1) tensor ... tensor t_(r-1)>=1. (5.8)
```

This violates the proposed conclusion that the transverse corner (2.10)
must vanish.  The example does not satisfy positivity, Markov origin,
the finite graph recursion, or realization by powers of one mixing
transformation.  Although its pair geometry is realized on a genuine
finite product probability space, the contractions (5.5) are not asserted
to be conditional-expectation cochannels of one joining.  The model proves
only the precise logical statement needed here: all R-151 face identities,
even in every target orientation, do not determine the pair-sector `HA`
corner.

---

## 6. Registered status

The physical pair projection is now exact.  Polarization and rerooting
annihilate every nonconstant outer letter that is monochromatic on at
least one pair of the inner all-two matching.  The remaining outer letter
must split every inner pair, and the resulting role observables lie in a
fully transverse quadratic shell.  R-478 removes every collision term
below `2r`, while R-151 removes every complete-face projection of that
shell; neither controls its transverse-to-transverse cochannel corner.

The complete all-`A` history tree is harmless by the R-499
Hilbert--Schmidt estimate, independently cross-checked in (4.7), and any
fixed number of exceptional axes is covered by (4.11).  What remains
unproved is a uniform estimate on the
commutator (3.2) with an unrestricted chronological prefix, equivalently
on the signed aggregate of the finite corners (2.10).  Pair-preserving
`H` runs do contract by (2.17), but the explicit `HHA` pattern
(2.18)--(2.21) leaks into a history-masked collision sector before those
losses can be multiplied globally.  The formal first-leakage estimate
(2.22) would give exponential decay, but its selector is an uncontrolled
cross-role Schur multiplier; the balanced array (2.25) shows that
unfiltered cancellation and contraction energy do not bound it.  The
abstract model (5.1)--(5.8) rules
out deriving the missing estimate from the R-151 identities alone.  A
closing theorem must use additional one-generator chronology, filtered
limit commutation, or signed control of the masked collision leakage.  No
stronger conclusion is registered.
