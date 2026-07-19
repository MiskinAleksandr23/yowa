# R-114: same-index inverse pairs, regular Gram limits, and the singular diagonal

## 0. Outcome

Let `r=s+1>=3` be a least failed order, normalize a separated bad row to

```text
a(m)=(0,a_1(m),...,a_s(m)),
min_i |a_i(m)| and min_(i<j)|a_i(m)-a_j(m)| -> infinity,       (0.1)
```

and let `A_a` be the coordinate action on the self-joining compactum.
At every finite index,

```text
A_(-a(m)) A_(a(m))=A_(a(m)) A_(-a(m))=Id.                    (0.2)
```

This note keeps the two signs coupled instead of replacing them by two
independent Ellis limits.  The resulting conclusions are exact, but they
do not force the top-order defect to vanish.

1. On the regular product Hilbert space `L^2(mu^r)`, put

   ```text
   V_a=I tensor U^(a_1) tensor ... tensor U^(a_s).
   ```

   Then, for arbitrary signs in the original row,

   ```text
   V_(a(m)) -> E_0,       V_(-a(m)) -> E_0                 (0.3)
   ```

   weakly, where `E_0` is conditional expectation onto the zeroth
   coordinate.  Nevertheless `V_(-a(m))V_(a(m))=I`.  In fact every fixed
   same-index word is classified: a balanced word in `V_(a(m))` and its
   adjoint is exactly `I`, while an unbalanced word converges weakly to
   `E_0`.  Thus the entire inverse-pair star-moment ledger is the direct
   sum of the trivial representation on `ran(E_0)` and the bilateral-shift
   ledger on `ker(E_0)`.

2. For every invariant probability on the joining compactum, joint
   pointwise limits of a homeomorphism and its inverse really are inverse
   almost everywhere.  This does not control the distinguished diagonal
   joining.  Its coordinate orbit is infinite, so every invariant
   probability gives the diagonal point mass zero.  Equivalently, the
   diagonal state is singular, and in the nontrivial case its restriction
   functional is unbounded for the product `L^2` norm.

3. There is a concrete one-generator compact affine system in which
   `H^(n_k)` and `H^(-n_k)` are exact inverse positive affine
   homeomorphisms, both sequences converge pointwise to the same continuous
   affine map `P`, and

   ```text
   P Delta=lambda,       P lambda=Pi,       P^2=c_Pi.       (0.4)
   ```

   The point `Delta` can be chosen extreme, and a finite factor of `lambda`
   is the full-support noisy-parity law

   ```text
   2^(-r)(1+rho product_i z_i),       0<|rho|<1.             (0.5)
   ```

   Hence all proper factors are product, the top channel is nonzero, and
   its norm is `|rho|<1`; there is no norm-one top sector.  This model also
   retains the **same-index** inverse relation, not merely two unrelated
   weak limits.

The exact missing property is therefore not inverse-pair compatibility.
It is continuity of the inverse cancellation at the singular
common-origin diagonal, or an origin-specific estimate putting that
diagonal evaluation into a fixed regular Hilbert/Markov topology.  The
stress model below is not the self-joining orbit of a mixing
`Z`-automorphism, and this absent common-origin tag is stated explicitly.

---

## 1. Coordinate action and exact indicator identities

Let `T` be an invertible mixing automorphism of `(X,B,mu)`.  Write

```text
C_a(x_0,...,x_s)=(x_0,T^(a_1)x_1,...,T^(a_s)x_s)       (1.1)
```

and, for an `r`-fold joining `eta`,

```text
A_a eta=(C_a)_*eta.                                    (1.2)
```

The diagonal and product joinings are denoted by `Delta` and `Pi`.  For a
rectangle `B=B_0 x ... x B_s`,

```text
(A_a Delta)(B)=mu(B_0 intersect intersection_(i=1)^s T^(-a_i)B_i).
                                                               (1.3)
```

No limiting argument is needed for the inverse formula.  At each row,

```text
(A_(-a)A_a eta)(B)
 =(A_a eta)(B_0 x T^(a_1)B_1 x ... x T^(a_s)B_s)
 =eta(B).                                                   (1.4)
```

The other order is identical.  Formula (1.4) is the full indicator-set
content of same-index cancellation.  It involves the moving sets
`T^(a_i)B_i`.  Weak convergence of `A_a Delta` tests fixed rectangles and
therefore does not permit passage to the last line of (1.4).

In Markov-kernel notation on `(X^r,mu^r)`,

```text
K_a(x,dy)=delta_(C_a x)(dy),       K_a^- =K_(-a),       (1.5)
```

and the exact Chapman--Kolmogorov identities are

```text
int K_a(x,dy)K_a^-(y,dz)=delta_x(dz)
 =int K_a^-(x,dy)K_a(y,dz).                              (1.6)
```

Thus any proposed consequence of the inverse tag must use more than
(1.4) or (1.6): those identities will be retained in all finite stages of
the stress tests below.

Normalization in (0.1) is sign-safe.  Starting from arbitrary pairwise
separated times `(n_0(m),...,n_s(m))`, subtract `n_0(m)` from every time.
This is a common translate in (1.3).  It gives `a_0=0` and
`|a_i(m)|->infinity`, whether the original times were positive, negative,
or interlaced.  No Weyl-chamber assumption is used in Sections 1--4.

---

## 2. The complete regular Hilbert ledger

Use the Koopman convention `U^n f=f o T^n`.  On

```text
H_r=L^2(mu^r)
```

the kernel (1.5) acts by the unitary

```text
V_a F=F o C_a
     =(I tensor U^(a_1) tensor ... tensor U^(a_s))F.    (2.1)
```

Let

```text
E_0 F(x_0,...,x_s)=int F(x_0,y_1,...,y_s)dmu^s(y).      (2.2)
```

### Theorem 2.1 (joint forward/backward weak limit)

For every row satisfying (0.1),

```text
V_(a(m)) -> E_0,       V_(-a(m)) -> E_0                (2.3)
```

in the weak operator topology.  At every `m`,

```text
V_(-a(m))=V_(a(m))^*,
V_(-a(m))V_(a(m))=V_(a(m))V_(-a(m))=I.                (2.4)
```

#### Proof

For elementary tensors `F=tensor_i f_i` and `G=tensor_i g_i`,

```text
<V_(a(m))F,G>
 =<f_0,g_0> product_(i=1)^s <U^(a_i(m))f_i,g_i>.       (2.5)
```

Twofold mixing, in both time directions, makes the `i`th remote factor
converge to `(int f_i)(overline{int g_i})`.  This is precisely
`<E_0F,G>`.  Finite linear combinations of elementary tensors are dense,
and the operators are contractions, which proves the first limit.  Replace
`a_i(m)` by `-a_i(m)` for the second.  Equations (2.4) are the finite
unitary identities.  QED.

The theorem uses only `|a_i(m)|->infinity`; the stronger pairwise
separation is already available after normalization.

### Corollary 2.2 (all same-index inverse words)

Let `epsilon_1,...,epsilon_l` belong to `{+1,-1}` and put
`d=sum_j epsilon_j`.  Then

```text
product_(j=1)^l V_(epsilon_j a(m))=V_(d a(m)),          (2.6)
```

and therefore

```text
WOT-lim_m product_j V_(epsilon_j a(m))
 = I,      if d=0,
 = E_0,    if d!=0.                                    (2.7)
```

For a Laurent polynomial `p(z)=sum_d c_d z^d`,

```text
WOT-lim_m p(V_(a(m)))
 =c_0(I-E_0)+p(1)E_0.                                  (2.8)
```

#### Proof

The coordinate unitaries commute, so (2.6) is exact.  If `d=0` it is the
identity.  If `d!=0`, then `|d a_i(m)|->infinity`; Theorem 2.1 applied to
the row `d a(m)` gives `E_0`.  Summing gives (2.8).  QED.

Thus no finite star-polynomial, Gram word, or same-index relative-square
word has been omitted.  On `ran(E_0)`, every `V_(a(m))` is literally the
identity.  On `ker(E_0)`, its nonzero Laurent moments tend weakly to zero,
exactly as for the bilateral shift.  For `F,G in ker(E_0)` and distinct
integers `d_j,d_k`,

```text
<V_(d_j a(m))F,V_(d_k a(m))G>
 =<V_((d_j-d_k)a(m))F,G> ->0,                          (2.9)
```

whereas the value for `d_j=d_k` is `<F,G>`.  The escaping copies become
asymptotically orthogonal; inverse cancellation returns all their norm only
when the two exponents match exactly.

In particular,

```text
<V_(a(m))F,V_(a(m))G>=<F,G>,                           (2.10)
```

but weakly passing each moving vector separately gives
`<E_0F,E_0G>`.  The missing energy is

```text
<(I-E_0)F,(I-E_0)G>.                                   (2.11)
```

Positivity gives a contraction and lower semicontinuity; it does not turn
weak convergence into the strong convergence needed to preserve (2.10).

### Markov form of the limit

The WOT limit `E_0` is the Markov kernel

```text
K_0(x,dz)=delta_(x_0)(dz_0) product_(i=1)^s mu(dz_i).  (2.12)
```

It satisfies `K_0^2=K_0`, not `K_0^2=I`.  Hence (1.6) can coexist with

```text
K_(a(m)) -> K_0,       K_(-a(m)) -> K_0               (2.13)
```

on every fixed `L^2` test.  This is already a concrete countermodel to
passing inverse composition through weak limits, and it uses the actual
coordinate powers of the original single transformation, not arbitrary
unrelated contractions.

---

## 3. Why the diagonal defect is absent from the regular ledger

For fixed `F`, the off-diagonal state is

```text
(A_a Delta)(F)=Delta(V_a F).                            (3.1)
```

The functional on the right is not a vector functional on `L^2(mu^r)`.
If `T` is nontrivial and mixing, the space is atomless.  For a set `B`
with `mu(B)=epsilon` and `r>=3`, put `F=1_(B^r)`.  Then

```text
Delta(F)=epsilon,       ||F||_(L^2(mu^r))=epsilon^(r/2),
Delta(F)/||F||_2=epsilon^(1-r/2) -> infinity.          (3.2)
```

Thus diagonal restriction is unbounded in exactly the Hilbert topology in
which (2.3) holds.  Formula

```text
Delta(V_(-a(m))V_(a(m))F)=Delta(F)                     (3.3)

```

is valid, but replacing the two unitaries by their WOT limits inside the
singular functional is not.

The top Hoeffding sector is especially transparent.  If every remote
factor of `F=f_0 tensor ... tensor f_s` is centered, then `E_0F=0` while
`||V_(a(m))F||_2=||F||_2`.  A bad higher correlation can be a nonzero
limit of the singular numbers `Delta(V_(a(m))F)` even though all regular
Hilbert matrix coefficients of `V_(a(m))` on this sector tend to zero.
Consequently the norm-one part `ran(E_0)` is merely the proper zeroth-role
sector.  It supplies no nonzero coefficient of the full top channel.

This is the same type boundary as R-073 in a sharper inverse-pair form.
The oriented cancellation uses `V^*V`; WOT supplies `E_0^*E_0=E_0`, and
the difference is the escaped Gram energy (2.11).  A positive Gram
construction therefore records norm without putting the singular diagonal
state into its Hilbert space.

### 3.1 Same-origin forward/backward rows raise the order

One can retain the common base point by considering the law of

```text
(x,(T^(a_i(m))x)_(i=1)^s,(T^(-a_i(m))x)_(i=1)^s).     (3.4)

```

This is a `(2r-1)`-fold off-diagonal joining.  After permuting the roles and
subtracting the smallest time one may put the original row in one chamber,
so the nonzero times in (3.4) are separated apart from the common anchor.
But a least-failed-order hypothesis controls only orders at most `r-1`,
not `2r-1`.  Without chamber thinning, cross collisions
`a_i(m)+a_j(m)=O(1)` can occur as well.  Thus the coupled Gram law either
raises the arity beyond the induction hypothesis or contains uncontrolled
collisions.  It does not create a lower-order coefficient.

Similarly, if

```text
q_m(x)=product_(i=1)^s U^(a_i(m))f_i(x),               (3.5)

```

then `<q_m,q_m>` is a same-row norm, whereas
`<q_m,q_m^->` with the inverse row uses the union of the times
`{a_i(m),-a_i(m)}`.  Polarization does not lower the number of moving
clusters.  This is the R-080 arity rise in inverse-pair notation.

---

## 4. Invariant measures on the joining compactum

There is a setting in which inverse cancellation *does* survive: an
invariant probability on the compactum.  It misses the diagonal point.

### Lemma 4.1 (inverse limits are inverse almost everywhere)

Let a countable group act on a compact metrizable space `K` by
homeomorphisms, let `theta` be an invariant Borel probability, and suppose

```text
h_m x -> P x,       h_m^(-1)x -> Qx                  (4.1)
```

for every `x in K`.  Then `P` and `Q` preserve `theta` and

```text
Q(Px)=x,       P(Qx)=x                                (4.2)

for `theta`-almost every `x`.

#### Proof

For `f in C(K)`, bounded pointwise convergence gives

```text
f o h_m -> f o P,       f o h_m^(-1) -> f o Q         (4.3)

```

strongly in `L^2(theta)`.  The two finite composition operators are
unitaries and are mutual adjoints.  Strong convergence of both factors
allows passage through their products, giving

```text
C_Q C_P=I=C_P C_Q.                                    (4.4)

```

Their norms also show that `P` and `Q` preserve `theta`.  A countable
dense family in `C(K)` separates points, so (4.4) implies (4.2) almost
everywhere.  QED.

Apply this to the coordinate action on `J_r(T)`.  If `T` is nontrivial and
mixing, the normalized orbit

```text
{A_a Delta:a in Z^s}                                  (4.5)

```

is infinite and has no repetitions.  Indeed equality of two graph
joinings, projected to coordinates `0,i`, would give
`T^(a_i-b_i)=Id`; a nontrivial mixing automorphism has no nonzero period.
For every coordinate-action-invariant `theta`, invariance assigns the same
mass to all points of (4.5), hence

```text
theta({Delta})=0.                                     (4.6)

```

Lemma 4.1 therefore proves inverse compatibility precisely off the point
at which the off-diagonal correlation is evaluated.  An invariant mean or
orbit average has the same defect: making the coordinate action unitary
forces the distinguished graph point to have zero Hilbert mass.  Extending
(4.2) from an almost-everywhere set to `Delta` would require continuity of
the Ellis limits at a transient orbit point or a uniform point-evaluation
estimate.  Neither follows from mixing.

---

## 5. A sharp one-generator soft-channel model

This section retains all same-index inverse identities, a continuous joint
forward/backward limit, an extreme distinguished point, and a soft
proper-independent top channel.

### 5.1 The symmetric sparse marker

Let `sigma` be the shift on `{0,1,2}^Z`.  Define

```text
a(0)=2,       a(+/-3^k)=1  (k>=1),       a(j)=0 otherwise,
b(0)=1,       b(j)=0       (j!=0),
z(j)=0        for all j.                                  (5.1)
```

Put

```text
Y=closure{sigma^j a:j in Z}.                            (5.2)
```

The only orbit-limit layers are the translates of `b` and `z`.  For
`n_k=3^k`, both forward and inverse powers converge pointwise on `Y` to
the same continuous map `p`:

```text
sigma^(n_k) -> p,       sigma^(-n_k) -> p,
p(sigma^j a)=sigma^j b,
p(sigma^j b)=z,
p(z)=z.                                                 (5.3)
```

To verify (5.3), fix a finite coordinate window.  Centering at either
marker `+3^k` or `-3^k` leaves one `1` in that window; all other markers
escape because their mutual gaps tend to infinity.  Centering a translate
of `b` sends its unique `1` out of the window.  These are also the only
ways a sequence of translates of `a` can have a nonzero limit, which proves
continuity at the two limit layers.  In particular,

```text
p^2=c_z.                                                (5.4)
```

Although `sigma^(n_k)` and `sigma^(-n_k)` are exact inverses for every
`k`, their two pointwise limits have constant composition.

### 5.2 Insert an arbitrary noisy-parity finite factor

Fix `0<|rho|<1`.  For `omega=(omega_0,...,omega_s) in {+1,-1}^r`, set

```text
w_omega=2^(-r)(1+rho product_(i=0)^s omega_i).          (5.5)
```

Choose distinct integers `q_omega`.  Since the finitely many points
`sigma^(q_omega)b` are distinct in the zero-dimensional compact space
`Y`, there are continuous functions `f_i:Y->[-1,1]` such that

```text
f_i(sigma^(q_omega)b)=omega_i.                         (5.6)
```

Define

```text
nu_0=sum_omega w_omega delta_(sigma^(q_omega)a),
nu_1=sum_omega w_omega delta_(sigma^(q_omega)b).        (5.7)
```

By (5.3),

```text
sigma_*^(+/-n_k)nu_0 -> nu_1,
sigma_*^(+/-n_k)nu_1 -> delta_z.                        (5.8)
```

To make the distinguished point extreme, let

```text
Omega=Y^Z,
V=the vertical shift,
K=M_V(Omega),                                           (5.9)
```

where `K` is the compact convex set of `V`-invariant probabilities.  Let
`H` apply `sigma` in every vertical coordinate.  It commutes with `V`, so
`H_*` is a positive affine homeomorphism of `K`.  Put

```text
Delta=nu_0^Z,       lambda=nu_1^Z,
Pi=delta_(z^Z).                                            (5.10)
```

The first two measures are vertical Bernoulli measures and hence are
extreme points of `K`.  Productization `nu |-> nu^Z` is continuous on
finite cylinders, so (5.8) gives

```text
H_*^(+/-n_k)Delta -> lambda,
H_*^(+/-n_k)lambda -> Pi.                               (5.11)
```

In fact (5.3) gives pointwise convergence on the whole of `K`:

```text
H_*^(n_k) -> P=(p^Z)_*,
H_*^(-n_k) -> P=(p^Z)_*.                               (5.12)
```

Indeed, for every continuous cylinder `F` on `Omega`,
`F o H^(+/-n_k)` converges pointwise and boundedly to `F o p^Z`; dominated
convergence applies to every measure in `K`.  The limit `P` is continuous
and affine, and

```text
P Delta=lambda,       P lambda=Pi,       P^2 eta=Pi
for every eta in K.                                    (5.13)
```

Every finite pair in (5.12) consists of mutual inverse homeomorphisms.
Thus the model retains the joint graph of the inverse pair, all balanced
word identities, positivity, affinity, continuity of the two limiting
maps, and a one-generator origin.

At vertical coordinate zero define `Z_i=f_i(y_0)`.  Under `lambda`, their
joint law is exactly (5.5).  Hence every proper subfamily is independent
and fair, while

```text
E(product_i Z_i)=rho,
E(Z_0 | Z_1,...,Z_s)=rho product_(i=1)^s Z_i.           (5.14)
```

The centered top channel is nonzero and has norm `|rho|<1`.  Full support
of (5.5) rules out a deterministic common bit or a unit-modulus phase.
Nevertheless (5.13) erases this channel after the second directional
application.

Lemma 4.1 is sharp in this model.  Since `P^2=c_Pi`, every
`H_*`-invariant probability on `K` is concentrated at `Pi`; the transient
points `Delta` and `lambda` have zero mass.  Thus all inverse cancellation
survives in every invariant `L^2` representation while failing at the
distinguished point.

### 5.3 Exact feature not supplied by the model

This is an audit model, not a counterexample to Rokhlin's conjecture.
The compactum `K` is not `J_r(T)` for a mixing automorphism, `H_*` is not
the coordinate action

```text
(Id,T^(a_1),...,T^(a_s))_*                             (5.15)
```

of one base transformation, and the point named `Delta` is not the
common-coordinate joining `x |->(x,...,x)`.  The proper independence in
(5.14) is an exact finite factor, but it is not the whole functorial family
of coordinate projections of a self-joining compactum.  Therefore the
model isolates, rather than removes, the possible origin-specific input:
one would have to use the common-coordinate diagonal and its compatibility
with every marginal to obtain a uniform estimate that is absent from
general affine dynamics.

---

## 6. Relation to R-073, R-074, and R-111

1. **R-073 (oriented versus Gram products).**  The inverse tag supplies
   the adjoint exactly, but this gives `V_m^*V_m=I` before the limit and
   `E_0^*E_0=E_0` after taking the two WOT limits.  The discrepancy is the
   full escaped energy on `ker(E_0)`.  A Gram dilation therefore does not
   recover the oriented Ellis composition at the diagonal.

2. **R-074 (compatible roots).**  Writing a row modulo a fixed `q` only
   inserts fixed residue unitaries before and after the operators in
   Theorem 2.1.  The residues cancel in the exact inverse word, while every
   nonzero divided exponent is still remote and has WOT limit `E_0`.
   Coherence over all `q` supplies no strong compactness and no bounded
   diagonal functional; the profinite residue bookkeeping does not change
   (3.2).

3. **R-111 (transient Ellis channel).**  Independent Ellis composition
   gave `Delta -> lambda -> Pi`.  Same-index inversion might have seemed
   stronger because it has the finite identity (0.2).  Equations
   (5.12)--(5.14) show that even a jointly convergent inverse pair with the
   same continuous limit can have exactly the same transient soft channel.
   What is discontinuous is the diagonal map

   ```text
   (h,h^(-1)) |-> h^(-1)h,                             (6.1)
   ```

   not either coordinate separately.

4. **Shift-unitary comparison.**  On `ker(E_0)`, Corollary 2.2 is exactly
   the familiar bilateral-shift example `S^(n_k),S^(-n_k)->0` weakly with
   `S^(-n_k)S^(n_k)=I`.  Theorem 2.1 proves that this is not merely an
   arbitrary-unitary analogy: it is the precise regular representation of
   the actual coordinate-power pair.  Section 5 supplies the complementary
   compact-state sector in which the soft boundary value remains visible.

---

## 7. Strongest surviving statement and exact gap

The same-index inverse route yields the following fully quantified package:

```text
finite indicator cancellation (1.4),
finite Markov cancellation (1.6),
all Laurent-word WOT limits (2.7)--(2.8),
all same-index Gram limits (2.9)--(2.11),
and invariant-measure inverse compatibility (4.2).      (7.1)
```

None supplies a nonzero proper-role coefficient or a norm-one component of
the top joining channel.  The only norm-one regular sector is `ran(E_0)`,
which forgets all remote centered roles.  The full defect is tested by the
singular diagonal functional (3.1).

A successful continuation would need a theorem specific to genuine
off-diagonal joinings, for example a uniform inequality of the form

```text
|Delta(F)| <= C ||F||_H                                (7.2)
```

on a fixed graph-origin subspace containing all `V_(a(m))F`, with a norm
`||.||_H` in which both inverse composition and weak limits are continuous.
For the ordinary product `L^2` norm (7.2) is false by (3.2); allowing the
subspace or constant to move with `m` merely restates the missing
uniformity.  Alternatively one would need an origin-specific continuity
theorem extending the almost-everywhere identities of Lemma 4.1 to the
zero-mass diagonal point.  Proving either conclusion for every mixing
automorphism is an order-reduction statement of the strength still absent.

Accordingly, inverse-pair compatibility is exhausted as a purely
operator/compactness mechanism.  It should be reopened only if a new
common-diagonal estimate, a fixed regularization retaining the top
coefficient, or a finite-arity marginal identity is proved from the actual
single-`T` graph origin.
