# Independent hostile audit of R-711 — all-face branching and occurrence rank

## 0. Verdict

**ACCEPT with one mandatory centered-factor reading of (2.5).**

The occurrence-top projection does commute with every literal diagonal-face
conditional expectation in the displayed fair product cube.  The `r`
pulled-back lower interactions are centered functions of disjoint independent
slabs, so the `L2` branching factor `r` is exact.  The Hilbert projective
branching theorem is also correct, including preservation of projective norm
under the factorwise face embeddings.  Finally, the pure-tensor argument has
the stated sharp exponent `r^(-r)` when there are `2r` occurrence factors.

There is one important scope point.  The last inequality in (2.5),

```text
sum_a ||P_(a,x)u_x||_2^2 <=||u_x||_2^2,
```

is false for a general noncentered `u_x`: a nonzero constant is fixed by all
`r` face projections and gives `r||u_x||_2^2` on the left.  In R-711 the
natural occurrence factors are the centered spaces
`H_(d,x)=L2_0(beta_(d,x))` from (0.1), so every factor in a projective
decomposition may and must be taken centered.  If `pi` is instead defined in
the ambient full `L2` factors, apply the norm-one orthogonal projections
`Q_x:L2->L2_0` factorwise to a decomposition first.  Since
`F_d=(tensor_x Q_x)F_d`, this produces a centered decomposition at no greater
cost, after which (2.5) applies.  Thus the frozen theorem needs no
mathematical repair, but downstream use without this centering step would be
invalid.

The other mandatory scope condition is already explicit in the primary:
orthogonality comes from disjoint fair sign slabs under one product reference
law.  Equal face marginals in an abstract projective field do not imply it.
R-711 therefore supplies a local fair-cube necessary condition, not the
missing theorem that the full cyclic physical `eta` hierarchy has this cube
and all these diagonal face identities.

The frozen artifacts are

```text
a28cc904d753f2af23cfd4844e2d31469bea984dfa60266ed61ecf10e70b60ed
    full_face_barycentric_exposure_r711.md
0efee006f2d23273d4405f003b3f00fe0dc1200bf8449d0051b25aa16ecbb238
    verify_r711_full_face_barycentric.py
```

Their checker and manifest pass.  The independent checker is
`verify_audit_r711_full_face_barycentric.py`; it imports no primary code.

---

## 1. Occurrence-top and diagonal-face projections

For one occurrence write

```text
Q_x=I-E_(beta_(d,x)),
P_(a,x)=E[ . | G_(a,x)].                            (1.1)
```

Conditional expectation preserves constants and total expectation, so

```text
P_(a,x)Q_x f=P_(a,x)f-Ef
                 =Q_xP_(a,x)f.                     (1.2)
```

On the product occurrence cube,

```text
Top_O=tensor_x Q_x,
P_a=tensor_x P_(a,x).                               (1.3)
```

Equations (1.2)--(1.3) prove the claimed commutation.  The independent
checker verifies it on every Walsh character of a finite two-slab cube;
those characters form a basis, so this is an operator identity rather than a
test on selected functions.

Suppose the full density face equation is

```text
P_a p_d=J_a p_(d-1).                                (1.4)
```

The canonical face map factorizes over occurrences,
`J_a=tensor_x J_(a,x)`.  Moreover

```text
Q_x J_(a,x)=J_(a,x)Q_x^(d-1),                       (1.5)
```

because integrating an embedded slab function under the depth-`d` fair cube
is the same as integrating the lower function.  Apply `Top_O` to (1.4), use
(1.2) and (1.5), and subtract the constant sector.  This gives exactly

```text
P_aF_d=J_aF_(d-1).                                  (1.6)
```

No forward/adjoint channel, cochannel, or one-`T` origin is used in this
deduction.

---

## 2. Orthogonality and `L2` branching

For `a!=b`, the sigma-fields `G_a` and `G_b` use disjoint fair sign blocks.
If `f` and `g` are centered and measurable in those respective fields, then

```text
<f,g>=Ef Eg=0.                                      (2.1)
```

Every `J_aF_(d-1)` is centered.  Hence the `r` vectors in (1.6) lie in
mutually orthogonal centered face subspaces.  Bessel gives

```text
||F_d||_2^2
 >=sum_a||P_aF_d||_2^2
 =r||F_(d-1)||_2^2.                                 (2.2)
```

The equality model `sum_aJ_aF_(d-1)` is legitimate in the isolated top
Hilbert sector: projecting to face `b` retains its `b` summand and kills all
other centered independent summands.  It need not be a positive density,
which is exactly the firewall stated by R-711.

Since `F_d` is an orthogonal Hoeffding component of `p_d-1`,

```text
chi^2(lambda_d|beta_d)=||p_d-1||_2^2>=||F_d||_2^2.  (2.3)
```

Iteration proves the factor `r^d`.  If the density is not in `L2`, the
left-hand side is infinite and the inequality remains true in the extended
sense.

### Why projectivity alone is insufficient

Take one fair sign `X` and declare all `r` nominal face fields to be the
same sigma-field `sigma(X)`.  Every face marginal can be identified with the
same lower law and `P_aX=X` for all `a`, but

```text
||X||_2^2=1 <r=sum_a||P_aX||_2^2.                   (2.4)
```

Thus equal/projective face laws do not imply (2.2); disjoint independence
under `beta_d` is indispensable.  The independent checker contains this
exact two-atom countermodel.

---

## 3. Projective tensor norm

Let

```text
H_(d,x)=L2_0(beta_(d,x))
```

and let `pi_d` be the projective norm on
`tensor_pi_(x in O)H_(d,x)`.  For a centered pure tensor
`u=tensor_xu_x`, put

```text
q_(a,x)=||P_(a,x)u_x||_2.
```

For fixed `x`, the projected vectors are centered and belong to mutually
orthogonal slab spaces, so

```text
sum_a q_(a,x)^2<=||u_x||_2^2.                       (3.1)
```

With `m=|O|=2r>=2`, generalized Holder on the finite label set gives

```text
sum_a product_x q_(a,x)
 <=product_x(sum_a q_(a,x)^m)^(1/m)
 <=product_x(sum_a q_(a,x)^2)^(1/2)
 <=product_x||u_x||_2.                              (3.2)
```

The middle inequality is the unnormalized finite-dimensional inclusion
`ell_2 subset ell_m` in norm form, `||q||_m<=||q||_2`, valid for `m>=2`.
Every direction and exponent in frozen (2.5) is correct.

For a centered projective decomposition

```text
F_d=sum_n tensor_xu_(n,x),
```

apply (3.2) termwise and use the definition of projective norm:

```text
sum_a pi_d(P_aF_d)<=pi_d(F_d).                      (3.3)
```

If one starts with an ambient full-`L2` decomposition, replace every factor
by `Q_xu_(n,x)`.  The tensor sum still equals `F_d`, while
`||Q_xu_(n,x)||<=||u_(n,x)||`; this supplies the centered decomposition
needed above without increasing its cost.

### 3.1 Face embeddings preserve `pi`, not just Hilbert norm

Each lower-to-face map `J_(a,x)` is a Hilbert isometry and its adjoint is a
contraction satisfying

```text
J_(a,x)^*J_(a,x)=I.                                  (3.4)
```

Functoriality of the projective norm under contractions gives both

```text
pi_d((tensor_xJ_(a,x))F)<=pi_(d-1)(F),
pi_(d-1)(F)
 =pi_(d-1)((tensor_xJ_(a,x)^*J_(a,x))F)
 <=pi_d((tensor_xJ_(a,x))F).                        (3.5)
```

Hence equality holds.  Applying this to (1.6) turns the left side of (3.3)
into `r pi_(d-1)(F_(d-1))`, proving frozen (0.5).

It would not be enough to know that a whole-tensor map is an isometry for
the Hilbert tensor norm: projective norm remembers the factorization.  The
physical `J_a` is valid because it is the tensor product of the occurrence
isometries in (3.4).

---

## 4. Pure occurrence tensors and the exponent

Assume

```text
F_d=t_d tensor_(x in O)M_(d,x),
F_(d-1)=t_(d-1)tensor_(x in O)M_(d-1,x),             (4.1)
```

where all factors are centered unit vectors and `t_(d-1)!=0`.  Then
`t_d!=0`, because a zero upper interaction cannot have a nonzero face.
Factorization of conditional expectation and pure-tensor uniqueness yield

```text
P_(a,x)M_(d,x)=c_(a,x)J_(a,x)M_(d-1,x),
product_xc_(a,x)=t_(d-1)/t_d.                       (4.2)
```

The projective equality is for each fixed `a`.  Since the lower factors are
unit, (3.1) becomes

```text
sum_a|c_(a,x)|^2<=1                                 (4.3)
```

for every occurrence `x`.

Put `k=|t_(d-1)/t_d|`.  Multiplying the absolute form of (4.2) over all
`r` labels and applying AM--GM to the `r` squared coefficients at each
occurrence gives

```text
k^r
 =product_x product_a|c_(a,x)|
 <=product_x[(1/r)sum_a|c_(a,x)|^2]^(r/2)
 <=product_x r^(-r/2).                              (4.4)
```

There are `m=2r` occurrences, so the right side is

```text
r^[-(r/2)(2r)]=r^(-r^2).
```

Taking the `r`-th root gives exactly

```text
k<=r^(-r).                                          (4.5)
```

No exponent `r^(-2r)`, `r^(-r/2)`, or extra square root is missing.  For
`r=4`, taking every face coefficient equal to `1/2` saturates (4.3)--(4.5):
the product across eight occurrences is `(1/2)^8=4^(-4)`.

If every `M_(d,x)` is a centered sign, the product sign takes both values
under the occurrence-product reference, so
`1+t_d product_xM_(d,x)>=0` exactly when `|t_d|<=1`.  Iterating (4.5) gives

```text
|t_0|<=r^(-rd)|t_d|<=r^(-rd),                       (4.6)
```

and an all-depth hierarchy has `t_0=0`.  Integrating any omitted pair in
any perfect matching kills the top product, so the one-depth stress really
does have every proper matching marginal product.  This does not extend the
argument to sums or entangled occurrence tensors.

---

## 5. Local fair cube versus the cyclic physical hierarchy

R-711 proves the implication

```text
certified fair product occurrence cube
+ all r literal diagonal-face density identities
  => L2/projective branching and pure-tensor decay.                 (5.1)
```

It does **not** prove any converse or the antecedent for an arbitrary
cyclic `eta` hierarchy.  A physical application must separately verify all
of the following.

1.  The newest address slabs are disjoint independent fair sign blocks in
    every occurrence under one common reference measure.
2.  The occurrence Hoeffding top sector used in (0.1) is the physical sector
    selected by the response, not merely a formally rematricized tensor
    axis.
3.  For each common label `a`, conditional expectation to the diagonal
    occurrence face has exactly the inherited lower density with no change
    of reference or Radon--Nikodym factor.
4.  The face embedding factorizes across occurrences as in (3.4).

Proper-product role marginals, equality of abstract face laws, selected
`P/Q` row/column faces, and one-`T` origin do not by themselves establish
these four facts.  Conversely, R-711 uses none of the forward/adjoint
channels, simultaneous physical cuts, crossed objective, injective address
typing, or marked graph recursion.  Its conclusion is therefore a necessary
local restriction on a certified cube, not the R-708 total-mass-one
barycentric exposure and not a multiple-mixing proof.

The primary states this firewall in Sections 0, 1, 4, and 5.  No frozen
scope repair is required.

---

## 6. Final hostile checklist

* `Top_O` and `P_a` commute factor by factor.
* The diagonal face count is `r`, not `r^(2r)`.
* Orthogonality is only for centered functions of independent slabs.
* Frozen (2.5) is valid only after centering each occurrence factor.
* Factorwise `J_(a,x)` and its contractive adjoint preserve projective norm.
* Bessel gives the factor `r` in both `L2` and projective mass.
* Pure-tensor uniqueness is applicable because both amplitudes are nonzero.
* With `2r` occurrences, AM--GM gives `r^(-r)` per depth.
* Positivity supplies only `|t_d|<=1`; it does not bound general growing-rank
  top interactions.
* Nothing here identifies occurrence-projective mass with the calibrated
  R-708 role-quadratic response mass.

No counterexample to the correctly centered R-711 theorem was found.  The
appropriate verdict is **ACCEPT with the centered-factor scope mandatory**.
