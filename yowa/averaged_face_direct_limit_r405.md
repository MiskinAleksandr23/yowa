# R-405: averaged face direct limits and the diagonal/product singularity

> **R-435 scope correction.**  The full-space hypothesis
> `J_(d,a)^*J_(d,b)=delta_(ab)I` below is an abstract assumption, not a
> proved property of the literal newest-outer face maps on all of
> `H_(d-1)=L2_0(eta_(d-1))`.  R-394's outer cross operators may be nonzero
> on new-layer vectors.  The physical hierarchy has the required
> orthogonality on persistent base-cell word sectors, where the finite-word
> angle calculations remain valid.  Thus the full direct limits and
> partial isometry in this note are abstract conditional constructions;
> they are not full-space direct limits already realized by the one-`T`
> hierarchy.

## 0. Scope and outcome

The actual all-depth face hierarchy contains `r^d` mutually orthogonal
persistent copies of a base centered observable at depth `d`.  This note
tests the stronger abstract model in which the one-level outer face maps
have orthogonal ranges on the whole centered space.  Under that hypothesis
the normalized face sum is an exact isometry and produces one
norm-retaining Hilbert direct limit; the response channel survives in a
second direct limit.

The two limits are, however, different.  The response uses the **same face
label in every remote role**, whereas the ordinary tensor power of the source
limit uses independent face labels.  If `s=r-1`, their one-level overlap is

```text
alpha=r^((1-s)/2)<1,
```

and their depth-`d` overlap is `alpha^d`.  Probabilistically, the common-label
law is product-label law conditioned on `s` paths being equal.  The event has
probability `r^(-d(s-1))`, the likelihood ratio is `r^(d(s-1))`, the
Hellinger affinity is `alpha^d`, and the relative entropy is
`d(s-1)log r`.  Thus the diagonal direct limit and the product direct limit
are mutually singular.  The literal finite-level/Hellinger comparison, and
every comparison obtained from a uniformly integrable change of these label
laws, loses the response; renormalizing that comparison has exponentially
growing norm.  There is nevertheless a canonical bounded Hilbert partial
isometry which resamples the other role labels and maps the diagonal average
to the product average.  It is not positive or unital on the ambient
probability `L2` space; its positive unital normalization attenuates the top
sector.  This distinction is part of the exact boundary below.

This gives an exact abstract averaged version of the singular-graph
boundary.  The hard tensor field realizes all formulas, so neither Hilbert
direct limits nor standardness alone identify the two limits.  To attach
the full-space construction to the physical hierarchy one first needs a
new one-`T` outer-face orthogonality theorem; a useful completion would then
also need a positive comparison from common to independent labels.

## 1. Abstract face hierarchy

Fix `r>=3` and put `s=r-1`.  Let `H_d` be Hilbert spaces and suppose that for
every `d>=1` there are isometries

```text
J_(d,a):H_(d-1)->H_d,             a in [r],           (1.1)
```

with orthogonal ranges:

```text
J_(d,a)^*J_(d,b)=1_(a=b)I.                            (1.2)
```

In the literal mixing hierarchy, twofold mixing gives the base cross
operator zero, and the certified reductions propagate zero on persistent
base-face copies.  They do not prove (1.2) on every new-layer vector:
R-394 retains possibly nonzero outer cross operators on the full spaces.
All results below are therefore conditional on (1.2), or apply after
restriction to a persistent word sector where the displayed compositions
are defined.

Put

```text
K_d=H_d^(tensor s).                                   (1.3)
```

Let `C_d:H_d->K_d` be contractions satisfying the forward face identity

```text
C_d J_(d,a)=J_(d,a)^(tensor s) C_(d-1).               (1.4)
```

The adjoint identity is available in the full hierarchy but is not needed
for the direct-limit construction.  A least-order defect supplies some
`f in H_0` for which

```text
gamma=||C_0f||>0.                                     (1.5)
```

## 2. Two normalized face averages

Define

```text
A_d=r^(-1/2)sum_(a<r)J_(d,a):H_(d-1)->H_d,            (2.1)

B_d=r^(-1/2)sum_(a<r)J_(d,a)^(tensor s)
       :K_(d-1)->K_d.                                 (2.2)
```

### Proposition 2.1

Both `A_d` and `B_d` are isometries, and

```text
C_d A_d=B_d C_(d-1).                                  (2.3)
```

### Proof

Using (1.2),

```text
A_d^*A_d
 =r^(-1)sum_(a,b)J_(d,a)^*J_(d,b)=I.                 (2.4)
```

Tensoring (1.2) gives

```text
(J_(d,a)^(tensor s))^*J_(d,b)^(tensor s)
 =1_(a=b)I,
```

so the same calculation proves `B_d^*B_d=I`.  Summing (1.4) over `a` and
dividing by `sqrt r` proves (2.3).  QED.

Let

```text
H_A=indlim(H_d,A_(d+1)),
K_B=indlim(K_d,B_(d+1)).                               (2.5)
```

Write `i_d:H_d->H_A` and `j_d:K_d->K_B` for the canonical isometries.  By
(2.3), the formula

```text
C_bar i_d h=j_d C_dh                                  (2.6)
```

is well defined on the dense direct-limit union and extends to a
contraction `C_bar:H_A->K_B`.  Moreover,

```text
||C_bar i_0f||=||C_0f||=gamma.                        (2.7)
```

Thus normalized averaging does not attenuate the response.  Any proposed
proof that says all face averages must decay is false at the Hilbert level.

## 3. The ordinary tensor-product direct limit

The tensor power of the source average is

```text
D_d=A_d^(tensor s)
 =r^(-s/2)sum_(a_1,...,a_s)
    J_(d,a_1) tensor ... tensor J_(d,a_s).             (3.1)
```

It is an isometry `K_(d-1)->K_d`.  Let

```text
K_D=indlim(K_d,D_(d+1)).                               (3.2)
```

Tensor products commute with this isometric direct limit: the map induced
by

```text
h_1 tensor ... tensor h_s
 |-> i_dh_1 tensor ... tensor i_dh_s                  (3.3)
```

extends to a canonical unitary

```text
K_D = H_A^(tensor s).                                 (3.4)
```

Indeed, simple tensors whose factors initially occur at different levels can
all be moved isometrically to their maximum level, and such tensors are dense.

The response target `K_B` is not this product limit.

### Proposition 3.1 (one-level angle)

For every `d`,

```text
B_d^*D_d=D_d^*B_d=alpha I,
alpha=r^((1-s)/2).                                    (3.5)
```

Consequently, if `B_[d:1]=B_d...B_1` and
`D_[d:1]=D_d...D_1`, then

```text
B_[d:1]^*D_[d:1]=alpha^d I.                           (3.6)
```

### Proof

Expand (2.2) and (3.1).  A term

```text
(J_a^*)^(tensor s)(J_(b_1) tensor ... tensor J_(b_s))
```

is nonzero exactly when `b_1=...=b_s=a`, in which case it is the identity.
There are `r` such terms, each with coefficient
`r^(-(s+1)/2)`.  This proves (3.5).  Equation (3.6) follows inductively,
because the middle one-level composition is the scalar `alpha I`.  QED.

Since `s>=2`, `alpha<1`.  Thus for fixed base vectors `y,z in K_0`,

```text
<B_[d:1]y,D_[d:1]z>=alpha^d<y,z> ->0.                (3.7)
```

The canonical same-finite-level pairing between `K_B` and `K_D` therefore
converges weakly to zero.  An abstract unitary between the two separable
Hilbert direct limits can of course be chosen, but it is not induced by the
finite face identifications and carries no positivity, multiplication, or
probability-algebra meaning.

### 3.2 A canonical Hilbert resampling partial isometry

There is a bounded comparison which must not be overlooked.  At one level,
on the pure centered tensor sector, put

```text
L_a=J_(d,a)^(tensor s),
M_a=J_(d,a) tensor A_d^(tensor(s-1)),
V_d=sum_(a<r)M_aL_a^*.                                (3.8)
```

The `L_a` have mutually orthogonal ranges.  The `M_a` do too, because their
first tensor-coordinate ranges are orthogonal.  Hence `V_d` is a partial
isometry of norm one.  Direct expansion gives

```text
V_dB_d=D_d.                                           (3.9)
```

Thus mere bounded Hilbert comparison does **not** lose the averaged response:
the operation keeps the first face label and averages fresh independent
labels in the other `s-1` roles.

What fails is positivity on the full probability `L2` space.  On uncentered
spaces, `J_a^*` is conditional expectation, while `A_d1=sqrt(r)1`.  The
formally positive extension of the sum in (3.8) sends

```text
1 |-> r^((s+1)/2)1.                                  (3.10)
```

Its positive unital normalization can be written

```text
V_d^(+)=r^(-1)sum_a
 [J_(d,a) tensor P_d^(tensor(s-1))]
 (J_(d,a)^*)^(tensor s),

P_d=r^(-1)sum_bJ_(d,b).                              (3.11)
```

On the pure centered tensor sector,

```text
V_d^(+)=r^(-(s+1)/2)V_d.                              (3.12)
```

It therefore attenuates the desired component at every level.  Conversely,
retaining (3.9) uses the centered Hoeffding sector implicit in (3.8), which
is not a positive probability-algebra operation.  This partial isometry is
more canonical than an arbitrarily chosen unitary, but it still gives no
joining or conditional expectation to which mixing can be applied.

## 4. Exact probability and information ledger

At depth `d`, let

```text
W=[r]^d.
```

There are two label laws on `W^s`:

```text
q_d(w_1,...,w_s)=r^(-d) 1_(w_1=...=w_s),             (4.1)

p_d(w_1,...,w_s)=r^(-ds).                             (4.2)
```

The first is the common word used by `B_[d:1]`; the second consists of the
independent words used by `D_[d:1]`.  If

```text
E_d={w_1=...=w_s},
```

then

```text
p_d(E_d)=r^(-d(s-1)),
q_d=p_d(.|E_d),
dq_d/dp_d=r^(d(s-1))1_(E_d).                          (4.3)
```

Hence

```text
TV(q_d,p_d)=1-r^(-d(s-1)),                            (4.4)

Aff(q_d,p_d)=sum sqrt(q_dp_d)
             =r^(-d(s-1)/2)=alpha^d,                 (4.5)

D(q_d||p_d)=d(s-1)log r.                              (4.6)
```

Formula (4.5) is precisely the Hilbert angle (3.6).  The likelihood ratios
in (4.3) are not uniformly integrable under `p_d`; under the product boundary
law, `E_d` decreases to the null event that all `s` infinite paths agree.
Under the diagonal boundary law that event has probability one.  The two
limits are mutually singular even though each is a standard Borel
probability law on the countable product boundary.

This corrects two possible shortcuts:

1. standardness does not identify diagonal and product path laws;
2. finite-level absolute continuity is useless here without a uniform
   density or contiguity estimate.

## 5. Positive averages and the cost of normalization

Before Hilbert normalization, define the positive averages

```text
P_d=r^(-1)sum_aJ_(d,a)=r^(-1/2)A_d,                  (5.1)

Q_d=r^(-1)sum_aJ_(d,a)^(tensor s)=r^(-1/2)B_d.       (5.2)
```

They are averages of probability-space pullbacks and preserve constants on
the uncentered `L2` spaces.  On the centered sectors their norms are
`r^(-1/2)`.  The face identity gives

```text
C_dP_d=Q_dC_(d-1).                                    (5.3)
```

The independent-role positive average is

```text
P_d^(tensor s)=r^(-s/2)D_d.                           (5.4)
```

It contracts a centered tensor by `r^(-s/2)`, whereas the common-label
average in (5.2) contracts by only `r^(-1/2)`.  Dividing out the latter
contraction produces the isometries `A_d,B_d`, but simultaneously multiplies
the product/diagonal likelihood ratio by the exponential factor in (4.3).
Thus positivity and norm retention occur on opposite normalizations.

More explicitly, any comparison which uses the literal finite-level
identity on `K_d` has matrix coefficient `alpha^d` between fixed direct-limit
vectors by (3.7).  Keeping that coefficient nonzero by scalar normalization
requires norm at least `alpha^(-d)=r^(d(s-1)/2)`.  This is the exact
uniform-integrability boundary; it is not a removable choice of constants.

## 6. Stress models and the one-`T` frontier

The hard tensor/parity field used in R-249 and R-394 has complete faces with
the orthogonality (1.2), a nonzero pure-top response, and the exact forward
face identity (1.4) at every depth.  It therefore realizes the nonzero direct
limit channel (2.6) simultaneously with the exponential singularity
(4.3)--(4.6).  The label boundary itself is the standard space `[r]^N`; no
nonstandard probability algebra is needed for this diagonal/product split.
What the hard field lacks is the full marked realization by powers of one
fixed mixing `Z`-automorphism across all depths.

The countable-cell inverse limit of R-137 gives the same finite formulas and
makes clear that a physical cell path and an independently sampled boundary
path are different objects.  Randomizing the label does not manufacture a
common physical decoder.

A sufficient new theorem would have to produce, from the one-`T`
off-diagonal origin, comparison maps

```text
W_d:(K_d, common-label geometry)->(K_d, product geometry)              (6.1)
```

which are positive or multiplicatively compatible, uniformly bounded on the
actual response vectors, coherent across the marked depths, and nonvanishing
in the limit.  Finite face projectivity gives only (4.3), whose densities
diverge.  Neither an arbitrary Hilbert-space unitary nor the canonical
centered partial isometry (3.8) is a substitute for (6.1): the first has no
finite provenance and the second is not positive/unital on the ambient
probability space.

If such a comparison placed `C_bar i_0f` nontrivially in
`H_A^(tensor s)` while preserving the proper-face product structure, it would
create a fixed tensor-level response to which lower-order mixing or an
adjoint square could be applied.  Establishing that comparison is an
origin-specific compatibility statement of theorem strength; it is not
proved by the averaged construction itself.  All signed-time issues occur
before the hierarchy is formed and are already absorbed by the pairwise
escaping differences in (1.2).

**Corrected status.**  The direct-limit, angle, and positive-normalization
theorems are exact under the abstract full-space orthogonality hypothesis.
For the actual one-`T` hierarchy, only their persistent base-word-sector
restrictions are certified; full-space physical provenance remains open.
