# R-218: soft process channels, posterior leakage, and Frobenius sectors

## 0. Scope and exact outcome

This note tests a tempting way to combine the dynamic face identities of
R-151 with independent full-support noise.  The finite-letter version has
a sharp dichotomy.  If a nonzero binary top response is passed through an
informative genuinely noisy channel, then already the first square has an
explicit forbidden cochannel coefficient.  For order `r` it is

```text
 beta^2 alpha^(2r-2)(1-alpha^2)
 --------------------------------,                    (0.1)
 sqrt(1-beta^2 alpha^(2r))
```

where `beta` is the hidden top coefficient and `alpha` is the maximal
one-letter correlation of the channel.  Hence simultaneous hidden and
observed R-151 reductions force

```text
 beta=0,       alpha=0,       or       alpha=1.       (0.2)
```

For a strictly positive full-rank binary channel, `0<alpha<1`, so a
nonzero response is impossible in the finite-letter model.  R-104 is
exactly the case `beta=1`; for `r=3`, (0.1) becomes its previously
computed leakage

```text
 (rho^(4/3)-rho^2)/sqrt(1-rho^2).                    (0.3)
```

The corresponding theorem on a stationary **process** has a different
and useful form.  Let `Q_d` be conditional expectation from an observed
depth-`d` cube process to its hidden cube process, let `J_d^X,J_d^Y` be
the literal zero-face embeddings, and put

```text
 B_d=J_d^Y Q_(d-1)^*,
 L_d=Q_d^*J_d^X-B_d.                                  (0.4)
```

The operator `L_d` is the extra posterior information about the hidden
face supplied by observations outside that face.  Its range is orthogonal
to the observed face space, and simultaneous hidden/observed forward
R-151 gives the exact Frobenius identity

```text
 [(B_d+L_d)^(tensor s)-B_d^(tensor s)]
             C_(d-1)^X Q_(d-1)=0,       s=r-1.        (0.5)
```

Every nonempty `L_d`-sector in (0.5) is orthogonal to every other one, so
each sector vanishes separately.  Simultaneous adjoint R-151 gives the
additional exact identity

```text
 L_d A_(d-1)^X Q_(d-1)^(tensor s)=0.                 (0.6)
```

For a full-column-rank finite memoryless channel, `Q_(d-1)` has dense
range.  Thus `L_d` annihilates the entire target-response space
`closure Ran A_(d-1)^X`, and all leg supports of `C_(d-1)^X` lie in
`ker L_d`.  This is a genuine all-depth consequence, with no constants
which deteriorate with depth.

It is not yet a contradiction.  The one-letter channel can be strictly
positive while the process channel has a nontrivial multiplicative
domain: a whole zero-entropy source may be exactly recoverable from its
infinite noisy output path.  In that case `L_d=0` on the recovered factor
at every depth.  Therefore one may not replace the process channel by its
one-letter singular value in (0.5).  The first unmodeled assertion needed
to turn (0.5)--(0.6) into an order drop is an origin-specific theorem that
either excludes global recovery of the bad response or makes some
outside-face observation improve its posterior.  Full support, full
one-letter rank, all R-151 identities, and all depths do not themselves
supply that theorem.

---

## 1. The channel functor on a joining hierarchy

Fix `r=1+s>=3`.  At depth `d`, let `H_d^X` and `H_d^Y` be the centered
`L2` spaces of a hidden and an observed cube system.  Couple them by a
coordinatewise channel and write

```text
 Q_d:H_d^Y -> H_d^X,
 Q_df=E(f(Y_d)|X_d).                                  (1.1)
```

The same notation on the full `L2` spaces includes the constants.  It is
a Markov contraction and `Q_d^*h=E(h(X_d)|Y_d)` in the canonical joint
coupling.

Suppose the depth-`d+1` laws are joinings of `r` innermost depth-`d`
slabs, with channels applied independently to the slabs conditional on
the hidden joining.  Let

```text
 C_d^X:H_d^X -> (H_d^X)^(tensor s),
 C_d^Y:H_d^Y -> (H_d^Y)^(tensor s)                    (1.2)
```

be their cochannels, and put `A_d^X=(C_d^X)^*` and
`A_d^Y=(C_d^Y)^*`.

### Lemma 1.1 (exact channel compression)

```text
 C_d^Y=(Q_d^*)^(tensor s) C_d^X Q_d,
 A_d^Y=Q_d^* A_d^X Q_d^(tensor s).                   (1.3)
```

#### Proof

For `f,h_1,...,h_s in H_d^Y`, conditional independence of the output
channels in distinct slabs gives

```text
 <C_d^Yf,tensor_i h_i>
  =E[f(Y_0) product_i h_i(Y_i)]
  =E[(Q_df)(X_0) product_i(Q_dh_i)(X_i)]
  =<C_d^XQ_df,tensor_iQ_dh_i>.                        (1.4)
```

This is the first formula in (1.3); taking adjoints gives the second.
QED.

Let

```text
 J_d^X:H_(d-1)^X -> H_d^X,
 J_d^Y:H_(d-1)^Y -> H_d^Y                           (1.5)
```

be pullback from the same literal zero face.  A function of the observed
face has channel expectation depending only on the hidden face, hence

```text
 Q_dJ_d^Y=J_d^XQ_(d-1).                              (1.6)
```

This forward equation is automatic.  Its adjoint analogue with `Q_d^*`
is generally false: observations outside the face can improve the
posterior of a hidden face variable.  That failure is exactly what (0.4)
measures.

### Lemma 1.2 (orthogonal posterior decomposition)

With `B_d,L_d` as in (0.4),

```text
 (J_d^Y)^*L_d=0,
 Q_d^*J_d^X=B_d+L_d,                                 (1.7)
```

and, for every `h in H_(d-1)^X`,

```text
 ||Q_d^*J_d^Xh||_2^2
   =||Q_(d-1)^*h||_2^2+||L_dh||_2^2.                 (1.8)
```

#### Proof

Using (1.6) and that both face maps are isometries,

```text
 (J_d^Y)^*Q_d^*J_d^X
  =(Q_dJ_d^Y)^*J_d^X
  =(J_d^XQ_(d-1))^*J_d^X
  =Q_(d-1)^*.                                        (1.9)
```

Subtracting `(J_d^Y)^*B_d=Q_(d-1)^*` proves the first
formula.  The two terms in (0.4) therefore have orthogonal ranges, and
Pythagoras gives (1.8).  QED.

Formula (1.8) is the exact strong-data-processing ledger.  Its second
term is not bounded below by a one-letter constant on process space.

---

## 2. The all-depth Frobenius sector theorem

Assume both hierarchies satisfy the full R-151 face identities at level
`d`:

```text
 C_d^XJ_d^X=(J_d^X)^(tensor s)C_(d-1)^X,
 A_d^X(J_d^X)^(tensor s)=J_d^XA_(d-1)^X,              (2.1)

 C_d^YJ_d^Y=(J_d^Y)^(tensor s)C_(d-1)^Y,
 A_d^Y(J_d^Y)^(tensor s)=J_d^YA_(d-1)^Y.              (2.2)
```

### Theorem 2.1 (orthogonal Frobenius sectors)

Put

```text
 V_d=C_(d-1)^XQ_(d-1).                               (2.3)
```

Then

```text
 [(B_d+L_d)^(tensor s)-B_d^(tensor s)]V_d=0.         (2.4)
```

More precisely, for every nonempty `S subset [s]`,

```text
 [tensor_(i in S)L_d tensor
  tensor_(i notin S)B_d]V_d=0,                       (2.5)
```

with the tensor legs kept in their displayed order.  The adjoint
identities also give

```text
 L_dA_(d-1)^XQ_(d-1)^(tensor s)=0.                  (2.6)
```

#### Proof

Use (1.3), (1.6), and hidden forward R-151:

```text
 C_d^YJ_d^Y
  =(Q_d^*)^(tensor s)C_d^XQ_dJ_d^Y
  =(Q_d^*)^(tensor s)C_d^XJ_d^XQ_(d-1)
  =(Q_d^*J_d^X)^(tensor s)C_(d-1)^XQ_(d-1)
  =(B_d+L_d)^(tensor s)V_d.                           (2.7)
```

On the other hand, observed forward R-151 and (1.3) at depth `d-1`
give

```text
 C_d^YJ_d^Y
  =(J_d^Y)^(tensor s)(Q_(d-1)^*)^(tensor s)
        C_(d-1)^XQ_(d-1)
  =B_d^(tensor s)V_d.                                 (2.8)
```

This proves (2.4).  By Lemma 1.2, `Ran B_d` lies in the zero-face space
and `Ran L_d` lies in its orthogonal complement.  Terms in the expansion
of (2.4) indexed by distinct subsets `S` therefore lie in mutually
orthogonal tensor sectors.  Their sum can vanish only if every term
vanishes, proving (2.5).

For the reverse identity, use the adjoint half of (1.3), (1.6), and
hidden adjoint R-151:

```text
 A_d^Y(J_d^Y)^(tensor s)
  =Q_d^*A_d^X(J_d^XQ_(d-1))^(tensor s)
  =Q_d^*J_d^XA_(d-1)^XQ_(d-1)^(tensor s)
  =(B_d+L_d)A_(d-1)^XQ_(d-1)^(tensor s).             (2.9)
```

Observed adjoint R-151 makes the same left side equal to

```text
 J_d^YQ_(d-1)^*A_(d-1)^XQ_(d-1)^(tensor s)
  =B_dA_(d-1)^XQ_(d-1)^(tensor s).                   (2.10)
```

Subtracting proves (2.6).  QED.

### Corollary 2.2 (full-rank response sufficiency)

Suppose `Q_(d-1)` has dense range.  Then `Q_(d-1)^*`, and hence `B_d`,
is injective, and

```text
 L_dA_(d-1)^X=0.                                     (2.11)
```

Furthermore, if `R_(d-1)` is the closed leg support of `C_(d-1)^X`,
namely the closed span of all one-leg slices of all `C_(d-1)^Xf`, then

```text
 R_(d-1) subset ker L_d,
 Ran C_(d-1)^X subset (ker L_d)^(tensor s).           (2.12)
```

#### Proof

The tensor power of a dense-range operator has dense range, so (2.6)
extends by continuity to (2.11).  Likewise (2.5) extends from
`C_(d-1)^XQ_(d-1)` to `C_(d-1)^X`.  Take a sector with exactly one `L_d`
leg.  Since every other `B_d` leg is injective, the kernel of that tensor
operator consists precisely of tensors whose selected leg lies in
`ker L_d`.  This follows first for the polar decompositions of the
operators and then by spectral truncation, or equivalently by applying
all bounded slice functionals on the injective legs.  Intersecting the
conclusions for all selected legs proves (2.12).  QED.

For a finite-alphabet stationary memoryless channel with full column
rank, `Q_0` has dense range on process `L2`: every hidden cylinder is the
conditional expectation of an observed cylinder because a tensor power
of the one-letter channel is onto, and cylinders are dense.  The same is
true for every finite cube channel `Q_d`.  Thus (2.11)--(2.12) apply to
the actual channel extension of an R-109 hierarchy.

In the homogeneous least-bad setup, let `G` be the fixed fair sign and
put

```text
 q=A_0^X(G^(tensor s)).                                (2.13)
```

If the base top coefficient is `beta`, then
`<q,G>=beta`, so `q!=0`.  Corollary 2.2 gives the concrete conclusion

```text
 L_1q=0.                                              (2.14)
```

Thus the first square does not merely kill an unspecified sector: it says
that the complete remote-coalition predictor of the marked sign gains no
posterior information from observations outside the marked face.  The
same statement holds for every target orientation and for all response
vectors in (2.11).

---

## 3. The finite-letter multiplicative-domain dichotomy

We now specialize to a finite probability model, where a state really is
one hidden bit rather than an entire stationary path.

Let `K` be a fair sign and pass it through any channel to an output `Y`.
Put

```text
 h(Y)=E(K|Y),       alpha=||h||_2.                    (3.1)
```

If `alpha>0`, define `e=h/alpha`.  Then

```text
 E e=0,       ||e||_2=1,       E(e(Y)|K)=alpha K.    (3.2)
```

Indeed, the centered hidden space is one-dimensional.  The positive
operator `QQ^*` acts on it by the scalar
`<K,QQ^*K>=||Q^*K||_2^2=alpha^2`, which proves (3.2).

The endpoints have their usual exact meaning:

```text
 alpha=0  iff K and Y are independent;
 alpha=1  iff K is measurable from Y.                 (3.3)
```

For a binary-output channel, full rank gives `alpha>0`, and strict
positivity of all transition probabilities gives `alpha<1`.

Let the hidden base line `(K_0,...,K_(r-1))` have law

```text
 P_beta(k)=2^(-r)(1+beta product_a k_a),
                       -1<=beta<=1.                  (3.4)
```

Thus every proper role family is iid fair and the top moment is `beta`.
Let a hidden square law have these line marginals and satisfy the hidden
cell R-151 identity.  Apply independent copies of the channel to all
square cells, producing the observed square.

### Theorem 3.1 (quantified soft-channel obstruction)

If the observed square also satisfies its cell R-151 identity, then

```text
 beta^2 alpha^(2r-2)(1-alpha^2)=0.                   (3.5)
```

When `|beta|alpha^r<1`, the norm defect of the observed forward identity
is at least the absolute value of (0.1).

#### Proof

Index a square cell by `(a,j)`, with `a` the outer face and `j` the
innermost slab.  Fix `a=0`, take slab `0` as target and slab `1` as the
distinguished remote slab.  Hidden R-151 says

```text
 E[K_(0,0)|remote hidden slabs]
   =beta product_(j=1)^(r-1)K_(0,j).                 (3.6)
```

Multiply by

```text
 product_(b=1)^(r-1)K_(b,1)
 product_(j=2)^(r-1)K_(0,j).                         (3.7)
```

All squared factors on the right disappear and the remaining first-slab
parity has mean `beta`.  Therefore the crossed support

```text
 S={(0,0)} union {(b,1):b!=0}
                 union {(0,j):j>=2}                  (3.8)
```

of size `2r-2` has hidden moment

```text
 E product_((a,j) in S)K_(a,j)=beta^2.               (3.9)
```

At distinct cells, (3.2) scales an observed `e`-moment by one factor
`alpha` per cell.  Hence the corresponding observed crossed moment is
`beta^2alpha^(2r-2)`.

The observed base line has top moment

```text
 rho=beta alpha^r.                                    (3.10)
```

Its proper marginals are product.  In one observed line put

```text
 p_0=product_(b=1)^(r-1)e_b,
 u_0=(p_0-rho e_0)/sqrt(1-rho^2).                    (3.11)
```

Then `p_0` and `e_0` are unit vectors with inner product `rho`, so `u_0`
is a unit vector orthogonal to `e_0`.  Directly from (3.2), or from the
first formula in (1.3), the observed base cochannel is

```text
 C_0^Ye=rho e^(tensor(r-1)).                          (3.12)
```

Pair the observed square cochannel `C_1^YJ_0e` against

```text
 u_0 tensor e_0^(tensor(r-2)).                        (3.13)
```

The actual pairing is

```text
 {beta^2alpha^(2r-2)-rho^2 over sqrt(1-rho^2)}
  ={beta^2alpha^(2r-2)(1-alpha^2)
      over sqrt(1-beta^2alpha^(2r))}.                 (3.14)
```

The R-151 value from `(J_0^Y)^(tensor(r-1))C_0^Ye` is zero, because its
first factor is `e_0` and `u_0` is orthogonal to it.  This proves (3.5)
and the stated norm lower bound.  At `|rho|=1`, the unnormalized version
of the same calculation gives (3.5) directly.  QED.

Equation (3.5) is a Frobenius/multiplicative-domain statement.  A nonzero
hidden response can survive an informative channel only when conditional
expectation is isometric on the hidden contrast.  By (3.3), that contrast
is then deterministically recoverable from one output letter.

---

## 4. The mandatory stress tests

### 4.1 R-104 soft tensor code

Take the hidden base coefficient `beta=1` and a binary symmetric channel
of sign attenuation `alpha=theta`.  Then the observed line coefficient is

```text
 rho=theta^r.                                         (4.1)
```

The crossed support in (3.8) has actual moment `theta^(2r-2)`, whereas
R-151 requires `theta^(2r)`.  At `r=3`, (3.14) is

```text
 theta^4(1-theta^2)/sqrt(1-theta^6)
  =(rho^(4/3)-rho^2)/sqrt(1-rho^2),                  (4.2)
```

exactly the R-201 leakage.  Thus the general channel calculation recovers
the earlier Walsh enumeration without using the tensor code beyond its
hidden R-151 identity.

### 4.2 The hard endpoint

At `alpha=1`, the output contrast is a deterministic copy of the hidden
bit.  The posterior leakage vanishes and every hidden face identity is
transported without loss.  This is precisely the hard tensor-code tower.
At `alpha=0`, the response is erased and the observed top coefficient is
zero.  These are the two exact endpoints in (3.5).

### 4.3 R-187 finite soft repairs

Every soft line `P_rho` can, as a one-line law, be obtained from the hard
parity line by a BSC with `alpha=|rho|^(1/r)` (up to a fixed affine sign
when `rho<0`).  If the R-187 square were the coordinatewise image of the
hard square under that same channel, its crossed moment would be

```text
 |rho|^(2-2/r).                                       (4.3)
```

The R-151 repair instead makes it exactly `rho^2`.  These values differ
for every `0<|rho|<1`.  Thus R-187 evades Theorem 3.1 in the only possible
way: its higher-level corrections are not independent site-channel images
of one hidden tower.  They correlate the completion routes while remaining
invisible to the prescribed proper marginals and finite face contractions.
The radius may shrink with depth, but no depth-dependent estimate is used
in (3.5).

### 4.4 The R-221 prefix/Markov stress

R-221 does not contradict Theorem 3.1.  Its soft coefficient belongs to an
external pairwise-independent self-joining of one Bernoulli marginal
algebra.  The prefix maps intertwine that joining's Markov cochannel, but
there is no hidden binary square followed by one independent observation
channel, and the next marginal law is not recursively identified with the
preceding external joining.  In the language of Sections 1--2, its natural
comparison channel is the identity (`alpha=1`); the number `rho` is a
joining coefficient, not a channel singular value.  It therefore stresses
the necessity of the channel-hierarchy and recursive-law hypotheses rather
than the calculation (3.14).

---

## 5. Why a stationary process is not one letter

For a stationary source process, a coordinate of an off-diagonal joining
is the **entire process state**, not merely its symbol at time zero.  A
memoryless channel is independent site by site, but the operator

```text
 Q_0^*:L2(source process)->L2(output process)          (5.1)
```

conditions on the whole output path.  It need not have the strict
one-letter contraction `alpha` on a source direction.  The exact
Pythagorean formula is (1.8), not an inequality obtained by replacing
`Q_d^*` by a scalar.

This is not a merely abstract warning.  There are mixing zero-entropy
binary processes with singular spectral type for which every
nondegenerate BSC output recovers the entire source process.  If `G_n` is
the centered source coordinate and `Y_n=G_nE_n` with `E E_n=theta!=0`,
then

```text
 Y_n-EY_n=theta(G_n-EG_n)+W_n,                        (5.2)
```

where the innovation `W_n` has Haar spectral measure and is orthogonal to
the source.  Projection of the noisy coordinate onto the singular spectral
support recovers `theta(G_0-EG_0)`, hence the whole binary source.  The
one-letter transition matrix is strictly positive and full rank when
`0<|theta|<1`, yet `Q_0^*` is isometric on the recovered source factor.

On such a recovered factor, conditioning on the observed face already
reveals the hidden face.  Consequently

```text
 Q_d^*J_d^Xh=J_d^YQ_(d-1)^*h,
 L_dh=0                                                (5.3)
```

for every recovered `h` and every depth.  Thus no universal process-level
strong-data-processing coefficient below one can be inferred from strict
positivity of the one-letter channel.

The same boundary is forced internally by threshold minimality.  R-202
shows that, under a least-order contradiction hypothesis, a
threshold-minimal zero-entropy bad factor is measurable from the output of
every full-column-rank memoryless channel.  Hence the multiplicative-domain
alternative in (5.3) cannot be discarded in the very setting where one
would want to use (0.5) for a contradiction.

---

## 6. Exact surviving lemma and exact unresolved step

The all-depth conclusion of this route is not merely that pairwise
independent joinings might fail to be product.  It is the following
fully quantified posterior statement:

```text
 every target response in closure Ran A_(d-1)^X gains exactly zero
 mean-square information from all observed cells outside its zero face,
 at every depth d.                                    (6.1)
```

Equations (1.8) and (2.11) prove (6.1) literally.  The forward identities
add the stronger tensor-leg statement (2.12).

To turn (6.1) into a contradiction one would need one of the following
new assertions.

1. **Response amplification:** some nonzero bad response is asymptotically
   determined by the growing collection of outside-face observations.
   Together with (6.1), this would put that response in the process
   multiplicative domain of the one-face channel.
2. **Recovery exclusion:** a nonzero response arising from the same
   separated powers of one mixing generator cannot belong to the common
   factor of a source and every full-support noisy output.

The first is an origin-sensitive infinite decoder theorem, not a finite
Frobenius identity.  The second is false for arbitrary mixing zero-entropy
processes by the singular-spectrum recovery example; it would require a
new property peculiar to the off-diagonal bad response.  Neither follows
from full support, full channel rank, static slab consistency, or any
finite collection of R-151 identities.

Thus R-218 closes the independent-softening route at its precise boundary:

```text
 finite letter / local sufficiency:  sharp endpoint dichotomy (3.5);
 full stationary process:            exact zero-leakage response sectors;
 missing bridge:                      exclude or exploit global recovery.
                                                               (6.2)
```

The formulas hold for every finite `r>=3`.  They use no ordering of the
original integer times and no rate of mixing.  In the actual R-109
application, the joint hidden/output hierarchies are extracted along the
same normalized separated rows; the iid channel noises become independent
copies in every distinct cube cell, so Lemma 1.1 applies without exchanging
the ordered limits.
