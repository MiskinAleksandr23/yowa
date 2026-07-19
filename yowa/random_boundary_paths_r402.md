# R-402 — Random boundary paths, separability, and the missing tail alignment

## 0. Outcome

Let `r=s+1>=3` and let `(eta_d)` be the ordered all-depth face hierarchy
obtained from one fixed mixing automorphism and one marked separated row.
Write

```text
H_d=L2_0(eta_d),
J_(d,a):H_(d-1)->H_d,          a in [r],              (0.1)
```

for pullback to the newest face `a`.  Fix a nonzero base response vector
`f in H_0`; when the response channel is relevant, assume additionally

```text
gamma=||C_0f||_2>0.                                  (0.2)
```

This branch asks whether the `r^d` norm-retaining copies at depth `d`
produce uncountably many boundary vectors and contradict separability.
They do not.  The exact result is as follows.

1. For a word `w in [r]^d`, let `J_w` be the composite face isometry.
   The cross-face reductions and ordinary twofold mixing give

   ```text
   J_u^*J_v=1_(u=v)I_(H_0).                            (0.3)
   ```

   Thus words which first diverge at any finite coordinate give orthogonal
   copies.  The forward and adjoint face identities independently give

   ```text
   C_dJ_w=J_w^(tensor s)C_0,
   C_d^*J_w^(tensor s)=J_wC_0^*.                      (0.4)
   ```

   Hence the response copies have the same orthogonality and norm `gamma`.
2. If `A,B` are iid uniform paths in `[r]^N`, then at depth `d`

   ```text
   E_(A,B)<J_(A|d)f,J_(B|d)g>
      =r^(-d)<f,g>.                                   (0.5)
   ```

   The first divergence is finite almost surely.  Randomization therefore
   makes the two copies asymptotically orthogonal; it does not force them
   to agree.
3. Suppose the depth spaces are isometrically placed in one separable
   Hilbert space and put `X_d(A)=J_(A|d)f` there.  The uncentered
   second-moment operator has

   ```text
   tr Q_d=||f||^2,
   ||Q_d||=r^(-d)||f||^2,
   ||Q_d||_HS^2=r^(-d)||f||^4.                        (0.6)
   ```

   Thus the norm escapes through increasing orthogonal rank.  No strongly
   measurable, norm-retaining boundary map `A->X(A)` can be a strong or
   in-probability limit of these sections.  A weak limit equal to zero is
   fully compatible with separability.
4. The finite obstruction is quantitative.  If one contraction `D`
   approximately sends all `r^d` copies to one vector `g`,

   ```text
   sup_w||DJ_wf-g||<=epsilon,
   ```

   then

   ```text
   ||g||<=epsilon+r^(-d/2)||f||.                      (0.7)
   ```

   The same conclusion holds with mean-square error over a uniform random
   word.  More generally, if `Z_d(A)=DJ_(A|d)f`, then two-iid-path Fubini
   gives

   ```text
   E_A||Z_d(A)||^2
    <=(1/2)E_(A,B)||Z_d(A)-Z_d(B)||^2+r^(-d)||f||^2. (0.8)
   ```

   Thus outputs of one word-independent contraction cannot both retain
   norm and coalesce across random divergent paths.  Applied to (0.4),
   the same statements hold for response copies with `||f||` replaced by
   `gamma`.
5. A single random path does have a legal standard Kolmogorov realization.
   Use the skew bonding map which restricts the next array to the face
   selected by that path.  Along this one fiber all `J_(A|d)f` are the same
   inverse-limit vector.  Different paths live in different fibers of a
   direct integral.  An individual fiber has boundary measure zero, so
   its section is not a separate vector of the total `L2` space.  This is
   exactly where the false uncountable-orthogonal-family proof breaks.
6. The hard tensor fields of R-249/R-394 and the countable-cell inverse
   limit of R-137 realize every finite formula above.  Their cell index set
   consists of eventually-zero paths and is countable.  A Bernoulli-random
   infinite path is almost surely not a cell.  The tempting replacement
   which assigns a nontrivial independent cell to every boundary path has
   an uncountably generated, nonstandard probability algebra and cannot be
   imported into the original standard system.  This says nothing against
   the standard skew one-path extension in item 5.

A sharply formulated sufficient route would be an additional same-sequence
identity aligning **path tail decoders**, not merely relabeling the raw face
copies.  It would place the outputs in one fixed standard proper-coalition
algebra, represent the physical decoder by one word-independent
contraction, and make two iid divergent-path outputs coalesce while their
norm stays positive.  Equations (0.7)--(0.8) would then give a
contradiction.  None of the projective, forward/adjoint, cross-face, or
finite marked-word identities supplies that certificate.  No claim is
made that every other possible alignment mechanism has been excluded.

---

## 1. Independent derivation of the finite-word formulas

### 1.1 Face isometries

At depth `d`, coordinates are indexed by `[r]^d`.  The newest face map

```text
pi_(d,a):X^([r]^d)->X^([r]^(d-1))                    (1.1)
```

restricts the newest coordinate to `a`.  Projectivity says

```text
(pi_(d,a))_*eta_d=eta_(d-1).                          (1.2)
```

Therefore pullback

```text
J_(d,a)h=h o pi_(d,a)                                (1.3)
```

is an isometry from `H_(d-1)` to `H_d`.  Repeated literal face
restrictions commute.  No axis-exchangeability or exchange of ordered
limits is used in this statement.

For two newest faces define the contraction

```text
R_(ab)^[d-1]=J_(d,a)^*J_(d,b):H_(d-1)->H_(d-1).      (1.4)
```

It obeys

```text
R_(aa)^[d-1]=I,
(R_(ab)^[d-1])^*=R_(ba)^[d-1].                       (1.5)
```

At the base, the two face copies arise from the same marked powers.  For
centered `h,k in H_0`,

```text
<h,R_(ab)^[0]k>
 =lim_m <h,U^(p_b(m)-p_a(m))k>=0,      a!=b,          (1.6)
```

by twofold mixing.  Negative or interlaced marked powers make no
difference, since only the escaping difference occurs.

The same finite graph calculation one level higher, followed in the
prescribed order, gives the interlevel reduction

```text
R_(ab)^[d]J_(d,c)=J_(d,c)R_(ab)^[d-1],               (1.7)
```

and its adjoint.  This is not the false cocycle
`R_(ab)R_(bc)=R_(ac)`; (1.7) moves one already formed cross operator
through a certified face.

### 1.2 Composite words and first divergence

For a word `w=(w_1,...,w_L)` beginning at level `k`, put

```text
J_w^[k]
 =J_(k+L,w_L)...J_(k+1,w_1):H_k->H_(k+L).            (1.8)
```

Repeatedly use (1.7) to push every cross operator down to level `k`.
Here is the induction with the letter order explicit.  For
`u=(u',a)` and `v=(v',b)` of length `L+1`,

```text
(J_u^[k])^*J_v^[k]
 =(J_(u')^[k])^* R_(ab)^[k+L] J_(v')^[k]
 =(J_(u')^[k])^* J_(v')^[k] R_(ab)^[k].             (1.9a)
```

The first equality uses exactly `R_(ab)=J_a^*J_b`, so the ordered pair is
`(u_(L+1),v_(L+1))`, not its reverse.  The second equality is (1.7)
iterated through the letters of `v'`.  Starting from the empty word gives

```text
(J_u^[k])^*J_v^[k]
 =product_(q=1)^L R_(u_qv_q)^[k].                    (1.9)
```

The product is ordered from the first letter to the last.  The factors do
commute because they lie in the same abelian diagonal Koopman algebra, but
commutativity is not needed below: at `k=0` a zero factor anywhere in this
ordered product annihilates it.

Putting `k=0`, equations (1.5)--(1.6) prove

```text
J_u^*J_v=1_(u=v)I.                                   (1.10)
```

If `u` and `v` first diverge after a common prefix of length `q-1`, then
the factors before `q` are identities and
`R_(u_qv_q)^[0]=0`; later factors are irrelevant.  Hence for
all `f,g in H_0`,

```text
<J_uf,J_vg>=1_(u=v)<f,g>,                             (1.11)
||J_uf-J_vf||=sqrt(2)||f||             (u!=v).        (1.12)
```

There are `r^L` vectors at this depth.  This is a finite orthogonal family
in the separable space `H_L`, not an uncountable family in one space.

### 1.3 Response copies

Let

```text
C_d:H_d->H_d^(tensor s)                               (1.13)
```

be one fixed orientation of the top cochannel.  The forward and reverse
same-row calculations give, independently,

```text
C_dJ_(d,a)=J_(d,a)^(tensor s)C_(d-1),
C_d^*J_(d,a)^(tensor s)=J_(d,a)C_(d-1)^*.             (1.14)
```

Induction over a word yields

```text
C_LJ_w=J_w^(tensor s)C_0,
C_L^*J_w^(tensor s)=J_wC_0^*.                         (1.15)
```

Therefore

```text
<C_LJ_uf,C_LJ_vg>
 =1_(u=v)<C_0f,C_0g>,                                (1.16)
P_LJ_w=J_wP_0,       P_d=C_d^*C_d.                   (1.17)
```

In particular a nonzero response is copied with unchanged norm `gamma`
onto `r^L` orthogonal blocks.  It is replicated, not aligned.

## 2. Random finite paths and second-moment escape

### 2.1 Exact two-path laws

Let `A=(A_q)` and `B=(B_q)` be iid paths whose labels are independent with
law `pi=(pi_0,...,pi_(r-1))`.  Put

```text
kappa=sum_a pi_a^2.                                   (2.1)
```

For the uniform law, `kappa=1/r`.  From (1.11),

```text
E_(A,B)<J_(A|d)f,J_(B|d)g>
 =kappa^d<f,g>,                                      (2.2)

E_(A,B)|<J_(A|d)f,J_(B|d)g>|^2
 =kappa^d|<f,g>|^2.                                  (2.3)
```

The first-divergence time `Q` has

```text
P(Q=q)=kappa^(q-1)(1-kappa),       q>=1.              (2.4)
```

Whenever `pi` has at least two positive atoms, `kappa<1` and `Q` is finite
almost surely.  Two random paths thus see the zero cross operator after a
finite random level.

There is also a probability-law formulation which uses no Hilbert
completion.  Sample `Y_d` with law `eta_d` and independent uniform words
`A|d,B|d`.  The two selected cells are the same with probability `r^(-d)`.
If their words differ, their first differing coordinate puts them in two
members of a proper slab family, so their joint law is `mu tensor mu`.
Consequently

```text
Law(Y_d(A|d),Y_d(B|d))
 =r^(-d)Delta_mu+(1-r^(-d))mu^tensor2
 ->mu^tensor2,                                        (2.5)
```

where `Delta_mu` is the diagonal coupling.  Fubini randomization sends two
boundary samples to product; it does not create a common decoder.

### 2.2 Mean and second-moment formulas

For uniform `A|d`, set

```text
X_d(A)=J_(A|d)f.                                     (2.6)
```

Within `H_d`, equations (1.10)--(1.11) give

```text
||E_A X_d(A)||^2=r^(-d)||f||^2.                       (2.7)
```

The positive trace-class uncentered second-moment operator

```text
Q_d=E_A |X_d(A)><X_d(A)|                             (2.8)
```

is `r^(-d)||f||^2` times the projection onto the span of the normalized
copies.  Therefore

```text
tr Q_d=||f||^2,
||Q_d||=r^(-d)||f||^2,
||Q_d||_HS^2=r^(-d)||f||^4.                          (2.9)
```

The trace does not disappear, but every fixed spectral direction does.
This is the precise separable-Hilbert version of mass escaping to new
branches.

### 2.3 No measurable norm-retaining boundary sections

Suppose there are isometries `I_d:H_d->H` into one separable Hilbert space
and a strongly measurable map

```text
X:[r]^N->H                                             (2.10)
```

such that

```text
I_dJ_(A|d)f ->X(A)                                   (2.11)
```

in probability and `||X(A)||=||f||` almost surely.  Since both sides are
bounded by the fixed norm, convergence in probability has a subsequence
which converges almost surely and then in `L2` over path space.

Take two iid paths.  Formula (2.3) and strong convergence give

```text
E_(A,B)|<X(A),X(B)>|^2=0.                             (2.12)
```

On the other hand,

```text
Q=E_A |X(A)><X(A)|                                   (2.13)
```

is a positive trace-class operator with

```text
tr Q=||f||^2>0,
||Q||_HS^2=E_(A,B)|<X(A),X(B)>|^2.                   (2.14)
```

Equations (2.12)--(2.14) are impossible.  This proves:

> **Random-boundary no-go.**  The finite norm-retaining sections have no
> strongly measurable, norm-retaining limit in one separable Hilbert
> space.  Any measurable weak boundary limit must lose norm; zero is the
> canonical possibility.

The same proof applies to the response sections in (1.16), replacing
`||f||` by `gamma`.  It also shows why merely saying that uncountably many
paths exist is insufficient: measurability and a common Hilbert space are
the hypotheses that create the contradiction, and the actual hierarchy
does not provide them.

### 2.4 A quantitative cross-depth obstruction

Even before taking a boundary, arbitrary common embeddings cannot make a
random child close to its parent.  Put

```text
x_w=I_dJ_wf,
y_(wa)=I_(d+1)J_(wa)f.                               (2.15)
```

For fixed `w`, Bessel's inequality gives

```text
sum_(a in [r])
 |<x_w/||f||,y_(wa)/||f||>|^2<=1.                    (2.16)
```

Hence the average real inner product is at most `r^(-1/2)`.  Averaging in
the uniform parent and child gives

```text
E_(w,a)||x_w-y_(wa)||^2
 >=2||f||^2(1-r^(-1/2)).                              (2.17)
```

For an `L`-generation jump, the same argument gives

```text
E||x_w-y_(wu)||^2
 >=2||f||^2(1-r^(-L/2)).                              (2.18)
```

Thus no clever choice of common embeddings makes the raw random path
Cauchy.  The zero-face embedding is even more explicit: the zero child is
the parent, while every nonzero child is orthogonal to it.  A uniform path
then has mean squared jump `2||f||^2(1-1/r)` at every generation.

## 3. What one standard random-path space does provide

### 3.1 The skew Kolmogorov inverse limit

Let `E_d=[r]^d times X^([r]^d)` with law

```text
zeta_d=u_d tensor eta_d,                              (3.1)
```

where `u_d` is uniform word measure.  Define the bonding map

```text
Phi_(d+1)(a_1,...,a_(d+1),x)
 =(a_1,...,a_d,pi_(d+1,a_(d+1))x).                   (3.2)
```

Projectivity (1.2) gives

```text
(Phi_(d+1))_*zeta_(d+1)=zeta_d.                       (3.3)
```

This is a countable projective system of standard Borel probability
spaces.  Its Kolmogorov inverse limit `(E_infinity,zeta_infinity)` is
standard.  It carries one random path `A` and one array history selected
along that path.

For `f in H_0`, define at level `d`

```text
F_d(a,x)=J_(a|d)f(x).                                 (3.4)
```

By construction,

```text
F_(d+1)=F_d o Phi_(d+1).                              (3.5)
```

Thus all these functions are one and the same vector `F_infinity` on the
inverse limit.  This is not an uncountable family: the path label is part
of the sample point.

### 3.2 Direct-integral interpretation

Disintegrate over the path coordinate:

```text
L2(E_infinity,zeta_infinity)
 =int_[r]^N^direct-sum H^A du(A).                     (3.6)
```

The field `A->F^A` in (3.5) is one measurable direct-integral vector.
For every deterministic path `a`, its fiber has `u({a})=0`.  A vector
supported only on that fiber is zero in the total `L2` space.  Therefore
the nonzero fiber sections cannot be counted as uncountably many mutually
orthogonal vectors of (3.6).

Two iid paths live naturally on the product of two such direct integrals.
Their fibers are separate; Fubini supplies no canonical equality between
the two copies.  Formula (2.5) is the lawful finite-depth comparison and
has product limit.

### 3.3 Why a common two-path history is not automatic

The bonding map (3.2) depends on the selected label.  If two paths choose
different labels `a!=b` at one generation, their restrictions are

```text
pi_(d+1,a)x,        pi_(d+1,b)x.                      (3.7)
```

These are two distinct face arrays.  A two-path inverse system cannot
declare both equal to the one common preceding array without changing
their joint law.  In fact the proper-slab law makes the two arrays
independent copies of `eta_d`.  Conditioning them to agree is generally a
singular diagonal operation.

One may instead split the history into two independent fibers at the
first divergence.  That is a legitimate standard coupling, but it
forgets any literal common ancestor and yields the product behavior in
(2.5).  A same-sequence theorem aligning the two histories would be new
information, not a consequence of Kolmogorov extension.

## 4. Common-decoder attenuation and two-path alignment

### 4.1 Uniform finite-word theorem

Let `(x_w)_(w in [r]^d)` be the copies `J_wf`, let `D:H_d->K` be a
contraction into any Hilbert space, and suppose

```text
sup_w||Dx_w-g||<=epsilon.                             (4.1)
```

If `||g||<=epsilon` there is nothing to prove.  Otherwise, with
`e_w=x_w/||f||`,

```text
<D^*g,e_w>
 =||f||^(-1)<g,Dx_w>.                                (4.2)
```

```text
Re <g,Dx_w> =||g||^2-Re <g,g-Dx_w>
 >=||g||(||g||-epsilon).                              (4.3)
```

Bessel and `||D^*g||<=||g||` give

```text
r^d ||g||^2(||g||-epsilon)^2/||f||^2
 <=||D^*g||^2<=||g||^2.                              (4.4)
```

Therefore

```text
||g||<=epsilon+r^(-d/2)||f||.                        (4.5)
```

This is sharp in scale: projection onto the normalized sum of the
`r^d` copies maps every copy to the same vector of norm
`r^(-d/2)||f||`.

### 4.2 Random/Fubini version

The uniform hypothesis can be weakened to one random path.  If

```text
(E_A||DJ_(A|d)f-g||^2)^(1/2)<=epsilon,                (4.6)
```

then Jensen, (2.7), and contractivity give

```text
||g||
 <=||g-E_A DJ_(A|d)f||+||D E_AJ_(A|d)f||
 <=epsilon+r^(-d/2)||f||.                            (4.7)
```

Thus two-iid-path/Fubini replacement is strong enough to audit a claimed
common decoder without ever selecting uncountably many sections.

### 4.3 Two-iid-path alignment inequality

There is a useful formulation which does not posit a preselected common
target.  Let `A,B` be iid uniform depth-`d` words, let `D:H_d->K` be one
contraction independent of the word, and put

```text
Z_d(A)=DJ_(A|d)f.                                    (4.8)
```

Equation (2.7) gives

```text
||E_A Z_d(A)||^2<=r^(-d)||f||^2.                     (4.9)
```

The elementary iid identity

```text
E_(A,B)||Z_d(A)-Z_d(B)||^2
 =2E_A||Z_d(A)||^2-2||E_AZ_d(A)||^2                 (4.10)
```

therefore proves

```text
E_A||Z_d(A)||^2
 <=(1/2)E_(A,B)||Z_d(A)-Z_d(B)||^2
   +r^(-d)||f||^2.                                  (4.11)
```

Consequently, for one word-independent contraction, pairwise coalescence
of two iid path outputs forces their mean-square norm to vanish.  This is
the precise Fubini substitute for choosing an uncountable family of
sections.

### 4.4 Response and proper-coalition interpretation

For a contraction `D:H_d^(tensor s)->K`, apply the same proof to

```text
y_w=J_w^(tensor s)C_0f.                              (4.12)
```

These are orthogonal and have norm `gamma`.  A common contraction which
aligns all remote response copies therefore has output norm at most

```text
epsilon+r^(-d/2)gamma.                               (4.13)
```

It also obeys the two-path estimate

```text
E_A||D y_(A|d)||^2
 <=(1/2)E_(A,B)||D y_(A|d)-D y_(B|d)||^2
   +r^(-d)gamma^2.                                  (4.14)
```

A conditional expectation onto one fixed common factor is a contraction.
Hence a nonzero proper-coalition factor common to every divergent word
would have to violate (4.13) or (4.14).  Path-dependent conditional
expectations do not do so: each may invert its own face embedding, but they
do not produce one random variable in one fixed sub-sigma-algebra.

This reverses the tempting separability conclusion.  Orthogonal branching
does not force two decoders to agree.  If an independent same-sequence
argument did force nonattenuated agreement through one word-independent
physical contraction in a proper coalition, then (4.14) would give the
contradiction and close the least failed order.

## 5. The exact same-sequence alignment still missing

At a finite graph stage, two face copies are related by the actual unitary

```text
U_d^(p_b(m)-p_a(m)).                                  (5.1)
```

After the ordinary separated limit, its WOT shadow on centered fixed
vectors is the zero operator (1.6).  The graph unitaries retain norm only
on vectors which move with `m`.  Multiplying WOT limits, choosing a
path-dependent moving vector, or exchanging the depth and row limits is
not licensed.

The projective and marked-word package proves every finite equation
(1.7)--(1.17).  It does not provide any of the following sufficient types
of additional data.

1. **Common-extension alignment.**  Isometries of all depth spaces into
   one standard `L2` and a nonzero strongly measurable boundary section.
   The raw copies cannot satisfy this by Section 2.
2. **Common proper decoder.**  Contractions
   `D_d:H_d^(tensor s)->K`, independent of the word and landing in one
   fixed proper-coalition algebra, and `g!=0` such that, with
   `y_w=J_w^(tensor s)C_0f`,

   ```text
   E_A||D_d y_(A|d)-g||^2->0.                         (5.2)
   ```

   The response version of (4.7) shows that this certificate contradicts
   the finite-word ledger.
3. **Physical two-path alignment.**  A single contraction `D_d` at each
   depth, independent of the word and realized by one fixed
   proper-coalition observation, such that

   ```text
   liminf_d E_A||D_d y_(A|d)||^2>0,
   E_(A,B)||D_d y_(A|d)-D_d y_(B|d)||^2->0.           (5.3)
   ```

   Equation (4.14) makes these two lines incompatible.  Deriving both from
   the same marked row would therefore close the least-order
   contradiction.

The word-independence in items 2--3 is essential.  The tautological
pathwise adjoints

```text
D_(A,d)=(J_(A|d)^*)^(tensor s)                       (5.4)
```

send `y_(A|d)` back to `C_0f` for every path.  They merely relabel each
selected fiber and depend on its entire word; they are not one physical
conditional expectation on a fixed proper-coalition algebra.  Thus they
give no cross-path equality in the original system and no contradiction.
An adequate same-sequence provenance identity would have to descend these
pathwise relabelings to a single word-independent physical decoder, or
supply some genuinely different order-lowering mechanism.  The present
forward, adjoint, star, slab, cross-face, and finite crossed-word formulas
do not perform that descent; other mechanisms are not ruled out here.

## 6. Mandatory hard-field and countable-cell stresses

### 6.1 The tensor field

Let

```text
W_r={u in F_2^r:sum_i u_i=0},
V_d=W_r^(tensor d).                                   (6.1)
```

Take Haar `K in V_d` and independent biased cell signs `Z_v`.  The full
cell is `(K_v,Z_v)` and the centered sign

```text
f(K_v,Z_v)=(-1)^(K_v)Z_v                             (6.2)
```

has a fixed nonzero top line response.  Restriction to every proper slab
family is onto and hence product.  Two distinct cells are independent,
so their centered face copies obey (1.10) exactly.  Every forward and
adjoint face reduction holds; distinct cross-face operators vanish.
Thus this concrete probability model realizes the whole finite random-path
Gram and attenuation ledger.

It is a static/projective stress, not a one-`T` counterexample.  It does
not supply automorphisms `S_d` which realize every `eta_(d+1)` as the
ordinary off-diagonal cluster of `(eta_d,S_d)` along the same marked
integer row.  That absent dynamic provenance is precisely why the model
tests all finite deductions without deciding the original conjecture.

Its countable projective realization uses the cell set

```text
I_r=[r]^((N))
 ={a in [r]^N:a_q=0 for all but finitely many q}.      (6.3)
```

This is a countable union of finite sets.  It contains every finite word
followed by the zero tail and hence every finite-depth test, while its
`L2` space remains separable.  A uniform random path has infinitely many
nonzero labels almost surely and is not an element of `I_r`.  The symbol
`K_A` is therefore not defined in this standard inverse-limit field.

For one chosen path, the skew construction of Section 3 gives a separate
fiber and retains (6.2).  Two chosen paths give separate fibers after
divergence.  This does not manufacture a common hard bit.  The full tensor
field may contain a tail secret recoverable from **all** roles along fresh
countable axes, but every proper role coalition is independent of that
secret.  It therefore supplies exactly the wrong coalition for order
descent.

### 6.2 The R-137 countable-cell inverse limit

R-137 works on the same kind of countable set `I_q=[q]^((N))` and imposes
the line parity equations in every fresh axis.  Countability is essential:
one full-measure event handles all cells, finite used-axis sets, and
countably many empirical limits.  The resulting compact group is
metrizable and its probability algebra is standard.

Every random finite prefix is represented, but a Bernoulli boundary path
is not a cell.  The empirical full-arm decoder at a fixed countable cell
recovers its hidden boundary bit; every proper arm coalition over all
fresh axes remains iid and independent of it.  Hence the model evades both
false steps:

```text
finite prefixes -> an uncountable family of measurable boundary cells,
full-coalition tail recovery -> a proper-coalition common factor.       (6.4)
```

The additional full-support nonmedial factor in R-137 does not change this
ledger.  It shows that visible positivity and all countable face
intersections do not supply the missing cross-path alignment.

### 6.3 The concrete independent-cell extension is nonstandard

There is one precise tempting construction.  Attach a nontrivial
independent cell `Xi_A` to every `A in [r]^N` and take their product law.
For one fixed nonconstant centered `h`, the coordinate functions

```text
h(Xi_A),                 A in [r]^N,                  (6.5)
```

form an uncountable orthogonal family.  Consequently this product `L2` is
nonseparable and its completed probability algebra is not countably
generated.  Realizing the boundary in this way has changed the category;
it gives no contradiction inside the original standard probability
space.

This statement is deliberately limited to the independent-cell
extension.  The skew construction of Section 3 is standard because it
carries one random selected history; its deterministic path fibers are
null and do not yield the coordinate family (6.5).  These are two
different constructions, not a theorem that every possible boundary
extension must have one of these two forms.  Any proposed third extension
must explicitly construct its joint measurable sections and check the
separability of its `L2` before using an uncountable-family argument.

## 7. Quantifier, arity, and induction audit

1. **Ordered limits.**  Every formula in Section 1 is finite-depth and is
   obtained after earlier scales are fixed.  No `d->infinity` limit is
   exchanged with a marked-row limit.
2. **Two iid paths.**  Equations (2.2)--(2.5) use finite word spaces and
   ordinary Fubini.  They are the lawful replacement for an uncountable
   simultaneous family.
3. **Measurability.**  The no-go theorem assumes strong measurability
   explicitly.  A pathwise choice on null fibers is not promoted to an
   `L2` vector.
4. **Signed/interlaced rows.**  Only the differences in (1.6) occur, so
   negative powers and arbitrary ordering chambers are covered.
5. **All arities.**  The constants are `r^d`, `r^(-d/2)`, and
   `2(1-r^(-1/2))`; nothing is special to `r=3`.
6. **Countable dense algebras.**  They make all finite-depth face and word
   limits simultaneous, but they do not make the boundary index set
   countable or align null fibers.
7. **No hidden common factor.**  Equality of abstract fiber labels is not
   equality of measurable random variables in the original system.  A
   proper-coalition factor must be exhibited as one fixed conditional
   expectation or sigma-algebra before (4.13)--(4.14) can be invoked.
8. **Induction frontier.**  If same-sequence provenance supplied the
   nonzero word-independent proper decoder in (5.3), the attenuation
   theorem would contradict it at large depth for the least failed `r`.
   This would
   close that induction step, and repeating it would close every finite
   order.  The required alignment is not derived.

## 8. Mechanism-grouped registry ledger

### Finite face-word mechanism

**Proved.**  The composite Gram formula (1.9), first-divergence
orthogonality (1.10)--(1.12), and the response-copy formulas
(1.15)--(1.17), independently from face projectivity, cross-face
reductions, and twofold mixing.

### Random-path/separability mechanism

**Proved.**  The iid two-path formulas (2.2)--(2.5), second-moment escape
(2.7)--(2.9), measurable-boundary no-go (2.10)--(2.14), and the sharp
cross-depth lower bounds (2.17)--(2.18).  Finite branching admits weak
escape to zero and creates no uncountable family in one separable space.

### Kolmogorov/Fubini mechanism

**Proved.**  One random path has the standard skew inverse limit
(3.1)--(3.5).  Its uncountable path fibers form one direct integral;
individual null fibers are not global vectors.  Two iid paths give a
product/orthogonal limit, not decoder agreement.

### Common-decoder mechanism

**Proved.**  Uniform and random approximate alignment by one contraction
obey the exact attenuation `epsilon+r^(-d/2)||f||`; the response version
has `||f||` replaced by `||C_0f||`.  The two-path estimate (4.11) says that
outputs of one word-independent contraction cannot simultaneously
coalesce and retain mean-square norm.  This closes that precise
common-decoder mechanism, not every possible alignment mechanism.

### Stress and provenance mechanism

**Passed stresses.**  The hard tensor/noise field realizes all finite
formulas and retains a fixed response.  Its standard inverse limit, and
the stronger R-137 simultaneous-axis model, use only countably many
eventually-zero cells.  Full-coalition tail secrets remain private from
every proper coalition.  The concrete independent-cell all-boundary
extension is nonstandard and nonseparable; the different standard skew
extension has null individual fibers.  This is an audit of those two
constructions, not a classification of every possible extension.

### Exact frontier

**Missing estimate.**  A same-marked-sequence descent from the tautological
path-dependent adjoints (5.4) to one word-independent physical decoder in
one fixed proper-role algebra, with the two positive-energy/coalescence
properties (5.3).  Finite graph unitaries align moving vectors before the
limit, but their fixed-vector WOT limits are zero.  No current projective
or marked-word identity transports that norm through both the depth and
row limits.  This is a sufficient missing certificate, not an exhaustive
classification of all possible future mechanisms.

**Status.**  Completed/registered random-path and separability audit.  No
nonseparability contradiction, proper-coalition factor, or unrestricted
order descent is claimed.
