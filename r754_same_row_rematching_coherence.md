# R-754: same-row rematching coherence and a graph-typed finite-stage obstruction

## 0. Verdict

The protected R-519 pair-splitting chain has an exact same-row
second-moment calculus.  At one adjacent split, after all other address
labels are grouped, there are Hilbert vectors `z_(alpha,e)` such that the
old and new raw sums are

```text
A=sum_alpha sum_e ||z_(alpha,e)||^2,
C=sum_alpha ||sum_e z_(alpha,e)||^2.                 (0.1)
```

Put `kappa=C/A` when `A>0`.  The R-738 unit-address normalization then gives
the exact identity

```text
Q_new/Q_old=kappa/sqrt(M).                           (0.2)
```

Thus the missing `sqrt(M)` is neither a counting convention nor an
uncontrolled chronology error.  It is exactly a lower-coherence demand:
one needs `kappa` of order `sqrt(M)`.  Positivity gives only

```text
0<=kappa<=M.                                        (0.3)
```

For a fixed chain, the weakest scalar conditional closure is a positive
lower bound on the product of the factors `kappa_j/sqrt(M)`.  A convenient
local sufficient hypothesis is

```text
kappa_j>=c_j sqrt(M),       product_j c_j>0.         (0.4)
```

This is the **marked graph coherence lemma** still needed by the route.  It
is not a consequence of the currently registered inputs.

The calculation below starts at the protected `pi_pair` node and controls
the `pi_pair -> pi_disc` chain.  R-753 enters at `pi_all`.  Compiling its
possibly bilinear all-common-edge scalar into the protected PSD R-519 node,
including the `pi_all -> pi_pair` normalization, is a separate entrance
subgate `G_pair-entry`.  It is assumed, not proved, by the conditional
closure below.  Thus one coherence lemma is not yet the whole `G_split`.

There is a literal one-transformation finite-stage stress.  On a Bernoulli
shift, take separated fixed-power address times `s_u` and the one fixed pure
pair payload `xi(x,y)=x_0y_0`.  The edge copies

```text
Y_{uv}=x_(s_u)x_(s_v)
```

are orthonormal for distinct unordered edges.  Hence their Gram kernel is
the identity, `A=C=M`, `kappa=1`, and one normalized split loses exactly
`M^(-1/2)`.  The address table can simultaneously have the R-730 exact-gap
multiplicity bound, and the identity kernel has more label symmetry than
the R-438 scalar-grid symmetry can demand.

This stress is graph-typed and lives on one source row, but it is only a
finite-stage implication obstruction.  The underlying separated Bernoulli
vertex-coordinate rows have product fixed-arity marginals, not the required
nonproduct marked cluster.  The growing derived edge catalogue is itself
not product (it has the usual triangle identities), and is not being called
a graph joining on independent edge roles.  The triangular address tables
below are also not asserted to be one frozen infinite chronological
hierarchy.  It is therefore neither a counterexample to multiple mixing nor
a proof that the full origin-sensitive `G_split` is false.

The remaining possible theorem must use the marked **nonproduct** graph
response to force (0.4), or force its cumulative product version.  Proper
faces, gap multiplicity, axis covariance and protected positivity by
themselves do not do it.

No multiple-mixing theorem or counterexample is claimed.

---

## 1. Exact protected-chain double count

Let `E` be the unordered address-edge set, `|E|=M`, and let the protected
R-519 coefficient kernel on `t` role edges be positive semidefinite:

```text
G(bold e,bold f)=<h_(bold e),h_(bold f)>,
bold e,bold f in E^t.                               (1.1)
```

The vectors in (1.1) may be obtained by applying the square root of the
protected positive contraction.  This section concerns the cumulative
full-edge pair chain.  Endpoint-disjoint masks and collision deletion are
separate physical steps and are not silently inserted here.

Let `sigma_j`, `0<=j<=t`, be the partition in which the first `j` protected
ket/bra edge pairs have been split and the remaining `t-j` pairs are still
equal.  Its raw cumulative sum is

```text
R_j=
 sum_(a_1,...,a_j,b_1,...,b_j,e_(j+1),...,e_t)
 G((a_1,...,a_j,e_(j+1),...,e_t),
   (b_1,...,b_j,e_(j+1),...,e_t)).                  (1.2)
```

Fix `j<t`.  For a tail `alpha=(e_(j+2),...,e_t)` and `e in E`, define

```text
z_(alpha,e)
 =sum_(a_1,...,a_j in E)
   h_(a_1,...,a_j,e,alpha).                         (1.3)
```

Directly expanding inner products gives

```text
R_j    =sum_alpha sum_e ||z_(alpha,e)||^2=:A_j,
R_(j+1)=sum_alpha ||sum_e z_(alpha,e)||^2=:C_j.     (1.4)
```

This is the exact same-row double count.  No limit, exchange of limits,
mixing estimate or tensor factorization is used.

### Lemma 1.1 (exact normalized coherence identity)

If `A_j>0`, put

```text
kappa_j=C_j/A_j.                                    (1.5)
```

Then the R-738 unit coefficients at the two adjacent partitions obey

```text
Q_(j+1)=Q_j kappa_j/sqrt(M),                         (1.6)
Q_(j+1)-Q_j
 =Q_j[kappa_j/sqrt(M)-1].                           (1.7)
```

#### Proof

The two raw sums have the common physical prefactor and are respectively
`A_j` and `C_j`.  The new partition has one more block.  Its unit cumulative
address vector therefore has one additional factor `M^(-1/2)`.  Hence

```text
Q_j=K_j A_j,          Q_(j+1)=K_j M^(-1/2)C_j       (1.8)
```

for the same frozen factor `K_j`.  Dividing proves (1.6), and subtraction
proves (1.7).  This is also the local form of R-753 (2.3).  QED.

The elementary Cauchy inequality gives

```text
0<=C_j<=M A_j,
0<=kappa_j<=M.                                      (1.9)
```

There is no positive lower bound: vectors in each tail can cancel.  Even
entrywise nonnegative Gram entries do not give the required scale, because
an orthogonal family has `kappa_j=1`.

### 1.1 The exact mass-transport term

Expansion of (1.4) gives

```text
kappa_j
 =1+
   [sum_alpha sum_(e!=f) Re<z_(alpha,e),z_(alpha,f)>]
   /[sum_alpha sum_e ||z_(alpha,e)||^2].             (1.10)
```

Thus any second-moment or mass-transport proof has one precise target.  For
normalized stability it must create off-diagonal coherent mass

```text
sum_alpha sum_(e!=f) Re<z_(alpha,e),z_(alpha,f)>
  =[sqrt(M)-1+o(sqrt(M))]A_j.                       (1.11)
```

For mere retention of a positive fraction, the right side may be replaced
by `[c sqrt(M)-1]A_j`.  Counting the vectors, or proving that (1.10) is
nonnegative, is not enough.

---

## 2. Conditional rematching theorem

The following statement isolates the weakest new scalar hypothesis inside
the protected Gram chain.

### Proposition 2.1 (cumulative marked-coherence closure)

Let `L<=t` be fixed.  Suppose the same protected compiler is used along a
chain of `L` Gram-compatible adjacent splits, `Q_0>=a>0`, and all
`A_j>0`.  Then exactly

```text
Q_L=Q_0 product_(j<L)[kappa_j/sqrt(M)].              (2.1)
```

Consequently the single cumulative hypothesis

```text
liminf_d product_(j<L)[kappa_(d,j)/sqrt(M_d)]>=c>0  (2.2)
```

implies `liminf Q_L>=ac>0`.  Within (2.1), (2.2) is the weakest scalar
lower condition: it makes no unnecessary demand on an individual split.

A local sufficient version is

```text
kappa_(d,j)>=c_j sqrt(M_d),
inf_d product_(j<L)c_j>0.                           (2.3)
```

If instead

```text
max_(j<L)|kappa_(d,j)/sqrt(M_d)-1|->0               (2.4)
```

and the finitely many `Q_j` are bounded, then

```text
sum_(j<L)|Q_(j+1)-Q_j|->0.                          (2.5)
```

#### Proof

Iterate (1.6) to obtain (2.1).  Equations (2.2)--(2.3) give the lower bound.
Equation (1.7), (2.4), boundedness and fixed `L` give (2.5).  QED.

R-753 supplies a positive `pi_all` node, not automatically the first
protected `pi_pair` node of this chain.  If a separate `G_pair-entry`
compiler transports that scalar into the protected chain without a
provenance or normalization loss, and if (2.2) holds through the remaining
pair-to-discrete splits, the discrete coefficient stays positive.  Under
the already stated bounded R-733 compiler hypotheses, collision deletion
and the CI endpoint then give the conditional contradiction.

None of the three italicized inputs is added by Proposition 2.1.  In
particular, (2.2) is a named missing hypothesis, not a proved consequence of
the graph origin.

---

## 3. What the registered inputs do and do not supply

### 3.1 R-519 positivity

R-519 supplies the Gram representation (1.1), so it proves `A_j,C_j>=0`
and the upper bound in (1.9).  A positive semidefinite matrix may be the
identity.  Therefore positivity gives no lower bound above `kappa_j=0`, and
even entrywise nonnegativity gives no lower bound above `kappa_j=1`.

### 3.2 R-438 covariance

R-438's axis identities apply to the full uniform scalar-grid tensors for
which they were proved; they cannot automatically be transferred to an
arbitrary marked filter.  Even granting every permutation symmetry of the
finite edge labels would not close the gap: the identity Gram kernel is
invariant under all simultaneous edge permutations and under transpose,
yet it has `kappa=1`.

Thus covariance can reduce a kernel to symmetry classes, but it still needs
a lower estimate on the off-diagonal class in (1.10).

### 3.3 R-730 gap multiplicity

R-730 is an upper-capacity statement.  An exact signed word gap occurs for
at most `N` ordered word pairs, and a fixed `K`-gap dictionary captures at
most `2K/(N-1)` of the squared flat edge mass.  It neither identifies
different edge vectors nor gives their inner products a positive sign.

In fact, ordinary mixing points in the opposite direction for fixed local
payloads: sufficiently separated translates can be nearly orthogonal.  A
common translation puts vectors in one Koopman orbit; it does not make them
equal.  The finite-stage construction in Section 4 has the R-730
multiplicity bound and exact orthogonality simultaneously.

### 3.4 Proper faces and the graph tag

Proper-product graph limits remove low-order correlations.  They do not
force the surviving top response to be spread coherently over
`Omega(sqrt(M))` edge directions.  Bernoulli shifts have product limits on
every fixed-arity row of separated underlying vertex coordinates and still
realize the overlapping derived-edge identity Gram below.  The complete
derived edge family is not a product family, because triangle products are
identically one; no argument uses such a false assertion.

The still unused possibility is specific to the target contradiction: a
nonproduct marked top coefficient, together with its exact one-`T`
chronology, might prohibit the orthogonal escape.  No result here rules that
out.  That is precisely why the marked graph coherence lemma remains open
rather than being declared false.

---

## 4. A graph-typed same-row finite-stage obstruction

Let `T` be the two-sided fair Bernoulli shift on
`X={-1,1}^Z`, and write `x_n` for the coordinate sign.  Fix `r>=5` and a
depth `d`.  Put

```text
W=[r]^d,             N=r^d,
B=2r+1,
c(w)=sum_(i=0)^(d-1) w_i B^i.                       (4.1)
```

Choose an integer `L=L_d` and use the actual powers

```text
s_w=L c(w),             w in W.                    (4.2)
```

The map `c` is injective and the address separation is at least `L`.  Taking
`L_d->infinity` gives a triangular family of separated graph rows.

### Lemma 4.1 (exact R-730-scale gap capacity)

Every signed gap `s_v-s_u` in (4.2) is realized by at most `N` ordered word
pairs `(u,v)`.

#### Proof

The digit difference vector

```text
delta_i=v_i-u_i in {-(r-1),...,r-1}                 (4.3)
```

is determined by the integer gap.  Indeed, equality of two gaps would give
a nonzero base-`B` relation with coefficients of magnitude at most
`2(r-1)`, impossible because `B-1>2(r-1)` by domination of the largest
digit.

For fixed `delta`, coordinate `i` has `r-|delta_i|` ordered realizations.
Thus the multiplicity is

```text
product_i(r-|delta_i|)<=r^d=N.                      (4.4)
```

QED.

Let `f(x)=x_0` and use the single fixed, bounded, symmetric pure pair
payload

```text
xi(x,y)=f(x)f(y).                                   (4.5)
```

For an unordered edge `e={u,v}` of `W`, its literal same-source graph copy
is

```text
Y_e(x)=f(T^(s_u)x)f(T^(s_v)x)=x_(s_u)x_(s_v).       (4.6)
```

### Lemma 4.2 (Walsh edge identity kernel)

For unordered edges `e,g`,

```text
<Y_e,Y_g>=1_(e=g).                                  (4.7)
```

#### Proof

The address times are distinct.  The product `Y_eY_g` is the Walsh
character supported on the symmetric difference of the two two-element
coordinate sets.  Its expectation is zero unless that symmetric difference
is empty, which for unordered edges means `e=g`.  Every `Y_e` has norm one.
QED.

Take `z_e=Y_e` in one tail of (0.1).  Equations (4.7) give

```text
A=sum_e||Y_e||^2=M,
C=||sum_eY_e||^2=M,
kappa=1.                                            (4.8)
```

Therefore

```text
Q_new/Q_old=M^(-1/2).                               (4.9)
```

The ratio uses the fixed payload (4.5).  If one wants the two local unit-flat
functionals themselves at the scale `Q_old=1`, multiply every `z_e` by the
common scalar `M^(-1/4)`.  Then exactly

```text
M^(-1/2)sum_e||z_e||^2=1,
M^(-1)||sum_e z_e||^2=M^(-1/2).                     (4.10)
```

This optional rescaling is a bounded rank-one moving scalar test; it is not
being advertised as a depth-independent payload.  The invariant content is
the scale-free ratio (4.9).

The kernel in (4.7) is invariant under all permutations of `E` and under
transpose.  The construction has literal powers of one `T`, one common
source, one row, pairwise-separated address times, a fixed pure pair
payload, and the exact gap capacity (4.4).  It therefore blocks every
finite-stage proof of `kappa>=c sqrt(M)` that uses only those properties.
It realizes the local Gram family for one split; it is not shown to be the
entire marked R-519 compiler with the R-753 entrance coefficient.

It does **not** satisfy the decisive marked nonproduct premise.  The
Bernoulli shift mixes of all orders, so every fixed-arity row of separated
underlying vertex coordinates converges to product.  The edge variables in
(4.6) overlap those vertices and obey triangle identities; their growing
catalogue is only the finite-stage Gram payload, not a product graph joining
on independent edge roles.  Also, (4.1)--(4.2) are a triangular finite-stage
address family; compatibility with one already frozen infinite R-730
chronology is not asserted.  Consequently (4.9) is not a bad PI cluster,
not a failure of the target theorem, and not a no-go theorem for an
origin-sensitive use of the nonproduct response.

---

## 5. Exact handoff

The ledger after this calculation is

```text
DER + effective diagonal o(1)
 -> positive all-common-edge coefficient;                     PROVED R-753

all-common possibly bilinear coefficient
 -> protected PSD pi_pair node at normalized scale;            G_pair-entry
                                                               OPEN

protected R-519 pair split
 -> exact same-row coherence identity (1.6);                   PROVED

positivity + proper faces + R-730 multiplicity + R-438 symmetry
 -> kappa>=c sqrt(M);                                          CLOSED NO
                                                               as a soft
                                                               finite-stage
                                                               implication

marked nonproduct one-T graph origin after protected entry
 -> cumulative coherence lower bound (2.2);                   G_split OPEN

G_pair-entry + (2.2) + bounded R-733 compiler
 -> positive CI endpoint -> contradiction;                    PROVED
                                                               conditionally.
```

The next lemma to prove, in its shortest useful form, is therefore:

> **Marked graph coherence lemma.**  After the separate protected-pair
> entrance has been obtained, a positive marked nonproduct graph response
> can be compiled on one fixed physical row so that, along the protected
> pair-to-discrete splitting chain,
> `product_j kappa_j/M^(L/2)` stays bounded below by a positive constant.

The stronger stability version asks `kappa_j/sqrt(M)->1` at every split.
The weaker cumulative version above is already sufficient for a positive
endpoint conditional on `G_pair-entry`.  Neither that entrance nor either
coherence version has been proved.
