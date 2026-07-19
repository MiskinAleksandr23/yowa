# R-755: marked pair entry, response-weighted coherence, and two same-row stresses

## 0. Verdict

The R-753 and R-754 conclusions do not yet form one typed implication.
R-753 produces a positive **bilinear scalar** at the extreme one-block
common-edge node.  R-754's exact `kappa` calculus starts only after one has
a protected R-519 positive-semidefinite arm Gram field at the `t`-block
pair-diagonal node.  No registered compiler identifies those two objects.
This is the old R-738 Gate P0, not a harmless change of notation.

After granting one protected Gram field, the whole extreme-to-discrete
ladder has two exact kinds of factors.  If `lambda_k` releases equality
between two role-edge labels on the **Gram diagonal**, while `kappa_j`
splits one ket/bra edge pair as in R-754, then

```text
Q_pair/Q_all
 =product_(k<t-1)[lambda_k/sqrt(M)],

Q_disc/Q_pair
 =product_(j<t)[kappa_j/sqrt(M)].                    (0.1)
```

Thus the full origin-sensitive extreme-to-discrete route has the more
precise decomposition

```text
G_pair-entry = G_PSD-identification + G_diagonal-spread,
G_split = G_pair-coherence = cumulative kappa lower bound. (0.2)
```

Here `G_diagonal-spread` asks for raw positive diagonal mass to grow by a
cumulative factor of order `M^((t-1)/2)`.  The R-754 gate then asks for the
off-diagonal coherent mass encoded by the `kappa_j`.  Positivity supplies
neither demand.

There is an exact response-weighted sufficient condition.  For the R-754
vectors `z_(alpha,e)`, any legally produced reader family `y_alpha` gives

```text
kappa/sqrt(M)
 >=R^2/[sqrt(M) A Y],                               (0.3)
R=sum_alpha Re<y_alpha,sum_e z_(alpha,e)>,
Y=sum_alpha ||y_alpha||^2.
```

Consequently a same-row marked reader with
`R^2>=c sqrt(M) A Y` at every required split closes the coherence part of
the gate.  This formulation exposes the missing signal-to-trace scale; an
untyped bounded mark or a positive response by itself does not supply it.

Two complementary finite-stage stresses use literal powers of one
Bernoulli shift, one common source, fixed rolewise pair payloads, and the
R-730 gap-capacity scale.

1. A static conditional expectation onto a top aggregate has protected
   Gram mass only when all role edges are equal.  It has
   `lambda_k=1` at every release and therefore loses
   `M^(-(t-1)/2)` before the R-754 chain even begins.
2. Without that projection, the coloured Walsh tuple Gram is the identity.
   It has `lambda_k=M` at every diagonal release but `kappa_j=1` at every
   ket/bra split.  Nevertheless a bounded moving mark, pure-top across the
   complete colour tracks, has a uniformly positive response to its unit
   tuple flat.

The first stress is not invariant under the shift after its finite address
table is frozen.  In the second, the mark moves with that table.  The
underlying separated Bernoulli **vertex** rows have product limits (the
derived edge catalogue still has triangle relations), and the triangular
tables are not asserted to be one completed hierarchy.  They are therefore
implication stresses, not counterexamples.  They show that the missing input must use
the **completed inherited marked graph provenance**, first to enter one
protected Gram compiler and then to produce adapted reader/anti-concentration
bounds at the square-root scale.

No proof or counterexample for multiple mixing is claimed.

---

## 1. The typing break before the `kappa` calculus

Let `R=2t`, `t>=2`, and let `E` be the unordered word-edge set, `|E|=M`.
R-753 begins with an actual polarized word kernel `B(u,v)` and defines

```text
gamma_{u,v}=1/2 Re[B(u,v)+B(v,u)],
Q_all^DER=M^(-1/2)sum_(u<v)gamma_{u,v}.              (1.1)
```

The entries in (1.1) are physical bilinear scalars.  Their sum is positive
under DER and effective-diagonal deletion.  They need not be diagonal
entries of a positive matrix, need not be individually nonnegative, and
do not yet carry an R-519 arm cut.

By contrast, the R-519/R-754 protected object has one Hilbert vector for
each labelled arm-edge tuple,

```text
G(bold e,bold f)=<h_(bold e),h_(bold f)>,
bold e,bold f in E^t.                               (1.2)
```

The R-754 `kappa` identity is a theorem about (1.2).  To apply it to (1.1)
one first needs a single physical conditional-square compiler, a fixed arm
cut, and an origin-preserving identity or lower bound that maps the positive
scalar in (1.1) into the appropriate normalized coefficient of (1.2).

There is no formal polarization argument that does this.  Polarization can
represent a bilinear scalar as a signed finite combination of quadratic
ones, but it neither makes the selected term positive nor places it on the
protected pair diagonal with one common chronology.  R-738 also proves the
support warning: for `t>=2` the internally disjoint protected pair diagonal
is orthogonal to the extreme all-common-edge address vector.

We call this first missing statement

```text
G_PSD-identification.                               (1.3)
```

It is a component of R-738 Gate P0.  Even after (1.3) is granted, a second
part of P0 remains.

---

## 2. Exact positive diagonal-mass releases

Work now inside one fixed protected Gram field (1.2).  Ignore internal
endpoint collisions only for the finite algebra below; licensing their
removal while retaining a lower bound is part of the physical gate.
Assume the common diagonal mass below is nonzero.

Define

```text
A_0=sum_(e in E)||h_(e,...,e)||^2,
A_pair=sum_(e_1,...,e_t in E)||h_(e_1,...,e_t)||^2. (2.1)
```

The first sum is the raw protected Gram diagonal on `pi_all`; the second is
the raw Gram diagonal on `pi_pair`.  If both use the same physical
prefactor, the R-738 unit-address normalization gives exactly

```text
Q_pair/Q_all
 =M^((1-t)/2) A_pair/A_0.                           (2.2)
```

This identity must not be confused with the bilinear coefficient (1.1):
it is conditional on `G_PSD-identification`.

There is a canonical factorization of (2.2).  For `0<=k<=t-1`, put

```text
A_k=
 sum_(e_1,...,e_k,e in E)
 ||h_(e_1,...,e_k,e,...,e)||^2.                    (2.3)
```

Thus `A_0` is as in (2.1) and `A_(t-1)=A_pair`.  When `A_k>0`, define

```text
lambda_k=A_(k+1)/A_k,       0<=k<t-1.              (2.4)
```

Every term of `A_k` is the slice `e_(k+1)=e` inside `A_(k+1)`, so positivity
gives only

```text
A_(k+1)>=A_k,       lambda_k>=1.                    (2.5)
```

One new address block changes the unit normalization by `M^(-1/2)`, hence

```text
Q_(k+1)/Q_k=lambda_k/sqrt(M),
Q_pair/Q_all=product_(k<t-1)[lambda_k/sqrt(M)].     (2.6)
```

The weakest scalar entry hypothesis is therefore

```text
liminf product_(k<t-1)lambda_k/M^((t-1)/2)>0.       (2.7)
```

A local sufficient form is `lambda_k>=c_k sqrt(M)` with
`product c_k` bounded below.  We call (2.7)
`G_diagonal-spread`.  It is an anti-concentration assertion for positive
Gram diagonal mass, independent of the off-diagonal cancellations measured
by `kappa`.

Once the pair node has been reached, R-754 gives

```text
Q_disc/Q_pair=product_(j<t)[kappa_j/sqrt(M)].       (2.8)
```

Combining (2.6) and (2.8) accounts for all
`(t-1)+t=R-1` adjacent releases from the extreme node to the discrete node.
This is the exact corrected split ledger.

---

## 3. A response-weighted sufficient theorem

At one R-754 pair split, write

```text
A=sum_alpha sum_e ||z_(alpha,e)||^2,
Z_alpha=sum_e z_(alpha,e),
C=sum_alpha ||Z_alpha||^2,
kappa=C/A.                                          (3.1)
```

Let `(y_alpha)` be any Hilbert reader family for which all inner products
below are physically licensed on the same completed row, and put

```text
R_y=sum_alpha Re<y_alpha,Z_alpha>,
Y=sum_alpha ||y_alpha||^2.                          (3.2)
```

### Proposition 3.1 (marked reader lower frame)

If `A,Y>0`, then

```text
C>=R_y^2/Y,
kappa/sqrt(M)>=R_y^2/[sqrt(M) A Y].                 (3.3)
```

Consequently, along `L` protected splits, if legally adapted reader
families satisfy

```text
R_(y,j)^2>=c_j sqrt(M) A_j Y_j,
inf product_(j<L)c_j>0,                             (3.4)
```

then

```text
Q_L>=Q_0 product_(j<L)c_j.                          (3.5)
```

#### Proof

Cauchy--Schwarz in the tail direct sum gives

```text
|R_y|^2
 <=(sum_alpha||y_alpha||^2)(sum_alpha||Z_alpha||^2)
 =YC.
```

Divide by `A sqrt(M)` and use the R-754 identity
`Q_(j+1)/Q_j=kappa_j/sqrt(M)`.  Iteration proves (3.5).  QED.

If readers are unrestricted, choosing `y_alpha=Z_alpha` makes (3.3)
tautologically sharp.  The theorem has origin content only when the
`y_alpha` come from the inherited fixed mark, are available before the
relevant chronological release, preserve the proper-face catalogue, and
have the declared budget `Y`.  Those are precisely the unproved parts.

One useful special case is a square-root trace estimate.  If a unit reader
has `|R_y|>=rho sqrt(M)` and

```text
A<=C_0 sqrt(M),                                    (3.6)
```

then `kappa/sqrt(M)>=rho^2/C_0`.  Mere effective-diagonal dilution
`A=o(M)` is too weak for (3.6); the threshold is `A=O(sqrt(M))` at one
split.

### 3.1 Paley--Zygmund and tail concentration

For `A_alpha=sum_e||z_(alpha,e)||^2>0`, set

```text
kappa_alpha=||Z_alpha||^2/A_alpha,
p_alpha=A_alpha/A.                                  (3.7)
```

Then

```text
sum_alpha p_alpha kappa_alpha=kappa,
0<=kappa_alpha<=M.                                  (3.8)
```

If, in addition, an origin theorem supplied

```text
sum_alpha p_alpha kappa_alpha^2<=K kappa^2,         (3.9)
```

Paley--Zygmund would give

```text
sum_(kappa_alpha>=theta kappa)p_alpha
 >=(1-theta)^2/K,          0<theta<1.               (3.10)
```

Thus (3.9) would prevent the marked response from escaping into a vanishing
set of tails and would permit a positive-mass chronological selection.
Without (3.9), the bound `kappa_alpha<=M` allows a mean of order `sqrt(M)`
to sit on only order `M^(-1/2)` of the `A`-mass.  Proper-face convergence
does not supply the second moment in (3.9).

Finally, the exact mass-transport expansion is

```text
C-A=sum_alpha sum_(e!=f)Re<z_(alpha,e),z_(alpha,f)>. (3.11)
```

To retain one normalized split, the right side must be of order
`sqrt(M)A`.  Proper faces can make every fixed summand tend to zero, but
there are movingly many terms and no registered uniform rate or sign.  A
common-row chronology alone does not change this arithmetic.

---

## 4. Same-row stress I: diagonal locking before the pair node

Let

```text
X={-1,1}^(Z times [t])
```

with product measure, and let `T` shift the integer coordinate.  Choose a
finite word set `W`, `|W|=N`, and distinct integer times `s_w`.  On colour
track `i` write

```text
xi_(i,w)(x)=x_(s_w,i),
F_w=product_(i=1)^t xi_(i,w),
S=sum_(w in W)F_w,
P=E(.|sigma(S)).                                    (4.1)
```

For an unordered word edge `a_i` in `E=binom(W,2)`, define the fixed
rolewise pure-pair graph payload

```text
H_(a_1,...,a_t)
 =product_(i=1)^t product_(w in a_i)xi_(i,w).       (4.2)
```

These are literal evaluations of the fixed payload
`(x,y)->x_(0,i)y_(0,i)` at powers `T^(s_u),T^(s_v)` of one transformation.

### Lemma 4.1 (exact diagonal lock)

For `M=binom(N,2)`,

```text
P H_(a_1,...,a_t)=0                 unless a_1=...=a_t,

P H_(a,...,a)=(S^2-N)/[N(N-1)],
||P H_(a,...,a)||_2^2=1/M.          (4.3)
```

#### Proof

Condition first on the independent vector `(F_w)_w`.  In one word column,
a nonempty proper product of the `t` colour signs has conditional mean zero.
Therefore every vertex used by one edge in (4.2) must be used by all colour
edges.  Since every edge has two vertices, this is possible exactly when
all `a_i` are the same edge `a={u,v}`; the surviving product is `F_uF_v`.

Conditional on `S`, exchangeability makes `E(F_uF_v|S)` edge-independent.
The identity

```text
S^2=N+2sum_(u<v)F_uF_v
```

gives the second formula.  Its squared norm is `1/M` by the fourth moment
of a Rademacher sum.  QED.

Put `h_bold a=P H_bold a`.  Then
`G(bold a,bold b)=<h_bold a,h_bold b>` is the compression of an actual
orthogonal conditional expectation.  Equations (2.3) and (4.3) give

```text
A_k=1,       lambda_k=1,       0<=k<t-1,            (4.4)

Q_pair/Q_all=M^(-(t-1)/2).                          (4.5)
```

This is already the cumulative, collision-permitting `pi_pair` vector.  If
the pair node is restricted to the literal R-519 arm tuples whose `2t`
endpoints are internally distinct, its mass is exactly zero: (4.3) requires
all role edges to coincide.  Thus collision deletion cannot repair (4.5);
it only strengthens the entry obstruction in this stress.

The word times may be chosen by the base-`2r+1` table of R-754, so every
signed gap has multiplicity at most `N`.  Thus positivity, a probability
conditional expectation, one common source, fixed pair payloads, literal
same-`T` powers, and the R-730 finite gap scale do not force
`G_diagonal-spread`.

The firewall is decisive.  The sigma-field `sigma(S)` depends on the
current finite address table and is not `T`-invariant.  Closing it under all
shifts can reveal much more than `S`, so (4.3) cannot be transported to an
invariant completed graph compiler.  The underlying separated Bernoulli
vertex rows converge to product.  Hence this is only a finite-stage
obstruction to a soft P0 proof.

### 4.1 Exact invariant-closure leakage

In fact the leakage can be computed.  Put

```text
F_n=product_(i=1)^t x_(n,i),
S_n=S o T^n=sum_(w in W)F_(n+s_w),
G_orb=sigma(S_n:n in Z).                            (4.6)
```

The `F_n` are iid Rademacher signs and their cyclic spectral measure is
Lebesgue.  If `p(z)=sum_w z^(s_w)`, then `S_n` corresponds to `z^n p(z)`.
The Laurent polynomial `p` is nonzero almost everywhere, so the closed
linear span of its translates is the whole cyclic space.  Hence every
`F_n` is `G_orb`-measurable and

```text
G_orb=sigma(F_n:n in Z)             modulo null sets. (4.7)
```

Conditioning (4.2) on this invariant factor gives

```text
E(H_(a_1,...,a_t)|G_orb)=0          unless a_1=...=a_t,
E(H_(a,...,a)|G_orb)=F_(s_u)F_(s_v),  a={u,v}.       (4.8)
```

Thus the diagonal lock and `lambda_k=1` survive invariant closure, but the
per-edge projected norm jumps from `1/M` to `1`.  The effective diagonal is
maximal rather than diluted.  This is exactly why the invariant object in
(4.8) is not a simultaneous stress to the full R-753 entrance: the
finite-label dilution and invariant completed provenance cannot simply be
asserted together.  A valid `G_PSD-identification` theorem has to preserve
both on one compiler.

---

## 5. Same-row stress II: full-chain orthogonality with a marked response

Keep the Bernoulli system and the functions (4.2), but now take
`h_bold a=H_bold a` without the projection `P`.

### Lemma 5.1 (coloured Walsh tuple identity)

```text
<H_bold a,H_bold b>=1_(bold a=bold b).              (5.1)
```

#### Proof

On each colour track, two different unordered edges give distinct
degree-two Walsh characters and are orthogonal.  Independence between the
tracks factors the inner product, proving (5.1).  QED.

For the diagonal release chain, (5.1) gives

```text
A_k=M^(k+1),       lambda_k=M.                      (5.2)
```

For the R-754 pair-splitting chain, after `j` pairs have been split,

```text
z_(alpha,e)=sum_(a_1,...,a_j)H_(a_1,...,a_j,e,alpha).
```

Distinct `(alpha,e)` have disjoint Walsh supports, and every such vector is
a sum of `M^j` orthonormal characters.  Therefore

```text
A_j=C_j=M^t,       kappa_j=1,       0<=j<t.         (5.3)
```

Consequently

```text
Q_pair/Q_all=M^((t-1)/2),
Q_disc/Q_pair=M^(-t/2),
Q_disc/Q_all=M^(-1/2).                              (5.4)
```

This stress has the large diagonal-release value `lambda_k=M` at every
stage, yet fails the coherence gate at every split.

The identity in (5.1) is only a Gram/pairwise statement.  On each colour
track the derived edges satisfy the exact triangle relation
`H_(uv)^[i] H_(vw)^[i] H_(uw)^[i]=1`; hence the edge catalogue is not
jointly product.  Product convergence belongs to the underlying fixed-arity
Bernoulli vertex row, as required for the finite-stage firewall.

It also supports a uniformly positive bounded moving mark.  On track `i`
put

```text
Z_i=M^(-1/2)sum_(a in E) H_(a)^[i],
psi_i=sgn(Z_i)-E sgn(Z_i),
Psi=product_(i=1)^t psi_i.                          (5.5)
```

Here `H_a^[i]=product_(w in a)xi_(i,w)`, and `sgn(0)=0`.  Then
`E Z_i=0`, `||Z_i||_2=1`, `E psi_i=0`, and `||psi_i||_infinity<=2`.
Moreover

```text
E[psi_i Z_i]=E|Z_i|.                                (5.6)
```

Writing `R_N=sum_(w in W)xi_(i,w)`, one has

```text
Z_i=(R_N^2-N)/sqrt(2N(N-1)),
E Z_i^4
 =[60N^4-312N^3+524N^2-272N]/[4N^2(N-1)^2]
 <=15.                                              (5.7)
```

Interpolation between `L^1`, `L^2`, and `L^4` gives

```text
E|Z_i|>=1/sqrt(E Z_i^4)>=1/sqrt(15).                (5.8)
```

The unit tuple flat factorizes:

```text
Z=M^(-t/2)sum_(bold a in E^t)H_bold a
 =product_(i=1)^t Z_i.                              (5.9)
```

Independence of the colour tracks now gives the uniform marked response

```text
E[Psi Z]=product_i E[psi_i Z_i]>=15^(-t/2),
||Psi||_infinity<=2^t.                              (5.10)
```

The mark is pure top with respect to the colour tracks: conditioning on any
proper set of complete tracks kills it because one centered `psi_i` is
missing.  Thus a bounded self-generated complete-track-top mark, a positive
unit-flat response, same-row powers, and fixed pair payloads still do not
force even one `kappa_j` above `1`.  This track-top statement is not
silently promoted to a completed `2t`-role proper-face graph joining.

Again the scope is finite-stage.  `Psi` depends on the current moving
address table, is not a fixed inherited observable of a nonproduct graph
cluster, and the Bernoulli transformation mixes of all orders.  Equation
(5.10) therefore pinpoints the missing provenance rather than refuting it.

---

## 6. Exact handoff

The corrected ledger is

```text
R-753 DER/effective diagonal
 -> positive bilinear extreme pi_all scalar;                  PROVED

that scalar -> one protected PSD R-519 compiler;              G_PSD-ident
                                                               OPEN

protected PSD pi_all -> positive normalized pi_pair
 -> cumulative lambda anti-concentration (2.7);               G_diag-spread
                                                               OPEN

positive protected pi_pair -> positive discrete coefficient
 -> cumulative kappa coherence / adapted readers (3.4);       G_pair-coh
                                                               OPEN

all three origin gates + bounded R-733 compiler
 -> positive CI endpoint -> contradiction;                    PROVED
                                                               conditionally.
```

We keep `G_PSD-ident + G_diag-spread` under the established name **R-738
Gate P0 / `G_pair-entry`**, and call the cumulative `kappa` demand **Gate
P1 / `G_split` / `G_pair-coherence`**.  The full terminal route needs both
gates.  A proof of only the R-754 `kappa` product would still leave the
DER-to-protected-pair entrance open.

The shortest useful new origin lemma is therefore:

> From one fixed marked nonproduct off-diagonal graph response, construct
> one completed protected Gram compiler for which the combined product of
> the `lambda_k/sqrt(M)` and `kappa_j/sqrt(M)` factors has positive liminf;
> equivalently, prove P0 and P1 on the same chronology.  A response-weighted
> proof may instead establish the adapted-reader estimates (3.4), but the
> readers must be inherited and available at the corresponding releases.

No such origin lemma is proved here.
