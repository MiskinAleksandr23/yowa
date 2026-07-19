# R-306 — Random parastrophe displacements and the Gibbs boundary

## 0. Verdict

This note tests two possible continuations of the measurable full-division
boundary isolated in R-298:

1. turn the random section maps into an idempotent probability law on
   `Aut(X,mu)` and then invoke compact-group structure;
2. replace a missing one-sample division in the soft case by an infinite
   posterior tail and cycle all conditional channels as a Gibbs sampler.

Both tests have exact positive statements, but neither closes the remaining
typed soft case.

The hard displacement statement is sharp.

> **Hard displacement theorem.**  Bare full divisions and all their
> parastrophes give an exchangeable cocycle of section differences.  They do
> not give convolution idempotence.  If the sections additionally satisfy
> the genuine parastrophic shared-rectangle identity supplied by one common
> iid medial operation, their section laws are right invariant under all
> displacement groups.  In the weak Polish topology of `Aut(X,mu)`, this
> invariance first makes the generated group compact.  The section law is
> then Haar measure on a compact torsor, and only then does
>
> ```text
> rho*rho=rho.
> ```
>
> All parastrophic displacement groups centralize one another.  The time
> automorphism normalizes the compact group; it need not centralize it.

The failure before the rectangle identity is not a null-set subtlety.  An
explicit Latin square of order six has all divisions and a proper-product
graph law, while its section-difference law satisfies

```text
rho(e)=1/6,                 (rho*rho)(e)=5/54.
```

Thus Kawada--Ito cannot be inserted immediately after R-298.

The soft operator statement is equally sharp.

> **Gibbs-boundary theorem.**  On any joining, let `E_i` be conditional
> expectation onto all roles except `i` and put
>
> ```text
> H=(1/r) sum_i E_i.
> ```
>
> Then `H` is a positive self-adjoint Markov contraction,
>
> ```text
> Fix(H)=L2(C),             C=intersection_i F_(-i),
> H^n -> E(.|C)             strongly.
> ```
>
> Hence persistence under powers of this one fixed heat-bath operator would
> produce an actual deterministic finite-coalition factor.  Spectral radius
> one alone does not: it may be unattained.  The same-sequence sum-grid
> recursion presently available intertwines operators at different depths;
> it copies soft singular values and is not an iteration of one `H`.

Soft parity, a noisy finite quasigroup, the zero-entropy all-noise decoder,
and a norm-one-unattained track tower all pass this audit in the expected
direction.  Infinite synchronized replicas can recover a response on a
singular full-coalition carrier, but that tail decoder is neither a
one-sample division nor an `Aut(X,mu)` section and is destroyed by independent
role rematching.

The first missing exact identities are therefore:

```text
hard:  one external typed shared rectangle with its product Latin shear;
soft:  powers of one fixed heat bath, or equivalently a special/idempotent
       target--complement square on the relevant response sector.
```

The homogeneous hard medial branch is already compact-affine by R-128.  The
genuine ordered typed hierarchy has not yet been shown to descend to that
one-operation hypothesis.  No new finite deterministic coalition factor is
forced by the currently certified soft identities.

---

## 1. The R-298 section field

Let `lambda` be an invariant joining of the role systems

```text
(X_i,B_i,mu_i,S_i),             i in [r],
```

whose every proper marginal is product.  Assume for the moment that every
coordinate is a measurable function of all the others.  Fix distinct roles
`i,k`, and collect the remaining coordinates into

```text
A=X_([r]\{i,k}),       alpha=mu_([r]\{i,k}).
```

R-298 gives, after choosing the divisions jointly, a measurable field

```text
phi_a:X_i -> X_k,       a in A,                         (1.1)
```

of mod-zero measure-preserving isomorphisms, with measurable inverse.  Its
time covariance is

```text
phi_(S_A a) S_i = S_k phi_a                         (1.2)
```

for `alpha`-almost every `a`.  Here `S_A` is the product action on the
auxiliary roles.

The maps in (1.1) live in the isomorphism torsor
`Iso((X_i,mu_i),(X_k,mu_k))`.  Choosing one fixed isomorphism `q:X_i->X_k`
identifies this torsor with `Aut(X_i,mu_i)` by `phi |-> q^(-1)phi`.  All
statements below are independent of `q`; differences of two sections need
no choice at all.

### 1.1 Exact topology

Let `(A_n)` be a countable probability-algebra generator of `(X_i,mu_i)`.
The weak topology on `Aut(X_i,mu_i)` can be metrized by

```text
d_w(g,h)=sum_(n>=1) 2^(-n-1) [
    mu_i(gA_n triangle hA_n)
   +mu_i(g^(-1)A_n triangle h^(-1)A_n)].             (1.3)
```

Modulo the usual harmless change of a generator, this is the standard
Polish group topology.  Composition and inversion are continuous.  It is
important that this topology is usually not locally compact.

The section map in (1.1) is Borel for (1.3).  Indeed, joint measurability of
`(a,x)|->phi_a(x)` and Fubini make

```text
a |-> mu_k(phi_a A_m triangle B_n)
```

measurable for every pair from countable generating algebras.  The same
argument for the jointly measurable inverse controls the second half of
(1.3).  Thus section laws, their supports, tightness, and closure of their
generated subgroups are all being taken in a specified exact topology.

---

## 2. What bare random parastrophes actually force

Take independent `a,b,c` with law `alpha` and define

```text
d_(ab)=phi_b^(-1) phi_a in Aut(X_i,mu_i).             (2.1)
```

Let `kappa` be the section law on the isomorphism torsor and let `rho` be
the law of `d_(ab)`.

### Lemma 2.1 (exchangeable displacement cocycle)

The array `(d_(ab))` has the following exact identities.

```text
d_(aa)=e,
d_(ba)=d_(ab)^(-1),
d_(bc)d_(ab)=d_(ac).                                 (2.2)
```

Its joint law is invariant under every finite permutation of the iid
parameter labels.  In particular,

```text
rho(E)=rho(E^(-1)).                                  (2.3)
```

Time covariance gives

```text
d_(S_Aa,S_Ab)=S_i d_(ab) S_i^(-1).                   (2.4)
```

Consequently `rho` is invariant under `Ad(S_i)`, and the closed group

```text
H=closure(<supp rho>)                                (2.5)
```

is normalized by `S_i`.

#### Proof

The three algebraic identities in (2.2) are cancellation of the section
maps.  Exchangeability is exchangeability of an iid parameter sample.
Equation (2.3) follows by swapping `a,b`.  Substituting (1.2) into (2.1)
gives (2.4), and essential support plus continuity of conjugation gives the
last assertion.  No grid identity has been used.  `square`

### 2.1 Coupled idempotence is not convolution idempotence

There is one superficially idempotent-looking consequence of (2.2).  If

```text
Gamma=Law(d_(bc),d_(ab)),
```

then both marginals of `Gamma` are `rho` and

```text
mult_* Gamma=rho.                                    (2.6)
```

But `Gamma` is generally not `rho tensor rho`: the two increments share the
middle section `phi_b`.  Conditional on `phi_b`, they are independent, but
their two conditional laws depend on `phi_b` in opposite ways.  In a fixed
torsor coordinate, if iid sections are `A,B,C` with law `kappa`, then

```text
d_(ab)=B^(-1)A,              d_(bc)=C^(-1)B.         (2.7)
```

The middle `B` cancels in their product.  Ordinary convolution instead
multiplies two increments with independent middle sections.  Thus all bare
parastrophes force (2.6), not

```text
rho*rho=rho.                                         (2.8)
```

Equivalently, after a torsor choice,

```text
rho=check(kappa)*kappa,                              (2.9)
```

and there is no general reason for the right side to be idempotent.

### 2.2 A finite Latin counterexample

Let `X={0,1,2,3,4,5}` with uniform measure and let `F(a,x)` be the Latin
table

```text
0  4  5  3  1  2
1  2  3  4  5  0
2  0  1  5  3  4
3  1  2  0  4  5
4  5  0  1  2  3
5  3  4  2  0  1.                                  (2.10)
```

Every row and column is a permutation.  Therefore, for independent uniform
`A,X`, the graph triple

```text
(A,X,F(A,X))                                         (2.11)
```

has product law on every pair and has every division.  All parastrophes of
the Latin relation exist.

Let `S_a(x)=F(a,x)` and let `rho` be the law of `S_b^(-1)S_a`.  Among the
36 ordered pairs `(a,b)`, the displacement law has support size 14: two
permutations occur six times and twelve occur twice.  Hence

```text
rho(e)=6/36=1/6.                                    (2.12)
```

Counting independent products of two displacements gives 120 identity
products among `36^2`, so

```text
(rho*rho)(e)=120/1296=5/54 != 1/6.                  (2.13)
```

In fact

```text
||rho-rho*rho||_TV=2/9.                             (2.14)
```

The missing hypothesis is visible pointwise: mediality already fails at
`(a,b,c,d)=(0,0,1,1)`, where the row-first and column-first values are 5 and
2.  Thus neither full divisions, proper independence, nor merely naming all
parastrophes makes the section-difference law Haar.

### 2.3 Relation to the time centralizer

Equation (2.4) proves only

```text
S_i H S_i^(-1)=H.                                   (2.15)
```

It does not prove `H subset C(S_i)`.  This distinction remains at the
compact-affine endpoint: if `H` is a translation group on a compact group
and `S_i` has linear part `alpha`, then

```text
S_i tau_g S_i^(-1)=tau_(alpha g).                   (2.16)
```

The translations commuting with time are only those with `alpha g=g`.
Under mixing that fixed subgroup is typically trivial.  The exact
centralizer statement obtained below concerns different *section
displacement groups*, not every displacement versus the time map.

---

## 3. What the genuine shared rectangle adds

The stronger hypothesis is not the existence of divisions by itself.  It
is the iid interchange law for one common full-Latin operation and all of
its parastrophes.  In the notation of R-128, for every two section types

```text
A=(P,i),       B=(Q,j),
S(u)=S_(P,i)(u),       T(b)=S_(Q,j)(b),              (3.1)
```

an independent remote block `C`, a shared arm `d`, and two independent
opposite arms `b,b'` give

```text
S(U)T(b)  =T(V) S(d),
S(U)T(b') =T(V')S(d).                               (3.2)
```

Here `(C,d)|->(C,U)` is an invertible product-measure-preserving triangular
Latin shear.  Dividing the two equations gives

```text
Ad(S(U))(T(b)T(b')^(-1))
   =T(V)T(V')^(-1).                                 (3.3)
```

After the shear, `U` is independent of `C`.  The left side of (3.3) depends
on `(U,b,b')`, the right side on `(C,b,b')`.  The elementary separation
lemma for two independent variables therefore makes their common value
independent of `U`.  Essential support and continuity in the weak topology
then give, for all section types `A,B`,

```text
Ad(S_A(u))(H_B)=H_B,
Ad(S_A(u))|_(H_B)=Ad(S_A(u'))|_(H_B),
[H_A,H_B]=1.                                        (3.4)
```

Inverse sections belong to the parastrophic family, which upgrades the
first inclusion to equality.  The last identity follows by quotienting the
two equal conjugation actions.  In particular the closed group generated
by all `H_A` is abelian.

### 3.1 The exact law identity

Conditioning the first equation of (3.2) on `b,d` and integrating `C`
gives the equality of section laws

```text
kappa_A delta_(T(b))=kappa_B delta_(S(d))            (3.5)
```

for almost every `b,d`.  Compare (3.5) for `b,b'`.  It yields

```text
kappa_A delta_(T(b)T(b')^(-1))=kappa_A.              (3.6)
```

Thus every section law is right invariant under every sampled
`B`-displacement, then under its algebraic generated group.  This is the
identity which the bare coupled cocycle (2.6) lacks.

### 3.2 Compactness before Haar and before Kawada--Ito

Let `K_alg` be the algebraic group generated by all section displacements
and let `K=closure(K_alg)`.  A section law `kappa_A` is a Borel probability
on a Polish torsor, so it is tight.  Choose compact `C` with

```text
kappa_A(C)>1/2.                                     (3.7)
```

For `h in K_alg`, right invariance makes `C` and `Ch^(-1)` both have mass
greater than one half.  They intersect, and hence

```text
h in C^(-1)C.                                       (3.8)
```

The latter set is compact because composition and inversion are continuous.
Therefore `K`, the closure of `K_alg`, is compact metrizable.  Right
invariance extends from `K_alg` to `K` by continuity of translation and
bounded continuous test functions.

Choose `s_0` in the support of `kappa_A`.  By definition of the displacement
group, every other support point lies in the single right orbit `s_0K`.
The unique right-invariant probability on that compact torsor is

```text
kappa_A=(s_0)_*m_K.                                 (3.9)
```

For two independent sections, their difference consequently has law

```text
rho=m_K,             rho*rho=rho.                   (3.10)
```

Adjacent differences from three iid sections are now independent Haar
increments as well as satisfying the coupled cancellation identity.

This order of proof matters.  The classical Kawada--Ito theorem is normally
stated for locally compact groups, whereas the ambient weak-Polish
`Aut(X,mu)` need not be locally compact.  No ambient extension is being
assumed here.  Rectangle invariance gives tight compactness directly;
Haar uniqueness and, if desired, the compact-group form of Kawada--Ito are
used only inside the already constructed compact `K`.

### 3.3 Point realization on the exact topology

For completeness, the compact torsor is not merely a formal subgroup of a
measure algebra.  Let `K<=Aut(X,mu)` be the compact group just obtained.
Its Koopman representation is strongly continuous.  Start with countably
many bounded generators `f_n` of the probability algebra and smooth them:

```text
f_(n,psi)(x)=integral_K psi(k) f_n(k^(-1)x) dm_K(k), (3.11)
```

where `psi` ranges over a countable dense family of continuous functions on
`K`.  Translation continuity in `L1(K)` makes the `K`-orbit of each
`f_(n,psi)` norm-continuous in `L-infinity`.  Approximate identities on `K`
recover each `f_n` in `L2`.

The separable unital `K`-invariant commutative `C*`-algebra generated by
these smoothed functions has a compact metrizable spectrum `Z`; the measure
induced by `mu` and the continuous `K`-action on `Z` realize the original
probability-algebra action mod zero.  If the Boolean action is ergodic, the
pushforward to the orbit space `Z/K` is an ergodic measure for the trivial
action, hence a point mass.  Thus the measure is supported on one orbit

```text
K/L,                                                 (3.12)
```

with its Haar quotient measure.  When `K` is abelian, this is a compact
abelian group torsor.  A section normalizing `K` becomes an affine map on
this torsor; the parameter-independent conjugation in (3.4) makes its
linear part depend only on the section type.  The usual Pexider argument
then gives the compact-affine form of the full operation, exactly as in
R-128.

---

## 4. Audit of the ordered typed sum grid

The genuine ordered sum-grid theorem is stronger than an arbitrary static
Markov completion: each finite grid is obtained from literal sums of the
same time vectors, every axis line has the original cluster law, the open
core is product, and zero faces are the preceding ordered grid.  In the
homogeneous hard case this is precisely what supplies the iid medial law

```text
F(F(rows))=F(F(columns))                            (4.1)
```

for the same operation `F`.  Latin shears then propagate (4.1) to all
parastrophes and Section 3 applies.

The present full-division conclusion of R-298 is typed.  It supplies maps

```text
F_k: product_(j!=k) X_j -> X_k                      (4.2)
```

and pair-section fields `X_i->X_k`.  It does not yet identify the role
spaces or prove that a cell used as a row output is encoded by the same map
when it is used as a column input.  A row-first composition of the maps in
(4.2) and a column-first composition can therefore live on different typed
carriers even though the two grid faces have the same marginal laws.

This is the internal/external distinction exposed in R-292.  The internal
same-source factor law may be a hard Latin circuit while the external role
joining is soft; even at the hard endpoint, an abstract `3 by 3` completion
can have all row and column laws without the prelimit identity

```text
Z_(ij)=T^(p_i(m)+p_j(l))x                           (4.3)
```

on one fixed source.  Conversely, retaining (4.3) as provenance does not by
itself identify the typed codings with one common operation.

The exact bridge needed for the displacement proof is not a slogan that
the grid is medial.  It is one external law on which, for every required
pair of parastrophes, (3.2) holds as an equality of maps in the same free
cell and the change `(C,d)->(C,U)` preserves the relevant product law.  If
that typed shared rectangle is proved, Sections 3.1--3.3 close the hard
branch.  It is not a formal consequence of the section cocycle (1.2), and
the order-six table proves that it cannot be omitted.

---

## 5. The cyclic heat-bath operator

Return now to an arbitrary invariant joining `eta` on
`X_0 x ... x X_(r-1)`.  Work in `L2(eta)`.  Let

```text
F_(-i)=sigma(x_j:j!=i),
E_i=E_eta(.|F_(-i)).                                 (5.1)
```

Each `E_i` is an orthogonal projection and a Markov operator.  The
random-scan heat bath is

```text
H=(1/r)sum_i E_i.                                   (5.2)
```

It is positive, self-adjoint, Markov, and commutes with the diagonal time
action.

### Theorem 5.1 (Gibbs boundary)

Put

```text
C=intersection_i F_(-i)                             (5.3)
```

as a completed probability algebra.  Then

```text
Fix(H)=L2(C),
H^n -> E_eta(.|C) strongly.                         (5.4)
```

#### Proof

For every `f in L2(eta)`, orthogonality gives the exact Dirichlet form

```text
<f,(I-H)f>=(1/r)sum_i ||f-E_i f||_2^2.              (5.5)
```

Thus `Hf=f` exactly when `E_i f=f` for every `i`, which is (5.3).  The
spectrum of the positive contraction `H` lies in `[0,1]`.  The spectral
theorem gives pointwise convergence `t^n->1_{t=1}` and dominated
convergence gives the strong limit in (5.4).  `square`

The factor `C` is the deterministic Gibbs boundary: it is represented by
every complementary coalition of `r-1` roles.  If a centered fixed vector
`f` satisfies

```text
limsup_n ||H^n f||_2>0,                              (5.6)
```

then `E(f|C)` is nonzero and `C` is a nontrivial actual invariant
finite-coalition factor.  This conclusion is much stronger than
`||H||_(L2_0)=1`.

There is also a systematic scan

```text
G=E_(r-1)...E_1E_0.                                 (5.7)
```

Equality throughout the chain of projection norm inequalities shows
`Fix(G)=L2(C)`.  The cyclic projections theorem gives
`G^n->E(.|C)` strongly.  The random scan is preferable here because (5.5)
and the spectral proof are completely transparent.

At the hard full-division endpoint every coordinate is measurable from its
complement.  Hence every `F_(-i)` is the full joining algebra,

```text
E_i=I,             H=I.                             (5.8)
```

At a genuinely soft endpoint, (5.8) is exactly what is missing.

### 5.1 Why same-sequence recursion is not a heat-bath power

The certified ordered hierarchy has interlevel identities of the form

```text
P_d J_d=J_d P_(d-1)                                 (5.9)
```

for conditional/posterior operators on different grid spaces.  Iterating
(5.9) transports an eigenvalue from one level to the next; it does not apply
one fixed operator repeatedly to one fixed vector.  In particular a soft
singular value `rho^2<1` is copied as `rho^2`, rather than becoming
`rho^(2n)`.  The same observation applies to the cyclic zero-face recursion.

To use Theorem 5.1 one needs an identity that identifies the level maps with
successive updates on one ambient joining, or directly proves (5.6) for one
fixed `H` and one fixed `f`.  In channel language this is the missing
specialness/idempotence

```text
P^2=P                                                   (5.10)
```

or a target--complement commuting square, not merely the outer-face squares
already present.  This agrees with the independent Frobenius audit in
R-301.

---

## 6. Mandatory heat-bath tests

### 6.1 Soft parity

On `r` fair signs let

```text
eta_rho(x)=2^(-r)(1+rho product_i x_i),       |rho|<1. (6.1)
```

The law has full support, so the intersection of all coordinate-complement
algebras is scalar.  Therefore `H^n` converges strongly to constants and,
in this finite-dimensional example, has a strict centered spectral gap.

The top two-dimensional calculation makes the gap explicit.  Fix `i` and
put

```text
a=x_i,             b=product_(j!=i)x_j.
```

Then

```text
Ha=((r-1)a+rho b)/r,
Hb=(b+(r-1)rho a)/r.                                (6.2)
```

The two eigenvalues on this invariant span are

```text
lambda_+- = [1 +- sqrt(1-4(r-1)(1-rho^2)/r^2)]/2.   (6.3)
```

For `|rho|<1`, `lambda_+<1`; it tends to one as `|rho|` tends to one.  At
`|rho|=1` the support collapses to the hard parity relation, every coordinate
is determined by its complement, and `H=I`.  Infinite depth does not turn a
fixed soft `rho` into the hard endpoint.

The one-anchor posterior says the same thing in smaller notation: on a top
character its eigenvalue is `rho^2`, so powers converge to constants even
though every finite posterior range can still generate the full response
factor.

### 6.2 A noisy finite quasigroup

Let `eta_F` be the uniform graph law of a finite full Latin operation and
let `u^r` be full product measure.  For `0<=theta<1`, set

```text
eta_theta=(1-theta)u^r+theta eta_F.                  (6.4)
```

All proper marginals remain product and every configuration has positive
mass.  Every single-coordinate conditional update can therefore move to
every value with positive probability.  The finite heat-bath chain is
irreducible, its Gibbs boundary is scalar, and it has a positive gap.  At
`theta=1`, Latin division makes every update the identity on the graph
joining.  This is the finite quasigroup version of the discontinuity in
(6.1).  It is a static channel stress, not a claimed zero-entropy off-diagonal
realization.

### 6.3 Zero entropy plus all-noise recovery

Let `X` be a finite-alphabet zero-entropy stationary process and observe it
through independent nondegenerate coordinate noise, for example

```text
Y=X E                                                   (6.5)
```

in a finite group.  The all-noise recovery theorem can make the two-sided
source `X` measurable from the entire observation `Y`.  On the joint process
law, the two-algebra heat bath then has

```text
sigma(X) intersection sigma(Y)=sigma(X),             (6.6)
```

so its fixed boundary is genuinely nontrivial.  This confirms, rather than
evades, Theorem 5.1: exact tail recovery supplies an actual common factor.

It is not an admissible replacement for a role division in the target
problem.  The noisy observation has positive entropy and is not another
copy of the common zero-entropy role system; embedded into the multi-role
package it also lacks the required proper-coalition product structure.  A
deterministic variable measurable from an independent coalition would be
trivial.  Thus all-noise recovery works precisely after leaving the target
hypotheses.

### 6.4 Norm one without a fixed vector

Mere spectral radius one is insufficient even for an average of
projections.  On

```text
Hcal=direct_sum_(n>=1) R^2
```

let `P_n` project onto `e_n`, let `Q_n` project onto

```text
v_n=cos(theta_n)e_n+sin(theta_n)f_n,
```

where `theta_n>0` and `theta_n->0`, and put

```text
HcalH=direct_sum_n (P_n+Q_n)/2.                      (6.7)
```

Its block eigenvalues are

```text
(1+cos(theta_n))/2,       (1-cos(theta_n))/2.        (6.8)
```

Hence `||HcalH||=1`, but `ker(I-HcalH)=0` and
`HcalH^m f->0` for every fixed `f`.  Near-maximizers run to higher tracks.
Correlated Gaussian coordinate algebras realize the same projection angles,
and R-273's shifted-level posterior tower gives the Markov-channel version:

```text
P u_j=rho_j^2 u_j,       rho_j->1,
||P||_(centered)=1,      ker(I-P)=0.                 (6.9)
```

Choosing a new almost-invariant vector at each sum-grid depth therefore
does not produce a Gibbs boundary.

---

## 7. Infinite replicas and the singular carrier

Let `Q` be a one-arm conditional channel and let `K=QQ*` be its posterior
move on the root side.  As in R-211,

```text
Fix(K)=L2(A intersection B),
K^n -> E(.|A intersection B) strongly,              (7.1)
```

where `A,B` are the root and one-arm probability algebras in the joint
channel law.  This follows from equality in the contraction chain and the
spectral theorem.  In a mixing system a nonzero such `K` is generally
noncompact: a compact operator commuting with the Koopman action would send
a weak-null orbit to a norm-null orbit.  Thus posterior iteration is not a
hidden compact `Aut` action.

Now take conditionally iid arms `Y^1,Y^2,...` given a root response `Z`.
The empirical/tail sigma algebra may recover `Z`, giving a decoder

```text
D:(Y^1,Y^2,...) |-> Z                                (7.2)
```

on the joint infinite-replica law.  Three cautions are exact.

1. `D` is a many-to-one map of an infinite coalition, not an invertible
   section of one role.  It gives no element of `Aut(X,mu)` and no section
   displacement.
2. The decoder is defined on the synchronized carrier

   ```text
   integral delta_z tensor kappa_z^infinity dmu(z),  (7.3)
   ```

   which may be singular to the independent role-product carrier.  A
   product-a.e. Latin shear cannot be performed on (7.3).
3. In the proper-product replica construction of R-300, recovery uses the
   matching of all role arms with the same replica label.  Every proper role
   coalition is independent of the root response, so the root is not in any
   coordinate-complement algebra and hence not in the Gibbs boundary (5.3).
   Independently scrambling the arm labels in different roles leaves only
   separate histograms and destroys every finite root decoder.

Thus replacing one-sample division by an infinite posterior tail preserves
exactly the singular full-coalition information that the hard parastrophe
proof is unable to use.  It does not license a Kawada--Ito or Mackey step.

---

## 8. Quantifier and hypothesis audit

The deductions can be summarized without changing their order of
quantifiers.

### Certified from the full-division joining alone

```text
joint measurable measure-preserving sections
 => Borel Aut-valued section field
 => exchangeable shared-middle cocycle
 => inversion-symmetric displacement law
 => Ad(time)-invariant law and normalized support group.
```

There is no independent-increment statement and no convolution idempotence.

### Certified after one common parastrophic shared rectangle

```text
product Latin shear
 => independence/separation in the rectangle
 => common conjugation action
 => all displacement groups centralize
 => right-invariant section laws
 => tight compact displacement group
 => Haar torsor section laws
 => convolution idempotence
 => compact homogeneous point realization and affine sections.
```

Compactness precedes Haar; Haar precedes the idempotent-law conclusion.  No
local compactness of the ambient automorphism group is assumed.

### Certified for one fixed Gibbs sampler

```text
fixed conditional projections on one joining
 => exact Dirichlet form
 => fixed space is the complement intersection
 => strong convergence of powers
 => persistent fixed-vector mass gives an actual coalition factor.
```

Interlevel conjugacy, copied singular values, spectral radius one, changing
near-maximizers, or a decoder on a singular infinite carrier do not meet the
fixed-operator premise.

---

## 9. Final status

This route produces a rigorous boundary rather than a new proof of the full
multiple-mixing statement.

* In the homogeneous exact hard-medial sector, R-128 already supplies the
  shared rectangle, compact abelian torsor, and affine rectification.  The
  section-difference law is genuinely Haar/idempotent there.
* In the typed R-298 full-division sector, the first unproved step is descent
  of the ordered fixed-source sum grid to that same external shared
  rectangle.  Bare all-parastrophe divisions are insufficient.
* In the soft sector, the first unproved step is a fixed target--complement
  idempotence/commuting square, or nonvanishing under powers of one fixed
  heat bath.  The current same-sequence recursion does not assert it.
* Infinite replicas recover only a synchronized singular full-coalition
  tail and do not manufacture a finite one-sample section.

Accordingly R-306 finds no additional finite deterministic coalition factor
under the present hypotheses.  It locates the first missing identity on both
the hard and soft sides and gives explicit adversaries to every weaker
operator or convolution inference.
