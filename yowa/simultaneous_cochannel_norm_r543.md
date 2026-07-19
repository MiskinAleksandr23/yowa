# R-543 — The simultaneous one-role cochannel norm and its realignment boundary

## 0. Verdict

Let

```text
E=H_0 tensor ... tensor H_5
```

be a finite physical coefficient space and let `Flat_a` reshape a tensor
as an operator from `H_a` to `tensor_(b!=a)H_b`.  The six physical
cochannels do have an exact common norm:

```text
epsilon(C)=max_(a<6)||Flat_a C||_op,                 (0.1)

pi(W)=inf_(W=sum_a W_a)sum_(a<6)||Flat_a W_a||_1.  (0.2)
```

The norms are dual.  In particular, every proper-product physical top
tensor satisfies `epsilon(C)<=1` in all six orientations at once, and

```text
|<C,W>|<=pi(W).                                     (0.3)
```

This is a genuine simultaneous contraction, not six independently chosen
cochannels.

It does **not** close the degree-fifteen recurrence.

1. The norm is invariant under rolewise occurrence unitaries, but not under
   occurrence permutations which split a physical role.  Each of the three
   legal `C/D/E` two-cycles in R-536 contains such a controlled
   realignment.
2. On every one of those cycles there is an exact finite proper-product
   parity tensor `P_n` for which, if the canonical role grouping is held
   fixed,

   ```text
   epsilon(P_n^top)=1,       pi(P_n^top)=n-1,
   epsilon(RP_n^top)=sqrt(n-1),
   pi(RP_n^top)=sqrt(n-1).                           (0.4)
   ```

   The inverse canonical realignment therefore expands this fixed-grouping
   `pi` by `sqrt(n-1)`.
   The loss is unbounded with the auxiliary dimension and equals `sqrt(5)`
   at the address alphabet size.
3. Under aligned rolewise tensor products the automatic dual inequality is
   in the wrong direction:

   ```text
   pi(W tensor_role V)>=pi(W)pi(V).                 (0.5)
   ```

   Thus the infimal-convolution norm supplies no local-to-global upper
   product estimate.
4. Applied to the sixteen R-536 pair-target masks, (0.2) rigorously
   certifies the same six active-language and thirteen recurrent-small
   one-digit contractions already visible from a single pair
   flattening.  The other cases remain undecided by this norm test.  A
   supercritical pair trace norm is only an upper bound for `pi`, not a
   lower bound.
5. The norm passes the R-541 dense pair-bundle stress at one aligned level:
   the physical rank-one perturbation `psi^(tensor 6)` has both norms
   `||psi||_2^6<=2^-6`, and the centered Gram perturbation obeys
   `||A^(tensor 6)||<=2^-6`.  Absolute support counting loses this exact
   tensor structure.  Controlled realignment is precisely where the
   retained factorization can be destroyed.

The six-variable parity core is not merely an arbitrary tensor: it is the
coefficient tensor of the Haar law on `x_0+...+x_5=0`, all of whose proper
marginals are product, and it occurs in the standard hard tensor-parity
hierarchy.  Its padding into the fifteen raw C/D/E occurrence slots is an
exact norm stress, but is not proved to belong to the complete
degree-fifteen physical admissible subspace.  Neither object is claimed to
have one-transformation off-diagonal origin.  If the
full physical admissible subspace and role partition are transported as
part of the automaton state, a single global occurrence permutation is
again an isometry.  The unresolved physical operation is the sum of
branches whose canonical permutations depend jointly on the target row
and remote column.

The exact finite checks are reproduced by
`verify_r543_simultaneous_norm.py`.  What remains inside this route is an
operator-valued, stateful transfer inequality which transports the full
physical role grouping through the row/column-dependent realignments.  It
does not follow from (0.1)--(0.2).

---

## 1. Exact duality

All Hilbert spaces in this section are finite-dimensional.  This is the
only case needed for a finite address compression; increasing finite
compressions may subsequently be taken without changing any constant.
Use the real part of the Hilbert inner product in the complex case.

For `a<6`, write

```text
F_a:E -> S_2(H_a,tensor_(b!=a)H_b)                  (1.1)
```

for the unitary Hilbert--Schmidt reshaping map.  Put

```text
N_a(C)=||F_aC||_infinity,
N_a^*(W)=||F_aW||_1.                                (1.2)
```

### Theorem 1.1 (simultaneous injective/projective duality)

For every `W in E`,

```text
sup_(max_a N_a(C)<=1)|<C,W>|
 =inf_(W=sum_a W_a)sum_a N_a^*(W_a).                (1.3)
```

The infimum is attained.

#### Proof

For every decomposition `W=sum_a W_a`, Schatten duality gives

```text
|<C,W>|
 <=sum_a ||F_aC||_infinity ||F_aW_a||_1
 <=epsilon(C)sum_a N_a^*(W_a).                      (1.4)
```

This proves the easy inequality in (1.3).

Let `q` denote the infimum on the right.  It is the infimal convolution
of the six norms `N_a^*`; in finite dimension it is a norm and its unit
ball is the closed convex hull of the six unit balls

```text
B_a^*={W:N_a^*(W)<=1}.                              (1.5)
```

Indeed, a decomposition with total cost at most one writes `W` as a
convex combination of points of the union of the `B_a^*`, and the converse
is immediate.  Hence the polar of the `q`-unit ball is

```text
intersection_a (B_a^*)^o
 ={C:N_a(C)<=1 for every a}.                        (1.6)
```

The last equality is ordinary operator/trace duality after the unitary
reshaping `F_a`.  The bipolar theorem now identifies the dual norm of `q`
with `epsilon=max_aN_a`, which is (1.3).  Compactness gives attainment.
QED.

### 1.1 Exact semidefinite formulation

The latent norm is not a metaphorical compatibility condition.  It is the
finite SDP

```text
minimize  (1/2)sum_a(Tr P_a+Tr Q_a)

subject to W=sum_a W_a,

           [ P_a       F_aW_a ] >=0       for every a.
           [ (F_aW_a)^* Q_a   ]                     (1.7)
```

For an `S_6`-invariant mask, all variables may be averaged over the color
action before solving (1.7).  This block-diagonalizes the SDP into the
commutant representations.  The pair-only choice `W_a=W`, `W_b=0` for
`b!=a` recovers exactly the R-536 trace-norm quotient.  A simultaneous
solution requires the full physical occurrence partition, not just the
alignment type of one marked pair.

The universal two-sided test

```text
||W||_2 <= pi(W) <= min_a ||F_aW||_1                (1.8)
```

will be useful below.  For the lower bound, `C=W/||W||_2` is feasible
because every operator flattening is bounded by the Hilbert--Schmidt norm.
The upper bound uses the one-term decomposition `W_a=W`.

---

## 2. Why one physical joining satisfies all six constraints

Let `lambda` be a six-fold joining whose every proper marginal is product.
Choose finite-dimensional centered subspaces

```text
E_a subset L2_0(mu_a)
```

and orthonormal bases `(e_(a,i))`.  Its pure-top coefficient tensor is

```text
C_(i_0,...,i_5)
 =int product_(a<6)e_(a,i_a)(x_a) dlambda(x).        (2.1)
```

For a fixed target `a`, define

```text
CalC_a f
 =P_(tensor_(b!=a)E_b) E_lambda[f(X_a)|X_(-a)].     (2.2)
```

The remote marginal is the product `tensor_(b!=a)mu_b`, so the codomain in
(2.2) is literally the Hilbert tensor product used in (1.1).  Conditional
expectation and orthogonal projection are contractions.  Therefore

```text
||CalC_a||<=1.                                      (2.3)
```

Its matrix coefficients are exactly (2.1), hence `CalC_a=F_aC`.  Since
the same argument applies to every `a`,

```text
epsilon(C)<=1.                                      (2.4)
```

No orientation is selected after seeing a coefficient.  The six
flattenings belong to the same tensor `C` and hence are compatible in the
precise dual sense of Theorem 1.1.

For repeated occurrences of one physical role, their product must first
be placed in the completed physical `L2` role space.  Replacing that space
by a raw Euclidean occurrence-support array can change its Gram norm and
does not follow from (2.3).  This typing point is essential in the R-541
test in Section 7.

### 2.1 Three distinct admissibility levels

The following levels must not be conflated.

```text
(A) abstract tensors C satisfying epsilon(C)<=1;

(B) coefficient tensors of proper-product probability laws, additionally
    obeying the certified low-cell zero patterns and forward/adjoint
    common-word identities of the physical hierarchy;

(C) tensors obtained as chronological off-diagonal limits of one mixing
    Z-automorphism.                                    (2.5)
```

Theorem 1.1 applies at level (A), and (2.1)--(2.4) put every level-(B) or
level-(C) tensor inside (A).  The converse implications are false.  The
six-variable parity core in Section 4 reaches level (B): its base law is
proper-product and its recursive hard-parity realization has proper
slabs, the common-word cochannel identities, and the certified axis-line
low-cell support.  The padded fifteen-occurrence tensor used to test a
fixed canonical regrouping is not shown to lie in the exact C/D/E subspace
`S_Q` of (4.6).  No construction below gives either tensor level-(C)
provenance.

---

## 3. Unitary invariance and the tensor-product direction

Let `U_a:H_a->H'_a` be unitary and `U=tensor_aU_a`.  Then

```text
F_a(UC)
 =(tensor_(b!=a)U_b)(F_aC)U_a^*.                   (3.1)
```

Thus

```text
epsilon(UC)=epsilon(C),       pi(UW)=pi(W).          (3.2)
```

This includes arbitrary occurrence changes of basis **inside** each fixed
physical role.

For aligned physical tensor products, let `C tensor_role D` mean that the
two copies of role `a` are grouped together.  Then

```text
||F_a(C tensor_role D)||_infinity
 =||F_aC||_infinity ||F_aD||_infinity,              (3.3)
```

and consequently

```text
epsilon(C tensor_role D)<=epsilon(C)epsilon(D).     (3.4)
```

Taking dual near-extremizers in (1.3) yields

```text
pi(W tensor_role V)>=pi(W)pi(V).                    (3.5)
```

Indeed, if `epsilon(C),epsilon(D)<=1`, then (3.4) makes
`C tensor_role D` feasible, while its pairing with `W tensor_role V` is
the product of the two pairings.  Approximation removes the word
"near".  Therefore the automatic multiplicative inequality for the mask
norm is a lower bound.  An upper recurrence would require additional
structure.

---

## 4. A sharp proper-product parity realignment counterexample

The failure below is exact for every integer `n>=2`.

Let `G` be a finite abelian group of order `n`.  Initially select one
occurrence variable `x_a in G` in each of the six physical roles.  In
counting-measure coordinates put

```text
P_n(x_0,...,x_5)
 =n^-2 1_(x_0+x_1+x_2+x_3+x_4+x_5=0),

P_n^top=P_n-u^(tensor 6),       u(x)=n^-1/2.        (4.1)
```

Unused occurrence factors are fixed at one unit basis vector in the
completed physical role space.  A target row in any role has `n^4` remote
completions of amplitude `n^-2`; distinct target rows have disjoint
supports.  Thus every one-role flattening of `P_n` has exactly `n`
nonzero singular values, all equal to one.  The constant vector is one
reducing singular direction.  Removing it leaves every flattening of the
pure-top centered tensor `P_n^top` with exactly `n-1` singular values equal
to one.  Also

```text
||P_n^top||_2^2=n-1.                                (4.2)
```

By (1.8), using any one flattening for the upper bound and `P_n^top`
itself as the dual witness for the lower bound,

```text
epsilon(P_n^top)=1,           pi(P_n^top)=n-1.      (4.3)
```

Now let an occurrence permutation put two selected variables inside one
output role and leave some output role with no selected variable.  The
empty-role flattening is rank one with its sole singular value equal to
`||P_n^top||_2=sqrt(n-1)`.  Every other operator flattening is at
most the Hilbert--Schmidt norm.  Therefore

```text
epsilon(RP_n^top)=sqrt(n-1).                        (4.4)
```

The same empty-role flattening has nuclear norm `sqrt(n-1)`, while the dual
witness `(RP_n^top)/sqrt(n-1)` gives the reverse bound.  Hence

```text
pi(RP_n^top)=sqrt(n-1).                             (4.5)
```

This proves (0.4) without an SDP solver.  Reversing `R` gives an exact
expansion by `sqrt(n-1)`.  It also explains why treating a non-rolewise
occurrence permutation as a harmless unitary is invalid: it is unitary on
the full Hilbert tensor, but it changes the six bipartitions defining
`epsilon`.

The probability law with density proportional to the indicator in (4.1)
is Haar measure on the zero-sum subgroup of `G^6`.  Projection to any five
coordinates is a bijective Haar factor, so every proper marginal is the
product Haar law.  Its target cochannel sends a character `chi` to the
common-character tensor `bar(chi)^(tensor 5)`.  Recursively choose five
independent hard-parity slabs and define the sixth as their negative sum.
This gives the standard group-valued hard tensor-parity hierarchy: every
proper slab family is product, the forward and adjoint common-word
identities hold, and the first six-cell character correlation is on an
axis line.  Thus (4.1) is a level-(B), not merely level-(A), stress in the
classification (2.5).  This statement concerns the six-variable physical
core.  Fixing unused raw occurrence factors embeds that core isometrically
for the norm calculation, but does not prove that the resulting
fifteen-occurrence vector satisfies every C/D/E leading-sector identity.
Nothing here realizes either object as an off-diagonal limit of one
transformation.

### 4.1 The realignments occur on the R-536 legal cycles

Canonicalize a set partition by concatenating its blocks, with the entries
inside each displayed block sorted.  If `p,q` are consecutive partitions,
write `rho_(p,q)` for the output-axis-to-input-axis permutation from the
`p` canonical order to the `q` canonical order.  The exact cycles of R-536
give the following data.  Physical roles are written in increasing size
order only to make them contiguous.

| physical profile | role sizes | `rho_(p,q)` | selected positions, one per input role | output roles of the six variables |
|---|---|---|---|---|
| C | `(2,2,2,2,2,5)` | `(0,6,2,7,9,12,1,4,8,3,5,10,11,13,14)` | `(0,2,4,6,8,10)` | `(0,1,3,0,4,5)` |
| D | `(2,2,2,2,4,3)` | `(0,3,2,5,1,6,4,7,8,9,12,13,10,11,14)` | `(0,2,4,6,8,12)` | `(0,1,3,2,4,4)` |
| E | `(2,2,2,3,3,3)` | `(0,3,2,4,1,5,6,9,12,7,10,13,8,11,14)` | `(0,2,4,6,9,12)` | `(0,1,1,3,3,3)` |

Initially there is one variable in every physical role.  Every output list
has a repeated role and at least one empty role, exactly the hypotheses
of (4.4)--(4.5).  The script verifies both directions of block
nonconstancy for `p,q`, computes these permutations, and at `n=3` checks
the operator and nuclear norms of all six flattenings directly.  Since the
histories alternate `p,q,p,q,...`, both `rho_(p,q)` and its inverse occur.

This crossing is not an artefact removable by choosing a permutation only
inside the physical roles.  For each cycle the script computes, for every
inner block, its six-vector of intersection sizes with the physical roles.
The multisets of these colored block vectors are different for `p` and
`q`.  That multiset is invariant under every rolewise occurrence
permutation, so no such permutation sends `p` to `q` in any of the three
cycles.

Accordingly, (4.3)--(4.5) is a decisive counterexample to a formal
fixed-grouping norm recurrence, but not to the strengthened physical
degree-fifteen recurrence.  Membership of the padded vector in that
smaller state space has not been established; the quotient construction
below is required before drawing a physical conclusion.

The actual controlled canonicalization in a complete address block is
even less separable: its occurrence permutation may depend jointly on the
target row and remote column.  A fixed global non-rolewise permutation
already defeats invariance, so ordinary unitary invariance cannot justify
the row/column-dependent case.

### 4.2 The smallest physical repair: a transported quotient norm

The preceding paragraph does not say that physical information is useless.
Let `Q` denote the full partition of the fifteen occurrences into the six
physical roles, and let `S_Q subset E` be the linear subspace cut out by all
currently certified homogeneous physical identities in that state:

```text
proper-face zero coefficients,
low-cell and off-axis zero coefficients,
forward and adjoint common-word linear identities,
and the completed physical-role Gram identifications.             (4.6)
```

Positivity and one-`T` provenance may shrink the admissible set further;
they are deliberately not encoded by the linear space `S_Q`.  Define the
restricted physical dual norm

```text
pi_(S,Q)(W)
 =sup{|<C,W>|:C in S_Q, epsilon_Q(C)<=1}.            (4.7)
```

The quotient-norm theorem and Theorem 1.1 give the exact formula

```text
pi_(S,Q)(W)=inf_(V in S_Q^perp)pi_Q(W+V).            (4.8)
```

Thus (4.8) is the smallest linear strengthening of the simultaneous norm
which uses all already proved physical identities.  An abstract tensor
outside `S_Q` is automatically quotiented out; a hard-parity tensor which
is physically admissible remains, as it should.

If a **single** occurrence permutation `R` transports both pieces of the
state,

```text
Q'=RQ,                 S_(Q')=R S_Q,                (4.9)
```

then direct substitution in (4.7) proves

```text
pi_(S_(Q'),Q')(RW)=pi_(S_Q,Q)(W).                   (4.10)
```

This is the correct response to the fixed-grouping parity expansion.  For
each of the three displayed `C/D/E` two-cycles, transporting `Q` and `S_Q`
by the listed global `rho_(p,q)` makes that one branch exactly isometric;
the script's `n-1->sqrt(n-1)` change disappears because it compared both ends
in the same canonical grouping.

The full R-536 digit block is not one such branch.  It is a sum

```text
sum_theta E_(theta_T,theta_R) tensor R_theta W_(ker theta), (4.11)
```

where `R_theta` depends jointly on the row and column data.  Different
summands transport `Q` and `S_Q` differently before being added.  Formula
(4.10) gives no norm bound after this addition.  The minimally adequate
automaton must therefore retain the full double-orbit state `(S_Q,Q)` and
the operator-valued interference between its outgoing branches.  Computing
that transfer is the separate R-542 joint-Gram problem; neither the
six-flattening duality nor the parity stress decides its spectral radius.

---

## 5. The sixteen degree-fifteen masks

Let `W_(p,T)` be the R-536 normalized recurrent mask, with `T` a physical
pair role.  Its Hilbert--Schmidt mass is independent of the placement of
`T`.  Equation (1.8) and the exact pair trace-norm certificates give

```text
sqrt(s_profile)<=pi(W_(p,T))<=U_(p,T),              (5.1)
```

where the exact squared lower bounds are

```text
             active                         C/D/E-only

C   15496925/272097792              15656525/408146688
D   17779175/272097792               5866465/136048896
E     4446905/60466176                 4359205/90699264. (5.2)
```

The upper endpoints below are rigorous rationals with denominator `10^9`.
An asterisk means that this one-pair decomposition already proves
`pi(W)<1`.

| alignment | active upper | C/D/E-only upper |
|---|---:|---:|
| C same-5 | `0.878833657` * | `0.694656165` * |
| C same-2 | `0.753566110` * | `0.624208666` * |
| C 5+2 | `1.103909486` | `0.878238289` * |
| C distinct-2 | `1.191164103` | `0.970127060` * |
| D same-4 | `0.942179411` * | `0.739955779` * |
| D same-3 | `0.940952352` * | `0.748238975` * |
| D same-2 | `0.808654838` * | `0.663635026` * |
| D 4+3 | `1.050842527` | `0.797627542` * |
| D 4+2 | `1.186148417` | `0.934669521` * |
| D 3+2 | `1.196872514` | `0.946463587` * |
| D distinct-2 | `1.277433685` | `1.030559089` |
| E same-3 | `1.000189793` | `0.791799313` * |
| E same-2 | `0.859247257` * | `0.701771362` * |
| E distinct-3 | `1.144913350` | `0.869200685` * |
| E 3+2 | `1.271710056` | `1.001096096` |
| E distinct-2 | `1.356685232` | `1.089466871` |

Thus the simultaneous norm gives a certified local contraction in at
least `6/16` active cases and `13/16` recurrent-small cases.  The word
"at least" matters: a decomposition among several target roles may lower
`pi`.  Conversely, an upper endpoint larger than one proves no expansion.

The sixteen labels record an inner partition and the alignment of one
marked pair.  They do not record the other five physical role blocks.
The exact simultaneous SDP is therefore not a function of these sixteen
labels alone.  Its complete finite state is a double-orbit datum for the
inner partition and the full physical occurrence partition.  The legal
cycles in Section 4.1 supply three such complete states; they are the
relevant recurrence stress.

For those cycles the certified recurrent-small pair products are

```text
C cycle: (1.001096091)^4(1.089466867)>1.094251345,
D cycle: (1.030559085)^4>1.127954509,
E cycle: (1.089466867)^3>1.293129683.               (5.3)
```

These are lower bounds for products of **individual pair trace norms**,
not lower bounds for `pi`.  They show that the one-term decompositions do
not supply a gap on the cycles.  The fixed-grouping parity calculation
shows that changing the chosen target/decomposition between digits cannot
be tensorized merely by invoking compatibility of all six contractions.
The transported quotient (4.7) survives a single branch, but its
multi-branch transfer value for these cycles is not determined here.

---

## 6. Parity/XOR tensors satisfying every flattening constraint

Let `G` be a finite abelian group of order `q` and, on six copies of
`ell_2(G)`, set

```text
P_G(g_0,...,g_5)
 =q^-2 1_(g_0+...+g_5=0),

P_G^top=P_G-u^(tensor 6),       u(g)=q^-1/2.        (6.1)
```

For each target value there are `q^4` remote completions.  The target rows
are orthogonal and have norm one.  Hence every flattening has `q` singular
values equal to one.  The constant direction is a reducing singular block;
after removing it, `P_G^top` has `q-1` singular values equal to one in
every orientation.  Theorem 1.1 gives

```text
epsilon(P_G)=1,             pi(P_G)=q.              (6.2)

epsilon(P_G^top)=1,         pi(P_G^top)=q-1.        (6.3)
```

Thus simultaneous one-role contractivity is fully compatible with a
nontrivial six-way parity tensor.  It is stronger than six unrelated
bounds, but it does not imply joint independence.

For the degree-fifteen occurrence profiles, embed the charge basis in a
role containing `m_a` occurrences by

```text
u_(a,g)=q^(-(m_a-1)/2)1_(sum of the m_a digits=g).  (6.4)
```

For `q=6`, the embedded full tensor `P_G` has entry `6^-13/2` when the
total digit sum is zero and entry zero otherwise.  Its pairing with the
R-536 mask is therefore

```text
#{legal maps with total charge 0}/6^14.             (6.5)
```

The embedded product constant has pairing
`#{legal maps}/6^15`.  Therefore the physically relevant pure-top pairing
is the difference of these two exact rationals.

The exact dynamic-programming counts are

| language/profile | six charge counts | full parity pairing | pure-top pairing |
|---|---|---:|---:|
| active C | `(4463251680,4463045760,4463045760,4463251680,4463045760,4463045760)` | `46492205/816293376` | `715/408146688` |
| active D | `(5122780704,5119213248,5119213248,5122780704,5119213248,5119213248)` | `17787433/272097792` | `4129/136048896` |
| active E | `(5765896224,5761835208,5761835208,5765896224,5761835208,5761835208)` | `741499/10077696` | `2089/60466176` |
| small C | `(3001780800,3008188800,3008188800,3001780800,3008188800,3008188800)` | `5211425/136048896` | `-11125/204073344` |
| small D | `(3377115072,3380068224,3380068224,3377115072,3380068224,3380068224)` | `1954349/45349632` | `-1709/68024448` |
| small E | `(3764791872,3767133744,3767133744,3764791872,3767133744,3767133744)` | `726233/15116544` | `-1807/90699264` |

The absolute values of all six pure-top pairings are below the
Hilbert--Schmidt lower bounds in (5.2), so this natural physical parity
witness does not decide any of the three remaining recurrent-small masks.
The test is nevertheless exact and confirms that the simultaneous feasible
set contains the expected centered XOR extremals.

---

## 7. The R-541 dense pair-bundle test

R-541 constructs an intrinsic centered pair observable

```text
psi=sum_(u<v)c_(uv)Y_uY_v,       ||psi||_infinity<=1/2, (7.1)
```

and the proper-product perturbation `delta psi^(tensor r)`.  In the
physical role Hilbert spaces this is a rank-one tensor.  Every flattening
has the single singular value

```text
||psi||_2^r<=2^-r.                                  (7.2)
```

The lower bound in Theorem 1.1, tested against the normalized same pure
tensor, and the one-flattening upper bound give the exact equality

```text
epsilon(psi^(tensor r))
 =pi(psi^(tensor r))
 =||psi||_2^r<=2^-r.                                (7.3)
```

On the first-Walsh compression the centered Gram is

```text
G=I+delta A^(tensor r),       ||A||<=1/2,           (7.4)
```

so

```text
||G||<=1+delta 2^-r.                                (7.5)
```

This remains bounded although each Gram row has exponentially many
nonzero entries.  Equations (7.3)--(7.5) show that the simultaneous norm,
when applied in the completed physical role spaces, retains exactly the
signed tensor structure which an absolute support recurrence destroys.

There is no contradiction with Section 4.  The factorization in (7.3) is
aligned with the physical roles.  A controlled occurrence realignment can
split those role factors, after which neither (7.3) nor (7.5) tensorizes in
the same fixed canonical grouping.  Transporting `(S_Q,Q)` restores a
single-branch isometry, as (4.10) requires.  A successful degree-fifteen
transfer would have to carry the intrinsic physical Gram and this full
state through the sum of all canonicalized branches, not expand it first
into an absolute support state.

---

## 8. Exact boundary

The surviving statements are:

```text
same physical tensor contracts in all six orientations:       proved;
exact latent dual norm and finite SDP:                         proved;
rolewise-unitary invariance:                                  proved;
R-541 aligned dense-block cancellation retained:              proved;
sixteen-mask one-digit tests:                       6/16 and 13/16;
fixed-grouping controlled-realignment invariance:             false;
transported single-branch invariance:                         proved;
dimension-free fixed-grouping realignment loss:               false;
automatic upper tensor-product recurrence for pi:       not obtained;
multi-branch recurrence for transported pi_(S,Q):        not obtained;
legal C/D/E cycle contraction from pi:                  not obtained;
degree-fifteen moment closure from this norm alone:      not established. (8.1)
```

The missing statement is narrower than an arbitrary compatibility slogan:
one needs a stateful operator-valued recurrence on the full physical Gram
quotient whose transition transports all six role blocks through the
row/column-dependent canonical occurrence permutation and whose spectral
radius is strictly below the degree-fifteen normalization.  The duality
theorem proves the local physical bound.  The level-(B) parity calculation
proves that freezing the grouping is invalid, while (4.10) identifies the
minimal transported repair; neither fact supplies the required
multi-branch estimate.

Status: completed exact norm theorem, physical contraction proof,
sixteen-mask and XOR tests, a level-(B) fixed-grouping realignment
counterexample, and the exact transported physical quotient repair; no
unrestricted multiple-mixing conclusion is claimed.
