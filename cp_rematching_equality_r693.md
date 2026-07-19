# R-693: positive rematching equality, hard face cancellation, and the soft frontier

## 0. Verdict

Fix `r>=5`, put `O=[r] times {0,1}`, and retain the literal arbitrary
signed, pairwise-separated row quantifier

```text
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

This branch does **not** prove that twofold mixing implies mixing of all
finite orders.  It closes two finite candidates and identifies two earlier
missing implications which prevent the proposed proof from being complete.

There are four exact conclusions.

1. Positivity at one depth is not an incompatibility.  On ten fair signs,
   Haar measure on the even-parity subgroup is a positive proper-product
   joining in every perfect-matching grouping.  Its pair-parity coefficient
   is one simultaneously for the edge-disjoint `r=5` matchings `P,Q` of
   R-664, and the two all-two coordinates distinguish all ten occurrences.
   Thus a one-level finite CP exclusion is false.

2. A persistent hard pair line and a common two-axis face square force, for
   every remote role, the residual Walsh character indexed by

   ```text
   b_j=a_0 tensor a_j+a_j tensor a_0                 (j!=0) (0.2)
   ```

   to be almost surely constant under the one-role square marginal.  If
   that marginal is faithful on these residual characters—for example, if
   it has full support—then `b_j=0`, whence `a_j=a_0`; global injectivity is
   impossible.  Without this residual-faithfulness hypothesis, the last
   implication is false: subgroup-supported laws can have nonzero
   deterministic Walsh characters.  The cancellation statement and its
   faithful corollary hold for every `r>=3`; they are not the reason the
   surrounding history proof starts at `r=5`.

3. The particular scaled-polar tensor in R-664 is not one simultaneous
   physical cochannel.  Let `f={0,2}` and let `U_P,U_Q` be the crossed polar
   partial isometries.  R-664 scales

   ```text
   K=(3125/tau_x)^2 (U_P tensor U_Q)                   (0.3)
   ```

   to give normalized response one in the `f` cut.  Every perfect matching
   containing `f` has an edge inside `{4,5,6,7,8}`.  On every such edge,
   an exact rational inverse-square-root enclosure gives, for each of
   `U_P,U_Q`, realigned operator norm greater than

   ```text
   367/100-1/4000 = 14679/4000 >1467/400.              (0.4)
   ```

   The exact bound `tau_x<5867<6000` then gives

   ```text
   ||K||_(that two-axis cut)
      >(3125/6000)^2 (1467/400)^2 >1.                 (0.5)
   ```

   Hence no division, positivity, or provenance question is needed to
   reject (0.3): it already violates a necessary cochannel contraction.

4. These facts do not close the **soft aggregate**.  A bad row is not shown
   to select a fixed `P->Q->P` cycle with value one at all depths.  Even if
   a crossed normalized aggregate equals one, that value is not an equality
   in the one-cut contraction bound: the crossed functional has norm
   `(tau_x/3125)^2>1`, and (0.3) attains value one with strict norm below
   one in its chosen cut.  Positivity plus all simultaneous cuts might still
   rule out every such soft tensor, but no theorem or licensed finite LP
   proves this.  In particular, no multiplicative-domain line may be
   inferred from the number one alone.

The first missing analytic assertion is therefore not a completed
equality-case calculation.  It is a uniform strict bound for the crossed
aggregate over the intersection of the positive Markov cone, all physical
cut-contraction balls, the simultaneous face identities, and the injective
slice—or a proof that equality exposes a hard phase line together with a
proof that the residual deterministic-character kernel is trivial.  The
first missing dynamical assertion is earlier still: the original signed
bad row must be shown to produce one persistent finite rematching response
to which that finite theorem applies.

---

## 1. Exact `r=5` data

Identify `O` with `{0,...,9}` and use

```text
P={{0,1},{2,3},{4,5},{6,7},{8,9}},
Q={{1,2},{3,4},{5,6},{7,8},{9,0}}.                   (1.1)
```

Label the displayed edges in order.  The two-coordinate occurrence
addresses are

```text
(0,4),(0,0),(1,0),(1,1),(2,1),
(2,2),(3,2),(3,3),(4,3),(4,4).                       (1.2)
```

They are pairwise distinct.  Thus `P,Q` are edge-disjoint and the common
edge state is already empty after two coordinates, exactly as in R-664.

### 1.1 The smallest positive one-level completion

Let `(Z_x)_(x in O)` be uniform on

```text
E={z in {+-1}^O: product_x z_x=1}.                   (1.3)
```

For any perfect matching `M` of `O`, regard the five pairs
`(Z_x,Z_y)`, `{x,y} in M`, as the five joining roles.  Omitting one role
leaves eight signs.  Every assignment of those signs has exactly two
extensions in `E`, so every proper role marginal is the product of the
corresponding uniform two-sign role laws (four laws in the displayed
maximal proper marginal).  If

```text
q_e=Z_x Z_y,                 e={x,y},                 (1.4)
```

then

```text
product_(e in M)q_e=1.                                (1.5)
```

Orient any edge as target.  The conditional-expectation cochannel is
positive and unital and satisfies

```text
C_M q_(e_0)=tensor_(e in M\{e_0})q_e,                (1.6)
```

with coefficient one.  Equations (1.5)--(1.6) hold for both `P` and `Q`
under the same probability law.  This is the sharp answer to the literal
one-depth CP question: compatibility exists.

This object is not yet the requested hierarchy.  It does not supply a
common next-depth law in which all row and column face copies of (1.6)
coexist, nor does it supply one automorphism and one marked separated row.
Those omissions are essential, not presentational.

### 1.2 What finite data positivity actually needs

A matrix on the pair Hilbert subspace is not, by itself, a finite positive
cochannel datum.  Positivity is order-unit positivity on the complete
finite probability algebra.  A legitimate finite LP must specify

```text
the atoms and their marginal weights;
the cell and pair functions on those atoms;
all role-block marginal maps;
all face embeddings and their overlaps;
the full Markov kernel (not only its centered compression).             (1.7)
```

Different choices in (1.7) have the same Hilbert compression and different
positive completions.  Consequently there is no canonical rational LP in
the entries of the R-664 tensor alone.  The exact computations below test
necessary simultaneous contraction conditions, which every choice in
(1.7) must satisfy.

---

## 2. Equality in the aligned nuclear bound

For one matching, R-502 writes the exceptional mask as a matrix `M_H` and
uses

```text
|Tr(K^*M_H)| <= ||M_H||_1,             ||K||<=1.     (2.1)
```

Let

```text
M_H=U|M_H|                                               (2.2)
```

be its polar decomposition and put `S=(ker M_H)^perp`.  Equality in (2.1)
holds if and only if, after one common scalar phase is removed,

```text
K|S=U|S.                                               (2.3)
```

Indeed equality in trace duality says that every singular direction with
positive singular value saturates the contraction.  Conversely (2.3)
gives equality term by term in a singular-value decomposition.

For the R-502 mask, the antisymmetric orientation subspace is the kernel.
The support `S` is the `m=binom(r,2)` dimensional block-symmetric space.
Thus aligned equality is not merely one large scalar sum: it makes an
`m`-dimensional subspace isometric.

If `K` is a compression of a Markov conditional expectation, norm equality
for a bounded `f in S` has the literal meaning

```text
f(X_0)=(Kf)(X_1,...,X_(r-1))              a.s.       (2.4)
```

Hence the algebra generated by norm-preserved bounded vectors lies in the
multiplicative domain.  For unit phases this becomes a hard perfect-secret
relation.  What does **not** follow is that an arbitrary crossed aggregate
of numerical value one satisfies (2.1) with equality; Section 4 makes this
gap quantitative.

The mask formula itself remains strict below the registered physical
scope.  With the notation of R-502,

```text
r=3: A=8,   V=36,
     nu_3=(sqrt(136)+2sqrt(16))/27
         =(2sqrt(34)+8)/27 <1;

r=4: A=120, V=1728,
     nu_4=(sqrt(18096)+5sqrt(240))/256 <1.            (2.5)
```

These are finite mask facts.  They do not extend the complete physical
history proof to `r=3,4`.  At `r=3`, the R-499 all-two base is
`sqrt(90)/9>1`.  At `r=4`, the pair-shell orthogonality used in R-494 can
involve four cells, while lower-order product independence is available
only for proper role sets; the proof used `4<r`.  Thus (2.5) must not be
substituted for the missing lower-arity physical reductions.

---

## 3. The hard face-square cancellation theorem

The next statement is the exact equality theorem available from positivity.
It deliberately states the extra simultaneous-square hypothesis.

### Proposition 3.1 (hard line plus one common face square)

Let `r>=3`.  Suppose one positive proper-product Markov hierarchy contains
a unit pair phase in every role, with nonzero `F_2` address incidence
vectors

```text
a_i=e_(u_i)+e_(v_i),                    0<=i<r,       (3.1)
```

and suppose its cochannel has the norm-one relation

```text
chi_(a_0)(X_0)=product_(i=1)^(r-1)chi_(a_i)(X_i)
                                                        a.s. (3.2)
```

Assume also that one common next two-axis law contains all face copies of
(3.2) in both coordinate directions, with commuting literal face maps.
Let

```text
K={b: chi_b is almost surely constant under the one-role square marginal}
                                                               (3.3)
```

be its deterministic Walsh-character kernel.  Then, for every remote role,

```text
a_0 tensor a_i+a_i tensor a_0 belongs to K.             (3.4)
```

If `K` contains none of these residual characters except zero (in
particular, if the one-role square marginal has full support), then

```text
a_i=a_0                         for every i.          (3.5)
```

and consequently (3.2) cannot occur on the globally injective pair sector,
where the `r` address edges are pairwise disjoint.  Without the stated
residual-faithfulness condition, only (3.4) follows.

#### Proof

Positivity and norm one give (3.2) as an almost-sure relation, not merely a
coefficient.  Copy it into every face in the first new axis.  Multiply the
two copies whose face labels are the endpoints of `a_0`.  In incidence
notation the role-`i` phase now has address

```text
a_0 tensor a_i.                                      (3.6)
```

Do the same in the second new axis.  Commuting face restrictions put this
relation in the same probability law, with role-`i` address

```text
a_i tensor a_0.                                      (3.7)
```

Multiply the relations (3.6) and (3.7).  The target phase cancels.  What
remains is an almost-sure unit-phase relation among the `r-1` remote roles,
whose joint law is product.  Therefore every one-role character in that
product is constant.  This proves

```text
a_0 tensor a_i+a_i tensor a_0 belongs to K,           (3.8)
```

which is the unconditional conclusion (3.4).  If the residual character
is faithful modulo constants, (3.8) implies
`a_0 tensor a_i=a_i tensor a_0`.  For nonzero vectors over a field,
`a tensor b=b tensor a` implies that `a,b` span the same line.  Over `F_2`
the only nonzero scalar is one, so `a_i=a_0`.  This proves (3.5).
Pairwise-disjoint edges cannot all be the same edge.  QED.

The residual-faithfulness clause is essential.  A probability law supported
on a proper linear subgroup has nonzero characters in its annihilator, and
those characters are constant almost surely.  Proper-product independence
across the remote roles proves constancy of each residual character; it
does not prove that the corresponding incidence vector is zero.  Thus
full support, or an equivalent exclusion of the particular residual
annihilator, cannot be omitted.

The proof is insensitive to orientation, signs attached to the phases,
or negative marked times.  It uses only the product marginal obtained by
deleting the target and the fact that both face directions live in one
common square law.  The exact checker exhausts the final tensor-line
implication after the residual has been proved zero for pair incidence
vectors at `r=3,4,5`; the algebraic implication is valid for every `r>=3`.
It does not check or imply residual faithfulness of a probability law.

### 3.1 Why this is not yet an origin theorem

R-151 forward and adjoint identities propagate an old-face relation within
one ordered hierarchy.  They do not identify the two opposite ordered
two-axis limits.  In an actual finite graph row,

```text
T^(p_i(m)+p_j(l))x = T^(p_j(l)+p_i(m))x,             (3.9)
```

but after separate ordered limits one side retains a synchronized hidden
source and the Markov-kernel square uses independent resampling.  R-500
audits this exact distinction.  Invoking the faithful corollary of
Proposition 3.1 for a physical bad row therefore requires both a
same-square/cross-depth theorem which keeps the hard relation while passing
(3.9) to the limit and an origin-specific exclusion of its residual
deterministic-character kernel.  Face naturality alone supplies neither.

---

## 4. Exact rejection of the scaled-polar tensor

For a single `H_P` axis and target cut `f={0,2}`, let `M_(P,f)` have polar
partial isometry `U_P`; define `U_Q` analogously.  R-664's two-axis tensor
is (0.3), where `tau_x=||M_(P,f)||_1=||M_(Q,f)||_1` and

```text
3125^(-2)<K,M_(P,f) tensor M_(Q,f)>=1.               (4.1)
```

The checker regenerates the `25 by 25` integer Gram matrix, constructs a
degree-six rational polynomial `B_0(G)` for `G^(-1/2)`, and verifies

```text
B_0>0,
||I-B_0 G B_0||_op
 <=||I-B_0 G B_0||_(infinity)<10^(-70).              (4.2)
```

Because `B_0` is a polynomial in `G`, it commutes with `G`.  Since the
least eigenvalue is greater than `91^2`, (4.2) bounds its operator distance
from the positive inverse square root by the residual divided by `91`.
Rounding entries to denominator `10^8`, exact integer enumeration of the
ten-label mask, and `||M||_F<1771` give total realignment error below
`1/4000`.

Test each two-leg realignment on the normalized constant row vector.  For
every edge inside

```text
S={4,5,6,7,8},                                       (4.3)
```

the exact rational squared Rayleigh quotient is greater than
`(367/100)^2` for both `U_P` and `U_Q`.  This proves (0.4).  The elementary
radical bounds

```text
sqrt(8384)<92,       sqrt(12176)<111,
sqrt(125504)<355,
sqrt(1396716544)<37400,
sqrt(135664+2*37400)<459,
sqrt(19915450624)<141200,
sqrt(1978864+2*141200)<1504                          (4.4)
```

give `tau_x<5867`.  A perfect matching containing `f` must match the five
vertices of `S` to only three available vertices outside `S`; hence it has
an `S`--`S` edge.  Operator norm is multiplicative for the two-axis
Kronecker tensor, and (0.5) follows.

This is stronger than saying that the polar tensor has not been proved
positive.  It proves that the exact R-664 tensor cannot be the simultaneous
pair compression of any one Markov joining, positive or otherwise.

It is only a stress.  It does not prove the corresponding universal
optimization over all tensors.

---

## 5. Hard and soft static endpoints

### 5.1 R-394

In the hard coordinate of R-394,

```text
V_d=W_r^(tensor d),
C_d chi_A=tensor_(j=1)^(r-1)chi_A.                   (5.1)
```

For `r=5`, two distinct pair characters cannot alias on `V_d`: their
incidence difference has weight at most four, whereas the dual tensor code
has minimum distance five.  Thus a norm-one pair coefficient from (5.1)
uses the same suffix edge in every role and is removed by global
injectivity.  The R-394 hard all-depth table therefore does not itself
realize the P/Q injective cycle.

R-394 remains a mandatory parity stress for any broader argument.  It is a
positive rational all-depth table with every static forward/adjoint face
identity and a hard factor.  It shows that static positivity and face
projectivity cannot be used to infer strict softness, residual Walsh
faithfulness, or one-`T` origin.

### 5.2 R-500 and typed endpoints

R-500's coordinatewise finite quasigroup hierarchy is positive, hard,
full Latin, and satisfies all forward and adjoint face identities, while
remaining nonmedial.  Its hard wiring is coordinate-aligned, so it does not
supply the injective rematching coefficient above.  It independently shows
why face identities cannot manufacture iid interchange.

If a fixed hard phase or a nontrivial residual deterministic character were
obtained with its actual separated off-diagonal provenance, R-105 is a
possible terminal input: relative Pinsker mixing makes the licensed unit
phase Pinsker-measurable, and the typed Haar marginal theorem excludes the
corresponding nontrivial compact phase in a mixing zero-entropy factor.  If
the hard output is a finite typed Latin relation rather than an abelian
phase, R-294 gives the corresponding typed endpoint exclusion.

Those theorems are terminal.  They require fixed role observables along the
actual pairwise-separated row.  They cannot be used to turn a soft crossed
aggregate into a phase, to align role codings, to create divisions, or to
identify the two ordered face squares.  Doing so would be circular.

---

## 6. The two missing implications

### 6.1 Missing implication I: bad row to persistent finite response

The proved history ledger is

```text
R-499: histories with too few exceptional letters decay;
R-494: an exposed HA survivor is transverse to its current matching;
R-502: one fixed aligned transverse aggregate loses nu_r<1;
R-664: after two edge-disjoint all-two letters every rematching is licensed.
                                                               (6.1)
```

It does not follow from (6.1) that one fixed pair `P,Q`, one fixed physical
cut, and one fixed finite coefficient tensor have normalized response one
at arbitrarily many depths.  A nonzero signed aggregate can be distributed
over exponentially many changing matching histories while every fixed
history tends to zero.  The matching state is finite, but the coefficient
space and the injective Schur selector grow with depth, so ordinary
finite-state cycle extraction does not apply.

The missing assertion would have to retain all of the following at once:

```text
one subsequence of the original signed row;
one fixed family of payload observables;
one physical target/remote role matching;
one P->Q->P rematching word;
the complete injective selector;
a normalized response which is exactly one, or tends to one strongly
enough to pass an equality theorem.                                  (6.2)
```

No registered result proves (6.2).

### 6.2 Missing implication II: soft value one to a hard line

For the crossed two-axis functional `L`,

```text
||L||_(one f-cut contraction ball)=(tau_x/3125)^2>1. (6.3)
```

Therefore `L(K)=1` is not an extremal equality in that ball.  The scaled
polar tensor has `||K||<1` in the `f` cut and still has `L(K)=1`.  Section 4
shows that this particular tensor fails other cuts, but it does not change
the logical point: Cauchy--Schwarz, Kadison, and conditional-expectation
equality cannot be invoked from `L(K)=1`.

The exact remaining finite theorem is one of the following alternatives:

```text
sup L(K)<1 over all positive/unital Markov cochannels satisfying
  every simultaneous physical cut contraction, every forward/adjoint
  face identity, and the injective slice;                            (6.4)

or

L(K)=1 in that intersection forces a nonzero bounded f with ||Kf||=||f||,
  the resulting multiplicative-domain factor satisfies the common
  face-square hypothesis of Proposition 3.1, and its residual
  deterministic-character kernel is trivial or physically excluded.  (6.5)
```

No exact positive soft completion with `L(K)=1` is constructed here, and
no proof of (6.4) or (6.5) is available.  This is the first finite
assertion still missing after rejection of the R-664 polar candidate.

---

## 7. Quantifier and status audit

The distinctions are now exact.

```text
(a) one-level finite cochannel incompatibility:
    false, by the even-parity completion (1.3);

(b) cross-depth hard pair line under one common simultaneous face square:
    its residual characters are deterministic; incompatibility with
    global injectivity follows only under residual Walsh faithfulness;

(c) soft normalized aggregate incompatibility:
    unresolved after the exact scaled-polar rejection (0.5);

(d) one-T off-diagonal provenance:
    unresolved before (b), at the same-sequence extraction and ordered
    face-square/independent-resampling boundary.                         (7.1)
```

All finite calculations use `r=5` only as a lemma.  Proposition 3.1's
cancellation and its explicitly conditional faithful corollary are
all-`r>=3`, while the physical R-494/R-499 history package still requires
its stated `r>=5` hypotheses.  No positive-time chamber is used.  Negative
times and normalization of one time to zero are harmless under (0.1).
Nothing is replaced by Cesaro convergence, density-one convergence, or a
different row at successive depths.

The exact checker is

```text
verify_r693_cp_rematching.py.                          (7.2)
```

It verifies the one-level positive completion, injective P/Q addresses,
the tensor-line implication *after* a residual has been proved zero at
`r=3,4,5`, the exact rational inverse-square-root residual, all forced
realignment Rayleigh bounds, the perfect-matching pigeonhole, and the
radical upper bound in (0.5).  It does not certify residual faithfulness.

**R-693 status.**  Repaired after hostile rejection.  The one-level CP
implication is false; a common face square makes every hard-line residual
character deterministic but does not make its Walsh index zero without a
new residual-faithfulness theorem; and the proposed scaled-polar soft tensor
fails a simultaneous cut before positivity.  The deterministic-character
kernel, universal soft positive optimization (6.4)--(6.5), and bad-row
extraction (6.2) remain unproved.  Consequently this branch supplies no
complete affirmative proof of the universal multiple-mixing implication.
