# R-326 — Countable typed horn closure and an all-depth linear stress

## 0. Scope and verdict

This note continues R-321 from finite typed parastrophic closure to the
countable ordered Hamming inverse limit.  It also tests the additional
information supplied by one fixed invertible transformation.

The first conclusion is a literal countable-closure theorem.  A finitary
line/internal-division derivation never acquires a component which was
absent from the closure in R-321.  This remains true after adjoining
countably many axes, because every derivation has finite support.  This
observation alone does not exclude acquisition by a martingale limit.

The second conclusion is a new, projectively consistent all-depth stress
which excludes precisely that martingale promotion.  It is enough to work
at the first nontrivial arity `r=3`.  On the two-bit cell alphabet put

```text
pi_0(a,b)=a,       pi_1(a,b)=b,       pi_2(a,b)=a+b       in F_2.       (0.1)
```

For every depth `d`, a linear code `C_d` on the ternary Hamming cube is
defined by imposing the typed XOR relation on every axis line.  Haar
measure on `C_d` has all of the following properties simultaneously.

1. Every internal cell circuit and every external line parastrophe holds
   pointwise.
2. Every proper family of complete slabs is a product family of copies of
   the preceding-depth law.  Hence the full binary open core consists of
   `2^d` iid complete two-bit cell states.
3. The zero-face projections are surjective homomorphisms and push Haar
   measure to Haar measure.  Thus the laws form one projective system at
   every finite depth.
4. At every depth `d>=2`, the type-`2` value at the far corner is a fair bit
   conditional on the whole binary open core.
5. In the countable inverse limit, the type-`2` value at the fixed old
   corner `(2,2,0,0,...)` remains fair conditional on the **entire**
   countable open-core algebra.  A single code translation fixes every
   open-core cell and flips that value.  Reverse or forward martingale
   convergence therefore does not repair the finite closure.

The construction has an exact one-`Z` invariant lift.  Take the Bernoulli
shift on two-bit symbols, and impose the code independently at every time.
Every `C_d` law becomes an invariant self-joining of copies of this one
mixing automorphism; all face maps commute with the diagonal action and all
time returns are exact.  The lift nevertheless fails the genuinely
off-diagonal datum: since every level is itself Bernoulli, its separated
graph cluster is the product of three level laws, not the next code law.

Consequently, unbounded grids, countable martingale tails, exact
parastrophes, all proper slabs, diagonal invariance under one mixing
automorphism, and all fixed time returns do **not** force the missing typed
corner into the open core.  The extra identity genuinely forced by the
R-109 construction is the same-marked-row graph-cluster equation at every
depth.  In the hard sign sector it becomes the explicit norm-one limit
(9.5) below.  The present stress violates that equation maximally.  Thus
the remaining possible theorem is origin-sensitive: it must use the
changing graph embeddings themselves, not only their invariant limiting
self-joinings.

This is alternative (B) in the assigned audit.  It is a probability stress,
not an off-diagonal counterexample.

---

## 1. Countable finitary closure

Fix `r=s+1>=3`.  Let

```text
V_infinity={u=(u_1,u_2,...): u_a in {0,...,s},
             u_a=0 for all but finitely many a}.                    (1.1)
```

At every cell `u` retain formal typed symbols `(u,k)`, `0<=k<=s`.  Let
`O` be the full open-core set

```text
O={(u,k): u_a<s for every a, 0<=k<=s}.                (1.2)
```

Close `O` under the two rules of R-321.

* On an axis line, if all but one of the designated typed line symbols are
  known, infer the last one by the corresponding external parastrophe.
* At one cell, if all but one of its typed components are known, infer the
  last one by the internal circuit.

Write `q(u)=|{a:u_a=s}|`.

### Proposition 1.1 (countable typed closure)

The least finitary closure is

```text
Cl_infinity
 =O union {(u,s):q(u)=1}.                              (1.3)
```

In particular, no component at a cell with at least two `s` coordinates
is obtained.

#### Proof

Every formal derivation is a finite rooted proof tree.  Only finitely many
axis addresses and finitely many cells occur in it.  Embed those addresses
in `[r]^d` for one finite `d`.  The derivation is then a derivation in the
finite closure system of R-321, Theorem 4.1.  That theorem permits exactly
the symbols in the right side of (1.3).  Conversely, if `q(u)=1`, the
type-`s` symbol follows from the line through `u` in its unique output
coordinate, all of whose other cells are open.  Hence every symbol in the
right side belongs to the closure.  QED.

Proposition 1.1 is deliberately only a statement about finite proofs.
Sigma-algebras may acquire new variables under a countable join or
intersection even when no finite algebraic derivation supplies them.  The
rest of the note constructs a model in which that acquisition still does
not occur.

---

## 2. The finite linear horn codes

From now on take `r=3`, write the labels as `{0,1,2}`, and let

```text
E=F_2^2.                                                (2.1)
```

For `x=(a,b) in E`, define the three typed values by (0.1).  Thus

```text
pi_0(x)+pi_1(x)+pi_2(x)=0.                             (2.2)
```

Any two typed values determine the third and also determine `x`.  This is
the internal full-division circuit.

Let `V_d={0,1,2}^d`, with `V_0` a singleton.  For an array
`x=(x_u)_(u in V_d) in E^V_d`, an axis `a`, and a choice `w` of all
coordinates except `a`, write `w[a<-i]` for the cell obtained by inserting
label `i` in coordinate `a`.  Define

```text
C_d={x in E^V_d:
       pi_0(x_(w[a<-0]))+pi_1(x_(w[a<-1]))
       +pi_2(x_(w[a<-2]))=0
       for every a and w}.                             (2.3)
```

This is a finite-dimensional vector space over `F_2`.  Put `nu_d` equal to
its uniform, equivalently Haar, probability measure.  Notice that
`C_0=E` and `nu_0` is uniform on the four cell states.

Every equation in (2.3) is the external typed relation

```text
pi_2(x_2)=pi_0(x_0)+pi_1(x_1).                        (2.4)
```

It has all three parastrophes.  Thus all internal and external divisions
already hold pointwise on `C_d`; no almost-everywhere selection issue is
present.

---

## 3. The scalar hexagon code

The slab-extension theorem rests on an exact computation of the image of
each typed component.

For a scalar field `f:V_d->F_2`, two distinct axes `a,b`, and fixed values
of the remaining coordinates, take the corresponding `3 by 3` face.  Its
off-diagonal hexagon sum is

```text
Hex_(a,b) f
 =sum_(i,j in {0,1,2}, i!=j) f(w[a<-i,b<-j]).          (3.1)
```

Let

```text
H_d={f in F_2^V_d: Hex_(a,b)f=0
                     on every coordinate 3 by 3 face}. (3.2)
```

For `d=0,1`, there are no two-axis conditions and `H_d` is the full scalar
space.

### Theorem 3.1 (common typed projection image)

For every `d>=0` and every `k in {0,1,2}`,

```text
pi_k(C_d)=H_d.                                         (3.3)
```

Here `pi_k` is applied cellwise.

#### Proof for `pi_0`

Write a codeword as `x_u=(a_u,b_u)`.  Equation (2.3) is equivalent to

```text
b_(w[a<-2])
 =b_(w[a<-1])+a_(w[a<-0])+a_(w[a<-2]).                (3.4)
```

Apply (3.4) twice to compute `b` at a cell whose `a`th and `b`th labels are
both `2`.  Replacing the first `2` and then the second gives the same answer
as replacing them in the opposite order.  After cancelling the common
terms, the equality is exactly

```text
sum_(i!=j) a_(w[a<-i,b<-j])=0.                        (3.5)
```

Thus `a in H_d` for every codeword.

Conversely, fix `f in H_d`.  Assign arbitrary values to `b` on the binary
subcube `{0,1}^d`.  At a point containing one or more labels `2`, use
(3.4), with `a=f`, to replace a selected `2` by `1`.  This recursively
defines `b`.  Any two replacement orders differ by adjacent transpositions.
The discrepancy for interchanging two adjacent replacements is precisely
the hexagon sum (3.1), and is zero.  The definition is therefore
path-independent.  Formula (3.4) then holds on every axis line by
construction, so `(f,b) in C_d`.  Hence `pi_0(C_d)=H_d`.

#### Proof for `pi_1`

Now prescribe `b=f`.  Rearrange (2.3) as

```text
a_(w[a<-2])
 =a_(w[a<-0])+f_(w[a<-1])+f_(w[a<-2]).                (3.6)
```

Start with arbitrary `a` on `{0,1}^d` and replace every `2` by `0` using
(3.6).  Interchanging two replacements again produces the six
off-diagonal terms (3.1).  The same path-independence argument gives a
codeword with `pi_1=f`.  Necessity follows by reversing the calculation.

#### Proof for `pi_2`

Put `c=a+b` and prescribe `c=f`.  Equation (2.3) becomes

```text
a_(w[a<-1])
 =a_(w[a<-0])+f_(w[a<-1])+f_(w[a<-2]).                (3.7)
```

Assign `a` arbitrarily on `{0,2}^d` and replace every label `1` by `0` via
(3.7).  The two-order discrepancy is again (3.1).  This constructs
`a`, then `b=f+a`, and proves sufficiency.  Necessity is the same
commuting-replacement calculation.  This proves (3.3).  QED.

The point of Theorem 3.1 is not a dimension count.  It identifies the
three typed projection ranges as the **same literal subspace on the same
indexed cube**.  This is exactly what is needed to fill a missing typed
slab.

---

## 4. Exact horn filling and product slabs

Fix an axis, say the last one, and write a depth-`d` array as three slabs

```text
(z_0,z_1,z_2),          z_i in E^V_(d-1).             (4.1)
```

The inner-axis equations say `z_i in C_(d-1)`.  The remaining outer-axis
equations say, pointwise on `V_(d-1)`,

```text
pi_0(z_0)+pi_1(z_1)+pi_2(z_2)=0.                     (4.2)
```

### Theorem 4.1 (linear horn filling)

For every `d>=1`, the restriction of `C_d` to any proper family of its
three slabs is onto the corresponding product of copies of `C_(d-1)`.
In particular, for distinct `i,j`,

```text
C_d -> C_(d-1) times C_(d-1),
x |-> (z_i,z_j)                                      (4.3)
```

is a surjective linear map.

#### Proof

Prescribe any two slabs `z_i,z_j in C_(d-1)` and let `k` be the missing
label.  By Theorem 3.1,

```text
pi_i(z_i)+pi_j(z_j) in H_(d-1)=pi_k(C_(d-1)).         (4.4)
```

Choose `z_k in C_(d-1)` whose type-`k` projection equals the left side of
(4.4).  Then (4.2) holds, so the three slabs form an element of `C_d`.
A one-slab horn is extended by first choosing an arbitrary second slab and
then applying the two-slab result.  QED.

### Corollary 4.2 (proper complete slabs are product)

Under `nu_d`, every one or two complete slabs in every coordinate direction
have law respectively

```text
nu_(d-1),                 nu_(d-1) tensor nu_(d-1).   (4.5)
```

#### Proof

The pushforward of Haar probability under a surjective homomorphism of
finite groups is Haar probability on the target.  Apply Theorem 4.1.  The
definition (2.3) is symmetric in the Hamming axes, so the conclusion holds
in every direction.  QED.

### Corollary 4.3 (iid open core)

The restriction of `nu_d` to the binary open core `{0,1}^d` is

```text
nu_0^(tensor 2^d).                                   (4.6)
```

Thus all `2^d` complete two-bit states in the open core are iid uniform.

#### Proof

Retain the two slabs labelled `0,1` in one coordinate and use (4.5).
Repeat in each remaining coordinate.  QED.

Corollary 4.2 is the full proper-slab axiom, not merely pairwise
independence of individual cells.

---

## 5. Projectivity at every depth

Let

```text
q_(d+1,d):C_(d+1)->C_d                               (5.1)
```

be restriction to the last-coordinate zero face.  Theorem 4.1 makes this
map surjective, and Corollary 4.2 gives

```text
(q_(d+1,d))_*nu_(d+1)=nu_d.                          (5.2)
```

Therefore `(C_d,nu_d,q_(d+1,d))` is a projective system of finite
probability groups.  It has one compact inverse-limit group `C_infinity`
with Haar probability `nu_infinity`.  Its coordinates are naturally
indexed by the countable set `V_infinity` in (1.1), and every finite axis
line satisfies (2.3).

This construction differs from the depth-by-depth finite stresses of
R-255: no parameter is sent to zero with the depth, and no positivity
radius deteriorates.  All identities hold for one fixed hard law through
every finite depth and in the countable inverse limit.

---

## 6. A surviving far-corner bit

Define a codeword `h^(2) in C_2` by setting all four binary-core states to
zero and

```text
h^(2)_(0,2)=(1,1),       h^(2)_(2,0)=(1,1),
h^(2)_(1,2)=h^(2)_(2,1)=(0,0),
h^(2)_(2,2)=(1,0).                                    (6.1)
```

Every omitted cell in (6.1) is zero.  The two nonzero edge states have
type-`2` value zero, while the far state has type-`2` value one.  The first
two rows and columns therefore satisfy (2.4) trivially.  In the last row
and last column, the right side and left side of (2.4) are both one.
Hence `h^(2) in C_2`.

For `d>=2`, extend it by

```text
h^(d)_(u_1,...,u_d)=h^(2)_(u_1,u_2).                 (6.2)
```

Lines in the first two axes satisfy (2.3) by the preceding check.  On any
later-axis line all three complete cell states are equal to some `y in E`,
and its line sum is

```text
pi_0(y)+pi_1(y)+pi_2(y)=0.                           (6.3)
```

Thus `h^(d) in C_d`, and the family is projectively compatible.

### Theorem 6.1 (finite-depth conditional entropy)

Let `X` have law `nu_d`, `d>=2`, and put

```text
Y_d=pi_2(X_(2,2,0,...,0)).                           (6.4)
```

Then

```text
Law(Y_d | sigma(X_u:u in {0,1}^d))=uniform(F_2),
H(Y_d | sigma(X_u:u in {0,1}^d))=log 2.              (6.5)
```

#### Proof

Translation `X |-> X+h^(d)` preserves Haar probability on `C_d`, fixes
every complete binary-core cell, and flips `Y_d`.  It pairs the two values
of `Y_d` inside every fiber of the open-core projection.  QED.

This is stronger than formal nonderivability: the far response is not even
measurable modulo null sets from the complete finite open core.

---

## 7. The countable open core and martingale audit

Inside `V_infinity`, let

```text
U={u in V_infinity:u_a in {0,1} for every a},
G_U=sigma(X_u:u in U).                                (7.1)
```

Let `v=(2,2,0,0,...)` and `Y=pi_2(X_v)`.  The compatible family (6.2)
defines `h in C_infinity`.  It vanishes at every cell in `U` and flips
`Y`.

### Theorem 7.1 (all-depth horn secret)

Under `nu_infinity`,

```text
E((-1)^Y | G_U)=0,
Law(Y|G_U)=uniform(F_2),
H(Y|G_U)=log 2.                                      (7.2)
```

#### Proof

Haar translation by `h` fixes `G_U` pointwise and multiplies `(-1)^Y` by
`-1`.  If `A in G_U`, invariance gives

```text
int_A (-1)^Y dnu_infinity
 =-int_A (-1)^Y dnu_infinity=0.                      (7.3)
```

This proves the conditional-expectation identity, hence the remaining
claims.  QED.

Let `G_D` be generated by the binary core in the first `D` axes, embedded
with zero tail.  Then `G_D` increases to `G_U`.  Theorem 7.1 says

```text
E((-1)^Y|G_D)=0  for every D>=2,
E((-1)^Y|G_D)->E((-1)^Y|G_U)=0                       (7.4)
```

strongly and almost surely.  Thus ordinary martingale convergence carries
the obstruction to the limit; it does not remove it.

The translation `h` also fixes every type-`2` symbol at a cell with exactly
one output label: those values are line functions of the binary core.
Consequently conditioning on the full countable finitary closure (1.3),
rather than merely the raw open cells, gives the same conclusion (7.2).

---

## 8. A lift to invariant self-joinings of one mixing `Z`-system

The preceding construction is static, but it can be placed inside one
fixed mixing automorphism without losing any of its identities.

Let

```text
X=E^Z,       mu=(uniform E)^Z,
(Tx)(n)=x(n+1).                                       (8.1)
```

This is the two-bit Bernoulli shift.  For every `d`, put

```text
widehat C_d=C_d^Z,
widehat nu_d=nu_d^Z.                                  (8.2)
```

Identify `widehat C_d` with a measure on `X^V_d` by reading, at each time
`n`, one codeword of `C_d`.  The diagonal action

```text
S_d=T^(times V_d)                                    (8.3)
```

is the Bernoulli shift on the finite alphabet `C_d`.  In particular it is
mixing of all orders.  Each individual cell marginal is `(X,mu,T)`, the
face restrictions commute with `S_d`, and (5.2) holds equivariantly.
All internal and external divisions hold at every time.  Every proper
family of complete slab **processes** has product law, by Corollary 4.2 at
each independent time.

The countable process lift has an even stronger form of (7.2).  The far
response process

```text
(Y(n))_(n in Z)
 =(pi_2(X_v(n)))_(n in Z)                             (8.4)
```

is an iid fair process conditional on all complete open-core processes.
Indeed, for any finite set of times, translate by `h` at an arbitrary
chosen subset of those time slices and by zero elsewhere.  These
translations fix all open processes and flip exactly the chosen response
bits.

Thus diagonal invariance under one fixed mixing automorphism, exact
equivariance of every face, and access to all positive and negative time
shifts do not force the far response into the open algebra.  What this lift
does not possess is the moving graph origin of an off-diagonal cluster.

---

## 9. The exact dynamic identity which the stress lacks

Normalize a candidate bad row at order three as

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                  (9.1)
```

For a genuine R-109 hierarchy built from one fixed transformation and this
same marked row, one has, at every depth,

```text
eta_(d+1)
 =lim_m (Gamma_m^(d))_*eta_d,
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i=0)^2,                (9.2)
```

in the weak topology on probability measures.  Equivalently, for all
fixed bounded `F_0,F_1,F_2` on the depth-`d` state space,

```text
lim_m int product_(i=0)^2 F_i(S_d^(p_i(m))z)deta_d(z)
 =int product_(i=0)^2 F_i(z_i)deta_(d+1).             (9.3)
```

This is not a generic consistency property of invariant self-joinings.  It
remembers that the next axis was made by graph embeddings of the same
automorphism along the same tuple.

In the hard typed sign sector, fix an old cell `u` and put

```text
F_i(z)=(-1)^(pi_i(z_u)).                              (9.4)
```

The outer-axis line relation in `eta_(d+1)` makes the right side of (9.3)
equal to one.  Since the integrand is a sign, (9.3) is equivalently the
strong relation

```text
|| product_(i=0)^2 F_i o S_d^(p_i(m)) -1 ||_(L2(eta_d))
 ->0.                                                 (9.5)
```

Equation (9.5), at every depth and for the same marked row, is an explicit
additional identity forced by the off-diagonal origin.

For the Bernoulli lift in Section 8, `S_d` is mixing of all orders.  Hence
for every tuple satisfying (9.1),

```text
(Gamma_m^(d))_*widehat nu_d
 ->widehat nu_d^(tensor 3),                           (9.6)
```

and the left side of (9.3) with (9.4) tends to zero.  On the other hand,
the corresponding outer line character is identically one under
`widehat nu_(d+1)`.  Thus

```text
widehat nu_d^(tensor 3) != widehat nu_(d+1),          (9.7)
```

with the single character (9.4) giving a maximum-size witness.  The stress
fails (9.2), not any slab, parastrophe, projective, martingale, or invariant
joining identity.

The distinction remains valid for negative or interlaced times, since
(9.6) uses only pairwise separation.  No arithmetic-progression assumption
has entered.

---

## 10. Tail homology and the remaining origin-sensitive target

The kernel of the countable open restriction is the compact subgroup

```text
K_horn={h in C_infinity:h_u=0 for every u in U}.      (10.1)
```

The codeword in Section 6 proves that the far response character is
nontrivial on `K_horn`.  Therefore the quotient by the open algebra retains
a genuine one-bit horn class.  Proposition 1.1 is the formal shadow of the
same class; Theorem 7.1 proves that it survives measure-theoretically.

The first new lemma capable of reviving the typed rectangle route must use
(9.2) or (9.5) to kill this class.  A fully quantified hard-endpoint version
would be the following.

> **Origin-sensitive horn-killing statement.**  Let a countable ordered
> Hamming hierarchy be obtained from one mixing `Z`-automorphism by (9.2)
> along one pairwise-separated marked row.  Suppose its typed response
> factors have pointwise internal divisions and its compressed external
> line has pointwise full divisions.  Then the response at every cell with
> at least two output coordinates is measurable from the complete open-core
> algebra.

This statement is false if (9.2) is removed, by Theorem 7.1.  It is also
not a generic theorem about a family of invariant self-joinings of one
mixing automorphism, by Section 8.  It is narrower than the full multiple
mixing conjecture because it assumes the external hard endpoint.  If
proved, it would supply the typed shared rectangle missing in R-321; the
R-306 parastrophe theorem would then force medial compact-abelian
rectification, which is incompatible with a nontrivial mixing factor.
The separate soft-to-hard passage would still have to be justified.

At the operator level, the desired new information cannot be merely
strong convergence of conditional expectations onto growing open cores:
those projections annihilate the far character in (7.4).  It must compare
the graph-cluster maps at different depths before taking their weak limits,
or provide a uniform estimate for the moving products in (9.5).  This is
the exact point at which the fixed generator can add information absent
from the all-depth code.

---

## 11. Relation to adjacent-face tails

R-312 showed that an outside Hamming tail may be maximal and that generic
pairwise commuting conditional expectations do not yield a cubic coupling.
The present code gives a complementary phenomenon.

* The obstruction is not hidden only in a cofinite outside tail: one fixed
  old corner is independent of the entire countable binary open core.
* The obstruction is stable under all finite and countable open-core
  martingales.
* It is represented by a literal compact-group translation, so no null-set
  or completion ambiguity is involved.
* All finite typed line and cell divisions hold exactly, rather than only
  through a soft posterior channel.

Thus an adjacent-face conditional-independence theorem cannot follow from
countable standardness plus the static Hamming identities.  In a genuine
off-diagonal hierarchy it must be derived from the same-row graph recursion
(9.2).  Conversely, merely postulating adjacent-face CI pairwise would not
by itself supply the higher-family relative product axioms, as R-312,
Lemma 2.3, already records.

---

## 12. Quantifier and circularity audit

1. The stress is constructed at `r=3`.  This is sufficient to refute a
   proposed universal tail-closure lemma for all `r>=3`; no assertion that
   the same linear presentation works at every arity is needed.
2. Every algebraic identity is pointwise on a finite vector space.  Haar
   pushforwards use surjective linear maps, so completed sigma-algebras and
   conditional probabilities introduce no exceptional representatives.
3. Productness is proved for complete slabs, not inferred from pairwise
   independence of cells.
4. The infinite law is one projective limit of one fixed family.  It is not
   a collection of unrelated finite-depth examples and no parameter depends
   on the depth.
5. The response at `(2,2,0,...)` is one fixed variable while the open-core
   algebras increase.  There is no moving-corner substitution in Theorem
   7.1.
6. Section 8 uses one fixed Bernoulli automorphism for every depth.  It
   claims invariant self-joinings and equivariant face maps, not an
   off-diagonal realization.
7. Equation (9.6) holds for arbitrary integer tuples whose pairwise
   differences escape, including negative and interlaced tuples.
8. The failure of the Bernoulli lift is identified by the exact graph
   equation (9.2).  It is not presented as a counterexample to multiple
   mixing.
9. The proposed horn-killing statement is explicitly classified as a new
   hard-endpoint lemma.  It is not used as if proved and is not claimed to
   settle the soft response problem.
10. No general implication from pairwise-independent joinings to product
    joinings is used anywhere.

---

## 13. Registry ledger

### Proposed mechanism

Pass the finite typed closure of R-321 to the countable Hamming inverse
limit and use martingale convergence, returned-source maps, or unbounded
grids to force the missing far response into the open-core algebra.

### Strongest rigorous result

The countable finitary closure remains exactly (1.3).  More decisively,
the projective Haar codes `C_d` give one all-depth law with pointwise
internal/external divisions, product proper slabs, iid full open cores, and

```text
H(pi_2(X_(2,2,0,...)) | G_U)=log 2.                  (13.1)
```

The same model lifts to invariant self-joinings of the one two-bit
Bernoulli shift at every depth.

### Exact unresolved step

Exploit the same-marked-row graph-cluster identity (9.2), equivalently the
hard sign limit (9.5), to eliminate the horn class (10.1) or to prove the
adjacent-face commuting square.  Static projectivity and invariant joining
structure do not imply this identity.

### Strength classification

The missing horn-killing statement is weaker than the full conjecture
because it assumes a hard typed external division.  It would close that
hard endpoint together with R-306, but it does not itself perform the
soft-to-hard passage.

### Concrete tests

The finite `3^d` linear codes; the countable compact inverse limit; and the
time-iid lift to the two-bit Bernoulli shift.  The explicit translation
(6.1) certifies the surviving far bit at every finite depth and at the
countable limit.  The outer-line sign in (9.4) certifies exact failure of
the dynamic cluster tag in the Bernoulli lift.

### Adversarial objections which remain

The stress is not a graph-cluster hierarchy of the Bernoulli shift.  The
same fixed transformation in the target problem may impose additional
cross-depth identities beyond (9.2), and those identities have not been
classified completely.  Even a proof of hard horn killing would still
require a licensed hardening of a general soft response channel.

