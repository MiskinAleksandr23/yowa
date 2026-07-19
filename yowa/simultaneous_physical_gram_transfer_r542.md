# R-542: simultaneous physical-Gram transfer at degree fifteen

## 0. Verdict

Fix `r=6`, `n=15`, and the recurrent profiles

```text
C=(5,2,2,2,2,2),
D=(4,3,2,2,2,2),
E=(3,3,3,2,2,2).                                  (0.1)
```

This note constructs the requested squared-history transfer with all of
the following data retained:

```text
the exact target-pair equality mask;
the constant/centered expansion at every shared remote cell;
the one-axis Gram support for loads 3 and 4;
the one-axis and two-line-cross support for load 5;
the exact physical-role product of those Gram blocks;
the current exact occurrence partition and target alignment;
the controlled occurrence matching used after canonicalization.       (0.2)
```

It does **not** contract.  There is an unavoidable physical diagonal
subsystem: take the same complete address history in the two copies.  The
target equality is then automatic, every occurrence realignment is the
same on both sides, and every remote load is below six.  Subcritical cell
productness makes each diagonal `K_2/K_3/K_4/K_5` Gram block exactly the
identity.  Thus none of the certified remote Gram zeros removes a diagonal
transition.

The exact three-state quotient of this diagonal subsystem is

```text
M_15^small=
[ 910972806   8787744000   8337600000;
 1044610560   9911687046   9318205440;
 1172931840  11067114240  10358072646].             (0.3)
```

The pair-target squared-history normalization is `6^13=13060694016` per
digit.  The characteristic polynomial of (0.3) is

```text
x^3-21180732498 x^2
   -953676475978026132 x
   -2043704422765778054273496,                       (0.4)
```

and exact integer sign evaluations give

```text
1.625156163 < rho(M_15^small)/6^13
            < 1.625156164.                           (0.5)
```

Already the elementary Collatz certificate is decisive:

```text
M_15^small 1
 >=18036316806 1
 >13060694016 1.                                    (0.6)
```

Consequently no nonnegative squared-history Perron--Frobenius bound, no
absolute block-Gram majorant, and no positive weighting of any refinement
by exact partitions, target alignments, support types, or occurrence
matchings can beat the normalization.  Controlled changes of the target
pair do not help: identical histories satisfy every possible target
equality.

This is not merely the generic profile-quotient objection in R-536.  The
three explicit bad partition cycles there are realized below by complete
injective occurrence words.  For the `C` and `D` examples, occurrences
which remain together in every digit of the repeating `p/q` suffix are
separated by one finite all-small inner digit.  On the product Rademacher
cell model the corresponding remote Gram blocks are actual identity
blocks, so the cycles are physically realizable Gram-support cycles.

The strongest corrected conclusion is negative but precise.  The
R-535/R-537/R-538 support geometry cannot repair the degree-fifteen
address wall by a positive squared-history transfer.  A genuinely signed
operator-valued cancellation is not ruled out.  It would have to use an
additional origin-sensitive identity for the actual cochannel coefficient
field, coherently across histories and occurrence realignments; it cannot
follow from the certified zero support and block contractivity alone.

The finite arithmetic and all prefix/cycle assertions are checked by
`verify_r542_diagonal_gram.py`.

---

## 1. The physical squared-history operator

Let `O={0,...,14}` be the ordered occurrences.  A physical profile is a
fixed partition `P` of `O` into roles.  Choose one of its two-point roles
as target `T`.  The remote role loads are then

```text
physical C: 5,2,2,2,2;
physical D: 4,3,2,2,2;
physical E: 3,3,3,2,2.                              (1.1)
```

In particular every remote load is at most five.

At depth `d`, an ordered address history is an injection

```text
phi:O->[6]^d.                                       (1.2)
```

Writing its coordinate digits as `alpha_j:O->[6]`, the recurrent part of
the history has `ker alpha_j` of profile `C`, `D`, or `E`, and a new digit
is nonconstant on every block of the preceding digit partition.  A finite
inner prefix is permitted and, once it makes (1.2) injective, adding outer
digits can never destroy injectivity.

For a role `B` of load `ell`, put

```text
F_B(phi)={phi(x):x in B}.                            (1.3)
```

Let

```text
V_(B,F): tensor_(x in B) H_0 -> L2(eta_d)           (1.4)
```

be the polarized cell-product isometry, with the occurrence slots retained
in their physical order.  Comparing histories `phi,psi` gives the remote
operator Gram block

```text
G_B(phi,psi)=V_(B,F_B(phi))^* V_(B,F_B(psi)),       (1.5)
```

after the controlled occurrence matching between the two ordered fibers.
The full remote block is

```text
G_R(phi,psi)=tensor_(B in P minus {T})G_B(phi,psi). (1.6)
```

For fixed unit payloads, write its scalar matrix coefficient as
`g_R(phi,psi)`.

The normalized pair-target incidence/synthesis operator has the schematic
form

```text
A_d=6^(-15d/2) sum_(phi legal)
       |Y_R(phi)><phi|_T|,                          (1.7)
```

where `Y_R(phi)` is the remote physical tensor.  Its exact Hilbert--Schmidt
square is

```text
||A_d||_2^2
 =6^(-15d) sum_(phi,psi legal)
    1_(phi|_T=psi|_T) g_R(phi,psi).                 (1.8)
```

Thus the squared-history state must retain simultaneously the target
equality, every remote role Gram block, and the occurrence matching.  The
target space has dimension at most `6^(2d)`, so the usual trace/Hilbert
step is

```text
||A_d||_1^2
 <=6^(2d)||A_d||_2^2.                              (1.9)
```

After (1.8), a nonnegative transfer for the squared sum must therefore
have one-digit radius strictly below

```text
6^(15-2)=6^13.                                      (1.10)
```

The ordered/unordered lifts and the fixed role factorials do not depend
on `d` and hence do not change (1.10).

---

## 2. Exact remote support retained by the automaton

Take two `ell`-sets `F,G`, let `j=|F intersect G|`, and expand at a shared
cell `u` as

```text
conjugate(h_(F,u))h_(G,u)=c_u+k_u,   int k_u=0.     (2.1)
```

For `E subset F intersect G`, the term using the centered part precisely
at `E` has centered support

```text
S_E=(F triangle G) union E,
|S_E|=2(ell-j)+|E|.                                 (2.2)
```

The exact R-535/R-537/R-538 block support at arity six is as follows.

### 2.1 Loads two, three, and four

For load two, every off-diagonal term has between two and four centered
cells and is zero.  Hence `K_2` has only its identity diagonal.

For loads three and four, an off-diagonal block can survive only if

```text
|S_E|=6,
S_E is one coordinate-axis line.                    (2.3)
```

The exact possibilities are

```text
ell=3: (j,e,a)=(0,0,3);
ell=4: (j,e,a)=(1,0,3) or (2,2,4),                 (2.4)
```

where `e=|E|` and `a=|F intersect S_E|`.  The first load-three type joins
the complementary triples on one line.  The two load-four types are the
external matching and the degree-six line component audited in R-538.
All other operator blocks are exactly zero, not merely small.

### 2.2 Load five

For load five, the one-axis alternatives are

```text
(j,e,a)=(2,0,3),(3,2,4),(4,4,5).                   (2.5)
```

There is one additional endpoint alternative:

```text
j=e=0,
F union G=L triangle L',                           (2.6)
```

where `L,L'` are two intersecting axis lines.  A fixed five-set lies in at
most `d-1` crosses, and R-538 gives the complete support-degree bound
`max(d+4,7)`.  These are the actual two-line states retained in the
requested automaton.

### 2.3 State description

For fixed `d` an exact squared state records

```text
(p_L,p_R,T_L,T_R,mu;
 (F_B,G_B,E_B,L_B,L'_B)_(B remote)),                (2.7)
```

with inapplicable line markers omitted.  Here `p_L,p_R` are exact
occurrence partitions, `T_L,T_R` are the controlled target choices, and
`mu` is the occurrence matching used by canonicalization.  The target
selector requires equality of the two ordered target word pairs.  For
each remote role, (2.3)--(2.6) is imposed before a transition is retained.
Quotienting by simultaneous digit-color relabeling, by occurrence
permutations preserving the physical roles, and by coordinate-direction
relabeling gives a finite exact support quotient at every fixed depth.

For a universal upper bound one takes block norms or absolute matrix
coefficients in (2.7), producing a nonnegative transfer.  Deleting any
impossible off-diagonal state is then monotone.  The next section shows
that even deleting **every** off-diagonal state leaves a supercritical
principal subsystem.

---

## 3. The physical diagonal lemma

### Lemma 3.1 (all remote diagonal blocks are identities)

Let `B` have load `ell<=5`, let `F` consist of `ell` distinct cells, and
retain arbitrary ordered tensor payloads.  Then

```text
V_(B,F)^*V_(B,F)=I.                                 (3.1)
```

#### Proof

There are fewer than six distinct cells.  Their cell algebras have product
law.  Hence the inner product of two products is the tensor product of the
one-cell inner products, which is exactly the assertion that `V_(B,F)` is
an isometry.

Equivalently, in (2.1) with `F=G`, the all-scalar choice gives the tensor
inner product.  Every nonempty centered choice has at most five centered
cells and vanishes.  Thus the shared-cell constant/centered expansion has
not hidden a second diagonal contribution.  QED.

### Corollary 3.2 (diagonal squared histories survive every mask)

Take `psi=phi`.  Then

```text
phi|_T=psi|_T,
G_R(phi,psi)=I,
mu=id.                                              (3.2)
```

The conclusion remains true if the target pair is changed between digits,
or if several target equalities are imposed simultaneously.  Any coherent
canonical occurrence permutation is applied to both copies and conjugates
the identity matching to itself.

The axis-line and two-line restrictions concern off-diagonal supports and
cannot remove (3.2).  Notice also that the polynomial `K_5` upper bound is
irrelevant here: the diagonal block has norm exactly one, not
`O(sqrt(d))`.

---

## 4. Exact finite quotient and spectral certificate

Let `P_i` be the set of exact partitions of `O` having profile
`i in {C,D,E}`.  On the diagonal subsystem, a transition from `p in P_i`
uses the same digit map `theta` in the left and right histories.  It is
retained precisely when `theta` is nonconstant on every block of `p` and
its active outer profile is `j`.  The six constant digits are the usual
self-loops.

The number of such maps depends only on the block sizes of `p`, not on its
alignment with the physical roles or on the target choice.  Therefore the
partition-to-profile lumping is exact and gives (0.3).  More explicitly,
if `D` is the exact-partition diagonal transfer and

```text
v_tilde(p)=v_(profile(p)),                           (4.1)
```

then

```text
(D v_tilde)(p)=(M_15^small v)_(profile(p)).         (4.2)
```

Thus every Perron eigenvalue of (0.3) lifts to the exact diagonal
partition system.  Adding target-alignment, matching, and remote-support
states cannot lower the radius of a nonnegative transfer, because this is
a principal physical subsystem.

Controlled target choice does not alter (4.2).  If the next target is a
function of the present state and of `theta`, refine by that target and
lift `v` independently of the target label.  Summing all target-labelled
successors of profile `j` still gives exactly `M_(i,j)`.  The same argument
works for a finite target schedule or for simultaneous target labels.

### 4.1 Exact Perron root

Direct integer multiplication verifies the Cayley--Hamilton identity for
(0.4).  The coefficient signs `+,-,-,-` show by Descartes' rule that the
polynomial has exactly one positive root.  At the rational endpoints

```text
x_-=(1625156163/10^9)6^13,
x_+=(1625156164/10^9)6^13,                          (4.3)
```

multiplication of the polynomial by `10^27` gives respectively

```text
-996827886974484070732869580683568332652872204288,
 4899851143075545153858688543407426848750907162624. (4.4)
```

Hence (0.5) is a rigorous isolating interval for the Perron root.  Its
normalized excess above one is more than `0.625156163`.  If one translates
the squared rate to an amplitude guide, the unavoidable positive-transfer
rate is greater than

```text
sqrt(1.625156163)>1.274816129.                      (4.5)
```

The cruder row certificate (0.6) already gives normalized squared rate at
least

```text
18036316806/6^13
 =3006052801/2176782336
 =1.380961592... .                                  (4.6)
```

Thus the failure is not a near-threshold numerical ambiguity.

---

## 5. Explicit injective physical cycles

The cycles in R-536 are cycles of exact digit partitions.  A repeating
digit suffix need not itself distinguish every occurrence: complete words
also contain the finite inner prefix.  The following construction keeps
all digits in the recurrent `C/D/E` alphabet and verifies this point
without an asymptotic shortcut.

Label the blocks displayed below by the six digit colors in their displayed
order.  Use the digit sequence, from inner to outer,

```text
s,p,q,p,q,p,q,... .                                  (5.1)
```

In every example:

```text
profile(s)=E;
p is nonconstant on every s-block;
q is nonconstant on every p-block;
p is nonconstant on every q-block;
ker(s) meet ker(p) meet ker(q)=hat 0.                (5.2)
```

The third identity makes the fifteen three-digit suffix words distinct.
They remain distinct after every further `p/q` digit.

### 5.1 Physical profile `C`

Take physical pair roles

```text
(01),(23),(45),(67),(89)                            (5.3)
```

and physical five-role `{10,11,12,13,14}`.  Put

```text
s: (0,1,14)(3,8,10)(4,9,11)(5,12)(7,13)(2,6),
p: (0,2)(1,4)(6,8)(3,5,10)(7,11,12)(9,13,14),
q: (0,3)(1,5)(7,9)(2,6,10)(4,8,11)(12,13,14).      (5.4)
```

The pair `{13,14}` stays together in both `p` and `q`; the digit `s`
separates it.  At both periodic digits, `(01)` has alignment
`E:distinct-2`, while the other four physical pair targets have alignment
`E:3+2`.  These are exactly the locally bad target multiset in R-536.

### 5.2 Physical profile `D`

Take physical pair roles

```text
(01),(23),(45),(67),                                (5.5)
```

physical four-role `{8,9,10,11}`, and physical three-role
`{12,13,14}`.  Put

```text
s: (2,12,14)(0,7,10)(3,8,11)(5,6)(1,9)(4,13),
p: (0,2)(1,4)(3,6)(5,7)(8,9,10,11)(12,13,14),
q: (0,4)(1,6)(2,5)(3,7)(8,9,12,13)(10,11,14).      (5.6)
```

The pairs `{8,9}`, `{10,11}`, and `{12,13}` stay together in the entire
`p/q` suffix; `s` splits all three.  Every physical target pair has
alignment `D:distinct-2` at both periodic digits.

### 5.3 Physical profile `E`

Take physical pair roles `(01),(23),(45)` and physical triple roles

```text
{6,7,8}, {9,10,11}, {12,13,14}.                     (5.7)
```

Put

```text
s: (5,9,13)(4,11,12)(1,2,6)(8,14)(0,3)(7,10),
p: (0,2)(1,4)(3,5)(6,7,8)(9,10,11)(12,13,14),
q: (0,4)(1,3)(2,5)(6,9,12)(7,10,13)(8,11,14).      (5.8)
```

Here `p meet q` is already discrete.  Every physical pair target has
alignment `E:distinct-2` at both periodic digits.

### 5.4 A concrete physical Gram realization

On the finite cell set `[6]^d`, take independent unit Rademacher
coordinates `(X_u)`.  For a cell set `F`, let

```text
Y_F=product_(u in F)X_u.                             (5.9)
```

Then

```text
<Y_F,Y_G>=1_(F=G).                                  (5.10)
```

This is a genuine probability-space Gram model satisfying all of the
certified low-load product and zero-support identities (with additional
zeros).  Use either copy of (5.1) as both the left and right history.  By
(5.2), all complete occurrence cells are distinct, so every target pair is
a nonloop.  For every remote physical role, left and right have the same
cell set and (5.10) gives Gram value one.  The target equality and
occurrence matching are literal identities.

Thus (5.4), (5.6), and (5.8) are actual physical Gram-support cycles, not
cycles that disappear because a repeating digit pair fails to separate
all occurrences.  The model is used only to stress the universal Gram
transfer; it is not asserted to furnish a nonzero degree-fifteen cumulant
for an arbitrary one-`T` off-diagonal row.

---

## 6. What the obstruction proves, and what it does not

### Theorem 6.1 (diagonal no-go for positive physical-Gram transfer)

Consider any nonnegative squared-history or absolute block-Gram transfer
which:

1. contains every legal recurrent `C/D/E` digit map;
2. imposes any fixed, controlled, or simultaneous collection of physical
   pair-target equality masks;
3. deletes histories only by the exact R-535/R-537/R-538 remote Gram zero
   rules;
4. may refine states by exact occurrence partitions, shared-cell expansion
   types, axis lines, two-line crosses, target alignments, and occurrence
   matchings.

Then its diagonal-history principal subsystem has spectral radius at least
`rho(M_15^small)`.  In particular its normalized squared radius is larger
than `1.625156163`, so it cannot prove pair-target trace contraction through
the rank/Hilbert estimate.

#### Proof

Lemma 3.1 and Corollary 3.2 retain every same-map diagonal transition with
unit Gram weight.  Equation (4.2) is an exact quotient of those transitions.
The spectral radius of a nonnegative matrix dominates the radius of every
principal submatrix and every lifted equitable quotient.  Apply (0.5).
QED.

### Corollary 6.2 (support geometry alone is insufficient)

The simultaneous axis-line and two-line support zeros cannot supply the
missing degree-fifteen exponential gap.  This remains true if the
`K_5=Theta(sqrt(d))` factor is replaced by its exact diagonal value one,
so the failure precedes the polynomial synthesis loss.

### 6.1 The unresolved operator-valued route

The theorem does not say that the exact signed sum in (1.8) is bounded
below by its diagonal terms in every physical hierarchy.  Off-diagonal
Gram coefficients can have signs, and a positive Gram matrix may exhibit
vector cancellation in the sum of its entries.  Nor does the theorem
contradict the local trace-norm contractions in thirteen of the sixteen
R-536 restricted masks: trace norm is not determined by a nonnegative
squared-support Perron radius.

A surviving proof would therefore need an operator-valued transfer before
absolute values are taken.  It must supply all three of the following new
facts:

```text
a coherent signed cancellation strong enough to overcome the unit diagonal;
compatibility of that cancellation with row/column-dependent occurrence
  realignment;
an origin-sensitive restriction on the actual physical cochannel, since
  cochannel contractivity alone permits the polar worst case.           (6.1)
```

No identity in R-516, R-525, R-535, R-537, or R-538 supplies (6.1).
R-516 keeps one target orientation fixed along an equality suffix and uses
common-label rectangle Schur multipliers; the present recurrent transfer
changes exact outer kernels and requires the forbidden joint row/column
realignment.  R-525 already shows that local nuclear norms cannot simply be
multiplied.  The calculation here strengthens that boundary: an absolute
physical-Gram refinement cannot repair the failure either.

---

## 7. Objection audit

1. **The `p/q` suffix does not separate every occurrence.**  Separation is
   a property of complete words, not of the repeating suffix alone.
   Equations (5.4) and (5.6) include an explicit finite recurrent digit
   `s` which separates every persistent `p/q` collision.  The three-digit
   meet is discrete.
2. **A target pair may lie in one repeating block.**  Complete target words
   are still distinct after the inner prefix.  In the squared comparison
   the two histories are identical, so every chosen target tuple agrees
   across the copies without becoming a loop.
3. **Remote Gram zeros are simultaneous across roles.**  They are imposed
   in (1.6), not multiplied as separate nuclear-norm estimates.  On the
   diagonal every factor is the identity, so their tensor product is the
   identity.
4. **Shared-cell centering might kill the diagonal.**  Lemma 3.1 performs
   the exact expansion.  The all-scalar term is the tensor inner product;
   every nonempty centered term has fewer than six cells and vanishes.
5. **Occurrence canonicalization may move the target cut.**  Equal
   histories induce the same canonical permutation in both copies.  The
   identity matching and every target equality survive conjugation.
6. **Changing targets may lower the future branching.**  The digit count by
   successor profile is independent of the target.  Lifting a Perron weight
   independently of the target label gives (4.2) for every controlled
   schedule.
7. **The diagonal quotient is only the old generic support quotient.**  The
   old quotient was an upper-language obstruction.  Here it is embedded as
   a principal subsystem of the actual simultaneous physical Gram support,
   with exact unit blocks and explicit injective word histories.
8. **A positive diagonal forbids every operator cancellation.**  False.
   It forbids a nonnegative PF or absolute block-norm proof.  A signed
   operator sum can cancel vectors, which is why the origin-sensitive route
   in Section 6.1 remains open.
9. **The product-cell realization proves failure of the desired moment.**
   It does not.  It proves that the certified physical Gram identities alone
   do not yield the proposed transfer.  A moment counterexample would also
   have to realize the relevant one-`T` cochannel coefficient field.
10. **Late exact-kernel decay repairs the recurrent radius.**  R-516 pays a
    fixed Moebius cost after a long common equality suffix.  The present
    `p/q` language is recurrent and nonconstant at every digit; the finite
    injective prefix removes the alleged loop obstruction, and no long
    equality-tail factor is available.

---

## 8. Registered boundary

```text
full target/remote squared-history state defined:          yes;
shared-cell and K3/K4/K5 zero support retained:            yes;
off-diagonal support enumeration needed for the verdict:   no;
physical diagonal Gram subsystem:                          exact identity;
finite symmetry quotient of that subsystem:                M_15^small;
normalized exact Perron bracket:                            (1.625156163,
                                                             1.625156164);
controlled target realignment:                              cannot help;
R-536 cycles with injective finite prefixes:                explicit;
positive squared-history contraction:                       impossible;
signed origin-sensitive operator transfer:                  unresolved;
degree-fifteen moment closure:                               not established.
```

Status: completed/registered as a no-go theorem for simultaneous positive
physical-Gram transfer.  The remaining route is a new signed,
origin-sensitive operator-valued identity, not a refinement of the
R-535/R-537 support automaton.
