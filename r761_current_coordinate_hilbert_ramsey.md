# R-761: current-coordinate direct DER and the Hilbert--Ramsey firewall

## 0. Verdict

There is one genuine simplification and one surviving obstruction.

The simplification is material.  The direct scalar endpoint condition of
R-751 is **stagewise**.  At infinitely many depths it asks for one actual
unweighted R-730-legal same-`T` row on which the whole current marked scalar
is positive.  Rows chosen at different depths need not have equal natural
prefixes.  Therefore, after a positive current-coordinate law has entered
the actual pointwise-legal space, the maximum principle selects rowwise DER:
old response coordinates, projective fusion, and natural-prefix tightness
are unnecessary for this shorter scalar route.

The remaining current-coordinate entrance is still open.  Put

```text
q_d(H,C,tau)
 =sup{Re K_d(p):p is an actual depth-d R-730-legal row
                    beyond H satisfying catalogue C to tolerance tau}. (0.1)
```

What is needed is one `c_0>0`, cofinal depths and tails, growing determining
catalogues, and `tau_d->0` for which `q_d>=c_0`.  The positive grouped
R-749 scalar and its fixed-depth rectangles do not prove (0.1).

Hilbert weak compactness, Grothendieck double-limit exchange, Ramsey
spreading, separate level symmetry, and a uniform bound on the rank of each
individual marked projection do not close this gap by themselves.

1. Current level symmetry permits a permutation only after a positive
   multiset of coupled levels has been found.  R-730 legality is a
   quantitative dominance property, and a multiset of comparable scales
   can fail it in every order.
2. Grothendieck exchange works for a genuinely rectangular Hilbert kernel
   `<x_m,y_n>` whose two feature families are independent of the opposite
   index.  The R-749 input is a synchronized moving-label response.  The
   missing assertion is precisely that this diagonal response spreads to
   legal off-diagonal exposures.
3. Rank one at every index does not put all ranges in one finite-dimensional
   or norm-precompact space.  Orthogonal rank-one ranges retain unit
   diagonal energy while their weak and Ramsey off-diagonal limits are zero.

The exact stress below is a separately level-symmetric positive Hilbert
kernel

```text
h_d(A,B)=1_(A=B).                                   (0.2)
```

Every moving marked projector has rank one and every synchronized current
value is one.  Both Grothendieck iterated limits on distinct cofinal
sequences are zero, every Ramsey off-diagonal thinning is zero, and every
disjoint legal surrogate is zero.  This is the multilevel Hilbert form of
the R-751 Bernoulli synchronized-block kernel.  It is not identified with
the actual R-749/R-730 scalar and is not a graph counterexample.

The corrected shortest ledger is

```text
positive current mean on actual pointwise-legal rows
 -> one positive legal row at that depth;                       PROVED

the preceding input at cofinal growing stages
 -> stagewise DER_row;                                         PROVED

grouped R-749 response + symmetry/PSD/finite individual rank
 -> positive actual current legal maximum (0.1);                NO SOFT ARROW

actual R-749/R-730 origin
 -> positive current legal maximum (0.1);                       OPEN

DER_row + effective diagonal control
 -> positive physical all-common-edge coefficient;             PROVED R-753

all-common edge -> normalized pair/CI endpoint;                 G_split OPEN.
```

No multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. Why current-coordinate legality is enough after entry

Fix a depth `d`, a cofinal tail `H`, a finite determining/proper-face
catalogue `C`, and tolerance `tau`.  Let `L_d(H,C,tau)` contain only rows

```text
p=((a_1,b_1),...,(a_d,b_d))                        (1.1)
```

with all of the following pointwise properties.

1. Every coupled pair belongs to the declared amplified marked row of the
   original transformation.
2. Every retained polarized summand in `K_d(p)` is evaluated on this same
   unweighted row.
3. The complete R-730 signed-gap dominance and collision ledger holds
   within the row.
4. The current finite determining and proper-face tests hold to tolerance
   `tau`.
5. The fresh indices lie beyond `H` and the tests approximate the fixed
   ordered hierarchy, rather than an unrelated depth-dependent model.

### Proposition 1.1 (stagewise maximum principle)

If a finitely supported probability `nu_d` on `L_d(H,C,tau)` satisfies

```text
int Re K_d(p)dnu_d(p)>=c,                           (1.2)
```

then one support point satisfies `Re K_d(p)>=c`.

#### Proof

Otherwise every term of the finite convex combination would be strictly
less than `c`, contradicting (1.2).  All legality and provenance conditions
are supportwise, so selecting the maximizing point preserves them.  QED.

Apply this at depths `d_n->infinity`, with cofinal tails, catalogues
exhausting the fixed determining tests, and tolerances tending to zero.
This gives the R-751 condition

```text
Re K_(d_n)(p_n)>=c_0                              (DER_row)      (1.3)
```

without comparing `p_n` to `p_(n+1)`.

This reading is independently forced by the downstream algebra.

- R-751 defines its weakest endpoint condition at infinitely many depths,
  requiring one common legal row for all summands **within each depth**.
- R-753's identity `T_d-D_d=(2sqrt(M_d)/N_d)Q_(d,all)` is finite algebra on
  that same depthwise row and contains no prefix projection.
- R-733 permits the bounded cell-projective payload and its factors to vary
  with depth.  Its constants are attached to the fixed ordered hierarchy,
  so the selected rows must carry growing tests approximating that hierarchy;
  their literal early indices need not agree.

The last point does not close `G_split`.  A future split compiler must be
uniform on the selected stagewise rows or explicitly assume extra
compatibility.  That is a separate same-row normalized-address gate, not a
reason to restore old-response fusion to the scalar selection step.

For the current coordinate, the one-dimensional legal defect is simply

```text
theta_d(H,C,tau)=[Re G_d-q_d(H,C,tau)]_+.           (1.4)
```

If `Re G_d>=c_*>0` and `theta_d=o(1)`, (1.3) follows with, for example,
`c_0=c_*/2`.  No full-vector Farkas separator is relevant to this claim.

---

## 2. Exact power and limitation of level symmetry

At finite depth the one-arm flat is a product of commuting Koopman
polynomials.  Hence the frozen whole-depth label and current scalar may be
chosen so that

```text
K_d(m_(sigma(1)),...,m_(sigma(d)))
 =K_d(m_1,...,m_d)                                  (2.1)
```

for every permutation `sigma`.  Thus if a positive multiset of coupled
levels has **some** R-730-legal ordering, symmetry immediately gives a
positive legal point.

The antecedent is false for arbitrary multisets.  Take the separated
three-role row

```text
p(n)=(0,n,2n).                                      (2.2)
```

At one level its distinct oriented digit-gap classes have values

```text
-2n,-n,0,n,2n.                                     (2.3)
```

Their minimum separation is `n`, whereas the complete spread of the
one-level signed-gap set is `4n`.  Consider the two scales `100` and `101`.
If `100` is first, the second level offers interclass separation only `101`,
which is not greater than the previous spread `400`.  If `101` is first,
the reversed order offers `100` against spread `404`.  Therefore neither
ordering satisfies the R-730 dominance recursion.

This is an actual arithmetic obstruction, not an old-prefix issue.  Dropping
the old response vector makes point-dependent sorting harmless to the
current value, but it does not make a nonlegal multiset legal.

R-730 can separately construct arbitrarily large all-legal product boxes by
placing later levels in genuine dominance bands.  What is unknown is whether
the current R-749 mean stays positive on such a box.  Replacing a positive
grouped rectangle by an all-legal box is exactly the scalar gate (0.1).

---

## 3. What a genuine Hilbert double-limit factorization would prove

There is a valid positive lemma behind the proposed Grothendieck attack.

### Lemma 3.1 (Hilbert rectangular exchange after thinning)

Let `(x_m)` and `(y_n)` be bounded sequences in one Hilbert space and put

```text
H(m,n)=<x_m,y_n>.                                   (3.1)
```

There are subsequences `m_i,n_j` on which both iterated limits exist and

```text
lim_i lim_j H(m_i,n_j)
 =lim_j lim_i H(m_i,n_j).                           (3.2)
```

If the first iterated limit already exists on the full sequences, the
subsequences may be chosen so that (3.2) equals that limit.

#### Proof

Pass to weakly convergent subsequences `x_(m_i)->x` and `y_(n_j)->y`.
For fixed `i`, the inner `j` limit is `<x_(m_i),y>`, whose outer limit is
`<x,y>`.  Reversing the order gives the same scalar.  A pre-existing
iterated limit is unchanged by subsequences.  QED.

The hypothesis is typed: `x_m` may not depend on `n`, `y_n` may not depend
on `m`, and the positive grouped input must be the rectangular iterated
limit of this kernel.

The physical R-751 history has only the coupled row axes `m_j`, each driving
both roles `(a(m_j),b(m_j))`.  Formally splitting those roles into independent
axes changes provenance.  More importantly, the completed R-749 mark is
self-generated from the current flat and is then used on both sides of the
quadratic response.  Finite atom count or finite rank of each conditional
expectation does not identify its positive synchronized response with the
rectangular limit in Lemma 3.1.

The lemma therefore says exactly what an additional `G_feat` statement
could buy.  It is not a consequence of the registered marked scalar.

There is a stronger positive statement tailored to the present current-only
route.

### Proposition 3.2 (separable finite-feature interleaving)

Fix `d`.  Suppose the frozen current scalar, up to an error `delta_d`, has
the genuine common-arm factorization

```text
F_d(a_1,...,a_d;b_1,...,b_d)
 =Re<phi_d(a_1,...,a_d),phi_d(b_1,...,b_d)>+E_d,
|E_d|<=delta_d,                                    (3.3)
```

where `phi_d` takes values in one fixed finite-dimensional Hilbert space
`mathcal H`, `||phi_d||<=R`, and has a vector ordered iterated limit

```text
v_d=lim_(a_1)...lim_(a_d)phi_d(a_1,...,a_d),
||v_d||>=c>0.                                      (3.4)
```

Assume the declared block-rich coupled row has the registered finite-depth
selection property: after any legal prefix and any two arm-coordinate tail
thresholds, one can place a new coupled pair `(a_j,b_j)` beyond both
thresholds and beyond the current R-730 dominance/determining threshold.
Then for every `epsilon>0` there is an actual legal interleaved row with

```text
||phi_d(a_1,...,a_d)-v_d||<epsilon,
||phi_d(b_1,...,b_d)-v_d||<epsilon.                (3.5)
```

Consequently its current response is at least

```text
Re F_d(a;b)>=||v_d||^2-2R epsilon-delta_d.          (3.6)
```

#### Proof

The vector iterated limit gives a tail threshold for `a_1` after which its
remaining `(d-1)`-fold vector limit is close to `v_d`; after choosing
`a_1`, it gives a threshold for `a_2`, and so on.  Run the identical
construction for the `b` arm.  At stage `j`, take the maximum of the current
`a`-threshold, `b`-threshold, the R-730 dominance threshold of the already
chosen coupled prefix, and the finite determining-test threshold.  The
block-rich compiler supplies one coupled entry `(a_j,b_j)` after all of
them.  The inserted `b_j` does not alter the left-arm feature and the
inserted `a_j` does not alter the right-arm feature.  Induction gives (3.5).

Finally,

```text
|<phi_d(a),phi_d(b)>-<v_d,v_d>|
 <=||phi_d(a)-v_d|| ||phi_d(b)||
   +||v_d|| ||phi_d(b)-v_d||
 <=2R epsilon,                                      (3.7)
```

because `||v_d||<=R`.  Equations (3.3) and (3.7) prove (3.6).  QED.

For an application along infinitely many depths, `mathcal H`, `R`, and `c`
are required to be depth independent (or to belong to one uniformly
precompact common feature package); the row itself may still change with
depth as permitted by `DER_row`.

Thus a common separable feature theorem with `delta_d=o(1)` would prove
`G_legal-current` directly, with no old responses or branch fusion.  The
word **common** is decisive.  The R-749 finite atom count gives a
finite-rank conditional expectation only after the whole-depth moving label
has been selected.  It does not give one physical feature map `phi_d(a)`
independent of the opposite arm and the matching map `phi_d(b)` on the same
unweighted coupled compiler.  An exact finite-label common-anchor graph
compiler with positive Rajchman-flat response is in fact ruled out by the
R-751/R-747 compact-invariant firewall.  Approximate noncompact
factorization remains `G_feat`; the direct marked scalar does not silently
supply (3.3)--(3.4).

---

## 4. Exact separately symmetric Hilbert stress

Fix `d>=1`.  Let `mathcal S_d` be the countable set of `d`-element subsets
of the natural numbers and let

```text
mathcal H_d=ell2(mathcal S_d).
```

For a tuple `x=(x_1,...,x_d)` of distinct indices, write `[x]` for its
unordered set and define

```text
phi_x=e_[x],
P_x=|phi_x><phi_x|,
h_d(x,y)=Tr(P_xP_y)=|<phi_x,phi_y>|^2
        =1_([x]=[y]).                               (4.1)
```

This kernel has all the proposed soft structure.

1. `h_d` is nonnegative and positive semidefinite: it is the Gram kernel of
   the unit Hilbert--Schmidt vectors `P_x`.
2. Every `P_x` has rank one.
3. Permuting the levels of `x` or of `y` separately leaves `h_d` unchanged.
4. Every synchronized value is exactly `h_d(x,x)=1`.

But let `(x_n)` be any sequence of distinct unordered level sets.  Then

```text
phi_(x_n) weakly ->0,
P_(x_n) weakly ->0 in Hilbert--Schmidt space,       (4.2)
```

and

```text
lim_n lim_m h_d(x_n,x_m)
 =lim_m lim_n h_d(x_n,x_m)=0,                      (4.3)
```

while `h_d(x_n,x_n)=1` for every `n`.  Infinite Ramsey thinning does not
help: every off-diagonal pair in the sequence already has color/value zero.

On a finite catalogue of `J` distinct sets,

```text
J^(-1)sum_n h_d(x_n,x_n)=1,
J^(-2)sum_(n,m)h_d(x_n,x_m)=1/J.                   (4.4)
```

Any legal surrogate requiring `[x]` and `[y]` to be distinct, for example
disjoint dominance bands, has response zero.  The ranges also have no norm-
compactness:

```text
||P_x-P_y||_HS=sqrt(2)              ([x]!=[y]).     (4.5)
```

Thus weak compactness and the Grothendieck double-limit property are fully
satisfied; they return the off-diagonal value zero.  What they do not do is
turn a moving synchronized diagonal into a rectangular or legal exposure.

For `d=1`, (4.1) is exactly the matrix identity kernel.  R-751 supplies a
literal one-`T` Bernoulli realization of the same local response type:

```text
e_N(m,n)=E_N^grp 1_(m=n),                           (4.6)
```

with binary self-generated labels and rank-one centered grouped features.
The multilevel construction (4.1) adds exact separate level symmetry.  It
does not claim that either kernel is the actual R-425 first swap or the
actual R-730 legal array.

---

## 5. The missing compactness is norm compactness, not weak compactness

The stress also identifies a clean sufficient strengthening.  Suppose the
moving marked feature package can be represented by Hilbert--Schmidt vectors
`Z_p` with

```text
||Z_p||_HS<=R                                       (5.1)
```

and the relevant current response contains the synchronized term
`<Z_p,Z_p>`.  If an origin-specific legalizer can find a legal exposure
`(p,q)` with

```text
||Z_p-Z_q||_HS<=epsilon,                            (5.2)
```

then

```text
|<Z_p,Z_p>-<Z_p,Z_q>|
 <=R epsilon.                                      (5.3)
```

Hence a norm-precompact feature family, together with a cofinal legal
recurrence statement inside each small feature ball, would spread a
positive synchronized response.  A fixed common finite-dimensional range
would give the precompactness automatically.

A uniform **individual rank** bound gives neither property.  The rank-one
family `(P_x)` in (4.1) is separated by `sqrt(2)` forever.  In weak-limit
language, if `Z_n weakly ->Z`, the rectangular double limit sees
`||Z||^2`; the synchronized diagonal may retain the additional defect

```text
lim ||Z_n||^2-||Z||^2>0.                            (5.4)
```

R-749 positivity can live entirely in that moving orthogonal defect.  An
actual one-`T` theorem excluding (5.4), or directly proving legal recurrence
of the feature package, would be a genuine origin-sensitive advance.

---

## 6. Decisive remaining statement

The shortest current-coordinate lemma is now:

> **Current legal endpoint lemma (`G_legal-current`).**  For infinitely many
> depths `d`, after every recursively imposed cofinal tail and with a growing
> determining/proper-face catalogue, there is one actual R-730-legal coupled
> row `p` of the original marked same-`T` compiler such that
> `Re K_d(p)>=c_0>0`.

Equivalently, prove that the one-sided defects (1.4) vanish along such
stages, or construct finite laws supported pointwise on those legal rows
with uniformly positive current mean.

This is strictly weaker than full old-vector legal moment transport and
strictly weaker than compatible-branch fusion.  It is also stronger than
the currently proved positive mean on arbitrary grouped rectangles.  The
Hilbert stress shows that it cannot be obtained merely by naming finite
rank, weak compactness, double-limit exchange, Ramsey thinning, PSD, or
level symmetry.

Once `G_legal-current` is proved, Proposition 1.1 gives stagewise DER_row.
R-753 then gives the all-common-edge coefficient under its declared
effective-diagonal typing.  The normalized address-spreading/compiler gate
`G_split` remains separate and open.
