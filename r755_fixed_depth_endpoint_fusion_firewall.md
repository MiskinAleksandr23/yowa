# R-755: fixed-depth endpoint rectangles and the fusion firewall

## 0. Verdict

There is an exact positive statement before the remaining endpoint gate.
After the R-749 finite marked catalogue is frozen, the grouped scalar at
one **fixed** depth can be approximated by a finite rectangular average of
literal physical endpoint scalars.  The rectangle has only the `d` coupled
indices required by the amplified row: its level-`j` alphabet consists of
pairs

```text
m_j=(a_j,b_j) in A_j times B_j.                       (0.1)
```

At finite indices the grouped and interleaved descriptions use exactly the
same powers of the same transformation.  Finite summation therefore gives
the identity

```text
Avg_(m_1,...,m_d) K_d(m_1,...,m_d)
 =Avg_(a_1,...,a_d,b_1,...,b_d)
    F_d(a_1,...,a_d;b_1,...,b_d).                    (0.2)
```

No adjacent role swap, exchange of limits, extra ordinary row variable, or
probability joining is used in (0.2).  Arbitrarily large prescribed finite
rectangles approximate every existing ordered grouped limit.  The R-425
diagonal can moreover be chosen block-rich enough to contain these finite
pair rectangles, for any one fixed finite catalogue.

This does **not** prove the coupled endpoint positive-mean lemma `(CEPM)` of
R-753.  That lemma asks for the positive means on one projectively
compatible system, hence for one infinite R-730 hierarchy scale sequence.
The rectangles above may have to be rebuilt from the first level when the
moving depth-`d` label changes.  R-730 explicitly permits only one sequence

```text
m_1,m_2,...,                                           (0.3)
```

and its signed-gap recursion couples every later choice to the already
frozen prefix.

The failure of the naive fusion step is sharp.  On legal coupled prefixes
put

```text
H_d(m_1,...,m_d)=1_(m_1>=d).                         (0.4)
```

For every fixed `d` and every tail there is an arbitrarily late all-legal
product box on which `H_d=1`.  Nevertheless, for every actual infinite
branch, `H_d=0` for all `d>m_1`.  A free invariant mean assigns value one to
every `H_d`, but it lives at infinity in the first coordinate and selects
no natural branch.  Every countably additive probability on natural
branches instead has

```text
E H_d=P(m_1>=d)->0.                                   (0.5)
```

The same firewall has a literal one-transformation majority realization:
the R-749/R-751 binary self-generated majority reader gives the exact
off-word kernel `c_N^2(1-1/N)1_(j=k)` in the notation of Section 5; choosing
its two block labels equal exactly when `m_1>=d` gives a positive grouped
response at every depth and the array (0.4) at the physical-reader level.
This is a moving-test implication stress, not an identification with the
R-425 endpoint and not a counterexample to multiple mixing.

Thus finite-depth graph origin is no longer the issue addressed by this
note.  For the rectangle-to-one-branch route, an exact sufficient endpoint
input is a **tight projective fusion lemma**: positive endpoint measures have
compatible prefix marginals on natural R-730 scales.  Neither stationarity,
an invariant mean, the conditional-square identity, nor per-depth rebuilt
legal boxes supplies that tightness.  Direct triangular `DER`, which could
bypass projective fusion by another origin argument, remains open as an
alternative.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. The finite same-`T` identity

Fix a depth `d`.  Freeze all data before any ordinary index moves:

1. the clipping and orbit window of R-749;
2. the finite quantizer and rare-atom threshold;
3. the continuity-set cylinder representatives;
4. the finite polarization of the retained marked scalar; and
5. the finite proper-face test catalogue required at this depth.

Let the old marked row be

```text
p(n)=(p_0(n),...,p_(r-1)(n)).                        (1.1)
```

One R-425 amplified digit is selected by an ordered old-row pair `(a,b)`
and has the two replica-role families

```text
q_(0,i)(a,b)=p_i(a),
q_(1,i)(a,b)=p_i(b).                                 (1.2)
```

For a depth-`d` choice of such pairs, every physical history coordinate is
the literal time

```text
s_(epsilon,w)(a,b)
 =sum_(j<=d) p_(w_j)(a_j if epsilon_j=0 else b_j),
 epsilon in {0,1}^d,  w in [r]^d.                   (1.3)
```

In particular the two constant histories are

```text
s_(0^d,w)=sum_j p_(w_j)(a_j),
s_(1^d,w)=sum_j p_(w_j)(b_j).                        (1.4)
```

These are exactly the two finite old grids used before taking the grouped
conditional square.  Integer addition is commutative, so regrouping the
displayed role names changes neither a time in (1.3) nor any fixed cylinder
coefficient evaluated at these times.

Let

```text
F_d(a_1,...,a_d;b_1,...,b_d)                         (1.5)
```

be the finite coefficient obtained by evaluating the frozen R-749 marked
catalogue on those two old grids, before any of its `2d` ordinary limits
are taken.  Let

```text
K_d((a_1,b_1),...,(a_d,b_d))                         (1.6)
```

be the same finite polarized sum read in the physical levelwise notation
(1.3).  The finite same-source identity is

```text
K_d((a_1,b_1),...,(a_d,b_d))
 =F_d(a_1,...,a_d;b_1,...,b_d).                      (1.7)
```

Equation (1.7) is deliberately not a statement about either ordered limit.
It does not identify the grouped and physical completed laws.  It says only
that both laws are limits of the same finite scalar array taken through
different chronologies.

### Lemma 1.1 (coupled rectangular identity)

For arbitrary finite nonempty sets `A_j,B_j`, put

```text
I_j=A_j times B_j.                                   (1.8)
```

Then exactly

```text
[product_j |I_j|]^(-1)
 sum_(m in product_j I_j) K_d(m)

 =[product_j |A_j||B_j|]^(-1)
 sum_(a in product_j A_j, b in product_j B_j) F_d(a;b). (1.9)
```

#### Proof

Substitute (1.7).  The map

```text
((a_1,b_1),...,(a_d,b_d))
 ->(a_1,...,a_d,b_1,...,b_d)                        (1.10)
```

is a bijection between the two finite index sets in (1.9).  QED.

This is the only sense in which the `2d` old variables are used.  A
physical point of the left side still has exactly `d` ordinary parameters,
each selecting one coupled pair.  The right side is merely a finite Fubini
rewrite of the mean.

---

## 2. Every fixed ordered limit has finite rectangles

The following elementary lemma records the exact quantifier supplied by an
ordinary iterated limit.

### Lemma 2.1 (finite rectangular approximation)

Let `F:X_1 times ... times X_q->C` be bounded, where every `X_i` is a
cofinal copy of the natural numbers.  Suppose the ordered iterated limit

```text
L=lim_(x_1) lim_(x_2) ... lim_(x_q) F(x_1,...,x_q)   (2.1)
```

exists.  For every `epsilon>0`, tail thresholds `h_i`, and prescribed
finite cardinalities `J_i>=1`, there are sets

```text
S_i subset {n>=h_i},       |S_i|=J_i,                (2.2)
```

such that

```text
| Avg_(S_1 times ... times S_q) F-L |<epsilon.       (2.3)
```

The same assertion holds simultaneously for a fixed finite family of
arrays with the same ordered limits.

#### Proof

Use induction on `q`, with the simultaneous finite-family version included
in the induction.  For `q=1`, every sufficiently late value of every array
is close to its limit, so choose any `J_1` such values.

For `q>1`, first choose `S_1` so that the inner `(q-1)`-fold limit for each
`x_1 in S_1` is within `epsilon/2` of the outer limit.  This produces only
finitely many inner arrays.  Apply the simultaneous induction hypothesis to
them to choose common `S_2,...,S_q` whose rectangular averages are within
`epsilon/2` of their inner limits.  Averaging over `S_1` and using the
triangle inequality proves (2.3).  Appending finitely many original arrays
changes only the finite family carried through the induction.  QED.

Apply Lemma 2.1 in the precise grouped order which defines the retained
scalar `G_d`.  With the finite proper-face tests appended to the family, it
gives rectangles `A_1,...,A_d,B_1,...,B_d` for which

```text
Re Avg F_d >=G_d-epsilon.                            (2.4)
```

Lemma 1.1 then gives the same lower bound for the coupled physical mean.
Since R-749 supplies `G_d>=c_*>0` for all large `d`, one obtains a positive
coupled mean at every fixed depth, on a rectangle rebuilt for that depth.

The ordinary pairwise-separation requirements at this fixed depth may be
included among the tail choices.  There are only finitely many partial
word differences.  When a new old-row index moves, every noncancelled new
digit difference escapes by the marked-row separation; a cancelled digit
reduces to an already checked partial word.  Thus the finite rectangle can
be chosen so that every displayed finite graph tuple is pairwise separated
and the fixed finite proper-face catalogue is accurate.

This last paragraph does **not** assert the all-depth R-730 signed-gap
multiplicity on the rebuilt rectangles.  That theorem uses one recursively
chosen infinite scale sequence, not merely finitely many separation tests.

### 2.1 A block-rich R-425 realization at finite resolution

The single R-425 diagonal itself causes no fixed-depth obstruction.  At
stage `k`, choose the rectangle after the first `k` one-level determining
tests and the current fixed-depth catalogue have been frozen.  Enumerate
all pairs in its finitely many sets `A_j times B_j` as a finite block of the
amplified row.  Choose the next block beyond all previous old-row indices,
with error at most `2^(-k)`.

Every element of the `k`-th block then satisfies the first `k` determining
tests for the R-425 deleted conditional square, so concatenating the blocks
is one ordinary one-`T` realization of that square.  It contains the finite
coupled rectangles needed at every separately requested depth.  What it
does not contain is a selection of one prefix

```text
m_1,...,m_d                                           (2.5)
```

which simultaneously comes from the rectangles for all growing depths and
obeys the one-sequence R-730 recursion.  The block construction restarts
the early levels.

---

## 3. What would make the fusion valid

The clean missing condition is projective compatibility, not another
finite Fubini identity.

Let `T_d` be a finite or countable set of legal coupled prefixes of length
`d`, with prefix maps `pi_d:T_(d+1)->T_d`.  Suppose there are probability
measures `nu_d` such that

```text
(pi_d)_*nu_(d+1)=nu_d                                (3.1)
```

and all prefixes in their support satisfy the same frozen R-730 hierarchy
and proper-face catalogue.  Consistency gives a countably additive
probability `nu` on infinite natural branches.

### Proposition 3.1 (tight projective CEPM selects DER)

Assume `|K_d|<=B`, and for a constant `c>0` and infinitely many `d`,

```text
int Re K_d dnu_d>=c.                                 (3.2)
```

Then a `nu`-positive set of branches satisfies

```text
Re K_d>=c/2                                          (3.3)
```

for infinitely many of those depths.  In particular one compatible legal
branch has direct endpoint response along an infinite subsequence.

#### Proof

For

```text
E_d={Re K_d>=c/2},
```

the elementary bound used in R-753 gives

```text
nu(E_d)>=c/(2B-c)=:alpha>0.                          (3.4)
```

Indeed the mean is at most `B nu(E_d)+(c/2)(1-nu(E_d))`.
For every `D`,

```text
nu(union_(d>=D) E_d)>=sup_(d>=D)nu(E_d)>=alpha
```

along the infinite selected set of depths.  Continuity from above yields

```text
nu(limsup_d E_d)>=alpha.                             (3.5)
```

QED.

The word **tight** in the proposition means that (3.1) is an honest
countably additive law on natural prefixes.  A finitely additive mean at a
nonprincipal point of `beta N` does not qualify.  Lemma 2.1 gives separate
finite measures at each depth, but it gives neither (3.1) nor tightness of
their first-prefix marginals.

One sufficient fusion target is a nested finitely branching legal tree on
which the depthwise rectangular measures can be chosen with compatible
marginals and (3.2).  A stronger, often easier-to-use target is a uniform
prefix extension estimate: after every prefix in a positive-mass subtree,
the conditional mean of every sufficiently late selected endpoint remains
at least `c`.  Ionescu--Tulcea followed by Proposition 3.1 would then close
the gate.  No registered endpoint identity supplies either form.

---

## 4. Exact noncompact fusion stress

Let the legal parameter space consist, even maximally generously, of every
strictly increasing natural branch

```text
m_1<m_2<... .                                         (4.1)
```

Define the bounded depth-`d` scalar by (0.4):

```text
H_d(m_1,...,m_d)=1_(m_1>=d).                         (4.2)
```

### Lemma 4.1 (rebuilt rectangles without a branch)

For every depth `d`, tail threshold `R`, and prescribed finite box sizes,
there is an all-legal product box beyond `R` on which `H_d=1`.  Yet every
infinite natural branch satisfies

```text
lim_(d->infinity)H_d(m_1,...,m_d)=0.                 (4.3)
```

#### Proof

Choose the first-coordinate set above `max(R,d)` and choose each later
finite set successively above the preceding one.  Every product tuple is
strictly increasing and has `H_d=1`.  On an infinite branch the natural
number `m_1` is fixed, and (4.2) vanishes whenever `d>m_1`.  QED.

Thus even fixed-depth means equal to one, on arbitrarily late all-legal
boxes, do not imply a compatible positive branch.  This is precisely the
noncompact first-prefix escape which a fusion lemma must forbid.

### Lemma 4.2 (invariant means fake the missing compactness)

Let `M` be any free mean on `N` which assigns value one to every cofinite
set; in particular `M` may be a shift-invariant Banach mean.  Then

```text
M_(m_1)...M_(m_d) H_d=1                             (4.4)
```

for every `d`.  On the other hand, for every countably additive
probability `nu` on natural infinite branches,

```text
int H_d dnu=nu(m_1>=d)->0.                           (4.5)
```

#### Proof

The set `{m_1>=d}` is cofinite, proving (4.4).  Under a countably additive
law, the decreasing events `{m_1>=d}` have empty intersection because
`m_1` is a finite natural number.  Continuity from above proves (4.5).
QED.

Hence an invariant mean can prove a formal positive endpoint mean at every
depth while being incapable of selecting a physical hierarchy.  Adding
stationarity to that mean does not repair countable additivity.

---

## 5. Literal one-`T` majority realization of the stress

The array (4.2) is not merely a sign-changing abstract matrix.  It can be
inserted into the exact Bernoulli majority kernel already mandatory in
R-749/R-751.

Let `T` be the two-sided fair Bernoulli shift.  For an odd `N`, allocate
pairwise disjoint coordinate blocks

```text
X_(w,j),        1<=w<=N,  j in J,                   (5.1)
```

where the countable label set `J` contains distinct symbols for every pair
needed below.  Put

```text
S_j=sum_w X_(w,j),
v_j=N^(-1/2)S_j,
L_j=sign(S_j),
P_j=E(.|sigma(L_j)).                                 (5.2)
```

Permutation symmetry gives

```text
P_jX_(w,j)=beta_N L_j,
beta_N=E|S_j|/N,
c_N=E|S_j|/sqrt(N),                                 (5.3)

e_N(j,k)
 :=||P_jv_k||_2^2
   -N^(-1)sum_w||P_jX_(w,k)||_2^2
 =c_N^2(1-1/N) 1_(j=k).                             (5.4)
```

For each `(d,m_1)`, choose two label symbols

```text
j(d,m_1), k(d,m_1)
```

equal when `m_1>=d` and distinct otherwise.  Then the literal one-`T`
moving-reader scalar is

```text
e_N(j(d,m_1),k(d,m_1))
 =c_N^2(1-1/N) H_d(m_1,...,m_d).                    (5.5)
```

The synchronized grouped reader always uses `j=k` and therefore retains
the positive off-word value `c_N^2(1-1/N)`.  Every coordinate in (5.1) is
a power of one Bernoulli generator; the label is binary, self-generated,
and has atoms of mass `1/2`.

Equation (5.5) is intentionally scoped.  The rule selecting `j` and `k`
has not been derived from the R-425 constant-history coordinates.  The
Bernoulli system is mixing of all orders.  The construction proves only
that literal one-`T` origin, stationarity, a finite self-generated label,
off-word positivity, per-depth late legal boxes, and invariant means do not
by themselves supply projective fusion.  It is neither an AFS counterexample
nor a multiple-mixing counterexample.

---

## 6. Exact handoff

The endpoint ledger is now

```text
finite same-T grouped/interleaved scalar identity (1.7);       PROVED

ordered grouped limit
 -> arbitrarily late fixed-depth coupled rectangles (2.4);    PROVED

fixed-depth rectangles
 -> one compatible infinite R-730 hierarchy;                  CLOSED NO
                                                               as a soft
                                                               compactness
                                                               implication

tight projectively consistent endpoint means
 -> one compatible branch with DER infinitely often;          PROVED

nonproduct R-425 graph origin
 -> tight projective endpoint means / uniform-prefix extension; OPEN

origin-sensitive CEPM or direct DER;                            OPEN.
```

One short useful assertion for this rectangle-fusion route is therefore:

> **Endpoint fusion lemma.**  The positive fixed-depth R-749 rectangular
> endpoint measures can be chosen on one nested R-730 legal tree with
> countably additive, compatible prefix marginals and a uniform positive
> endpoint mean at infinitely many depths.

Alternatively, a response-specific uniform-prefix extension estimate which
constructs such marginals is a stronger sufficient condition.  A free
invariant mean is insufficient, and rebuilding the rectangle after the
moving label is known is insufficient.  This fusion statement is one
origin-sensitive sufficient completion of `CEPM`; a different direct
triangular `DER` argument could bypass it.  Neither route has been proved
here.
