# R-789: one cofinal graph sequence reduces exactly to the full-top square core

## 0. Verdict

The common-sequence four-replica certificate of R-788 is genuine provenance,
but it does not create an additional limiting identity.  For every graph
cluster

```text
kappa_j=(id,Gamma_j)_*mu -> kappa,                 (0.1)
```

every finite anchor-relative power `kappa^[s]` is automatically an iterated
limit of `s` rows of that same sequence.  A nested diagonal can retain the
same-sequence origin and make all noncommon graph times mutually separated.
Thus the four-replica certificate is not an extra compactness, productness
or Schatten hypothesis; after the graph limits are taken it records exactly
`kappa^[4]` and nothing stronger.

All proper-marginal information can also be exhausted exactly.  If
`P_top` is the full Hoeffding projection on the `r-1` remote coordinates,
then

```text
QF=int F dnu + QP_top F.                           (0.2)
```

Every nonconstant proper-coordinate Hoeffding component is killed by the
product proper faces.  Write

```text
R=QP_top,
c_(d,x)=int A_(d,x)dnu,
h_(d,x)=P_top A_(d,x),
r_(d,x)=R h_(d,x).                                 (0.3)
```

The complete centered leaf square is then exactly

```text
Y_(d,x)=2 Re(conjugate(c_(d,x)) r_(d,x))
          +|r_(d,x)|^2-||r_(d,x)||_2^2.           (0.4)
```

Consequently the R-788 minimal gate is equivalent, without any loss or new
hypothesis, to decay of the Cantor average of the pure graph-origin top
polynomial (0.4).  Equivalently, it is decay of its common-anchor
four-replica covariance defect.  No proper-face summand remains to be killed.

This is a genuine reduction in that it proves the same-sequence
relative-power certificate automatic and removes every lower Hoeffding
sector.  The final equivalence itself is a normal-form restatement of the
surviving full-top term: it does not lower its arity, prove a new estimate or
make the R-788 gate analytically easier.

At finite graph rows this defect is a separated correlation of four complete
remote replicas and, after expanding an elementary two-endpoint full-top
rectangle, eight endpoint groups containing every remote role.  Rerooting
changes the common anchor; it does not delete a group or an original role.
The least-bad-order hypothesis controls proper original faces, not this
higher-arity connected top.

Therefore no derivation of `||b_d||_2->0` from the stated premises alone is
obtained.  The exact implication left after (0.1)--(0.4) is the already open
full-top assertion:

```text
one graph-origin top channel R from one fixed cofinal sequence
 -> Cantor average of its complete square polynomial tends to zero. (0.5)
```

R-787's grouped endpoint-product condition is a sufficient release, but its
coefficient is `||Q[fU^n g]||_2^2`; proving that condition is already control
of the same top channel.  Invoking it here would be circular.

A finite `Z/3Z` secret-sharing joining below shows that product proper faces,
Markovness, invariance and the four-relative-power algebra allow a nonzero
pure-top square barycenter.  It has identity marginal actions and no cofinal
separated graph origin, so it is only an exact limit-level implication
stress, not a dynamical counterexample.

The sharpened gate is
`G_same-sequence-Cantor-top-square-factorization`.  It is precisely the
minimal R-788 averaged gate written after proper-face exhaustion.  It remains
open.  No compactness premise is added, and no universal multiple-mixing
theorem or counterexample is claimed.

---

## 1. Same-sequence relative powers are automatic

Retain the R-788 notation.  Thus

```text
Gamma_j(x)=(T^(n_(1,j))x,...,T^(n_(r-1,j))x),
(id,Gamma_j)_*mu -> kappa,
(QF)(z)=int F(a)kappa_z(da).                       (1.1)
```

For `s>=1`, let

```text
kappa^[s](dz,da_1,...,da_s)
 =mu(dz) product_(v=1)^s kappa_z(da_v).            (1.2)
```

### Proposition 1.1 (same-sequence relative-power lemma)

For every finite bounded tensor catalogue there is one nested selection of
indices from the original sequence such that

```text
(x,Gamma_(j_(1,l))(x),...,Gamma_(j_(s,l))(x))_*mu
 ->kappa^[s].                                      (1.3)
```

The indices can be selected so that all graph times belonging to different
nonanchor coordinates and different selected rows are mutually separated.

**Proof.**  It is enough first to test a product

```text
phi(z) product_(v=1)^s F_v(a_v).                   (1.4)
```

For fixed `j_1,...,j_(s-1)`, graph convergence applied with the bounded
source test

```text
phi(x) product_(v<s)F_v(Gamma_(j_v)(x))            (1.5)
```

gives

```text
lim_(j_s) int phi(x)product_(v<=s)F_v(Gamma_(j_v)(x))dmu
 =int phi(x)product_(v<s)F_v(Gamma_(j_v)(x))QF_s(x)dmu.
                                                               (1.6)
```

Repeat for `j_(s-1),...,j_1`.  The resulting iterated limit is

```text
int phi(z) product_(v=1)^s QF_v(z)dmu(z),           (1.7)
```

which is the integral of (1.4) under (1.2).  Finite tensor linearity and
bounded approximation give the prescribed catalogue.  Diagonalize over a
countable determining algebra if a full weak joining limit is desired.

At every nested choice, only finitely many old graph times have been fixed.
Every nonanchor track escapes in absolute value and every within-row gap
escapes by the original pairwise-separation assumption.  The next index can
therefore be chosen beyond the current approximation threshold and away
from all old times.  Adding this finite list of inequalities to the usual
nested diagonal proves the last statement.  QED.

For endpoint-shifted leaf tests, first freeze the finite depth `d` and its
finite offsets, then make the graph-time separation threshold larger than
those offsets.  A final diagonal in `d` retains full signed separation of
the expanded physical times.  This respects the legal order

```text
leaf catalogue fixed -> graph rows selected.                  (1.8)
```

Proposition 1.1 proves the R-788 origin certificate, but does not permit an
exchange of the later `d` limit with the nested graph limits.  In particular,
it supplies no uniform strong convergence on the growing Cantor catalogue.

---

## 2. Exact proper-face exhaustion

Let the remote coordinate set be `J={1,...,r-1}` and
`nu=mu^(tensor J)`.  Write the ordinary Hoeffding decomposition

```text
F=int Fdnu +sum_(empty!=I subset J)F_I,             (2.1)
```

where `F_I` depends only on the coordinates in `I` and has zero conditional
mean after integrating any active coordinate.  Let `P_top F=F_J`.

### Proposition 2.1 (top-channel normal form)

If every proper coordinate marginal of `kappa` is product, then

```text
QF_I=0                   for empty!=I proper_subset J,
QF=int Fdnu+QP_topF.                              (2.2)
```

**Proof.**  The marginal on the source coordinate together with the remote
coordinates in `I` is a proper marginal of the original `r`-joining.  It is
therefore `mu tensor mu^(tensor I)`.  Conditional expectation of `F_I`
onto the source equals its integral, which is zero.  Summing (2.1) proves
(2.2).  QED.

Put

```text
R=QP_top.                                           (2.3)
```

The range of `R` is centered because `Q` preserves integrals.  For every
R-788 leaf input `A_(d,x)`, definitions (0.3) therefore give

```text
QA_(d,x)=c_(d,x)+r_(d,x),       int r_(d,x)dmu=0.  (2.4)
```

Expanding the centered modulus square proves (0.4).  This equality includes
the linear constant/top interference and the quadratic top square.  It is
not legitimate to keep only the latter unless `c_(d,x)=0` has been proved
for the actual payload.

This is the maximal consequence of the proper original faces at the
conditional-operator level.  They remove every lower Hoeffding sector and
leave the unrestricted graph-origin full-top channel `R`.

---

## 3. Three exactly equivalent forms of the minimal gate

Let

```text
P_(d,x)=2 Re(conjugate(c_(d,x))r_(d,x))
          +S(r_(d,x)),
S(r)=|r|^2-||r||_2^2.                              (3.1)
```

By Proposition 2.1, `P_(d,x)=Y_(d,x)`.  Hence the following three statements
are exactly equivalent for the fixed R-788 data.

1. **Barycenter decay**

   ```text
   ||b_d||_2 ->0.                                  (3.2)
   ```

2. **Top-polynomial decay**

   ```text
   ||N_d^(-1)sum_(x in W_(d-1))P_(d,x)||_2 ->0.    (3.3)
   ```

3. **Averaged common-anchor defect decay**

   ```text
   N_d^(-2)sum_(x,y)
    [int |c_(d,x)+r_(d,x)|^2 |c_(d,y)+r_(d,y)|^2dmu
     -alpha_(d,x)alpha_(d,y)] ->0,                 (3.4)

   alpha_(d,x)=||c_(d,x)+r_(d,x)||_2^2.
   ```

Indeed the expression in (3.4) is

```text
N_d^(-2)sum_(x,y)<Y_(d,x),Y_(d,y)>=||b_d||_2^2.   (3.5)
```

Proposition 1.1 spatializes the first term in (3.4) as the nested limit of
four rows of the one fixed graph sequence.  The disconnected product in
(3.4) is the product of the corresponding two-row limits.  Thus (3.4) is
also exactly the R-788 minimal same-sequence four-replica statement.

Equations (3.2)--(3.5) prove an equivalence, not a decay theorem.  After
Proposition 2.1 there is no surviving proper-face term to which lower-order
mixing can be applied.

---

## 4. Finite graph spatialization retains the whole top

Take one elementary rectangular full-top term of a leaf payload.  Each
`A_(d,x)` contains two endpoint groups, at shifts `x` and `C_d-x`, and every
group contains every one of the `r-1` remote roles.  The product in (3.4)
uses

```text
A_x, conjugate(A_x), A_y, conjugate(A_y),          (4.1)
```

on four conditional graph rows.  Its full rectangular expansion therefore
has eight endpoint groups and `8(r-1)` original single-coordinate
occurrences before coincidences are collected.

For two independent Cantor addresses, the four endpoint shifts are pairwise
separated almost surely.  Proposition 1.1 lets the four base graph rows be
chosen after the fixed finite leaf catalogue, so every remaining cross-row
and cross-role time can also be made separated.  This produces a legal
high-arity separated correlation, not a proper face.

At a finite depth the diagonal address pairs `x=y` have Cantor-pair mass
`1/N_d`; their uniformly bounded contribution is `O(1/N_d)`.  More
generally, for every fixed `L` the pairs with `|x-y|<=L` have mass
`O_L(1/N_d)`.  Literal repeated times in those exceptional monomials must
be grouped rather than called separated.  Removing this vanishing part
leaves the fully separated cross table described above.

Deleting an original remote role would indeed annihilate its full Hoeffding
factor, but no such deletion occurs in (4.1).  Deleting one conditional
replica would change a square or the product of squares.  Rerooting at the
common source only subtracts one time from all occurrences; it preserves the
incidence and the arity.  Thus none of these bookkeeping operations invokes
the product proper marginals a second time.

At a least possibly bad order `r`, the induction hypothesis controls
correlations with fewer than `r` original roles.  It does not factor an
`8(r-1)`-occurrence connected top.  Calling all four rows members of the same
sequence does not lower this occurrence count.

This is the exact type obstruction.  A proof of (3.4) must use a new
same-sequence top factorization before the graph WOT split; ordinary
proper-face mixing has already been exhausted in Proposition 2.1.

---

## 5. Exact limit-level full-top stress

The following finite coupling checks that no algebraic consequence of
proper faces, Markovness and relative powers kills (3.4).

Let every role alphabet be `Z/3Z`.  Choose `A,B` independently uniform and
put

```text
Z=A+B mod 3.                                        (5.1)
```

The three-role law of `(Z,A,B)` has every proper role marginal product.  Let
all marginal actions be the identity and let

```text
(QF)(z)=E[F(A,B)|Z=z].                              (5.2)
```

This is a positive unital Markov operator and it intertwines the identity
actions.  Put

```text
h(0)=2,        h(1)=h(2)=-1,
F(a,b)=h(a+b).                                      (5.3)
```

Every row and column mean of `F` is zero, so `F=P_topF`, while

```text
QF=h(Z),
int|QF|^2=2,
S(QF)=|h(Z)|^2-2=h(Z).                             (5.4)
```

Choose the symmetric endpoint tensor

```text
xi=(1 tensor F+F tensor 1)/2.                      (5.5)
```

Since the actions are the identity,

```text
A_(d,x)^xi=F,
Y_(d,x)=h(Z),
b_d=h(Z),                 ||b_d||_2^2=2            (5.6)
```

at every depth.  The four-relative-power identity is exact and

```text
int|QF|^4-(int|QF|^2)^2=6-4=2.                    (5.7)
```

This stress realizes precisely the pure-top polynomial left by Proposition
2.1.  Its identity actions are nonmixing, and it is not a cluster of one
pairwise-separated cofinal graph sequence.  It therefore refutes only a
limit-level algebraic/proper-face derivation of (3.4); it is not a
graph-origin or multiple-mixing counterexample.

---

## 6. Relation to the known grouped-face core

On the relative square of the joining, R-787 computes the grouped endpoint
coefficient

```text
int F W^nG d rho_A=||Q[fU^n g]||_2^2.              (6.1)
```

If this grouped endpoint marginal converges to product on the determining
catalogue, the centered elementary top square vanishes (and the more general
polarized response receives the stated Host--Assani localization).  This is
a valid sufficient route.

But (6.1) is already a norm square of the same full-top conditional channel.
The arithmetic escape of `n`, the original product proper faces and the
same-sequence relative-power lemma do not make it zero.  Assuming grouped
productness in order to prove (3.4) therefore assumes a theorem-strength
release of the object isolated in Proposition 2.1.

The exact current implication is

```text
fixed cofinal graph origin + proper faces
 -> one covariant graph-origin top channel R;                  PROVED

R + complete Cantor endpoint geometry
 -> one of the equivalent decays (3.2)--(3.4);                 OPEN.
```

This is the `G_same-sequence-Cantor-top-square-factorization` gate.  It is
the R-788 minimal gate after all automatic same-sequence and proper-face
consequences have been used.  No additional compactness, spectral
regularity, grouped productness or uniform mixing rate is inserted.

Accordingly R-789 should be registered as a type-exhaustion/equivalence
audit, not as closure of an analytic gate.  Its new proved content is
Propositions 1.1 and 2.1; equations (3.2)--(3.4) identify, rather than solve,
the remaining core.

---

## 7. Final ledger

```text
one graph cluster from one fixed sequence
 -> every finite common-anchor relative power from that sequence; PROVED

nested diagonal
 -> base graph-row cross-time separation;                       PROVED

proper original marginals
 -> Q=int(.)+QP_top;                                            PROVED

complete centered leaf square
 -> top polynomial (0.4);                                       PROVED

R-788 minimal averaged gate
 <-> barycenter/top-polynomial/four-replica defect (3.2)--(3.4); PROVED

four common-sequence rows
 -> a deleted original role / lower-order proper face;           FALSE

automatic relative-power formula (1.3), after the WOT limits
 -> an extra algebraic identity beyond kappa^[4];                 FALSE

grouped endpoint product
 -> a sufficient top release;                                  PROVED R-787

fixed cofinal graph-origin top channel
 -> G_same-sequence-Cantor-top-square-factorization;             OPEN.
```

No universal multiple-mixing theorem and no dynamical counterexample is
obtained.

## Pinned input and unpinned comparison

```text
r788_strict_cofinal_two_leaf_product_gate.md
```

Section 6 also compares with
`r787_cantor_common_secret_spectral_attack.md`; that report is not pinned in
the R-789 bundle while its independent audit is still active.
