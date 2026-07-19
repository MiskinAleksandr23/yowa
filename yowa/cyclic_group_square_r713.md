# R-713 — the cyclic group-square obstruction

## 0. Verdict

A nonabelian finite-group graph law can satisfy the complete **local**
proper-role and rematched split-cut tests while carrying an entangled
matrix-coefficient response.  It cannot be the hard base law of the full
recursively proper ordered square.

Let `G` be a finite group with uniform law and, for fixed `r>=3`, let
`lambda_G` be the law of

```text
(g_0,g_1,...,g_(r-1)),
g_1,...,g_(r-1) iid uniform,
g_0=g_1 g_2 ... g_(r-1).                            (0.1)
```

Suppose a law `eta` on an `r by r` array `(X_(a,i))` has all three
properties below.

1. Every row has law `lambda_G`, with column `0` as target.
2. Every column has law `lambda_G`, with row `0` as target.
3. The remote columns `i=1,...,r-1` are independent copies of
   `lambda_G`.

Then `G` is abelian.  Consequently the `D8` graph law cannot occupy the
base and every row/column face of the depth-two ordered hierarchy.  This
rejects the proposed `D8 x Z2` construction only as a **full cyclic
hierarchy**.  Its local fair-cube split-cut and matrix-product calculations
remain meaningful stresses for any exposure argument which omits the
oldest-role recycling identity.

There is also a robust probability version.  If the interior block is
within total variation `delta` of iid uniform and the `2r` row/column group
equations have respective failure probabilities `epsilon_l`, then

```text
q_(G,r) <= delta + sum_l epsilon_l,                 (0.2)
```

where `q_(G,r)` is the iid probability that row-major and column-major
products of an `(r-1) by (r-1)` uniform group matrix disagree.  For
`G=D8,r=3`,

```text
q_(D8,3)=3/8.                                       (0.3)
```

Thus an approximate `D8` cyclic square must pay a fixed defect.  This is a
hard-group endpoint theorem, not yet the soft quadratic-exposure theorem
needed for the original mixing problem.

---

## 1. Properness of the group graph

The law (0.1) has uniform product marginal on every proper role family.
If the target is omitted this is immediate.  If the target is retained and
some remote role `k` is omitted, then, after all displayed group values are
fixed, the equation

```text
g_0=g_1...g_(k-1) g_k g_(k+1)...g_(r-1)            (1.1)
```

has exactly one solution for `g_k`.  Uniform counting therefore gives the
product marginal.  Omitting further roles only averages this same uniform
law.

This explains why a group graph passes all proper-role tests even when the
group is nonabelian.  The obstruction below needs two chronological
orientations in one common law.

---

## 2. The exact square theorem

### Theorem 2.1

If `eta` satisfies properties 1--3 of Section 0, then `G` is abelian.

### Proof

Write the interior entries as

```text
Y_(a,i)=X_(a,i),       1<=a,i<=r-1.                 (2.1)
```

By property 3, the remote columns are independent.  Inside each such
column, its remote rows form a proper marginal of `lambda_G` and hence are
independent uniform by Section 1.  Therefore all `(r-1)^2` variables in
`Y` are iid uniform on `G`.

The nonzero rows determine the left boundary:

```text
X_(a,0)=product_(i=1)^(r-1) Y_(a,i),
                                      1<=a<=r-1.    (2.2)
```

The nonzero columns determine the top boundary:

```text
X_(0,i)=product_(a=1)^(r-1) Y_(a,i),
                                      1<=i<=r-1.    (2.3)
```

The target row and target column now compute the same corner in two ways:

```text
X_(0,0)
 =product_(i=1)^(r-1) product_(a=1)^(r-1)Y_(a,i)
 =product_(a=1)^(r-1) product_(i=1)^(r-1)Y_(a,i).   (2.4)
```

The first expression is column-major and the second row-major, with the
displayed orders fixed.  Since the iid interior has full support, (2.4)
holds for every deterministic interior matrix.  Set all entries to the
identity except

```text
Y_(1,2)=u,       Y_(2,1)=v.                         (2.5)
```

Then (2.4) reads `vu=uv`.  The elements `u,v` were arbitrary, so `G` is
abelian.  QED.

Only depth two is used.  No limiting operation is exchanged: in the actual
ordered hierarchy every displayed row and column is a literal face, while
proper oldest-role slabs give property 3.

### Corollary 2.2 (`D8` local/full firewall)

The signed-permutation group `D8` is nonabelian, so its hard multiplication
law admits no `eta` satisfying 1--3.  In particular, taking independent
`D8` graph laws at each address word gives all internal address faces and
proper role marginals, but its oldest-role face is the fair product cube,
not the preceding nonproduct group graph.  The missing face is exactly the
one detected by (2.4).

---

## 3. Robust form

For an interior matrix `y in G^((r-1)^2)`, define

```text
R(y)=product_(a=1)^(r-1) product_(i=1)^(r-1)y_(a,i),
C(y)=product_(i=1)^(r-1) product_(a=1)^(r-1)y_(a,i),

q_(G,r)=P_iid(R(Y)!=C(Y)).                          (3.1)
```

### Proposition 3.1

Let an arbitrary array law have interior marginal `nu` satisfying

```text
d_TV(nu,Unif(G)^((r-1)^2))<=delta.                  (3.2)
```

Let `E_l` be the failure event for each of the `r` row equations and `r`
column equations, and put `P(E_l)<=epsilon_l`.  Then (0.2) holds.

### Proof

If no line equation fails, the boundary substitutions (2.2)--(2.4) are
valid and force `R(Y)=C(Y)`.  Hence

```text
P_nu(R(Y)!=C(Y))<=P(union_l E_l)<=sum_l epsilon_l.  (3.3)
```

Total variation changes the probability of the interior event
`{R!=C}` by at most `delta`, which proves (0.2).  QED.

For every nonabelian finite group and fixed `r>=3`, `q_(G,r)>0`: the event
that all entries except the two in (2.5) are the identity and that `u,v` do
not commute has positive iid probability.  The explicit lower bound is

```text
q_(G,r)>=|G|^(-((r-1)^2-2))
          P_(u,v iid uniform)(uv!=vu).              (3.4)
```

When `r=3`, cancellation in the four-entry square shows that `R=C` exactly
when the two crossing entries commute.  The commuting probability of a
uniform pair in a finite group is `k(G)/|G|`, where `k(G)` is the number of
conjugacy classes.  The dihedral group `D8` has five conjugacy classes, so

```text
P(commute)=5/8,             q_(D8,3)=3/8.           (3.5)
```

---

## 4. Relation to the live exposure problem

The two-dimensional irrep of `D8` produces a unit open matrix-product
remote vector with role-projective norm `2^((r-2)/2)`.  Theorem 2.1 shows
why this entanglement cannot simply be recycled through the true ordered
square: cyclic row/column consistency forces the underlying hard group to
be abelian, and finite abelian groups have only one-dimensional complex
irreducible representations.

This does not yet prove that an arbitrary positive high-density soft law
has a near-unit rank-one branch.  A soft law need not be close to any hard
finite-group graph, and the normalized crossed response does not currently
control either `delta` or the line defects in Proposition 3.1.  The next
bridge must turn a large physical quadratic response into one of those
defects or prove an analogous operator-valued commutator gap.

The exact checker `verify_r713_cyclic_group_square.py` enumerates `D8` as
signed permutation matrices, checks the group and its five conjugacy
classes, exhausts all `8^4` interiors at `r=3`, and verifies the robust
union-bound ledger on exact rational test values.

**Status.** Exact hard cyclic obstruction proved; soft exposure and the
original arbitrary signed mixing implication remain open.
