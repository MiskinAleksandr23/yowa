# R-892: hostile audit of the R-888 Ramsey almost-mixing packet attack

## 0. Verdict

**PASS / THE BERGELSON--ZELADA TYPE IS CORRECT / THE NATURAL PACKET
DIRECTIONS ARE DEGENERATE / THE CONDITIONAL ADMISSIBILIZATION GATE IS
SUFFICIENT BUT OPEN.**

R-888 correctly rules out a tempting shortcut.  A crossed literal
`s`-packet Gram is a `2s`-point correlation, so after rooting it lives in
`Z^(2s-1)` and the Bergelson--Zelada good set is
`tilde-Sigma^*_(2s-1)`.  Such a star set is guaranteed to meet sums of
`2s-1` coordinatewise admissible direction sequences.  The packet surface is
naturally parametrized by only two row indices, and in its exact decomposition
one direction has `s` repeated coordinates while the other has `s-1` constant
zero coordinates.  Neither direction is admissible.

The report also keeps the decisive logical qualification: checking the two
natural directions does **not** prove that the entire bad packet surface lacks
some more subtly embedded admissible `tilde-Sigma_(2s-1)` set.  Producing such
a set from a strict tail is precisely the new open gate
`G_Ramsey-packet-admissibilization(s)`.  If that gate were proved, the
Bergelson--Zelada theorem would contradict it.  R-888 does not claim that the
gate, any `G_s`, or the universal multiple-mixing implication is proved.

This audit independently supplies two routine points that are implicit in
R-888 and confirms that they cause no gap:

* The published theorem is stated for measurable-set readers, while packet
  Grams use fixed bounded complex readers.  Theorem 3.1(ii), multilinearity,
  simple-function approximation and a uniform `L1` telescoping bound extend
  the same `tilde-Sigma^*` conclusion to those bounded readers.
* With one left row `i` frozen, currying that packet into the root reader makes
  the remaining `s`-coordinate row sequence one admissible direction.  It
  still supplies only one direction, not the `s` summand directions required
  by `tilde-Sigma_s`; varying `i` makes the curried root reader move.  Thus the
  fixed-slice observation does not release the gate.

No repair to the frozen R-888 files is required.

---

## 1. Frozen boundary and primary-source comparison

The primary manifest
`ramsey_almost_mixing_packet_attack_r888.sha256` has SHA-256

```text
abc3f28515a50096bcb418d7154399bb9d389b6591221d2e9355e7f0f7314e71.
```

It freezes

```text
73c8908d343a04aa64eb9f39b9bbca8c073d69f159556e34da201ecc28d1e6ed
  r888_ramsey_almost_mixing_packet_attack.md

0d3b8cd9f08a40c50471bd8d60eb8f1dc43e30765bcc5f861f0af25401ca48ed
  verify_r888_ramsey_almost_mixing_packet_attack.py
```

and pins the audited R-870/R-875 route and the R-881 dependency audit.  The
manifest, `py_compile`, and primary checker all pass.

The theorem typing was compared directly with V. Bergelson and R. Zelada,
*Strongly mixing systems are almost strongly mixing of all orders*, Ergodic
Theory Dynam. Systems **44** (2024), 1489--1530,
DOI `10.1017/etds.2023.63`, and with arXiv:`2010.06146v2`.  The exact relevant
items are Definitions 1.7--1.9 and 1.19, Remark 1.20, Theorem 1.21 = Theorem
3.1, Definition 5.6, and Corollary 5.9.  The arXiv v2 source retrieved for this
audit had `main.tex` SHA-256
`2e1aacf827332fe0fabff8b0b3426626af6c73da2ee64229cf574f39adfb9b5c`.

The source confirms all theorem and corollary numbers used by R-888.

---

## 2. Exact `tilde-Sigma` type: rank, ambient dimension, and directions

For `E subset G^d`, a `tilde-Sigma_m` set has the form

```text
{v^(1)_(k_1)+...+v^(m)_(k_m): k_1<...<k_m}.              (2.1)
```

For each summand position `r=1,...,m`, the vector sequence

```text
v^(r)_k=(v^(r)_(k,1),...,v^(r)_(k,d)) in G^d             (2.2)
```

must satisfy

```text
v^(r)_(k,t) ->infinity                         for every t,
v^(r)_(k,t)-v^(r)_(k,u) ->infinity             for t!=u. (2.3)
```

Here escape means leaving every finite subset of `G`; for `G=Z`, either sign
is allowed.  Equivalently, when the data are transposed as `d` sequences in
`G^m`, those `d` sequences are non-degenerated and essentially distinct in
every summand position.

There are two independent integers in this typing:

* `d` is the ambient correlation dimension, the number of non-root readers;
* `m` is the Ramsey sum rank, the number of summand positions and ordered
  indices `k_1<...<k_m`.

The definition does not require linear independence of the `m` direction
sequences or a cross-position condition between `v^(r)` and `v^(r')`.
Admissibility is the coordinatewise escape and pairwise coordinate separation
inside each fixed summand position.

For an `(ell+1)`-point correlation, Theorem 3.1 gives a
`tilde-Sigma^*_ell` good set in `G^ell`.  Thus a crossed `s`-packet Gram has

```text
ell=d=m=2s-1.                                             (2.4)
```

R-888's phrases “`2s-1` directions” and “in `Z^(2s-1)`” therefore have the
right, distinct meanings.  Its use of “independent” refers to the ordered
summand indices, not to an unstated linear-independence hypothesis.

Corollary 5.9 also matches the report exactly: every
`tilde-Sigma^*_m subset G^d` has uniform density one in the authors' sense,
namely upper density `1` along every Foelner sequence.

---

## 3. Independent reconstruction of the packet-pair surface

Let

```text
xi_j=d_0^(-1) product_(a=1)^s U^(n_(a,j)) phi_a,
d_0=product_a ||phi_a||_2.                                (3.1)
```

For two rows `i<k`, root the crossed Gram at the left role `r`.  Order the
other left roles first and all right roles second.  Its `2s-1` time vector is

```text
g_r(i,k)=
 (n_(a,i)-n_(r,i): a!=r;
  n_(1,k)-n_(r,i),...,n_(s,k)-n_(r,i)).                  (3.2)
```

It has the exact two-row decomposition

```text
p^(r)_i=
 (n_(a,i)-n_(r,i): a!=r;
  -n_(r,i),...,-n_(r,i)),                                (3.3)
                         s repeated final coordinates

q_k=(0,...,0;
     n_(1,k),...,n_(s,k)),                               (3.4)
     s-1 initial zeros

g_r(i,k)=p^(r)_i+q_k.                                    (3.5)
```

Full physical separation makes the complete configurations in (3.2)
pairwise separated.  It does not fix (2.3): the last `s` coordinates of
`p^(r)_i` have zero mutual differences, and the first `s-1` coordinates of
`q_k` do not escape zero.

For `s=2`, `r=1`, and `(n_(1,j),n_(2,j))=(a_j,b_j)`, this is exactly

```text
(b_i-a_i,a_k-a_i,b_k-a_i)
 =(b_i-a_i,-a_i,-a_i)+(0,a_k,b_k).                       (3.6)
```

Rooting at a right role gives the symmetric decomposition

```text
(n_(1,i),...,n_(s,i); n_(a,k)-n_(r,k): a!=r)

=(n_(1,i),...,n_(s,i);0,...,0)
 +(-n_(r,k),...,-n_(r,k);
   n_(a,k)-n_(r,k):a!=r).                                (3.7)
```

Now the first direction has `s-1` zeros and the second has `s` repeated
coordinates.  Rerooting only swaps which row carries which defect.

If a constant reader is kept at time zero and all `2s` physical readers are
left unrooted, the ambient dimension and Ramsey rank both become `2s`.  The
two directions are

```text
(n_(1,i),...,n_(s,i),0,...,0),
(0,...,0,n_(1,k),...,n_(s,k)),                            (3.8)
```

with blocks of `s` zeros.  A common translation split as `c_i+d_k` can be
absorbed into the two directions, but then one direction still has `s`
equal coordinates on the other packet block and so does the other direction.
After physical rooting, a common translation cancels entirely.  Relative
differences therefore preserve the synchronous defect.

These calculations certify the failure of every natural two-row additive
typing.  They do not classify arbitrary subsets or nonlinear
reparametrizations of the full surface.  R-888 explicitly avoids that
overclaim.

---

## 4. The fixed-left-row slice does not supply the missing Ramsey rank

For one fixed `i`, (3.5) gives

```text
{g_r(i,k):k>i} subset p^(r)_i+H,
H={0}^(s-1) x Z^s.                                      (4.1)
```

In the original `2s` fixed-reader correlation, this coordinate subgroup is
nonadmissible: every vector in it has its first `s-1` coordinates zero.  Its
coset contains no naturally supplied `tilde-Sigma_(2s-1)` set, and the
ambient star theorem alone gives no point on the slice.

There is a useful alternative view which does not change the conclusion.
For this one fixed `i`, set

```text
F_i=product_a conjugate(U^(n_(a,i)) phi_a).               (4.2)
```

Then `C_(i,k)` is an `(s+1)`-point correlation with the fixed root reader
`F_i` and remote times

```text
(n_(1,k),...,n_(s,k)).                                    (4.3)
```

By physical separation, (4.3) is one coordinatewise admissible direction in
`Z^s`.  But the good set for this correlation is `tilde-Sigma^*_s`, which is
forced to meet an `s`-direction sum, not the image of one arbitrary direction.
Nothing in the hypotheses exhibits such an `s`-direction sum inside the
slice.  If `i` is allowed to vary, `F_i` is no longer a fixed reader, so a
single Bergelson--Zelada application cannot be made uniform in `i`.

Thus R-888's fixed-slice firewall is sound.  “Nonadmissible slice” refers to
the original fixed-`2s`-reader ambient typing; currying improves one direction
but not the missing Ramsey rank.

---

## 5. Three-row Schur residuals retain the deficit

For late rows `i<j<k`, the scalar residual is

```text
R_(i,j,k)=C_(i,k)-C_(i,j)C_(j,k)/G_j.                    (5.1)
```

Every `C_(u,v)` is separately a `2s`-point correlation of the form audited in
Section 3.  The second term in (5.1) is a product of two scalar correlations;
it is not a lower-order same-system correlation to which Theorem 3.1 directly
applies.  The theorem gives no relation among three separately selected good
points on three degenerate pair surfaces.

Putting all three rows into one raw moment instead gives `3s` physical readers,
hence ambient dimension and Ramsey rank `3s-1`.  Its natural parametrization
has only the three row indices.  Rooting at one row leaves repeated coordinates
in that row's direction and zero blocks in the other two directions.  This raw
moment is not itself the Schur expression, and the same dimensional deficit
remains.

Consequently the exact tail calculation

```text
C_(i,k),C_(i,j),C_(j,k)->theta,  G_j->1
 =>R_(i,j,k)->theta(1-theta)>0                              (5.2)
```

cannot be contradicted by the published almost-mixing theorem without an
additional admissibilization or density statement.  R-888's Schur ledger
passes.

---

## 6. Bounded packet readers are legally covered

Theorem 3.1 is printed for indicator correlations.  Its conclusion extends
to the fixed bounded complex functions occurring in a packet Gram.

Let `f_0,...,f_ell` be fixed bounded readers, and let `D` be an arbitrary
admissible `tilde-Sigma_ell` set generated by `ell` direction sequences.
Theorem 3.1(ii) gives an infinite `S` on which the corresponding Ramsey
correlations converge simultaneously for every choice of measurable sets.
Multilinearity gives the same convergence for fixed simple functions.

For bounded readers `f_t` and bounded simple approximants `h_t`, a telescoping
replacement of one factor at a time gives, uniformly in all time vectors,

```text
|int product_t U^(g_t)f_t - int product_t U^(g_t)h_t|
 <=sum_t ||f_t-h_t||_1 product_(u!=t) M_u,                (6.1)
```

where `M_u` bounds both `||f_u||_infinity` and
`||h_u||_infinity`; the root reader is interpreted as time zero.  The same
bound controls the products of the means.  Bounded `L1` approximation
therefore extends the Ramsey convergence to `f_0,...,f_ell`.  Taking one
sufficiently late `alpha in S^(ell)` produces a good point in `D`.  Hence the
bounded-function good set is itself `tilde-Sigma^*_ell`.

For the packet Gram, the fixed readers are

```text
conjugate(phi_1),...,conjugate(phi_s),phi_1,...,phi_s.     (6.2)
```

They are bounded and individually centered, so the product of their means is
zero.  If a strict tail has `C_(i,k)->theta>0`, choose a tolerance
`0<epsilon<theta/2`; the late packet-pair surface lies in the corresponding
bad set.

Now assume `G_Ramsey-packet-admissibilization(s)`: that bad set contains an
admissible `tilde-Sigma_(2s-1)` set.  The bounded-function extension above says
the good set must meet it, contradicting disjointness of the good and bad
sets.  The conditional implication

```text
Bergelson--Zelada + G_Ramsey-packet-admissibilization(s)
 -> exclusion of the strict s-packet Gram                         (6.3)
```

is therefore rigorous.  The gate is sufficient, not proved.

The primary route works on a standard zero-entropy factor, so the separability
assumption in the published paper is satisfied.  More generally, finitely
many readers can be localized to their countably generated invariant factor.

---

## 7. Density and superlacunarity have the stated limited scope

Corollary 5.9 is a statement about ambient Foelner density.  It does not force
intersection with an arbitrary prescribed sparse catalogue.  The fixed-slice
subgroup `H` in (4.1) has codimension `s-1`; in standard boxes of
`Z^(2s-1)`, its relative density is

```text
(2N+1)^s/(2N+1)^(2s-1)=(2N+1)^(-(s-1))->0.               (7.1)
```

The paper's own admissible-subgroup results show the combinatorial point even
more sharply: the complement of a nonadmissible subgroup may be
`tilde-Sigma^*_m` while missing that subgroup entirely.

The R-870 thinning provides superlacunarity only as a firewall against every
already fixed bounded-coefficient finite overlap circuit.  It demonstrates
that no positive-density or finite-additive recurrence is forced by the
selector.  Neither R-870 nor the counting shadow in the R-888 checker proves
that the **full** two-row packet surface contains no admissible Ramsey set.
R-888 says exactly this in Section 5 and labels the containment assertion
`OPEN`.

Thus neither uniform density one nor `tilde-Sigma^*` largeness licenses an
intersection with the selected packet or Schur surface on the current
hypotheses.

---

## 8. Audited status

```text
Bergelson--Zelada theorem/corollary typing;                         PASS

2s-point Gram -> d=m=2s-1;                                       PASS

g_r(i,k)=p^(r)_i+q_k with repeated/zero directions;               PASS

left/right reroot and common-translation firewall;                PASS

fixed-i original slice nonadmissible, curried slice rank-deficient; PASS

three-row Schur use of almost mixing;                              PASS

bounded-reader extension and conditional gate sufficiency;        PASS

full bad surface contains no admissible Ramsey set;                NOT CLAIMED

G_Ramsey-packet-admissibilization(s);                              OPEN

G_2 or every G_s;                                                  NOT PROVED

universal multiple-mixing implication;                            OPEN.
```

R-892 accepts R-888 without repair.  It certifies an obstruction and an exact
conditional release only, not a proof or counterexample to Rokhlin's problem.
