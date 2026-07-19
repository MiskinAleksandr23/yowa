# R-320 — Iterated two-row rectangles and the missing same-point alignment

## 0. Setting and conclusion

Put `r=s+1>=3`.  Work at a least failed order, after translating every
time row by a common integer, so that

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                 (0.1)
```

Let `lambda` be an off-diagonal cluster along this row.  Its proper
marginals are products.  Let the minimal response factors of R-292 be

```text
pi_i:X -> Z_i,                 0<=i<=s,                (0.2)
```

and write

```text
kappa=(pi_0,...,pi_s)_*mu,
eta  =(pi_0,...,pi_s)_*lambda.                         (0.3)
```

Under `kappa` there are exact internal divisions

```text
z_t=F_t(z_(-t))                         kappa-a.s.      (0.4)
```

and every proper marginal of `eta` is the corresponding product marginal.
For the strongest possible audit below, assume also the hard endpoint that
`eta` has exact external divisions

```text
z_t=D_t(z_(-t))                           eta-a.s.      (0.5)
```

for every `t`.  This is an audit assumption, not a conclusion of R-292.

The iterated two-row construction does give a useful exact fact: any two
fixed, finitely decorated bad-row blocks become independent when their
outer role separation tends to infinity.  It therefore supplies two
independent copies of every finite decoded block, with a completely valid
order of decoder and mixing limits, even for arbitrary signed rows.

It does **not** turn the typed square into the shared medial rectangle of
R-306.  A row reads component `j` from cell `(i,j)`, whereas a column reads
component `i` from that same cell.  The internal divisions convert one into
the other only after consuming the remaining same-cell components.  The
exact returned-corner identity consequently contains unaligned local keys.

This distinction is real even under hypotheses stronger than the presently
proved ones.  For every `r>=3` there is an explicit finite model in which

* the internal and external laws are the **same** quasigroup graph;
* all internal and external parastrophes are exact;
* every row and column has the required joining law;
* the first `s` rows are independent joining copies, as are the first `s`
  columns; and
* the open `s by s` array consists of iid full cell states,

while the common operation is nonmedial.  Thus equality `kappa=eta`, full
division, and the two-row independence conclusion still do not align the
two types read at one cell.  The minimal missing diagrammatic input is a
same-point role alignment: fixed conjugacies must identify `pi_i(x)` and
`pi_j(x)` on one physical sample, and the divisions must descend to that
common code.

The finite model is only a stress test of the derived identities.  It is
not asserted to be an off-diagonal cluster of one mixing automorphism.  In
particular it does not settle the remaining infinite, constant-`T`
compatibility problem.

This report complements rather than duplicates R-321.  R-321 proves a
finite typed-closure theorem at arbitrary Hamming depth.  The present note
isolates the exact iterated two-block mixing lemma, writes the returned
corner identity including all internal keys, and gives a same-law
nonabelian stress satisfying the stronger independent-row and
independent-column boundary package.

---

## 1. The exact fixed-block independence lemma

### Lemma 1.1 (two fixed decorated blocks)

Let `T` be mixing, let `Phi:X->Y` be a measurable map to a standard Borel
space, put `nu=Phi_*mu`, and let `|h_k|->infinity`.  Then, for all bounded
measurable `f,g` on `Y`,

```text
int f(Phi(x))g(Phi(T^(h_k)x))dmu(x)
   -> int f dnu int g dnu.                             (1.1)
```

Equivalently, the graph joinings of the two `Phi`-blocks converge to
`nu tensor nu` on all product tests.  If `Phi` is finite-valued, the whole
finite joint law converges in total variation.

#### Proof

First take indicators `f=1_A`, `g=1_B`.  Equation (1.1) is precisely
twofold mixing, with the sign of `h_k` irrelevant.  Linear approximation
gives it for bounded measurable functions.  For finite `Y`, apply the
indicator conclusion to the finitely many atoms of `Y times Y` and sum the
absolute errors.  QED.

For a fixed inner scale `m`, define the fully decorated bad-row block

```text
Phi_m(x)=((pi_t(T^(p_i(m))x))_(0<=t<=s))_(0<=i<=s).
                                                               (1.2)
```

Any fixed finite list of measurable decoders, partition names, or internal
division outputs may be adjoined to (1.2).  It remains one fixed observable
when the outer limit is taken.

### Corollary 1.2 (two outer roles)

For distinct outer roles `alpha,beta`, put

```text
h_k=p_beta(k)-p_alpha(k).                              (1.3)
```

Then, with `nu_m=(Phi_m)_*mu`,

```text
Law(Phi_m(T^(p_alpha(k))x),
    Phi_m(T^(p_beta(k))x)) -> nu_m tensor nu_m         (1.4)
```

on every product test as `k->infinity`, for each fixed `m`.  If along the
chosen cluster row `nu_m->nu_infinity` in the usual joining topology, then

```text
lim_m lim_k Law(two decorated blocks)
       =nu_infinity tensor nu_infinity                 (1.5)
```

on finite partition tests.

#### Proof

Translate the first block back by `p_alpha(k)`.  The second block is then
its translate by (1.3).  Condition (0.1) gives `|h_k|->infinity`, so Lemma
1.1 applies.  After the outer limit the two copies are exactly independent;
the inner cluster limit may then be taken separately in each factor.  QED.

No positivity or monotone ordering of the times was used.  In particular,
large negative `p_i(k)` and changes of sign cause no modification.

### Corollary 1.3 (mixing of the hard external joining system)

Suppose (0.5) holds in every orientation and the maps are equivariant factor
maps.  Deleting any one coordinate is then a measure-space isomorphism
from `(product_i Z_i,eta)` to

```text
product_(j!=t)(Z_j,beta_j),                            (1.6)
```

because the deleted coordinate is recovered by `D_t`, while the retained
coordinates have product law.  The diagonal action on the right is a finite
product of mixing factor actions and is mixing.  Hence the full external
joining system is mixing as well.

This observation licenses a second two-row independence limit *inside the
hard endpoint*.  It does not identify different coordinate types at the
same physical cell.

---

## 2. Decoder and limit order

The only safe order for a finite decoded rectangle is the following.

1. Fix a finite test partition, an error tolerance `epsilon>0`, a replica
   depth, and every decoder which will occur in the intended identity.
2. Choose the finitely many licensed inner graph stages in their prescribed
   nested order so that the sum of the `L2` decoder errors is at most
   `epsilon`.
3. Freeze all those stages and all resulting physical offsets.  They now
   form one fixed finite block `Phi_m`.
4. Send the outer scale `k` to infinity.  Lemma 1.1 applies because neither
   the observables nor their offsets vary in this limit.
5. Only after that take the inner cluster limit `m->infinity`, and finally
   let `epsilon` decrease to zero.

For bounded factors of modulus at most one, replacing one decoded factor
`u` by `u'` changes any product expectation by at most

```text
||u-u'||_1 <= ||u-u'||_2.                              (2.1)
```

Successive replacement therefore costs at most the sum of the decoder
`L2` errors.  Adding the ordinary mixing error gives an explicit ledger

```text
total error <= sum decoder errors + mixing error.      (2.2)
```

There is no hidden uniformity assertion in (2.2): all decoders are fixed
before mixing is invoked.

If two decoded types are demanded at one physical cell, this procedure has
an unavoidable fork.  Separating their decoding bouquets makes their
anchors different, so it no longer produces two types of the same cell.
Keeping a common anchor preserves the desired same-point statement, but
ordinary mixing supplies no independence between the two bouquets at that
anchor.  This is the local form of the obstruction below.

All finite named offsets can be chosen collision-free and arbitrarily
separated by the dominance argument of R-307.  That argument uses absolute
separation of a late signed row and hence applies to arbitrary signed,
superlacunary subrows; it does not turn tuple-dependent decoders into fixed
observables.

---

## 3. The exact typed square

Use two row scales and write, suppressing scale superscripts,

```text
X_ij=T^(p_i(m)+p_j(k))x,
Z_t^(ij)=pi_t(X_ij),              0<=i,j,t<=s.         (3.1)
```

Every cell carries the full internal source vector

```text
(Z_0^(ij),...,Z_s^(ij)) ~ kappa,                       (3.2)
Z_t^(ij)=F_t((Z_a^(ij))_(a!=t)).                       (3.3)
```

The external row and column readings are different:

```text
row i:    (Z_0^(i0), Z_1^(i1),...,Z_s^(is)) ~ eta,
column j: (Z_0^(0j), Z_1^(1j),...,Z_s^(sj)) ~ eta.     (3.4)
```

Thus cell `(i,j)` is read as type `j` by its row and type `i` by its
column.  Under the hard endpoint (0.5), define the open-core readings

```text
A_ij=Z_i^(ij),             B_ij=Z_j^(ij),   i,j<s,    (3.5)
```

and the first returned edge values

```text
C_j=D_s(A_0j,...,A_(s-1)j)=Z_s^(sj),       j<s,
R_i=D_s(B_i0,...,B_i(s-1))=Z_s^(is),       i<s.       (3.6)
```

For each bottom cell `(s,j)`, let

```text
K_j=(Z_a^(sj))_(a notin {j,s}),                         (3.7)
```

with coordinates inserted in their fixed typed order.  For each right cell
`(i,s)`, similarly let

```text
L_i=(Z_a^(is))_(a notin {i,s}).                         (3.8)
```

The internal circuit gives

```text
Z_j^(sj)=F_j(K_j,C_j),
Z_i^(is)=F_i(L_i,R_i),                                  (3.9)
```

where (3.9) abbreviates insertion into the appropriate argument slots.

### Proposition 3.1 (the returned-corner identity)

In every typed square satisfying (3.2)--(3.4) and the hard divisions, one
has almost surely

```text
D_s((F_j(K_j,C_j))_(j<s))
   =D_s((F_i(L_i,R_i))_(i<s)).                         (3.10)
```

#### Proof

The left side is the external output of the bottom row, hence
`Z_s^(ss)`.  The right side is the external output of the right column,
hence the same random variable `Z_s^(ss)`.  Equations (3.6) and (3.9)
give the displayed formula.  QED.

The desired medial identity would instead be

```text
D_s((D_s((x_ij)_(i<s)))_(j<s))
 =D_s((D_s((x_ij)_(j<s)))_(i<s))                       (3.11)
```

for one shared product array `(x_ij)`.  Formula (3.10) is not (3.11):
`A_ij` and `B_ij` are different components of the same cell, and each
conversion in (3.9) consumes the additional local key `K_j` or `L_i`.
Neither two-block independence nor the all-but-one factor circuit removes
those keys.

For `r=3`, (3.10) reads explicitly

```text
D_2(F_0(K_0,D_2(A_00,A_10)),
    F_1(K_1,D_2(A_01,A_11)))
 =
D_2(F_0(L_0,D_2(B_00,B_01)),
    F_1(L_1,D_2(B_10,B_11))).                          (3.12)
```

Here each of `K_0,K_1,L_0,L_1` is the single remaining same-cell type.
Even this smallest square visibly lacks a common four-variable core.

---

## 4. A finite general-`r` stress satisfying the stronger boundary package

Let `Q` be a finite set of cardinality at least two, with uniform law `u`.
An `s`-ary quasigroup is a map

```text
q:Q^s->Q                                                     (4.1)
```

for which every equation `q(x_0,...,x_(s-1))=y` has a unique
solution for any one variable after the other `s-1` variables and `y` are
fixed.  Let `kappa_q` be the graph law

```text
V_0,...,V_(s-1) iid u,
V_s=q(V_0,...,V_(s-1)).                                (4.2)
```

Every proper marginal of `kappa_q` is product-uniform, and every coordinate
is a measurable function of the other `s` coordinates.

Let `R:Q^s->Q` be another `s`-ary quasigroup and let `eta_R` be its graph
law.  Define a joining `Lambda_(q,R)` of `r` full cell states as follows:

```text
sample Y=(Y_0,...,Y_s) ~ eta_R;
conditionally on Y, independently sample
V^i ~ kappa_q conditioned on V_i^i=Y_i,   0<=i<=s.     (4.3)
```

Every proper family of the `V^i` is independent with law `kappa_q`, because
the corresponding proper family of selected values `Y_i` is independent
uniform.  Its selected diagonal `(V_i^i)_i` has law `eta_R`.

We next construct an `r by r` array `(V^(ij))` of full `kappa_q`-states.

1. Sample the open core `(V^(ij))_(i,j<s)` iid with law `kappa_q`.
2. Put

   ```text
   r_i=R(V_0^(i0),...,V_(s-1)^(i,s-1)),       i<s,
   c_j=R(V_0^(0j),...,V_(s-1)^(s-1,j)),       j<s.     (4.4)
   ```

3. Sample `W` uniformly.  Conditional on `W`, independently sample
   `A=(A_0,...,A_(s-1))` and `B=(B_0,...,B_(s-1))`
   uniformly from the fiber `R^(-1){W}`.
4. For every `j<s`, sample the bottom cell from

   ```text
   kappa_q(. | V_j=A_j, V_s=c_j).                      (4.5)
   ```

   For every `i<s`, sample the right cell from

   ```text
   kappa_q(. | V_i=B_i, V_s=r_i).                      (4.6)
   ```

   Make these conditional samples independent given the variables already
   named.
5. Sample the bottom-right cell from

   ```text
   kappa_q(. | V_s=W).                                 (4.7)
   ```

The conditionals in (4.5)--(4.7) exist with positive constant-size fibers,
because every proper marginal of `kappa_q` is product-uniform.

### Proposition 4.1 (stress laws)

The array above has all of the following properties.

1. Every cell has law `kappa_q`.
2. Every row and every column, as a joining of its `r` full cell states,
   has law `Lambda_(q,R)`.
3. The first `s` rows are mutually independent `Lambda_(q,R)` copies.
   The first `s` columns are likewise mutually independent copies.
4. The open `s by s` core is iid in full cell states.
5. Every cell obeys all internal `q`-divisions, and every selected row and
   column obeys all external `R`-divisions.

#### Proof

The pair `(A_j,c_j)` is product-uniform: `A` is independent of the core,
each coordinate of `A` is uniform, and `c_j` is uniform.  Mixing the
conditionals in (4.5) against this correct two-coordinate marginal recovers
`kappa_q`.  The same argument applies to `(B_i,r_i)`, and (4.7) recovers
`kappa_q` after mixing over uniform `W`.  This proves (1).

Fix `i<s`.  Its first `s` cells are independent `kappa_q` states, their
selected coordinates

```text
(V_0^(i0),...,V_(s-1)^(i,s-1))                        (4.8)
```

are iid uniform, and their `R`-output is `r_i`.  Unconditionally `B_i` is
uniform and independent of the core.  After averaging (4.6) over `B_i`,
the last state has law `kappa_q` conditioned on its selected coordinate
`V_s=r_i`.  This is exactly (4.3).  Columns `j<s` are identical with `A_j`
and `c_j` in place of `B_i` and `r_i`.

For the bottom row, conditional on `(A,W)`, the variables `c_j` are
independent uniform, since they use disjoint iid core columns.  Averaging
(4.5) over `c_j` gives independent `kappa_q` states conditioned only on
`V_j=A_j`; (4.7) is conditioned on `V_s=W`.  Since `(A,W)~eta_R`, the
bottom row has law (4.3).  The right column is the same argument using
`(B,W)~eta_R` and the independent row outputs `r_i`.  This proves (2).

Unconditionally `B` is uniform on `Q^s`: sampling uniform `W` followed by
a uniform point of its equal-size quasigroup fiber is uniform on the whole
domain.  Hence its coordinates are independent uniform.  The first `s`
rows use disjoint core rows, the independent coordinates `B_i`, and
independent conditional fillers.  They are therefore mutually independent.
The column statement follows from the same fact for `A`.  Property (4) is
part of the construction, and (5) follows from support on the two graph
laws.  QED.

### Proposition 4.2 (same-law nonmedial instance)

Take a finite nonabelian group `G`, for example `S_3`, and set `Q=G` and

```text
q(x_0,...,x_(s-1))=R(x_0,...,x_(s-1))
                   =x_0 x_1 ... x_(s-1).              (4.9)
```

Then `kappa_q=eta_R`, so the internal and external divisions are literally
the same typed maps.  Nevertheless `R` is not medial.  Indeed choose
`a,b in G` with `ab!=ba` and an `s by s` matrix all of whose entries are
the identity except

```text
x_(0,1)=a,                  x_(1,0)=b.                 (4.10)
```

Applying `R` first to rows and then to their outputs gives `ab`; applying it
first to columns and then to their outputs gives `ba`.  Thus (3.11) fails.

This model satisfies every assertion of Proposition 4.1 with identical
internal and external operations.  It proves that the gap is not merely
`kappa` versus `eta`, nor absence of parastrophes, nor absence of two-row
independence.  It is the use of two different coordinate projections at a
single cell.

---

## 5. The minimal missing identity and audit verdict

A sufficient same-point alignment is the following.

```text
There are a standard probability space (Z,beta) and fixed measure
isomorphisms theta_i:Z_i->Z such that

theta_i(pi_i(x))=theta_j(pi_j(x))       mu-a.s.        (SP)

for every i,j, and the conjugated external divisions descend to one
operation on this common code.
```

Under (SP), row and column readings at every grid intersection become one
and the same random variable.  The open product boundary furnished by the
ordered sum-grid limit is then a genuinely shared rectangle.  Its two
evaluations give the medial identity (3.11), after which the R-306/R-128
Haar-affine mechanism applies.

The full equality in (SP) is stronger than may ultimately be necessary; a
common nontrivial subfactor carrying the correlation defect would suffice.
But some same-sample identification of this kind is indispensable for the
current division-to-medial circuit.  R-292 proves instead

```text
B_i subset join_(j!=i) B_j                               (5.1)
```

and, at the minimal endpoint, equality of every all-but-one join with the
ambient minimal factor.  This coalition circuit does not imply any
one-input relation between `B_i` and `B_j`.  In the stress above, the
individual coordinate factors have trivial pairwise intersections even
though (5.1) and every division identity hold.

The conclusions survive the required audits.

* **Quantifiers and signs.**  Every use of mixing is made after the entire
  finite inner block is frozen and uses only
  `|p_beta(k)-p_alpha(k)|->infinity`.  No time is assumed positive and no
  arithmetic-progression configuration is selected.
* **Convergence type.**  Lemma 1.1 is ordinary correlation convergence, not
  Cesaro, density-one, or subsequential averaging.  A subsequence is used
  only where the original cluster law itself was fixed.
* **No false independence.**  Proper-product marginals are used only for
  proper coordinate families.  The full law is never called product.
* **No decoder exchange.**  Approximation precedes the outer limit and the
  error is bounded by (2.2).  There is no tuple-dependent observable in a
  mixing assertion.
* **No joining circularity.**  Pairwise-independent joinings are not
  declared product.  Proposition 4.2 explicitly satisfies the finite
  joining identities while violating mediality.
* **Exact frontier.**  The iterated two-row mechanism proves independent
  decorated blocks and the keyed identity (3.10), but not (SP) and not the
  shared medial rectangle.  Any continuation through this route must use a
  genuinely new constant-`T`, unbounded-depth argument which forces a
  common same-point code or eliminates all local keys.

