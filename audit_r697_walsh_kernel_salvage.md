# Independent hostile audit of R-697 — recursive Walsh-kernel salvage

## 0. Verdict

**ACCEPT**, with the scope stated in the frozen note.

The recursive thin-sector theorem is correct measure-theoretically when its
hypothesis is read literally as a compatible family `(mu_0,...,mu_d)` for
which the proper-product oldest-slab statement is available at every
inherited level.  The application to

```text
b=a tensor c+c tensor a
```

is correct for disjoint pair incidences at `r>=5`.  Just as importantly,
R-697 does **not** identify the independently resampled Markov square with
the literal recursively proper ordered square.  It leaves that provenance
statement unresolved, so it does not turn the conditional kernel theorem
into a proof for one transformation.

I independently reconstructed the `r=3` R-394 static stress inside the
single literal `V_5` common table, not merely in separate marginals.  Both
ordered copied hard relations lie in `V_5^perp`; their target blocks cancel;
each remote block is the advertised nonzero weight-eight character in
`V_4^perp`; and the two remote `V_4` slabs have exact product Haar law.  The
proper-face and reverse-fibre rank checks also pass.  The `r=4` equality
alias and the `r=5` no-alias boundary are exact.

No counterexample was found to the literal theorem.  The obvious affine
subgroup, biased-base, constant-minus-one, and width-equality attacks either
are handled by the proof or violate one of its explicit hypotheses.

The audited frozen inputs are

```text
582352b7a920de40c2dac6028e5606237c0371a4606807310ee0bb69624e6c96
    walsh_kernel_salvage_r697.md
ee5239dab74b9849d61a704f4e105c161de1033bc8a72efd19a9656bdd400944
    verify_r697_walsh_kernel_salvage.py
```

The primary checker runs to `PASS` and reproduces the depth-two disjoint
pair-alias counts `(27,24,0)` for `r=(3,4,5)`.

---

## 1. Exact interpretation of the recursive hypothesis

For the theorem at depth `d`, the necessary and sufficient reading of the
displayed assumptions is:

```text
for every k=1,...,d and every proper J subset [r],
the J oldest-slab marginal of mu_k is
                  tensor_(j in J) mu_(k-1),          (1.1)

and mu_0 is a nondegenerate law on one F_2 sign.     (1.2)
```

The note says this by requiring the same face statement recursively after
restriction.  If one assumed `RP(d)` only at the top level and made no
assumption about `mu_(d-1)`, the induction would of course not follow.  The
frozen statement does not make that weaker claim.  `P(k)` also records that
the one-slab marginal is the named inherited `mu_(k-1)`; for the kernel
proof itself this singleton fact is already contained in (1.1).

No permutation of axes is used.  At each stage only the currently oldest
axis is removed, so the order on the remaining axes is the inherited one.
This is exactly the direction which R-435 permits.

---

## 2. Measure-theoretic audit of Theorem 2.1

Let `beta_j` be the nonempty oldest-slab slices and let `J` be their label
set.  If `width_oldest(beta)<r`, then `J` is proper.  Under (1.1), the random
variables

```text
Y_j=chi_(beta_j)(X_j),             j in J,           (2.1)
```

are independent unit signs with the exact `mu_(d-1)` marginals.  If their
product is an almost-sure constant `epsilon in {+1,-1}`, then

```text
1=|E product_j Y_j|=product_j |E Y_j|.               (2.2)
```

Every factor on the right is at most one, hence all have modulus one.
Equality in the triangle inequality for a unit sign says precisely that
the sign is almost surely constant.  Thus every `beta_j` lies in
`K(mu_(d-1))`.  This argument covers a residual constant of either sign;
the proof does not need it to be `+1`.

For each remaining chronological coordinate `q`, slicing cannot enlarge
the set of labels used:

```text
width_q(beta_j) <= width_q(beta) < r.                (2.3)
```

The inherited induction hypothesis therefore makes every nonempty slice
zero.  At depth zero, a nondegenerate binary law has both signs in its
support, so its only deterministic Walsh exponent is zero.  This proves the
theorem.  There are only finitely many slices and levels, so there is no
uncountable null-set intersection or conditional-probability subtlety.

The support-span formula in Section 1 is also exact.  For a finite law,
`chi_beta` is constant on its support iff `beta` annihilates all differences
`x+x_*`; hence

```text
K(mu)=span{x+x_*:x in supp(mu)}^perp.                (2.4)
```

In particular, neither positivity nor productness between different roles
implies faithfulness inside one role.  The theorem obtains the required
faithfulness only in the strict thin sector through the recursive geometry.

### Hostile variants

* A biased but nondegenerate base does not break the proof: its nontrivial
  character has expectation strictly between `-1` and `1`, and (2.2) still
  detects it.
* An affine coset can give deterministic characters equal to `-1`, but
  (2.2) uses absolute values and the induction excludes every strict-thin
  one under (1.1).
* The even-parity law at one level gives a nonzero deterministic top
  character, but that character uses all `r` labels.  It shows sharpness,
  not a counterexample.
* A putative dependence among the `Y_j` would invalidate the conclusion,
  but exact dependence is ruled out by the tensor-product marginal (1.1).

---

## 3. Audit of the residual and the `r>=5` threshold

Let `A,C` be disjoint two-point address sets with incidence vectors `a,c`.
Then

```text
supp(a tensor c)=A times C,
supp(c tensor a)=C times A.                          (3.1)
```

The two rectangles are disjoint, so their symmetric difference is nonempty
and has exactly eight cells.  In every coordinate of the first address
block, and separately every coordinate of the second block, the support
uses labels drawn from the four words in `A union C`.  Consequently

```text
b=a tensor c+c tensor a !=0,
width_q(b)<=4 for all 2d chronological coordinates. (3.2)
```

For `r>=5`, every width is strictly less than `r`; Theorem 2.1 therefore
says `b notin K(mu_(2d))` for a literal recursively proper square.

The preceding legal face-square cancellation supplies

```text
product_(i=1)^(r-1) chi_(b_i)(X_i)=1                (3.3)
```

under the product law of whole remote-role arrays.  Applying (2.2) at the
role level gives `b_i in K` separately.  Global injectivity is used only to
ensure that the target pair and each remote pair are disjoint, which makes
(3.2) nonzero.  The contradiction is therefore valid under the literal
square hypothesis and does not require the invalid inference
`constant character => formal exponent zero`.

The strict inequality is essential.  At `r=4`, take complementary pairs in
one complete four-cell line, for example

```text
A={(0,0),(0,1)},       C={(0,2),(0,3)}.              (3.4)
```

Their restrictions to `V_2=W_4 tensor W_4` are equal because `a+c` is the
complete row incidence.  The associated square residual is deterministic,
and its width in the varying coordinate is exactly four.  Thus the theorem
is correctly silent at equality.

---

## 4. Provenance firewall

The frozen note keeps the two statements below separate:

```text
(i) a literal ordered mu_(2d) has the recursive proper-slab law;

(ii) the two forward/adjoint copies produced by separate Markov
     constructions coexist over that same literal hidden source.       (4.1)
```

Theorem 2.1 uses (i).  Proposition 3.1's legal cancellation needs (ii).
The one-transformation argument currently supplies the copied directions
through ordered Markov limits, but it does not identify their independently
resampled square with the literal `mu_(2d)` source.  Sections 3.2 and 6 of
R-697 explicitly say that (4.1)(ii), equivalently the relevant
same-square/cross-depth theorem, remains missing.

I found no sentence in the frozen theorem or status ledger which silently
replaces (ii) by simultaneous Markov-square provenance.  Corollary 3.1 and
the corrected hard face-square statement both state the literal recursive
square as an additional hypothesis.  The final status again labels the
result conditional and says that no complete mixing theorem follows.

---

## 5. Independent reconstruction of the `r=3` R-394 stress

Put `W_3={u:sum u_j=0}` and `V_d=W_3^(tensor d)`.  For

```text
A_0={(0,0),(1,1)},
A_1={(0,2),(2,1)},
A_2={(1,2),(2,0)},                                  (5.1)
```

the six addresses are distinct.  The equal-label fibres in each of the two
coordinates give perfect matchings on the six occurrence slots, and the
two matchings have no common edge.

Writing `a_i` for the pair incidences, direct annihilator arithmetic gives

```text
a_0+a_1=row_0+column_1 in V_2^perp,
a_0+a_2=column_0+row_1 in V_2^perp.                 (5.2)
```

Their common restriction to `V_2` is nonzero.  Since

```text
V_3={(x_0,x_1,x_2) in V_2^3:x_0+x_1+x_2=0},         (5.3)
```

the exponent containing `a_i` in role slab `i` lies in `V_3^perp`, proving
the hard relation.  Projection to any two role slabs is all of `V_2^2`
with uniform fibres, so the proper-role law is the exact Haar product.

I additionally formed the two copied exponents in the one common `V_5`
table:

```text
E_forward = sum_i e_i tensor a_0 tensor a_i,
E_reverse = sum_i e_i tensor a_i tensor a_0.         (5.4)
```

Pairing each exponent with every pure-tensor basis vector of `V_5` gives
zero.  Thus both relations coexist literally, not merely as two unrelated
weak-limit tables.  Their target blocks are both
`a_0 tensor a_0` and cancel.  For `i=1,2`, the remaining role block is

```text
b_i=a_0 tensor a_i+a_i tensor a_0,                  (5.5)
```

which has weight eight, is formally nonzero, and pairs to zero with every
basis vector of `V_4=V_2 tensor V_2`.  Projection of `V_5` to the two remote
role slabs has rank

```text
2 dim(V_4)=32=dim(V_5),                              (5.6)
```

so those role arrays have exact product Haar law.  This reconstructs the
entire static cancellation used as the `r=3` stress.

### Static face and reverse-channel facts

For `V_d`, projection to any proper family `J` of complete slabs has rank

```text
|J| (r-1)^(d-1),                                    (5.7)
```

the dimension of `V_(d-1)^J`; every block is contained in `V_(d-1)`.
Thus the projection is onto and Haar pushes forward to product Haar.  A
single face has rank `(r-1)^(d-1)` and hence exact law `V_(d-1)`.

Condition on one target slab.  Homogeneous differences of the `r-1`
remote slabs have dimension `(r-2)(r-1)^d`.  Restricting all of them to a
face has rank

```text
(r-2)(r-1)^(d-1),                                   (5.8)
```

which is the full target affine-fibre dimension.  The map is therefore
onto with constant fibres.  This is the finite linear fact needed for the
reverse/adjoint channel; ordinary restriction also commutes with the slab
sum, giving the forward channel.  The independent checker verifies these
ranks in every axis for `(r,d)=(3,4)` and `(4,3)`.

The stress is consequently a valid positive static common-square example.
It still has no one-`T` off-diagonal origin, exactly as R-697 states.

---

## 6. The `r=4/r=5` alias boundary

At depth two, grouping all pair incidences by their restriction to `V_2`
and counting unordered disjoint pairs in a common class gives

```text
r=3: 27,
r=4: 24,
r=5:  0.                                            (6.1)
```

For `r=4`, the 24 aliases have the expected elementary source: each of the
eight complete rows/columns can be partitioned into two unordered pairs in
three ways.  Equation (3.4) is one such alias.  For `r=5`, a disjoint pair
alias would make the weight-four word `a+c` a nonzero element of
`V_2^perp`, contradicting the minimum kernel weight five (or directly the
exhaustive syndrome catalogue).  This agrees with the strict-width theorem.

The independent checker also reconstructs the ten globally injective
`r=5` P/Q addresses used in the note and verifies that every target/remote
residual has eight cells and width at most four in all four square axes.

---

## 7. Independent checker and minor editorial observations

The independent checker is

```text
verify_audit_r697_walsh_kernel_salvage.py
sha256 b1cfb3d7935a05a59b588c4cb8679c7350b4c4d674f0eaee23881441a53c098f
```

It reports

```text
recursive face/rank ledgers: [(3, 4, 16, 8), (4, 3, 27, 9)]
r=3 literal common square: hard/copies/residual/product PASS
pair-alias counts and strict-width boundary: {3: 27, 4: 24, 5: 0}
thin-sector exhaustive searches: [(3, 9, 1), (4, 16, 1)]
independent R-697 audit ledgers: PASS
```

Two nonblocking wording observations do not affect the verdict.

1. The comment in the primary checker saying that every proper role
   assignment has `|V_2|` extensions is too broad: for a specified pair of
   roles in (5.3), the omitted role is unique.  The code correctly checks
   count one, and the claimed product marginal is correct.  A specified
   single role has `|V_2|` extensions.
2. Theorem 2.1 is safest read with `RP(k)` quantified for every inherited
   level `k<=d`, as in (1.1).  The surrounding frozen text explicitly says
   that the statement is available recursively, so this is clarification,
   not a missing hypothesis.

**Final audit verdict: ACCEPT in the exact conditional scope stated by
R-697.**
