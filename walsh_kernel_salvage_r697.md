# R-697 — deterministic Walsh kernels: the recursive thin-sector theorem and the exact static stress

## 0. Verdict

This note repairs the precise defect found in R-693 Proposition 3.1, but it
does not repair the independent common-square provenance gap.

After the legal face-square cancellation one knows only

```text
product_(i=1)^(r-1) chi_(b_i)(X_i)=1,
b_i=a_0 tensor a_i+a_i tensor a_0,                  (0.1)
```

under a product law of the remote roles.  Hence every `chi_(b_i)(X_i)` is
constant.  It is false in general that this forces `b_i=0`: the exact
statement is that `b_i` belongs to the deterministic-character kernel of
the one-role marginal.

There are four conclusions.

1. For a law supported on an affine Walsh subspace `x_*+H`, the kernel is
   exactly `H^perp`; positivity, forward/adjoint face maps, and productness
   between different roles do not make it trivial.

2. There is nevertheless a sharp recursive theorem in the physical range.
   In a literal ordered hierarchy whose **oldest innermost** slabs have
   product law for every proper label family, a nonzero deterministic Walsh
   character cannot use fewer than `r` labels in every chronological axis.
   This is an iterated conditional statement and does not exchange limits or
   use newest-outer face independence.

3. If `a,c` are disjoint pair incidences, then

   ```text
   b=a tensor c+c tensor a                              (0.2)
   ```

   is nonzero and uses at most four labels in every axis.  Therefore, if
   `r>=5` and the one-role common-square marginal in (0.1) is literally a
   recursively proper ordered marginal, `b` is not in its deterministic
   kernel.  The invalid inference `constant => b=0` may be replaced by the
   stronger contradiction `constant => false` under that exact additional
   hypothesis.

4. The additional hypothesis cannot be silently attached to the Markov
   square.  R-435 shows that the newest outer faces carrying the
   forward/adjoint recursion are not certified as a proper-product family;
   identifying their simultaneous square with the literal recursively
   proper ordered marginal exchanges two iterated limits.  Thus R-697
   closes the **kernel subproblem conditional on a literal physical
   square**, not the same-square provenance problem itself.

The threshold is real.  At `r=3`, the R-394 Haar subgroup hierarchy gives
an exact positive static common-square stress with two edge-disjoint
all-two address coordinates, six distinct complete addresses, three
syntactically disjoint pair phases, and nonzero constant residuals (0.2).
It satisfies the full static forward/adjoint package.  At `r=4`, local
disjoint pair aliases already occur in R-394 and the width theorem is at
equality, so this argument gives no exclusion.  At every `r>=5`, width four
is strictly proper and the recursive theorem applies.

No complete proof that twofold mixing implies mixing of all finite orders
is obtained.

---

## 1. The exact deterministic-character kernel

Let `G=F_2^N`, let `mu` be a probability law on `G`, and put

```text
chi_beta(x)=(-1)^(<beta,x>),
K(mu)={beta in G: chi_beta is mu-a.s. constant}.     (1.1)
```

Choose one point `x_*` in the support and let

```text
H_mu=span_F2{x+x_*:x in supp(mu)}.                  (1.2)
```

Then

```text
K(mu)=H_mu^perp,                                    (1.3)

chi_beta(x)=(-1)^(<beta,x_*>)  mu-a.s.
                    for beta in K(mu).              (1.4)
```

Indeed a character is constant on the support exactly when it annihilates
every support difference.  In particular, if `mu` is Haar on the affine
coset `x_*+H`, then `K(mu)=H^perp`.  The constant can be either sign; no
full-support inference is available.

The same description works for any finite product of Walsh alphabets.  If
the state has additional independent visible noise, project to the hard
Walsh coordinate first.  A positive atom law on a subgroup is already a
fully legitimate probability law, so positivity cannot remove (1.3).

### 1.1 What product roles do and do not prove

Suppose `Y_1,...,Y_s` are independent and unit-modulus, and

```text
product_j Y_j=1 a.s.                                (1.5)
```

Taking absolute values of expectations gives

```text
1=product_j |E Y_j|.                                (1.6)
```

Thus every `Y_j` is constant.  Applied to (0.1), this proves exactly

```text
b_i in K(mu_i)                                      (1.7)
```

for each one-role marginal `mu_i`.  It proves neither `b_i=0` nor full
support of `mu_i`.

Global injectivity is also insufficient by itself.  It proves that
different role edges have disjoint endpoint sets and hence that (0.2) is a
nonzero formal exponent.  It says nothing about whether that exponent lies
in `K(mu_i)`.

### 1.2 Face maps and aliases

If a face restriction is a surjective linear map `q:H_d->H_(d-1)` between
Haar subgroup supports, then

```text
q^T K_(d-1) subset K_d.                              (1.8)
```

Surjectivity makes the corresponding face marginal exact.  Conditional
expectations and their adjoints act on `L2`, where two characters whose
exponents differ by `K_d` are literally the same function.  Consequently
the forward and adjoint identities preserve aliases; they do not make the
Walsh representation faithful.  R-394 below realizes this observation
with all of those identities present.

---

## 2. Recursive proper slabs and the thin-kernel theorem

This section uses the chronological direction which is actually licensed.
Let `W_d=[r]^d`, written from newest to oldest, and let `mu_d` be a law of
cell signs `(Z_w)_(w in W_d)`.  Write the oldest-innermost decomposition as

```text
W_d=disjoint_union_(j in [r]) W_(d-1) times {j}.     (2.1)
```

Assume:

```text
RP(d)  every proper family J proper-subset [r] of the complete oldest
       slabs has law tensor_(j in J) mu_(d-1);        (2.2)

P(d)   every one-slab face has law mu_(d-1), and the same statement is
       available recursively after that restriction; (2.3)

B      the one-cell sign is not deterministic, so K(mu_0)={0}.         (2.4)
```

These are statements about one fixed ordering.  No axis permutation and no
newest-outer product law is assumed.

For `beta in F_2^(W_d)`, let `beta_j` be its slice in the oldest slab `j`
and define its width in an axis `q` by

```text
width_q(beta)=|{w_q:w in supp(beta)}|.               (2.5)
```

### Theorem 2.1 (recursive thin-sector faithfulness)

Under (2.2)--(2.4), if

```text
width_q(beta)<r              for every chronological axis q,           (2.6)
```

then

```text
beta in K(mu_d)   iff   beta=0.                      (2.7)
```

#### Proof

Induct on `d`.  The base is (2.4).  Let `J` be the set of nonempty oldest
slices of `beta`.  By (2.6), `J` is proper.  Under (2.2),

```text
chi_beta=product_(j in J) chi_(beta_j)               (2.8)
```

is a product of independent unit signs.  If it is constant, (1.6) says
that every `chi_(beta_j)` is constant under `mu_(d-1)`.  Every nonempty
slice still has width less than `r` in every remaining chronological axis.
The induction hypothesis makes every slice zero.  Hence `beta=0`.  The
converse is immediate.  QED.

The proof gives a useful kernel classification beyond (2.7): a nonzero
deterministic character must, before the recursion reaches the base, have
support meeting **all `r` labels in some currently oldest axis**.  Internal
kernel characters may descend through one or several slabs, but eventually
they must expose a full-label top relation.  This is exactly what the
R-394 tensor code does.

### 2.1 Why this proof respects R-435

At no point are four complete newest-outer face algebras declared
independent.  The proof first cuts only the oldest innermost axis, uses its
certified proper-product law, passes to the literal face marginal
`mu_(d-1)`, and repeats in the inherited order.

The tempting alternative would group four complete depth-`e` outer faces
and invoke lower-order mixing on their moving block functions.  In the
actual ordered limit that evaluates the reverse iterated limit and is not
licensed.  Theorem 2.1 deliberately avoids that operation.

---

## 3. Application to the face-square cancellation residue

Let `A,C` be disjoint two-element subsets of `W_d`, write their incidence
vectors as `a,c`, and put

```text
b=a tensor c+c tensor a in F_2^(W_d times W_d).      (3.1)
```

The two rectangles are disjoint, so

```text
b!=0,                    wt(b)=8.                   (3.2)
```

In each of the first `d` axes, the labels appearing in `supp(b)` are among
the corresponding labels of the four words in `A union C`; the same is
true in each of the last `d` axes.  Therefore

```text
width_q(b)<=4                 for every q.           (3.3)
```

### Corollary 3.1 (corrected kernel step, `r>=5`)

Let the one-role marginal of the common face square be a literal law
`mu_(2d)` satisfying the recursively proper ordered hypotheses of Theorem
2.1.  If `r>=5` and `A,C` are disjoint pair addresses, then

```text
b notin K(mu_(2d)).                                  (3.4)
```

Thus a legal cancellation which makes `chi_b` constant is impossible.

This is stronger than proving the formal tensor identity `b=0`; it says the
nonzero residual character cannot be deterministic in the licensed
ordered marginal.  No full support is assumed.

### 3.1 Corrected hard face-square statement

Suppose the hypotheses up to the legal part of R-693 Proposition 3.1 hold:
the hard relation is an almost-sure relation, both copied directions live
in one common probability law, and literal face restrictions commute.
Suppose additionally that each one-role square marginal is a literal
recursively proper ordered marginal as above.  Then, for `r>=5`, global
injectivity makes every target/remote pair of address edges disjoint;
(0.1), role productness, and Corollary 3.1 contradict one another.

This is the repaired finite theorem.  It does not assert `a_i=a_0`, and it
does not need a compact-factor endpoint.

### 3.2 Why it is still conditional in the one-`T` argument

The ordered one-`T` hierarchy does supply (2.2) in its oldest innermost
direction.  It also supplies the forward and adjoint cochannel reductions
along newest outer face embeddings.  What is not supplied is their
simultaneous identification:

```text
independently resampled Markov face square
       = literal ordered mu_(2d) square.             (3.5)
```

At a finite graph stage, addition of powers commutes.  Passing the two
orders separately to weak limits does not preserve a common synchronized
hidden source; the Markov square resamples it.  R-435 records exactly that
newest outer face algebras need not be a proper-product family, while
R-500 records the same independent-resampling boundary.

Consequently Theorem 2.1 may be applied after a proof of (3.5), but it does
not prove (3.5).  The R-693 same-square provenance gap survives unchanged.

---

## 4. Exact `r=3` R-394 common-square stress

The threshold in (3.3) cannot be lowered by the same argument.  Here is an
exact positive static stress at `r=3`.

Let

```text
W_3={u in F_2^3:sum_j u_j=0},
V_d=W_3^(tensor d) subset F_2^([3]^d),               (4.1)
```

and give `V_d` Haar measure, as in R-394.  At depth two choose the three
role-pair address edges

```text
A_0={(0,0),(1,1)},
A_1={(0,2),(2,1)},
A_2={(1,2),(2,0)}.                                  (4.2)
```

All six addresses are distinct.  In either coordinate each label
`0,1,2` occurs exactly twice, so the two coordinate letters are all-two
perfect matchings.  Their edge sets are disjoint.  Thus (4.2) is a literal
injective two-coordinate P/Q address word.

Let `a_i` be the incidence vector of `A_i`.  The three functionals have the
same restriction to `V_2`.  Explicitly,

```text
a_0+a_1 = row_0+column_1 in V_2^perp,
a_0+a_2 = column_0+row_1 in V_2^perp.               (4.3)
```

They are nonzero functionals on `V_2`.  Now view

```text
V_3={(x_0,x_1,x_2) in V_2^3:x_0+x_1+x_2=0}.         (4.4)
```

Haar measure on (4.4) is positive, and every two-role projection is the
product of two Haar `V_2` laws.  Equations (4.3)--(4.4) give the hard,
syntactically injective relation

```text
chi_(a_0)(x_0)=chi_(a_1)(x_1)chi_(a_2)(x_2) a.s.    (4.5)
```

For `i=1,2`, put

```text
b_i=a_0 tensor a_i+a_i tensor a_0.                  (4.6)
```

Each `b_i` is nonzero of weight eight.  Nevertheless

```text
b_i in (V_2 tensor V_2)^perp=V_4^perp,              (4.7)
```

because for pure tensors `x tensor y in V_2 tensor V_2`,

```text
<b_i,x tensor y>
 =<a_0,x><a_i,y>+<a_i,x><a_0,y>=0                  (4.8)
```

by (4.3).  Hence `chi_(b_i)=1` on the one-role square marginal.

The R-394 laws are Haar subgroup laws at every depth.  Their face maps are
surjective, complete proper slab families are product, and Proposition 5.2
of R-394 proves the full forward and adjoint face-channel identities on
`L2`, commuting face restrictions, and the cross-face reductions.  Since
the restrictions in (4.3) are literally equal functions, all copied hard
relations coexist in the common tensor-code hierarchy and their legal
cancellation leaves (4.7).

This stress has everything required of a **static** positive common-face
square, including global injective P/Q addresses.  It has no one-`T`
off-diagonal origin; that is exactly R-394's declared boundary.

---

## 5. Linear-code and parity audit

### 5.1 R-394 kernel at general arity

For

```text
V_d=W_r^(tensor d),
W_r={u in F_2^r:sum_j u_j=0},                        (5.1)
```

the deterministic kernel is

```text
K_d=V_d^perp
   =sum_(q=1)^d F_2^(tensor(q-1)) tensor <1_[r]>
                  tensor F_2^(tensor(d-q)).          (5.2)
```

Thus it is generated by complete axis-line incidences.  Theorem 2.1 gives
at once

```text
minimum nonzero weight of K_d = r:                  (5.3)
```

a nonzero kernel word must expose all `r` labels in some axis, while an
axis line realizes weight `r`.

For pair incidences `a,c`, the square residual annihilates
`V_d tensor V_d` exactly when the two restricted linear functionals are
dependent.  Over `F_2`, for nonzero restrictions this means

```text
a+c in K_d.                                         (5.4)
```

If the pair edges are disjoint, `wt(a+c)=4`.  Equations (5.3)--(5.4)
therefore exclude the alias for every `r>=5`, independently confirming
Corollary 3.1 on the R-394 table.

At `r=3`, weight-four words can be sums of two intersecting length-three
axis lines, exactly as in (4.3).  At `r=4`, a pair and its complement in a
length-four axis line are disjoint aliases.  The checker finds, at depth
two,

```text
r=3: 27 unordered disjoint alias pairs,
r=4: 24 unordered disjoint alias pairs,
r=5:  0 unordered disjoint alias pairs.             (5.5)
```

The `r=4` local aliases show that the width-four boundary is genuine.  This
note neither constructs a complete four-role injective common-square
stress nor proves its impossibility; the recursive thin theorem is silent
at equality.  The R-494/R-499 physical history package is in any case
registered only for `r>=5`.

### 5.2 The even-parity one-level law

For Haar measure on

```text
H={z in F_2^N:sum_j z_j=0},                          (5.6)
```

the deterministic kernel is `H^perp=<1_N>`.  Every proper coordinate
marginal is uniform product, while the nonzero top character is identically
one.  This is the smallest warning against the rejected faithfulness step.
The R-693 ten-sign completion groups the same law into five pair roles.

It is only a one-level warning.  Unlike Section 4, (5.6) alone does not
supply all common-square face maps or an all-depth hierarchy.

### 5.3 General linear-code laws

Any subgroup code `H` gives a positive Haar law and kernel `H^perp`.
Proper-role productness is a statement that coordinate projections of `H`
are onto with constant fibres.  It is compatible with nonzero internal
annihilators, as Sections 4--5.2 show.  A valid proof must therefore use
either the recursive support geometry of Theorem 2.1 or an independent
faithfulness hypothesis; positivity and CP language alone add nothing.

---

## 6. Provenance, compact factors, and signed rows

### 6.1 No automatic compact factor from a static kernel

A nonzero `b in K(mu_d)` in a static weak-limit table is not by itself a
fixed factor of the original transformation.  Its carrier can be a new
martingale-layer variable, its Walsh address can move with `d`, and the two
ordered squares can retain different hidden sources.  R-394 is an exact
all-depth illustration.

If a fixed unit phase were coherently pulled through actual equivariant
graph maps at every level, then the registered compact/typed endpoint
theorems could be invoked.  Neither kernel membership nor the
forward/adjoint identities manufacture that fixed carrier.  R-697 therefore
does not claim a new compact-factor theorem.

For the residual sector at `r>=5`, no compact-factor endpoint is needed
once the common-square marginal is known to be literal and recursively
proper: Theorem 2.1 excludes the residual earlier.

### 6.2 Signs, orientations, and arity

All character arithmetic is over `F_2`; reversing a unit sign or changing
an edge orientation leaves its Walsh exponent unchanged.  A constant
residual may be `+1` or `-1`; the modulus-one argument in (1.6) covers both.

Negative marked times do not enter the finite kernel proof.  In an actual
hierarchy they are handled by the same absolute separation and Koopman
adjoint rules as in R-394.  No positive-time chamber, Cesaro limit, density
subsequence, or replacement row is used.

The exact arity ledger is

```text
r=3:  full static R-394 P/Q stress, Section 4;
r=4:  local R-394 aliases; recursive width theorem inconclusive;
r>=5: no nonzero thin residual in a literal recursively proper square;
all r: positivity/role product alone only gives b_i in K(mu_i).         (6.1)
```

---

## 7. Exact checker and status

The checker

```text
verify_r697_walsh_kernel_salvage.py                   (7.1)
```

uses only integer and `F_2` arithmetic.  It verifies:

* the six distinct `r=3` addresses and both all-two, edge-disjoint
  coordinate matchings;
* equality and nontriviality of the three pair functionals on `V_2`;
* the hard relation (4.5) on every Haar subgroup atom and every proper-role
  projection;
* nonzero weight-eight residuals and their exact annihilation of
  `V_2 tensor V_2`;
* face surjectivity, commutation with the target-sum channel, and constant
  reverse affine-fibre counts;
* the R-664 `r=5` P/Q addresses, residual weight eight, and every
  chronological width at most four;
* the exact depth-two alias counts (5.5).

**R-697 status.**  Completed conditional kernel salvage plus exact static
counterstress.  The R-693 faithfulness step is false as stated.  It is
repaired for `r>=5` if the common one-role square is a literal recursively
proper ordered marginal.  Proving that the physical simultaneous face
square has that provenance remains a separate, unresolved theorem-strength
step.
