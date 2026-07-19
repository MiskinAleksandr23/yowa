# R-878: hostile audit of R-875 arbitrary-arity strict-gate direct attack

## 0. Verdict

**PASS / PURE `2s`-CUMULANT TYPING CORRECT / MULTIROW AND IID-TIME
FIREWALLS EXACT / ZERO-ENTROPY SAME-`T` SCHUR GATE OPEN.**

The frozen R-875 survives hostile audit.  Its principal new claim is exact:
after the least-order reduction, a crossed scalar Gram coefficient of two
complete `s`-packets is the normalized pure joint cumulant of their `2s`
physical readers.  This uses only productness of every marginal of size at
most `s`, centering, and a one-line partition-size argument.  Complex readers
cause no hidden problem because the first packet enters as the explicitly
listed conjugated readers.

The remaining negative analyses also pass.

1. The Schur term is correctly typed as one normalized `2s`-cumulant minus a
   product of two independently typed normalized `2s`-cumulants, divided by
   the separately controlled same-row `s`-moment `G_j`.
2. Proper-face channels send constants to constants and kill only centered
   nonconstant/top responses.  Finite polarization and currying do not delete
   the other moving physical packets.
3. Rerooting permutes a strict `(s+1)`-role channel but creates no inverse or
   fixed two-role Markov channel.
4. `P_j` is correctly identified as a global rank-one Hilbert projection,
   not coordinate conditioning.  The multirow firewall retains the positive
   covariance `theta(1-theta)` even under genuine conditioning on the full
   middle packet.
5. The common-root parity model has every global marginal of at most `s`
   physical variables equal to the fair product law.  Its two-complete-row
   remote face is explicitly nonproduct and has size `2s`, so it lies outside
   the lower-mixing table rather than contradicting it.
6. The iid-time Walsh channel, complete proper role-process faces, and all
   one-row reroot symmetries are exact.
7. The lift is honestly scoped as positive-entropy Bernoulli and directly
   imposed, not as a scalar-power graph cluster of a zero-entropy system.

The primary checker contains a few unusual-looking tests, but none is an
unsound regression: repeated coordinate indices are used deliberately to
check a sign-square norm, the cumulant recursion is called only on distinct
indices, and the constant-channel assertion is redundant but correct.  Its
finite values of `s`, row count, and time-block length are executable shadows;
the uniform proofs are in the report and are independently audited below.

R-875 proves neither the `2s`-cumulant Schur release, the least-order
induction step, universal multiple mixing, nor Rokhlin's theorem.

---

## 1. Frozen provenance and scope

The primary manifest
`arbitrary_arity_strict_gate_direct_attack_r875.sha256` has SHA-256

```text
7c482493d1bb13a276c0480e95791187e191be86d1c9377b84de1fd3b9e94eb7.
```

It freezes

```text
834a3d457572f0cfe6dcd17942bd082b7185d62423cc89cdbade793e1733a47b
  r875_arbitrary_arity_strict_gate_direct_attack.md

5e98db82137cbfba3a4e5e29448db86543bf7a3ed85b67d53f7b219662c38099
  verify_r875_arbitrary_arity_strict_gate_direct_attack.py
```

and pins the repaired R-871 reduction and the R-873 hostile audit.  All
manifest entries and the primary checker pass.  The input scope is precisely
the strict branch of the least failed order `s+1`:

```text
s>=3,
T invertible, mixing and zero entropy,
T mixing through order s,
0!=phi_1,...,phi_s in L_infinity intersect L2_0,
one tail-fully-separated literal s-packet selector,
0<theta<1.                                                (1.1)
```

The parity firewalls are constructed uniformly already for `s>=2`; the
`s=2` case corresponds to the separate two-packet R-870 wall.  This extension
of the firewall's range does not change the `s>=3` input attacked by R-875.

---

## 2. The crossed Gram is a pure `2s`-cumulant

For two selected rows `i<k`, write

```text
X_(a,i)=U^(n_(a,i))phi_a,
X_(a,k)=U^(n_(a,k))phi_a,
d=product_a||phi_a||_2.                                  (2.1)
```

With the convention `<f,g>=int conjugate(f)g dmu`, the crossed Gram is

```text
C_(i,k)=d^(-2) E product_(a=1)^s
                    conjugate(X_(a,i)) X_(a,k).          (2.2)
```

All `2s` physical times in (2.2) are mutually escaping.  Along a convergent
reader-law subsequence, mixing through order `s` makes every marginal of at
most `s` listed readers the product of its one-coordinate laws.  This applies
without change to `conjugate(X_(a,i))`: conjugation preserves boundedness and
zero mean, and lower mixing is stable under replacing a fixed test by its
complex conjugate.

Consider a non-one-block partition of the `2s` reader indices.  Since it has
at least two blocks, not every block can have size greater than `s`; hence one
block `B` satisfies

```text
1<=|B|<=s.                                                 (2.3)
```

If `|B|=1`, its cumulant is its zero mean.  If `2<=|B|<=s`, productness of
that marginal makes its joint cumulant zero.  Therefore the product of block
cumulants for this partition contains a zero factor.  Every nontrivial
partition term vanishes, so the moment-cumulant formula gives

```text
C_(i,k)=d^(-2) kappa_(2s)(
  conjugate(X_(1,i)),...,conjugate(X_(s,i)),
  X_(1,k),...,X_(s,k))                                   (2.4)
```

in the pair-cluster limit.  No product marginal of size greater than `s` is
used.  In particular, the two complete remote packets themselves form a
`2s`-coordinate face and are not asserted product.

The word “pure” is thus justified: every decomposable partition contribution
has vanished.  It does not mean that lower mixing has made the surviving
one-block cumulant zero.

---

## 3. The Schur product has the correct conjugations and arities

Use

```text
C_(i,j)=<xi_i,xi_j>,          G_j=<xi_j,xi_j>.            (3.1)
```

With the linear-in-the-second-variable convention implicit in (2.2),

```text
P_j f=xi_j <xi_j,f>/G_j,
<xi_i,P_j xi_k>=C_(i,j)C_(j,k)/G_j.                      (3.2)
```

Thus no missing complex conjugate occurs in the frozen formula

```text
R_(i,j,k)=C_(i,k)-C_(i,j)C_(j,k)/G_j.                    (3.3)
```

Each crossed `C` is separately a normalized `2s`-cumulant of the form
(2.4), possibly on a different pair marginal of a common late triple law.
Their product is a product of scalar cumulants, not a cumulant on a
role-deleted face.  The denominator is different in type:

```text
G_j=d^(-2) int product_a U^(n_(a,j))|phi_a|^2 dmu ->1,   (3.4)
```

and (3.4) uses only the known `s`-fold mixing of the fixed functions
`|phi_a|^2`.

Tail-uniform equicorrelation gives

```text
R_(i,j,k)->theta-theta^2=theta(1-theta)>0.               (3.5)
```

There is no hidden `3s`-order tower law: lower mixing controls at most `s`
of the `3s` physical coordinates in a triple block.

---

## 4. Proper faces, constants, polarization, and currying pass

Let `K:L2(mu^s)->L2(mu)` be the one-row conditional channel.  Every proper
joining marginal containing the root and fewer than all `s` remote roles is
product.  Therefore its proper-face channel is

```text
K_A g=(int g dmu^A) 1.                                   (4.1)
```

In particular `K_A 1=1`: a proper-face Markov channel is not the zero
operator.  Its restriction to centered nonconstant functions is zero.  When
the root test and active remote readers are centered, inserting a constant in
one omitted role consequently gives a zero multilinear coefficient.

Finite polarization only takes linear combinations of such coefficients; it
does not turn a zero missing-role monomial into a nonzero fixed lower-role
response.  R-875 states this restricted conclusion and explicitly preserves
constants.

Currying with fixed nonconstant readers in `s-2` roles may define a nonzero
algebraic bilinear form, but on row `j` its literal pullback still contains

```text
product_(a notin {p,q}) U^(n_(a,j))h_a.                  (4.2)
```

Absorbing (4.2) into a reader makes the reader depend on `j`.  Integrating
against arbitrary centered `h_a` does not give a positive unital proper-face
conditional channel.  Hence currying does not produce the fixed two-packet
syntax required by R-870.

---

## 5. Rerooting and the projection/conditioning distinction pass

Rerooting one `(s+1)`-role graph row subtracts the chosen root time from all
times and permutes the roles.  It preserves the full arity; it does not make
`K` invertible or identify all rerooted channels on one fixed remote tensor
space.  Combining different rows also introduces row-dependent translations.

The one-row noisy-parity density

```text
2^(-(s+1))(1+rho product_(a=0)^s y_a)                    (5.1)
```

is invariant under every coordinate permutation.  Every reroot therefore has
the same strict top coefficient `rho`, while all proper faces remain product.
This exact symmetric model refutes any purely one-row reroot argument for norm
attainment.  It does not refute a genuinely same-one-`T` multirow argument.

The Schur operator

```text
P_j=|xi_j><xi_j|/G_j                                    (5.2)
```

is a global rank-one Hilbert projection.  It is neither conditional
expectation onto a coordinate face nor a Markov operator, so proper-face
productness supplies no tower law for it.

The firewall survives genuine conditioning too.  In the common-root model,
the full middle row is equivalent to the data

```text
(A_(1,j),...,A_(s-1,j),H_j),       H_j=X B_j.            (5.3)
```

The `A_(a,j)` are independent of all packet parities.  Therefore conditioning
on the entire vector `(Y_(1,j),...,Y_(s,j))` gives the same conditional law of
`H_i,H_k` as conditioning only on `H_j`.  With `theta=rho^2`,

```text
E[H_i|Y_j]=theta H_j,
E[H_k|Y_j]=theta H_j,
E[H_iH_k|Y_j]=theta,
Cov(H_i,H_k|Y_j)=theta(1-theta)>0.                        (5.4)
```

The primary checker verifies (5.4) after conditioning on `H_j`; the
independent R-878 checker enumerates the full middle vector and confirms the
equivalence in (5.3).

---

## 6. The common-root multirow parity law has the advertised marginals

Let `X` be fair, let independent `B_j` have mean `rho`, and let all
`A_(a,j)`, `a<s`, be independent fair signs.  Define

```text
Y_(a,j)=A_(a,j)                              for a<s,
Y_(s,j)=X B_j product_(a<s)A_(a,j),
H_j=product_(a=1)^sY_(a,j)=X B_j.            (6.1)
```

The one-row density is exactly (5.1), with root `X`.  Hence every proper
one-row face is fair product and the top conditional response is
`E[H_j|X]=rho X`.

### 6.1 Every global marginal of size at most `s` is product

Take any selection from the common root and all remote variables.

* If every selected row is incomplete, then in each row containing
  `Y_(s,j)` at least one unselected fair mask `A_(a,j)` remains.  That mask
  makes the selected row variables fair and independent of `X` and of all
  other rows.  Rows not containing `Y_(s,j)` consist only of independent
  masks.
* A selection of at most `s` variables can contain a complete remote row only
  if it contains exactly those `s` variables and nothing else.  That row is
  uniform: its first `s-1` coordinates are fair masks and its parity
  `H_j=X B_j` is fair because `X` is fair.

Therefore every marginal of at most `s` physical variables is the fair
product law.  The proof is uniform in `s` and in the number of rows.

### 6.2 The `2s` remote face is deliberately nonproduct

For two complete rows `i!=k`, each row is individually uniform, but

```text
E[H_iH_k]=E[B_iB_k]=rho^2=theta>0.                       (6.2)
```

Thus their joint `2s`-variable remote face is not product.  This is required
for the strict Gram and is explicitly acknowledged by R-875.  It is neither
a marginal of size at most `s` nor a proper face of either individual
`(s+1)`-role row.  Treating the two complete packets as two “giant roles”
would change the physical marginal table and is forbidden.

For three rows the same law gives unit packet norms, crossed Gram `theta`,
and Schur/conditional residual `theta(1-theta)`.  Since all blocks of size at
most `s` in a two-row `2s` family are product and centered, its pure top
cumulant is exactly the full moment `rho^2`.

---

## 7. The iid-time Walsh channel and reroot symmetry are exact

Take iid copies of the full one-time construction over `t in Z`.  For one
row and finite time sets `E_a`, the conditional expectation factorizes over
time.  At a fixed time a nonempty remote Walsh character has nonzero response
only when it uses all `s` roles.  Consequently

```text
E[product_(a=1)^s Y_(a,E_a) | (X_t)_t]
 =rho^|E| X_E,       if E_1=...=E_s=E,
 =0,                 otherwise.                          (7.1)
```

The empty synchronized set correctly gives the constant `1`.  Deleting any
role kills every nonconstant centered coefficient but not constants.

At every time the one-row density depends only on the full product of its
`s+1` coordinates.  The complete process law is therefore invariant under
every permutation of the role processes, and (7.1) holds after every one-row
reroot with the new root in place of `X`.

Every proper collection of complete role processes is an independent family
of fair Bernoulli processes: the corresponding one-time face is product and
the lift is independent over time.  The multirow copy retains the exact
same-time Gram, cumulant, and Schur formulas.

---

## 8. Positive entropy and non-graph scope are correct

The iid-time lift is a nondegenerate finite-alphabet Bernoulli shift.  It has
positive entropy already because its fair root process is a factor.  This
does not conflict with the zero-entropy hypothesis of the target gate.

Moreover, the stationary joining was imposed directly.  It is not the weak
limit of mutually separated scalar powers of the common marginal
transformation.  That marginal is Bernoulli and mixing of all orders, so all
of its genuinely separated graph clusters are product.

The construction is therefore a firewall against arguments using only the
enumerated marginal/cumulant/reroot/positivity data.  It is not a graph
counterexample to the induction step or to Rokhlin's theorem.

---

## 9. Audit of the primary checker regressions

The primary checker passes and its unusual lines are correctly typed.

1. `moment(law, indices+indices)==1` deliberately repeats each sign index.
   Since signs square to one, this is the exact packet-norm-square check; it
   is not an attempt to form a marginal with duplicate coordinate labels.
2. The cumulant recursion groups partitions by the block containing the
   first index:

   ```text
   moment(S)=sum_(A subset S, first in A) kappa(A) moment(S\A). (9.1)
   ```

   All actual cumulant calls use distinct coordinate indices, so conversion
   of the chosen extra block to a set loses no multiplicity.
3. The constant assertion divides the mass of a root fiber by itself.  It is
   redundant, but it faithfully checks the unital identity `K_A 1=1` and is
   not used to infer a nontrivial response.
4. Exhaustion of global lower marginals is run at `s=3`, pure cumulants at
   `s=3,4`, reroots at `s=3,4,5`, and Walsh blocks at `s=3` and two times.
   These are finite regression shadows.  The report's independent-mask and
   time-factorization proofs, not the finite loops, establish all `s` and all
   finite blocks.

The independent checker below uses a different `rho`, checks `s=2` and
`s=3` marginal tables, and conditions on every full middle packet vector.

---

## 10. Final audited ledger

```text
<=s product marginals + centered complex readers
 ->crossed Gram is a pure normalized 2s-cumulant;              PASS

Schur product/conjugation/same-row denominator typing;         PASS
proper-face constants and centered top deletion;               PASS
finite polarization and nonconstant currying no-descent;       PASS
one-row reroot symmetry gives no inverse;                      PASS
P_j distinguished from genuine conditioning;                  PASS

common-root multirow law: every <=s marginal product;          PASS
two-complete-row 2s remote face nonproduct;                    PASS
strict Gram and full-middle conditional residual;              PASS
iid-time Walsh channel and all one-row reroots;                PASS
positive-entropy / directly imposed non-graph scope;           PASS
primary checker regression semantics;                          PASS

same-one-T zero-entropy chronology
 ->2s-cumulant Schur release;                                  OPEN
least-order induction step / universal multiple mixing;        OPEN
Rokhlin's theorem;                                             OPEN
same-one-T graph counterexample;                               NONE.
```

The R-878 verdict is **PASS**.  R-875 identifies the exact first uncontrolled
cumulant and constructs a sharp dynamic firewall, but leaves the genuinely
dynamical zero-entropy graph-origin lemma untouched.
