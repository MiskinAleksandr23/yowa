# R-886: hostile audit of R-883 shared-source replica purification

## 0. Verdict

**REPAIR REQUIRED / TRIANGULAR RELATIVE-IID GRAPH COMPILER CORRECT /
FULL SIGNED SEPARATION CORRECT / LLN AND RESPONSE RATIOS CORRECT / RANK
`m` CLAIM TRUE BUT ITS PROPER-FACE JUSTIFICATION MUST BE INSERTED / HEADER
OVERSTATES FINITE-PURE NONEXISTENCE / HAAR-LICENSED OUTPUT OF THE OPEN GATE
MUST BE TYPED EXPLICITLY.**

The substantive positive result of R-883 survives hostile reconstruction.
For every fixed finite replica count `m`, one may send the literal graph rows
late one at a time, keeping all older rows frozen.  Weak convergence of the
next one-row graph operator can then be tested against the bounded product of
the already frozen rows.  Backward iteration gives exactly the relative
product over the common root, and a final finite-catalogue diagonal choice is
compatible with arbitrary signed physical separation.  No product of two
simultaneously moving weak limits is used.

The conditional-iid calculations are also exact:

```text
E[A_m|X]=eta,
||A_m||_2^2=theta+(1-theta)/m,
||A_m-eta||_2^2=(1-theta)/m,
||E[A_m|X]||_2^2/||A_m||_2^2
 =theta/[theta+(1-theta)/m]<1.                         (0.1)
```

The claimed Schmidt and CP rank of the displayed average is indeed `m`, but
the proof as frozen omits the indispensable proper-face disintegration which
makes the two flattening catalogues orthogonal.  That missing line is easy to
supply and is stated precisely below; it must be inserted into the primary
report rather than left implicit.

There is also one scope defect.  The title and verdict say, without a method
qualifier, that purification occurs “only at infinite rank” and that there is
“NO FIXED FINITE PURE DECODER”.  R-883 proves only that its packet average and
finite noisy majorities do not produce such a decoder.  The possible
extraction of some other fixed finite pure decoder is exactly the gate which
Sections 0 and 8 label `OPEN`.  The header must say “no fixed finite pure
decoder produced / finite-pure attainment open”.

Finally, the open extraction gate must state the complete Haar input type.
A pure tensor on the finite multirow relative-product joining is not by itself
enough: a proper face can contain a complete old row and hence be nonproduct.
The gate must output a one-`T`, zero-entropy, fully separated graph-cluster
channel with product remote marginal and all proper root/remote marginals
product, together with one fixed nonzero bounded centered pure tensor attaining
conditional norm one.  The frozen prose recognizes this obstruction in
Section 4, but the displayed gate abbreviates it as “licensed graph roles” and
then calls the tail compilation “equivalent”.  That abbreviation is too weak
for a theorem dependency.

These are local exposition and typing repairs.  They do not invalidate the
relative-iid compiler, the exact purification ledger, the exchangeable scalar
mean collapse, or the common/private firewall.  R-883 still does not prove the
finite-pure attainment gate, the strict Schur release, universal multiple
mixing, or Rokhlin's theorem.

---

## 1. Frozen provenance

The primary manifest
`shared_source_replica_purification_attack_r883.sha256` has SHA-256

```text
ba3202296843beaeb388f9ba22d847d0eff71ee679c150ca6496454b2b63d18e.
```

It freezes

```text
c9d438730120b636a1c8ca5d77a0a3802b07f1221185c17fcdcf6367dddbb319
  r883_shared_source_replica_purification_attack.md

b27f78a0688aad4613344c5100643a9bf5467cc4413f7d919c39ec5ebfdf7b1c
  verify_r883_shared_source_replica_purification_attack.py
```

and pins the audited R-812, repaired R-871, R-878, frozen R-880 and R-881
inputs.  Every entry in the primary manifest passes, as do byte compilation
and execution of the primary checker.  Those mechanical checks do not cover
the weak-limit quantifiers or cure the two scope/typing defects above.

The audited one-row data are

```text
lambda_j=(id,R_j)_*mu ->lambda=mu(dx)P_x(dy),
R_j(x)=(T^(n_(1,j))x,...,T^(n_(s,j))x),
v=phi_1 tensor ... tensor phi_s,
||v||_2=1,
eta(x)=int v(y)P_x(dy),
0<theta=||eta||_2^2<1.                                  (1.1)
```

Every `phi_a` is bounded, centered and nonzero.  The R-871 subsequence may
be relabelled so that, in addition to (1.1), every new remote time is farther
from zero, from the other times in its row and from all previously selected
remote times by a threshold tending to infinity.  This is the separation
input used below.

---

## 2. Reconstruction of the triangular graph compiler

For a fixed bounded row reader `F`, write

```text
K_jF(x)=F(R_j(x)),                 KF(x)=int F dP_x.       (2.1)
```

One-row graph convergence gives `K_jF -> KF` weakly against every fixed
bounded root test.  It is enough first to state this on a countable bounded
determining algebra; bounded approximation then permits every root test
which occurs in the finite induction.

Fix `m`, bounded readers `F_1,...,F_m`, and a bounded root test `f`.  Put

```text
I(j_1,...,j_m)=int f product_(ell=1)^m K_(j_ell)F_ell dmu. (2.2)
```

With `j_1,...,j_(m-1)` frozen, the product of their readers with `f` is one
fixed bounded root test.  Hence

```text
lim_(j_m->infinity) I(j_1,...,j_m)
 =int f [product_(ell<m)K_(j_ell)F_ell] KF_m dmu.          (2.3)
```

Now `KF_m` is itself one fixed bounded root reader.  Send `j_(m-1)` late,
then continue backward.  The genuine iterated limit is

```text
lim_(j_1->infinity) ... lim_(j_m->infinity) I(j_1,...,j_m)
 =int f product_(ell=1)^m KF_ell dmu.                     (2.4)
```

Here the innermost limit is always taken first.  It is harmless to require
`j_1<...<j_m`: after the old indices have been fixed, the next index has a
cofinal tail available.  At the same choice one imposes the finitely many
lower bounds on signed cross-row gaps.  The relabelled R-871 sequence makes
those separation constraints cofinal as well.  Thus approximation, ordering
and full physical separation can be met simultaneously.

Diagonalize only after `m`, a finite reader catalogue and a tolerance have
been fixed.  Product cylinder moments determine the joint law, and (2.4)
therefore yields

```text
(X,R_(j_1)(X),...,R_(j_m)(X))
 ->mu(dx) product_(ell=1)^m P_x(dy_ell).                  (2.5)
```

A second diagonal over `m` gives a nonnested growing triangular array whose
every fixed finite marginal tends to (2.5).  It does not give a single fixed
finite reader of unbounded arity, and it does not justify placing
`m=m(j)->infinity` inside one graph-row limit.  This is exactly the order of
limits recorded by R-883.

No deeper weak-limit defect was found.  In particular, (2.3) never asserts
`K_j^*K_j ->K^*K`; the old graph rows are literal fixed functions while the
one new row is sent to its weak limit.

---

## 3. Conditional average and response ratio

Under (2.5), `V_ell=v(Y_ell)` are iid conditional on `X`, with

```text
E[V_ell|X]=eta(X),                 E|V_ell|^2=1.           (3.1)
```

For complex readers the crossed term is
`E[conj(V_ell)V_k|X]=|eta|^2`; thus the same computation works without a
hidden real-valued assumption.  For
`A_m=m^(-1)sum_ell V_ell`,

```text
E|A_m|^2
 =m^(-2)[m+m(m-1)theta]
 =theta+(1-theta)/m.                                     (3.2)
```

Conditional expectation is the orthogonal projection onto the root, so
(3.1)--(3.2) give all of (0.1).  Since `0<theta<1`, the response ratio is
strictly below one for every fixed finite `m` and tends to one only after the
finite limiting experiment has been formed.

At the literal prelimit graph stage every remote row is a deterministic
function of the same root.  Its trivial graph measurability is not the
conditional channel used in (0.1); conditional noise appears in the weak
cluster limit.  R-883 does not confuse these two levels.

---

## 4. The missing proper-face step in the rank proof

Let `A` be a proper subset of the `s` remote roles.  The least-order channel
has

```text
lambda_(X,Y_A)=mu tensor mu^A.                             (4.1)
```

Disintegrating (4.1) over `X` gives, for almost every `x`,

```text
(P_x)^A=mu^A.                                             (4.2)
```

Apply (4.2) to the two proper faces `{1}` and `{2,...,s}`.  In the
relative product of `m` rows, the role-1 supercoordinate
`Z_1=(Y_(ell,1))_(ell<=m)` has law `mu^m`, while the complementary
supercoordinate `Z_(2:s)` has law `mu^(m(s-1))`.  This is the missing reason
that the two catalogues

```text
e_ell(Z_1)=phi_1(Y_(ell,1)),
h_ell(Z_(2:s))=product_(a=2)^s phi_a(Y_(ell,a))           (4.3)
```

are nonzero and mutually orthogonal in their respective product-role
spaces.  Centering is essential here; constants would collapse the
catalogue, and zero factors would remove a diagonal coefficient.  R-871
supplies nonzero centered factors, so neither problem occurs.

The reader average, regarded in the ambient product-role syntax
`L2(mu^m) tensor L2(mu^(m(s-1)))`, is

```text
A_m=m^(-1)sum_(ell=1)^m e_ell tensor h_ell.                (4.4)
```

After normalizing (4.3), (4.4) is a diagonal Schmidt decomposition with
exactly `m` nonzero coefficients.  Therefore its flattening rank is `m`.
Every CP decomposition induces a flattening decomposition, so CP rank is at
least `m`; the displayed `m`-term expression gives the reverse inequality.
Thus

```text
Schmidt rank(A_m)=CP rank(A_m)=m.                          (4.5)
```

The full remote marginal of the relative product need not be product across
all `s` superroles.  Accordingly, (4.5) is a statement about the fixed
ambient role-reader expression, not a claim that the entire multirow joining
is a product joining.  The primary Section 4 needs (4.1)--(4.3) explicitly;
the bare observation that each individual `g_(a,ell)` is orthogonal in
`L2(mu^m)` does not by itself establish the right-hand flattening catalogue.

Odd packet majority has the analogous Walsh diagonalization.  Every odd
subset of replica labels has nonzero majority coefficient, so its exact
role-flattening and CP ranks are `2^(m-1)`.  Positive noise gives both root
signs positive posterior probability after every finite pattern, while the
infinite empirical tail recovers the root sign.  This finite/infinite
firewall is correct, but it is a model-specific obstruction, not a theorem
that no other finite pure reader exists in the graph channel.

---

## 5. Exchangeability and the directing mean

Simultaneous thinning is logically separate from the deliberately compiled
relative product.  Infinite Ramsey thinning on a countable determining
algebra, followed by a diagonal choice over arity and tests, produces
consistent row laws invariant under increasing injections.  The resulting
row sequence is spreadable and hence exchangeable.  With the root marked,
conditional de Finetti gives

```text
mu(dx) int Gamma_x(dpi) pi^(tensor infinity).             (5.1)
```

For `M(pi)=int v dpi`, the one-row root channel gives

```text
E[M|X]=eta(X).                                             (5.2)
```

The fully selected strict tail Gram gives

```text
E|M|^2=E[conj(v(Y_1))v(Y_2)]=theta=E|eta|^2.              (5.3)
```

Conditional Pythagoras in (5.2)--(5.3) yields
`E|M-eta(X)|^2=0`.  Thus the selected scalar directing mean really is root
measurable.  This says nothing about other full-row tests, and it does not
force `Gamma_x` to concentrate on one directing measure.

The R-883 common/private construction correctly witnesses that distinction.
Every collection of at most `s` physical cells is uniform product; the
chosen top packet has directing mean `rho A`, determined by the marked root,
whereas a second full-top packet has directing mean `kappa C`, with `C`
hidden from the root.  Two complete rows can reveal their common `C` only at
order at least `2s`, outside the proper-face table.  The iid-time lift is a
positive-entropy self-joining model and is explicitly not claimed to be a
zero-entropy same-`T` graph counterexample.  Its stated firewall scope is
correct.

---

## 6. Infinite-tail and fixed-observable boundary

The countable relative product supports the strong conditional law of large
numbers, so its empirical packet average equals `eta(X)` in the tail.  That
is an exact countable-coordinate statistic.  It is not one fixed bounded
reader of one fixed finite graph configuration.  The finite averages have
rank `m`, majority has still larger rank, and their arity changes with `m`.

Zero Kolmogorov--Sinai entropy does not identify replica label with orbit
time.  Every finite self-joining of zero-entropy coordinate systems still
has zero entropy, and sparse samples can look nearly independent.  Hence the
LLN and a one-site conditional covariance do not themselves yield a temporal
entropy contradiction.  R-883's infinite-tail barrier is correctly scoped.

---

## 7. Exact repair request

The following repair is necessary and sufficient for a re-audit of R-883.

1. Replace the title phrase “purify ... only at infinite rank” by a
   method-qualified phrase such as “the replica averages purify the selected
   response only in their infinite-rank limit”.  Replace the verdict phrase
   `NO FIXED FINITE PURE DECODER` by
   `NO FIXED FINITE PURE DECODER PRODUCED / FINITE-PURE ATTAINMENT OPEN`.
   Add a checker regression anchor forbidding the old unqualified verdict.

2. In Section 4, insert (4.1)--(4.3): proper-face productness implies
   `(P_x)^{\{1\}}=mu` and `(P_x)^{\{2,...,s\}}=mu^(s-1)` almost surely; after
   taking the relative product this makes the left and right replica
   catalogues orthogonal in `L2(mu^m)` and `L2(mu^(m(s-1)))`.  State that the
   rank is the ambient product-role reader rank.  Then the exact Schmidt and
   CP rank `m` conclusion is fully justified.

3. Rewrite `G_zero-entropy-shared-root-replica-finite-pure-attainment(s)` so
   that its output is explicitly a Haar-licensed one-`T` zero-entropy graph
   cluster: a fixed finite fully separated row channel with product remote
   marginal and **every proper root/remote marginal product**, plus one fixed
   nonzero bounded centered rank-one tensor whose conditional response has
   equal norm.  State that a pure tensor merely on
   `lambda^(tensor_X m)` is insufficient because one of its proper faces may
   contain a complete nonproduct row.  Remove the literal word
   `equivalently`, or qualify it as a proposed compilation target rather than
   a proved logical equivalence.

4. Regenerate the primary checker and a repaired primary manifest while
   retaining the explicit `OPEN` status of finite-pure attainment, the strict
   Schur release, the induction step, universal multiple mixing and Rokhlin's
   theorem.

No change to the triangular compiler, equations (0.3)--(0.6), the de Finetti
mean collapse, or the firewall construction is requested.

---

## 8. Audit ledger

```text
primary manifest and dependency hashes                              PASS
primary checker / byte compilation                                  PASS

one-row WOT tested only against frozen bounded root readers           PASS
backward iterated limit gives relative product over root              PASS
increasing indices and arbitrary signed physical separation           PASS
finite catalogue, m, row and infinite-tail limit order                PASS
no K_j^*K_j ->K^*K substitution                                      PASS

conditional average response, norm and L2 error                       PASS
strict finite response ratio and limiting ratio one                   PASS
proper-face disintegration needed for flattening rank              MISSING
Schmidt/CP rank m after that disintegration                           TRUE
finite majority error and rank 2^(m-1)                               PASS

spreadability/exchangeability and relative de Finetti                 PASS
selected directing mean M=eta(X)                                     PASS
full directing measure root-measurable                                NO ARROW
common/private lower-face and hidden-top firewall                     PASS
positive-entropy/non-graph scope                                      PASS

unqualified absence of every fixed finite pure decoder             OVERSTATED
finite-pure attainment                                                OPEN
Haar-licensed proper-face output typing in displayed gate       UNDERSPECIFIED
strict same-one-T Schur release                                       OPEN
universal multiple mixing / Rokhlin's theorem                         OPEN.
```

After the three local repairs above, the mathematical core of R-883 should
pass re-audit.  In its frozen form it must not yet be registered as an
audited theorem input.
