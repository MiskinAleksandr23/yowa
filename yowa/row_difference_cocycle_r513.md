# R-513: graph-row difference cocycles, scalar holonomy, and the one-match WOT boundary

## 0. Scope and verdict

Let `T` be one invertible mixing probability-preserving transformation on a
standard probability space.  Let

```text
nu_m=(x |-> (T^(p_0(m))x,...,T^(p_(r-1)(m))x))_*mu -> lambda       (0.1)
```

be an **ordinary** limit with

```text
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                            (0.2)
```

The purpose of this note is to retain information that two or three rows
come from integer powers of this one `T`, instead of replacing `lambda` by
an arbitrary pairwise-independent joining.

There is one exact origin-sensitive invariant and one sharp boundary.

1. Give two rows an arbitrary relative common translation and extract all
   cross-differences.  Every cross-difference is then either one fixed
   integer or escapes in modulus.  The fixed differences form a partial
   matching.  In the two-row limiting Markov operator, that matching is an
   exact multiplicative-domain coordinate algebra; every unmatched
   one-coordinate block is zero by mixing.

2. For three simultaneous rows, fixed difference labels are a genuine
   integer cocycle.  Along a chain the labels add, and the three pairwise
   Markov operators compose exactly on the matched coordinate algebra.
   They need not compose on its orthogonal complement.  This is the legal
   remnant of finite-stage one-generator multiplication after WOT passage.

3. A recurrent **full** affine match gives a weighted coordinate
   permutation

   ```text
   (S_(sigma,c)x)_i=T^(c_i)x_(sigma(i))
   ```

   which preserves `lambda`.  If `lambda` has every proper marginal
   product and is nonproduct, then for `q=ord(sigma)` the cycle sums

   ```text
   C_i=sum_(t=0)^(q-1)c_(sigma^t(i))                              (0.3)
   ```

   must all be equal.  Equivalently, the coordinate-power part of the
   stabilizer of a nonproduct PI joining is only the diagonal copy of
   `Z`.  A nonconstant `C` forces `lambda=mu^r` by ergodicity of a product
   of nonzero powers of `T`.

4. Difference types from several recurrent row comparisons must multiply
   in the wreath product `Z^r semidirect S_r`.  Thus every word in the
   recurrent row-shape group must have scalar cycle sum.  For example, a
   cyclic role rotation and an oppositely oriented twisted rotation whose
   product is a nonconstant coordinate-power vector cannot both recur in
   one PI bad sequence.  This is a concrete three-row obstruction peculiar
   to one-`Z` graph origin.

5. The obstruction is not universal.  Every separated row sequence has a
   further subsequence, still converging ordinarily to the same `lambda`,
   on which two distinct late rows have at most one bounded cross-match
   after **any** relative common translation.  This is an exact Sidon/
   hierarchical thinning.  Hence full affine recurrence, and therefore
   the stabilizer obstruction, can be removed without losing the bad
   limit.

6. The ordered two-star diagonal has a different outcome.  Freezing the
   first row and sending the second row far enough produces the conditional
   independent square and its projection Markov operator.  The same inner
   limit necessarily destroys every second bounded cross-match.  A full
   recurrence diagonal and the conditional-square diagonal therefore
   cannot be identified by ordinary convergence.

7. The boundary is sharp.  A stationary noisy-XOR PI joining has a positive
   Markov self-coupling with exactly one matched coordinate, all other
   cross-coordinate marginals product, and a norm-one vector orthogonal to
   the matched-coordinate algebra.  Also `U^n->0`, `U^(-n)->0` WOT on the
   centered space while `U^(-n)U^n=I`.  Thus neither positivity nor the
   vanishing unmatched WOT blocks gives strict contraction or product.

The new usable conditional theorem is consequently exact: a recurrent
full affine row-difference type with non-scalar cycle holonomy rules out a
PI defect.  The precise general boundary is the hereditary one-match
subsequence.  No assertion `pairwise independent => product` is made.

---

## 1. Gauged two-row comparison and finite difference extraction

Write `[r]={0,...,r-1}`.  Common translation of every time in one row does
not change its graph law.  Therefore, for arbitrary index sequences

```text
a_k->infinity,             b_k->infinity
```

and arbitrary `q_k in Z`, consider the genuine two-row graph joining

```text
eta_k = law_mu(
  (T^(p_j(a_k))x)_(j in [r]),
  (T^(p_i(b_k)-q_k)x)_(i in [r])).                    (1.1)
```

Its marginals are `nu_(a_k)` and `nu_(b_k)`.  Put

```text
delta_(i,j)(k)=p_i(b_k)-q_k-p_j(a_k).                 (1.2)
```

### Proposition 1.1 (finite cross-difference type)

After one subsequence extraction, simultaneously:

```text
delta_(i,j)(k)=c_(i,j) for every k,       or
|delta_(i,j)(k)|->infinity,                           (1.3)
```

for every `(i,j) in [r]^2`, and `eta_k->eta` ordinarily
on a countable determining algebra.  The constant pairs form a partial
bipartite matching `M subset [r]_B times [r]_A`.

For `(i,j) in M`, the `(X_j,Y_i)` marginal of `eta` is the graph law

```text
Y_i=T^(c_(i,j))X_j.                                  (1.4)
```

For `(i,j) notin M`, that marginal is `mu tensor mu`.

#### Proof

An integer sequence has a subsequence which is constant or escapes every
finite set.  Indeed, either one value occurs infinitely often, or every
finite set has only finitely many occurrences.  Apply this dichotomy
successively to the finite family of `r^2` sequences in (1.2).  The joining
space defined by a fixed countable generating algebra is compact metrizable,
so extract once more to obtain `eta`.

If one `i` were constantly matched to distinct `j,j'`, then

```text
p_(j')(a_k)-p_j(a_k)=c_(i,j)-c_(i,j')                (1.5)
```

would be bounded, contrary to (0.2).  The same subtraction on the other
side excludes two `i` incident to one `j`.  Hence `M` is a matching.

For an edge, every finite-stage pair satisfies (1.4).  For each bounded
`h` from a countable dense family,

```text
int |h(Y_i)-h(T^cX_j)|^2 d eta_k=0.                  (1.6)
```

This is a finite sum of rectangle tests, so it passes to the limit and
proves (1.4).  For a nonedge, its pair marginal is the graph of
`T^(delta_(i,j)(k))`; mixing and (1.3) give `mu tensor mu`.  QED.

The extraction is only finite pigeonhole plus a countable compactness
diagonal.  It does **not** produce a large matching.  The gauge `q_k` is
important: it is the relative common shift between the two orbit rows.
Choosing it can expose an affine shape match which is invisible if both
rows are first normalized at a preassigned role.

---

## 2. The Markov partial multiplicative domain

Both marginals of `eta` are `lambda` because (0.1) is ordinary and
`a_k,b_k->infinity`.  Define the bistochastic Markov contraction

```text
K:L2(lambda)_B -> L2(lambda)_A,
(KF)(X)=E_eta(F(Y)|X).                                (2.1)
```

It commutes with the diagonal Koopman operator of `T^(times r)`.

Let `I` be the set of matched roles in the second row and write their
partners as `sigma(i)` and their offsets as `c_i`.  On the coordinate
sigma-algebra `B_I`, define

```text
(Phi_I H)(X)=H((T^(c_i)X_(sigma(i)))_(i in I)).       (2.2)
```

### Proposition 2.1 (exact partial MD identities)

For bounded `H in B_I` and bounded `F in L2(lambda)`,

```text
K H=Phi_I H,
K(HF)=(Phi_I H)K(F),
K^*(Phi_I H)=H,
K^*K H=H.                                            (2.3)
```

Thus `K` is isometric and multiplicative on the whole matched-coordinate
algebra.  For every unmatched pair `(i,j)` and centered `f,g in L2(mu)`,

```text
<K(f o pi_i),g o pi_j>_(L2(lambda))=0.                (2.4)
```

#### Proof

Equation (1.4) holds simultaneously on all matched coordinates, so
`H(Y)=Phi_IH(X)` almost surely.  Conditional expectation gives the first
two identities.  Conditioning the same equality in the reverse direction
gives the third, and the fourth follows.  Equation (2.4) is exactly the
product two-coordinate marginal of Proposition 1.1.  QED.

This is stronger than merely saying that `K` is a positive contraction,
but much weaker than `K` being a coordinatewise graph map.  In particular,
(2.4) controls only its one-coordinate matrix blocks.  Section 7 gives a
positive norm-one top-sector action compatible with all these identities.

---

## 3. Three rows: the exact difference cocycle and its licensed product

Take three rows with arbitrary gauges and write their displayed times as

```text
t_(u,i,k)=p_i(n_(u,k))-q_(u,k),
u in {0,1,2},                  i in [r].              (3.1)
```

Extract simultaneously so that every difference between two displayed
sites is constant or escapes, and so that the three-row graph laws converge.
Declare two sites equivalent when their difference is constant.

### Proposition 3.1 (integer cocycle)

Every equivalence class contains at most one site from each row.  If

```text
t_(1,j,k)-t_(0,i,k)=a,
t_(2,l,k)-t_(1,j,k)=b,                               (3.2)
```

then necessarily

```text
t_(2,l,k)-t_(0,i,k)=a+b.                             (3.3)
```

In the limiting three-row joining,

```text
X^(1)_j=T^aX^(0)_i,
X^(2)_l=T^bX^(1)_j=T^(a+b)X^(0)_i.                   (3.4)
```

Let `K_(uv)` be the Markov operator from row `v` to row `u`.  On every
coordinate algebra carried by classes meeting all three rows,

```text
K_(02)=K_(01)K_(12).                                 (3.5)
```

#### Proof

Within-row separation proves the first statement.  Equations (3.3) and
(3.4) are respectively subtraction of integers and passage of the fixed
graph identities to the limit.  On a class meeting all three rows, both
sides of (3.5) send a coordinate function `h` to
`h(T^(a+b)X^(0)_i)`.  The module identity (2.3) extends this equality to
the generated coordinate algebra.  QED.

Equation (3.5) is the legitimate same-one-`T` composition law.  There is
no general equality on all of `L2(lambda)`: `K_(01)K_(12)` is the Markov
composition obtained by conditionally resampling through the middle row,
whereas `K_(02)` is the actual `(0,2)` marginal of the common three-row
joining.  Equality outside the deterministic MD would be an unproved
conditional-independence assertion and an illegal multiplication of WOT
limits.

---

## 4. Full affine recurrence and scalar holonomy

A full difference type is a permutation `sigma in S_r`, an offset vector
`c in Z^r`, and row pairs `a_k,b_k->infinity` for which some `q_k in Z`
satisfies

```text
p_i(b_k)-q_k=p_(sigma(i))(a_k)+c_i
                         for every i and k.           (4.1)
```

Adding a scalar vector to `c` only changes `q_k`.  Define

```text
(S_(sigma,c)x)_i=T^(c_i)x_(sigma(i)).                 (4.2)
```

Then exactly

```text
nu_(b_k)=(S_(sigma,c))_*nu_(a_k).                    (4.3)
```

Ordinary convergence on both arms is decisive here.

### Proposition 4.1 (recurrent type gives a stabilizer)

Every full type (4.1) satisfies

```text
(S_(sigma,c))_*lambda=lambda.                         (4.4)
```

If the two arms merely had cluster limits `lambda_A,lambda_B`, the only
valid conclusion would be `S_*lambda_A=lambda_B`.

#### Proof

For bounded rectangle tests, (4.3) passes to the two ordinary limits in
(0.1), giving (4.4).  The last assertion is the same calculation with two
possibly different marginal limits.  QED.

The following joining lemma is the rigidity input.

### Theorem 4.2 (coordinate-power stabilizer rigidity)

Assume that every proper marginal of `lambda` is product.  If

```text
P_v=(T^(v_0),...,T^(v_(r-1)))
```

preserves `lambda` for a nonconstant `v in Z^r`, then

```text
lambda=mu^r.                                          (4.5)
```

#### Proof

Choose one value `beta` taken by `v` and put

```text
J={i:v_i=beta},                I=[r] minus J.         (4.6)
```

Choose `beta` so that both sets are nonempty.  Combining `P_v` with the
inverse diagonal power shows that `lambda` is invariant under

```text
A_I times Id_J,
A_I=product_(i in I)T^(v_i-beta).                    (4.7)
```

Every exponent in `A_I` is nonzero.  Since `T` is mixing, a finite product
of its nonzero powers is mixing, hence ergodic, on `(X^I,mu^I)`.  The
`I`- and `J`-marginals of `lambda` are `mu^I` and `mu^J`.

For centered `f in L2(mu^I)` and bounded `g in L2(mu^J)`, invariance gives

```text
int f(x_I)g(x_J)d lambda
 =int A_I^n f(x_I)g(x_J)d lambda.                    (4.8)
```

Average in `n`.  The mean ergodic theorem sends the average of `A_I^nf`
to zero in `L2(mu^I)`.  Cauchy--Schwarz under `lambda`, using its fixed
`I`- and `J`-marginals, sends the right side to zero.  Thus the two blocks
are independent.  Their marginals are product, proving (4.5).  QED.

Let `q=ord(sigma)`.  Iterating (4.2) gives

```text
S_(sigma,c)^q=P_C,
C_i=sum_(t=0)^(q-1)c_(sigma^t(i)).                   (4.9)
```

The vector `C` is constant on every cycle of `sigma`.

### Corollary 4.3 (scalar-holonomy constraint)

If `lambda` is a nonproduct PI joining and (4.1) recurs, then

```text
C_0=C_1=...=C_(r-1).                                 (4.10)
```

For `sigma=Id`, every `c_i` must be equal, so the apparent recurrence is
only a common row translation.  Condition (4.10) is unchanged by replacing
`c` by `c+d(1,...,1)`.

#### Proof

Proposition 4.1 makes `S_(sigma,c)` a stabilizer, hence (4.9) makes `P_C`
a stabilizer.  Theorem 4.2 makes a nonconstant `C` impossible.  QED.

This packages the origin constraint as a group statement.  Let `G_row` be
the subgroup of `Z^r semidirect S_r` generated by all recurrent full row
difference types of the one ordinary witness.  Every word `g in G_row`
stabilizes `lambda`; therefore the cycle-sum vector of every such word is
scalar.  In particular, two individually harmless types can be jointly
forbidden.

For a concrete three-row example at `r=3`, let `sigma=(012)`.  Let

```text
g=S_(sigma,0),
h=S_(sigma^(-1),d),               d nonconstant.      (4.11)
```

Each permutation has one cycle, so its own cycle sum is automatically
scalar.  But the exact row-difference composition is

```text
h g=P_d.                                               (4.12)
```

If three simultaneous row comparisons realize `g` from row zero to row
one and `h` from row one to row two, Proposition 3.1 forces (4.12).  Then
Theorem 4.2 gives product.  Arbitrarily selected pairwise joinings have no
reason to obey this wreath-product cocycle.

---

## 5. Exact time equality, the ordinary diagonal, and Sidon thinning

The scalar-holonomy condition is real but cannot be forced from an
arbitrary bad row.

For a finite integer set `B`, write

```text
gap(B)=min_(u!=v in B)|u-v|,
diam(B)=max(B)-min(B).                                (5.1)
```

Put `B_m={p_i(m):i in [r]}`.

### Lemma 5.1 (a frozen first row loses every second match)

Fix one row `B_a` and `R<infinity`.  For all sufficiently large `b`, every
relative translate of `B_b` and `B_a` has at most one pair of sites at
distance at most `R`.

#### Proof

Two such matches, using distinct sites `u_1,u_2 in B_a` and
`v_1,v_2 in B_b`, would give after subtraction

```text
gap(B_b)<=|v_1-v_2|<=diam(B_a)+2R.                   (5.2)
```

The right side is fixed while `gap(B_b)->infinity`.  QED.

This lemma is the exact ordinary-limit obstruction.  Normalize
`p_0(m)=0`, disintegrate

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
(QF)(x)=int F(y)dkappa_x(y),                          (5.3)
```

and put

```text
Q_mF(x)=F((T^(p_i(m))x)_(i=1)^(r-1)).                (5.4)
```

Ordinary graph convergence says `Q_mF->QF` weakly for every fixed bounded
`F`.  Hence, for fixed `m`,

```text
lim_n int A Q_mF Q_nG dmu=int A Q_mF QG dmu,
lim_m int A Q_mF QG dmu=int A(QF)(QG)dmu.             (5.5)
```

Enumerate a countable determining family as `(A_l,F_l,G_l)`.  Choose
`a_M` so that, for every `l<=M`, the outer-limit error in (5.5) is less
than `1/(2M)` and all gaps in its row exceed `M`.  With this `a_M` frozen,
choose `b_M` so that all first `M` inner-limit errors are less than
`1/(2M)`, all gaps in its row exceed `M`, and

```text
min_(i,j>=1)|p_i(b_M)-p_j(a_M)|>M.                   (5.6)
```

The resulting ordinary graph diagonal converges to

```text
mu(dx)kappa_x(dy)kappa_x(dz).                         (5.7)
```

The error on each of the first `M` tests is at most `1/M`.  Hence this is
one ordinary diagonal, not merely an iterated-limit symbol.

Its Markov operator between the two full arms is the conditional
expectation onto the common-anchor algebra.  It kills the orthogonal
complement of that algebra.  But Lemma 5.1 shows why the inner limit in
(5.5) cannot retain a second fixed cross-match, let alone the full matching
needed in Section 4.  A simultaneous full-recurrence diagonal and the
ordered conditional-square diagonal are different triangular limits.

There is also a hereditary version which removes full recurrence entirely.

### Proposition 5.2 (universal one-match subsequence)

Every sequence `(B_m)` with `gap(B_m)->infinity` has a subsequence, again
denoted `(B_k)`, such that for every fixed `R`, all sufficiently late
distinct `j,k` and all relative translations of the two rows have at most
one cross-pair at distance at most `R`.  The subsequence may be taken inside
any ordinary graph-convergent subsequence and therefore retains `lambda`.

#### Proof

Choose recursively so that

```text
gap(B_k)>k^2[1+sum_(l<k)(1+diam(B_l))].               (5.8)
```

This is possible because the gaps escape.  If `j<k` admitted two
`R`-matches after arbitrary common translations, the translations cancel
on subtraction and give

```text
gap(B_k)<=diam(B_j)+2R,                               (5.9)
```

contrary to (5.8) for late `k`.  Further thinning preserves ordinary
convergence.  QED.

After applying Proposition 1.1 to any two-row comparison from this
subsequence, the fixed-difference matching has size at most one.  The same
largest-row subtraction shows that, for any fixed finite number of rows,
the incidence graph between row vertices and bounded-difference classes is
a forest.  Thus a three-row class may carry the cocycle (3.3), but two
independent classes cannot close a bounded-difference cycle.  A full match
of `r>=2` roles already gives a four-cycle between two row vertices and is
excluded.

This is an exact time-equality/Sidon obstruction, not a density estimate:
on the selected tail the forbidden full matches are absent.

---

## 6. Why WOT limits do not add a contraction

Let `U` be the Koopman unitary on `L2_0(mu)`.  Mixing gives

```text
U^n->0 WOT,             U^(-n)->0 WOT,               (6.1)
```

but

```text
U^(-n)U^n=I.                                             (6.2)
```

Thus individual escaping cross-differences do not determine a same-index
product.  This failure remains inside the abelian algebra generated by one
`U`.

There is a literal graph-row version.  Compare the separated two-site rows

```text
A_n=(0,n),                 B_n=(n,0).                 (6.3)
```

The corresponding-role differences are `n` and `-n`, so both associated
powers have WOT limit zero on the centered space.  The **full** difference
matrix, however, has the two zero cross-edges

```text
B_0-A_1=0,                 B_1-A_0=0.                 (6.4)
```

The two-row Markov operator is the coordinate-swap unitary, not zero.
Equations (6.1)--(6.4) show both necessary cautions: inspect the entire
bipartite difference type, and do not multiply WOT limits.

Even when the full difference type has no fixed edge, Proposition 1.1
only annihilates one-coordinate blocks.  A higher-support action is a
same-index nonlinear product and is not determined by (6.1).  The next
section realizes that boundary with a positive Markov kernel.

---

## 7. Noisy XOR and a positive norm-one top block

Let `beta` be the fair Bernoulli shift on `{-1,1}^Z`.  Take independent
fair Bernoulli processes `A_1,A_2` and an independent iid sign process `N`
with

```text
E N_0=rho,                  0<|rho|<1.                (7.1)
```

Set pointwise

```text
A_0=N A_1 A_2.                                         (7.2)
```

The law `lambda_rho` of `(A_0,A_1,A_2)` is a diagonally Bernoulli joining
of three copies of `beta`.  Every proper role-process marginal is product,
while

```text
E A_0(0)A_1(0)A_2(0)=rho!=0.                          (7.3)
```

Thus it is PI and nonproduct.

Let `H` be another independent fair Bernoulli process and define a second
arm by

```text
B_0=A_0,                B_1=H A_1,       B_2=H A_2.  (7.4)
```

Then `(B_0,B_1,B_2)` again has law `lambda_rho`, since
`B_0=N B_1B_2`.  The only deterministic cross-coordinate match is
`B_0=A_0`; every other cross pair of role processes is product.  Let `K`
be the resulting Markov operator from the `B` arm to the `A` arm.

For the centered top-parity variable

```text
h(a)=a_0(0)a_1(0)a_2(0)-rho                           (7.5)
```

one has

```text
K h=h,                       ||h||_2^2=1-rho^2.       (7.6)
```

Moreover `h` is orthogonal to the anchor algebra: the process `N` is
independent of `A_0=N(A_1A_2)`, because `A_1A_2` is an independent fair
Haar mask.  On the other hand, `K` sends every centered function of `B_1`
alone or `B_2` alone to zero.  Hence this is a positive, unital,
diagonal-shift-intertwining Markov contraction satisfying the one-match MD
and every unmatched one-coordinate zero in Section 2, while retaining a
norm-one vector off the matched algebra.

This model is not an off-diagonal cluster of its Bernoulli marginal;
Bernoulli shifts mix of all orders.  It is an implication stress showing
that the difference-type Markov identities alone do not yield strict
contraction.  The ordered construction (5.7) selects the conditional
independent coupling instead and has a different `K`.

The same noisy-XOR law also tests the holonomy boundary.  It is invariant
under pure role permutations, whose cycle sums are scalar.  It is not
invariant under a nonconstant coordinate-power vector: iterating such a
vector separates at least one time group, and the iid proper-marginal law
makes the transformed top moment in (7.3) equal zero.  Thus scalar holonomy
is a genuine necessary constraint, but scalar permutation symmetry does
not itself imply product.

---

## 8. Quantifier and claim audit

1. The starting convergence (0.1) is ordinary on one fixed countable
   determining algebra.  Both arms of every recurrent type are subsequences
   of that same convergence.  With two unrelated cluster limits,
   Proposition 4.1 gives only a map between the limits.
2. Every integer extraction is finite: `r^2` cross-differences for two
   rows, or finitely many displayed differences for a fixed multirow
   diagram.  A bounded integer difference is made exactly constant before
   any graph identity is passed to the limit.
3. The relative shifts `q_k` are allowed to be arbitrary and signed.  They
   do not change either row marginal.  All uses of mixing concern absolute
   differences escaping to infinity.
4. The full recurrent map (4.1) is an additional arithmetic condition, not
   a Ramsey consequence.  Proposition 5.2 shows that it can always be
   removed by a valid thinning.
5. Three-row Markov composition is asserted only on the deterministic
   matched-coordinate algebra.  No product of general WOT limits and no
   global conditional-independence identity is used.
6. The conditional square uses the ordered diagonal (5.5)--(5.6).  It is
   not identified with an arbitrary simultaneous two-row cluster.
7. Theorem 4.2 uses proper-product marginals and mixing of finite products
   of nonzero powers.  It never invokes the false implication that an
   arbitrary pairwise-independent joining is product.
8. The noisy-XOR and `U^n,U^(-n)` examples are implication stresses, not
   counterexamples to multiple mixing.

The remaining problem is therefore sharply localized.  A proof using row
differences must either force a recurrent full type with non-scalar
holonomy before the hereditary thinning is taken, or produce a new
same-index origin identity acting on the higher-support complement left by
the one-match Markov algebra.  Ordinary mixing and WOT convergence supply
neither step.
