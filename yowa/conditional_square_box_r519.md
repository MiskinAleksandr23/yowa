# R-519: iterated conditional squares, rooted box energies, and the disjoint-endpoint positivity audit

## 0. Scope and verdict

Let `lambda_0` be a nonproduct proper-product off-diagonal cluster of one
mixing transformation, and iterate the R-425 anchor-deleted conditional
square.  The resulting marked rows have arities

```text
r_(n+1)=2(r_n-1),
r_n=2^n(r_0-2)+2.                                    (0.1)
```

Every stage carries a nonzero nested conditional-expectation energy.  These
energies are genuine Cauchy--Schwarz/Gowers-box-type positive quantities.
They do not, however, make the physical disjoint quadratic endpoint of any
fixed amplified row a nonzero sum of absolute squares.

There are three exact obstructions.

1. **A box diagonal is an address-collision diagonal.**  At an amplified
   arity `R=2t`, an absolute square repeats the same pair-address tuple in
   the two conditional replicas.  It therefore has at most `R` distinct
   source words among the `2R` occurrences.  The R-516 endpoint requires
   all `2R` words distinct.  Iterating the square repeats this phenomenon at
   the newest replica split; it never moves a box diagonal into the
   disjoint sector.
2. **The positive completion has no lower bound.**  If `G_d>=0` is the
   protected arm Gram matrix of the amplified hierarchy, then completing
   the disjoint cross-arm sum by all collision terms gives exactly

   ```text
   U_d=<x_d,G_dx_d>=||G_d^(1/2)x_d||_2^2>=0.           (0.2)
   ```

   R-478 makes the added collision aggregate tend to zero, so the polarized
   R-516 theorem implies `U_d->0`.  Nonzero base cochannel response says
   only that `G_d` is nonzero on an inherited fixed sector; it gives no
   positive angle with the moving flat pair vector `x_d`.
3. **Squaring a completed old hierarchy is not the hierarchy of the squared
   row.**  At depth two the physical amplified hierarchy interleaves the
   two R-425 replica indices level by level, schematically

   ```text
   (a_1,b_1) before (a_2,b_2),                         (0.3)
   ```

   whereas the conditional square of the completed old hierarchy groups

   ```text
   (a_1,a_2) before (b_1,b_2).                         (0.4)
   ```

   Passing between them exchanges two moving ordinary limits.  Thus an
   entrywise square `|c_(n,d)(alpha)|^2` is not a licensed coefficient of
   the next physical hierarchy.

The diagonal loss can be quantified sharply.  For `N=R^d`, the completely
matched two-word diagonal has physical size `O_R(N^(2-R))`; noisy parity
attains this power.  The internally disjoint arm Gram diagonal can be
nonzero only on one coordinate-axis line and has size

```text
O_R(d N^(1-R)).                                       (0.5)
```

All intermediate diagonal incidence types vanish by the R-478 powers.
Even the address histories necessary to compare one interleaved square
with two grouped old grids occupy only a fraction `2^(1-d)` of the new word
space, giving a pair-flat projection loss `2^(1-d)` per physical role.

Therefore this positivity route produces useful nonnegative completions
and rooted box witnesses, but no lower bound contradicting R-516.  The
only way found to turn the coefficient field into a sum of entrywise
absolute squares either stays in a repeated-address sector, uses
depth-dependent signed/entangled tests, or exchanges the ordinary limits
in (0.3)--(0.4).

---

## 1. The exact rooted box-energy tower

Let a PI law `lambda` of arity `r` be disintegrated at an anchor `a`:

```text
lambda(dx_a,dy)=mu(dx_a)kappa_(x_a)(dy),
Q_aF(x_a)=int F(y)kappa_(x_a)(dy).                    (1.1)
```

Choose bounded centered unit tests `f_i` detecting the full top sector and
write

```text
F_a(y)=product_(i!=a)f_i(y_i),
beta=|<f_a,Q_aF_a>|>0.                               (1.2)
```

The R-425 output is

```text
rho(dy^0,dy^1)
 =int kappa_x(dy^0)kappa_x(dy^1)dmu(x).              (1.3)
```

On the inherited tests it has the exact positive full-top coefficient

```text
beta'=rho(F_a tensor conjugate(F_a))
      =||Q_aF_a||_2^2
      >=beta^2.                                      (1.4)
```

Reroot the new PI law at any one of its individual roles and repeat.  If
`Q_(n,a_n)` is the successive conditional operator and `F_n` the product
of the inherited remote tests, then

```text
beta_(n+1)=||Q_(n,a_n)F_n||_2^2,
beta_(n+1)>=beta_n^2,
beta_n>=beta_0^(2^n)>0.                              (1.5)
```

The scalar in (1.5) is a rooted box energy: at each node one makes two
conditionally independent copies over the chosen anchor and pairs them
with conjugate tests.  Every step is an ordinary one-`T` cluster by R-425.

It is important not to overstate the cube structure.  The newest output has
one guaranteed arm involution.  That involution is fixed-point-free, so
rerooting at an individual role has trivial stabilizer in the old
involution.  The next output is guaranteed its new arm swap, not the old
one.  Hence (1.5) is a pruned, rerooted Cauchy--Schwarz tree, not a law with
a guaranteed `C_2^n` action on the leaves.

A one-shot `m`-arm star would retain all arm permutations:

```text
rho_m=int kappa_x^(tensor m)dmu(x).                   (1.6)
```

But for `m>=3`, a proper marginal retaining two complete arms is `rho_2`,
which is nonproduct.  Thus (1.6) is not a proper-product row and R-516 does
not apply to it.  Iterated two-arm deletion preserves the PI hypothesis at
the price of losing the Boolean-cube symmetry.

No quantitative lower bound independent of the initial defect is hidden
in (1.5).  In the noisy-parity family, R-425 maps the coefficient
`rho` to `rho^2`, and equality holds throughout:

```text
beta_n=|rho|^(2^n).                                  (1.7)
```

---

## 2. The protected arm Gram matrix on the pair sector

Fix one amplified row of even arity

```text
R=2t>=6,
A={0,1} times [t].                                   (2.1)
```

Build its literal ordered hierarchy.  At depth `d`, put

```text
W_d=[R]^d,        N=R^d,
E_d=binom(W_d,2), M=|E_d|.                           (2.2)
```

For a normalized pair payload in edge block `e`, write `k_e`.  The family
`(k_e)` is orthonormal.  For a labeled arm tuple

```text
bold e=(e_1,...,e_t) in E_d^t,
v_(bold e)=k_(e_1) tensor ... tensor k_(e_t),         (2.3)
```

let `G_d` be the coefficient matrix between the two complete arms.  The
R-425 conditional-square structure propagates across the oldest innermost
arm plane, and therefore

```text
G_d(bold e,bold f)
 =<v_(bold e),P_d^arm v_(bold f)>,
0<=P_d^arm<=I,
G_d>=0.                                              (2.4)
```

This is a different flattening of the same physical order-`R` coefficient
tensor whose one-role flattenings are contractions.

Let `mathcal A_d` be the labeled `t`-tuples of edges whose `R=2t`
endpoints are mutually distinct.  Define the physical arm-flat vector

```text
x_d=(2sigma^2/N)^t
       sum_(bold e in mathcal A_d)v_(bold e).         (2.5)
```

Its protected-arm top coefficient is the exact sum of squares

```text
U_d=<x_d,P_d^arm x_d>
   =||(P_d^arm)^(1/2)x_d||_2^2>=0.                   (2.6)
```

Equivalently,

```text
U_d=(2sigma^2/N)^R
 sum_(bold e,bold f in mathcal A_d)G_d(bold e,bold f). (2.7)
```

Thus conditional-square positivity does give a genuine positive completion
of the desired endpoint.

Let `D_d^disj` retain in (2.7) only pairs for which the endpoint sets of
`bold e` and `bold f` are disjoint.  This is precisely the polarized
disjoint `2R`-address sector.  The difference

```text
U_d-D_d^disj
```

is a finite sum of source-incidence sectors with fewer than `2R` distinct
addresses.  R-478, in its bounded polarized form, gives

```text
U_d-D_d^disj ->0.                                    (2.8)
```

The R-516 trace-mask proof also works directly with fixed role-dependent
unit pair payloads; alternatively this follows by finite polarization.
Hence

```text
D_d^disj->0,
U_d->0.                                              (2.9)
```

Equation (2.9) is not a contradiction.  Nonproductness supplies a fixed
vector `F` with `<F,P_0^arm F> >0`, and its persistent copies show that the
arm operator is not identically zero.  The vectors `x_d`, however, change
with `d` and lie in the flat two-cell Hoeffding sector.  Positivity alone
does not give a uniform angle between `x_d` and the nonzero response
subspace.

The elementary matrix

```text
P=(1/2)[[1,-1],[-1,1]],       x=(1,1)                (2.10)
```

already has

```text
0<=P<=I,       Tr P=1,       x^*Px=0.                (2.11)
```

Thus even a nonzero positive contraction with positive diagonal mass may
annihilate the flat vector exactly.

---

## 3. Why the disjoint mask itself is not a square

In the arm matrix, the disjoint endpoint has symbol

```text
M_disj(bold e,bold f)
 =1_(endpoints(bold e) disjoint endpoints(bold f)).   (3.1)
```

Its diagonal is zero, while it has nonzero off-diagonal entries.  Every
nonzero `2 by 2` principal block of the form

```text
[[0,1],[1,0]]                                        (3.2)
```

has eigenvalues `+1,-1`.  Therefore `M_disj` is not positive and

```text
sum_disjoint G_d(bold e,bold f)                      (3.3)
```

is not, at finite depth, a sum of absolute squares merely because
`G_d>=0`.  Adding the collision entries changes (3.3) into the square
(2.6), but (2.6) can vanish.

One might try to replace `bold f=bold e` by a fixed-point-free address
relabeling `bold f=tau(bold e)` so that the two endpoint sets are disjoint.
Then the summand is

```text
<Q_dv_(bold e),Q_dv_(tau bold e)>,                   (3.4)
```

not `||Q_dv_(bold e)||_2^2`.  It becomes an absolute square only after an
identity `Q_dv_(tau bold e)=Q_dv_(bold e)`.  R-425 supplies no such address
rematching.  Its guaranteed symmetry exchanges physical role arms; acting
by a role permutation on an occurrence map preserves the number of its
equality blocks and cannot turn a collision diagonal into a `2R`-injective
map.  Applying a swap to only one address replica would require the
unlicensed outer-plane symmetry discussed in Section 6.

---

## 4. Every absolute-square diagonal has repeated addresses

The support obstruction can be stated without norms.

### Lemma 4.1 (box diagonals miss the disjoint endpoint)

Let an arity-`R=2t` row be obtained by one R-425 square.  In its physical
pair sector, a diagonal term of the protected arm Gram matrix uses the same
unordered edge `e_i` in roles `(0,i)` and `(1,i)` for every `i<t`.  Hence
its `2R` labeled occurrences have at most `R` distinct complete address
words.  In particular it is disjoint from the `v=2R` endpoint.

The same assertion holds at every later R-425 stage: a diagonal at the
newest square duplicates all address data of the remote configuration, so
it has at most half as many distinct address words as occurrences.

#### Proof

For each `i`, equality of the two arm indices means equality of their
unordered role edges.  After choosing orientations, either

```text
phi(0,i,0)=phi(1,i,0),  phi(0,i,1)=phi(1,i,1),
```

or the two equalities are crossed.  Thus the four occurrences belonging to
the two roles use at most two words.  Summing over `t` pairs gives at most
`2t=R` distinct words among `4t=2R` occurrences.

At the next stage the new arity is `R'=2(R-1)`.  An absolute square repeats
the complete remote pair configuration in the two new replicas.  That
configuration contains `2(R-1)=R'` occurrence words, while the output has
`2R'=4(R-1)` occurrences.  Induction proves the last assertion.  QED.

The lemma also covers an attempted Hilbert--Schmidt/Gowers refinement.
For example, a positive sum

```text
sum_(alpha,beta)|G_d(alpha,beta)|^2                  (4.1)
```

does allow `alpha` and `beta` to have disjoint endpoint sets.  But realizing
`|G_d(alpha,beta)|^2` as a conditional-square diagonal repeats the whole
`(alpha,beta)` configuration in the conjugate replica.  In the next row
those repetitions are new source-address collisions.  They are internal
payload equalities, not distinct words of the new hierarchy.

Thus iteration can square off-diagonal coefficients algebraically only by
moving the resulting term into a repeated-address sector at the next
physical stage.

---

## 5. Quantifying the diagonal normalization loss

The positive diagonals of Lemma 4.1 are not merely outside the endpoint;
their physical aggregates vanish.

### 5.1 Internally disjoint arm diagonal

Take `bold e in mathcal A_d`, so the diagonal uses exactly `R` distinct
source words.  Every source word belongs to two physical roles, one in each
arm, and no source word has full degree `R`.  R-478's `R`-cell source
dichotomy says that the coefficient is zero unless those `R` words form
one coordinate-axis line in `[R]^d`.

There are exactly

```text
d R^(d-1)                                             (5.1)
```

axis lines.  On a fixed line, the number of labeled `t`-tuples of unordered
edges covering all `R=2t` vertices is

```text
R!/2^t.                                              (5.2)
```

Since every normalized Gram diagonal is at most one, its physical
contribution satisfies

```text
0<=T_d^axis
 <=(2sigma^2/N)^R d R^(d-1)R!/2^t
 =2^t(R-1)!sigma^(2R)d N^(1-R).                     (5.3)
```

This proves (0.5) with an explicit constant.

### 5.2 Completely matched two-word diagonal

At the other extreme, take

```text
e_1=...=e_t=e.
```

There are `M=binom(N,2)` choices.  Even if every corresponding coefficient
has one fixed positive strength `gamma^2`, the total is only

```text
(2sigma^2/N)^R M gamma^2
 =2^(R-1)sigma^(2R)gamma^2
      (N-1)N^(1-R)
 =O_(R,sigma,gamma)(N^(2-R)).                        (5.4)
```

This power is sharp.  The hard/noisy-parity tensor tower has exactly (5.4).
After `n` R-425 lifts its parity coefficient is
`gamma_n=rho^(2^n)`, and its matched positive endpoint is

```text
2^(R_n-1)(N-1)N^(1-R_n)rho^(2^(n+1)).                (5.5)
```

It tends to zero for every fixed `R_n>=5`, even for hard parity
`|rho|=1`.

### 5.3 Intermediate equality patterns

Every other box diagonal has `v<=R<2R` distinct source words.  R-478 gives,
after restoring the fixed physical pair normalization,

```text
O(N^(v/2-R))                 with no full-degree vertex,
O(N^((v+1)/2-R))             with one full-degree vertex,
O(N^(2-R))                   with two full-degree vertices. (5.6)
```

All exponents are negative for `v<=R` and `R>=6`; at `v=R`, (5.3) is the
sharper origin-specific estimate.  Because Gram diagonal entries are
nonnegative, these are genuine bounds on positive mass, not cancellation
statements.

Consequently no positive box diagonal retains a depth-independent mass
which could lower-bound the disjoint endpoint.

---

## 6. The ordinary-limit chronology obstruction

The support ledger above already rules out a direct diagonal argument.
There is a separate reason that a higher box norm of the old completed
coefficient field cannot be declared a coefficient field of the next
amplified hierarchy.

Let the old marked row be

```text
p(m)=(0,p_1(m),...,p_s(m)).                           (6.1)
```

R-425 selects indices `a_M,b_M` so that the new row has roles

```text
q_((0,i))(M)=p_i(a_M),
q_((1,i))(M)=p_i(b_M).                               (6.2)
```

For fixed tests, the construction first takes the second replica limit
with the first replica frozen, then takes the first replica limit, and
diagonalizes these nested ordinary limits on a countable determining
algebra.

Now build the depth-two hierarchy from `q`.  Expanding the two new row
indices back into old indices gives the levelwise interleaving

```text
(a_1,b_1), (a_2,b_2).                                (6.3)
```

If one first completed the old depth-two hierarchy and then formed its
conditional square, the two complete copies would instead be grouped as

```text
(a_1,a_2), (b_1,b_2).                                (6.4)
```

Whichever convention is used to write inner limits first, passing from
(6.3) to (6.4) swaps `b_1` past `a_2`.  The test at that swap depends on the
other row index.  Ordinary weak convergence on the fixed determining
algebra used to choose `a_M,b_M` supplies no uniformity for this moving
test.  Finite Koopman powers commute, but WOT limits do not multiply
continuously.

At general depth the discrepancy is

```text
(a_1,b_1),...,(a_d,b_d)
versus
(a_1,...,a_d),(b_1,...,b_d).                         (6.5)
```

Therefore the licensed statement is

```text
one base coefficient -> one conditional square of that fixed coefficient,
```

not

```text
completed depth-d coefficient field
 -> entrywise square inside the next depth-d physical hierarchy.          (6.6)
```

Repeating R-425 repeats this interleaving at every stage.  It does not
construct the Boolean cube of independently swappable hierarchy axes that
a genuine Gowers box-norm identity for the endpoint would require.

---

## 7. Necessary coherent histories are exponentially sparse

The address count makes (6.5) visible before limits are taken.  For one
R-425 lift, the new role alphabet is

```text
{0,1} times [s],                    R=2s.             (7.1)
```

A depth-`d` cell has word

```text
((epsilon_1,i_1),..., (epsilon_d,i_d)).              (7.2)
```

In two grouped copies of the old remote-digit depth-`d` grid there is one
global replica bit `epsilon`, so a necessary condition for (7.2) to
represent one of those cells is

```text
epsilon_1=...=epsilon_d.                             (7.3)
```

The coherent subset has exact cardinality

```text
|C_d|=2s^d,
|W_d|=(2s)^d,
|C_d|/|W_d|=2^(1-d).                                 (7.4)
```

Condition (7.3) is only necessary: it does not itself exchange the limits
in (6.5).  Even this necessary subset is exponentially sparse.

Let `z_d` be the unit flat unordered-pair vector on `E_d`, and let
`P_(C_d)` retain edges with both endpoints in `C_d`.  Then

```text
||P_(C_d)z_d||_2
 =sqrt[binom(2s^d,2)/binom((2s)^d,2)]
 =2^(1-d)(1+O_s(s^(-d))).                            (7.5)
```

A target form with `R` physical pair roles is contractive in every role.
Thus the part in which all role-pair vectors are confined to this necessary
coherent set is at most

```text
C_(R,h)2^(-R(d-1))                                   (7.6)
```

in absolute value.  If one optimistically retains `n` independent replica
bits through `n` square stages, coherence of all bits would replace the
cell fraction in (7.4) by `2^(n(1-d))`, making the loss still larger.  The
actual rerooted tower has fewer guaranteed bits, never more.

Hence restricting to histories on which grouped and interleaved replicas
might agree cannot produce a nonvanishing endpoint.

---

## 8. Random signs and the trace/box-norm attempt

For a positive matrix `G_d`, independent signs can remove the flat-vector
cross terms.  Choose signs separately for every arm role and edge and put

```text
x_epsilon=(2sigma^2/N)^t
 tensor_(i=1)^t [sum_(e in E_d)epsilon_(i,e)k_e].     (8.1)
```

Then

```text
E_epsilon <x_epsilon,P_d^arm x_epsilon>
 =(2sigma^2/N)^R sum_(bold e)G_d(bold e,bold e).      (8.2)
```

The right side is a positive trace/box diagonal.  This does not give a
physical contradiction for two independent reasons.

1. The sign table has one entry for every depth-`d` address edge.  The test
   in (8.1) is a depth-dependent signed pair polynomial on the hierarchy,
   not the persistent copy of one fixed bounded observable on `X`.  It
   cannot be used in the ordinary diagonal sequence defining a fixed
   amplified marked row.
2. Every summand on the right of (8.2) is a repeated-address diagonal from
   Lemma 4.1.  Sections 5.1--5.3 show that its physically normalized total
   tends to zero even if such external signs are allowed.

An arbitrary sign on the whole multi-edge index would be still worse: it
is an entangled complete-arm test rather than a product of individual role
tests.  External Rademacher randomization can realize such traces in a
larger auxiliary system, but it is not an unweighted off-diagonal row of
the original transformation and gives no conclusion about the original
marked cluster.

---

## 9. Finite matrix and probability stresses

The `2 by 2` matrix in (2.10) separates all three quantities relevant to
the proposed argument:

```text
positive trace:                 Tr P=1,
flat positive completion:       (1,1)P(1,1)^T=0,
off-diagonal masked sum:         P_12+P_21=-1.         (9.1)
```

Its second box energy is positive,

```text
sum_(i,j)|P_ij|^2=Tr(P^2)=1,                          (9.2)
```

but realizing (9.2) as a square diagonal duplicates `(i,j)` in the
conjugate copy.  This is exactly Lemma 4.1 in finite dimension.

There is also a genuine conditional-square probability model.  Let a
remote arm carry two independent full-coordinate sign characters `F,G`,
let `X` be a fair anchor sign, and put

```text
kappa_x(dy)=mu(dy)[1+epsilon xF(y)].                  (9.3)
```

Every incomplete remote marginal is product, and the deleted square has
arm operator

```text
P F=epsilon^2F,
P G=0.                                               (9.4)
```

Thus it has a strictly positive inherited box witness while annihilating an
orthogonal tested sector exactly.  The iid stationary lift of (9.3) is not
an off-diagonal cluster of its Bernoulli marginal shift, so it is not a
counterexample to R-516.  It is an exact implication stress: conditional-
square positivity plus nonzero response cannot lower-bound an unrelated
moving flat sector.

---

## 10. Quantifier and normalization audit

1. Every scalar box energy in Section 1 is formed after one fixed ordinary
   joining limit and is realized by the R-425 countable diagonal procedure.
2. No relative product is asserted to be continuous under weak convergence.
   Section 6 records the first required exchange explicitly.
3. The pair coefficient uses `(2/N)^R` on unordered role-edge tuples,
   equivalently `N^(-R)` on all oriented occurrence maps.  Equations
   (5.3)--(5.5) retain this physical normalization.
4. The positive arm completion `U_d` and the disjoint endpoint `D_d^disj`
   use the same completed physical coefficient tensor.  Their difference
   is exactly a finite union of R-478 collision sectors.
5. Role-dependent bounded payloads cause only fixed products of their
   `L2` or `L-infinity` norms.  Both R-478 and the R-516 trace pairing are
   multilinear/polarizable, so (2.8)--(2.9) do not rely on one preferred
   scalar sign.
6. An absolute square is taken only with identical coefficient data in the
   two conditional replicas.  Lemma 4.1 tracks the resulting address
   equalities instead of relabeling them as independent words.
7. The coherent-address fraction in (7.4) is an exact finite count.  It is
   described as necessary, not sufficient, for the forbidden regrouping of
   limits.
8. Noisy parity is used only as a sharp normalization stress.  No parity
   joining is claimed to be a one-`T` off-diagonal counterexample.

---

## 11. Conclusion

Iterated rerooted conditional squares preserve a nonzero rooted box energy,
and the newest amplified row has an exact positive arm flattening.  The
physical disjoint endpoint nevertheless remains an off-diagonal masked
sum.  Its positive completion is a norm square but can converge to zero on
the moving flat vector; every entrywise absolute-square diagonal repeats at
least half of the address words and is removed by R-478 before R-516 is
reached.

Trying to square old depth-`d` coefficients at the next amplification stage
adds the independent chronology failure (6.3)--(6.5).  Restricting to the
necessary globally coherent replica histories loses `2^(1-d)` in cell
density and `2^(1-d)` in pair-vector norm per role.  Random-sign trace
extraction uses depth-dependent address tests and still lands on the
vanishing diagonal sectors.

Status: completed negative positivity audit.  No amplified marked row is
proved to have a disjoint quadratic endpoint equal to a nonzero
depth-uniform sum of absolute squares.  The R-516 endpoint decay is fully
compatible with every licensed conditional-square/Gowers-box positivity
statement above.
