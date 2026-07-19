# R-855: every fixed return path dies, but the literal packet core can split into an exponential coherent tree

## 0. Verdict

**EXACT LEGAL `N`-ROW SELECTOR / EXACT BINOMIAL PROJECTION-PATH
CALCULUS / EXACT `N`-RANGE SCHUR FIREWALL / ACCUMULATED MODULUS-CARRIER
IDENTITY / GRAPH-ORIGIN COHERENCE RELEASE OPEN.**

Retain the attained finite-rank branch audited in R-847.  Thus `T` is an
invertible mixing zero-entropy transformation and

```text
F_j=v(T^(a_j)x,T^(b_j)x) ->f(x) strongly in L2,
|a_j|, |b_j|, |a_j-b_j| ->infinity,                    (0.1)
```

where `f` is nonzero and centered and

```text
v(y,z)=sum_(r=1)^R sigma_r conjugate(phi_r(y))psi_r(z),
s=||f||_2^2=sum_r sigma_r^2,
Theta=diag(theta_1,...,theta_R),  theta_r=sigma_r^2/s. (0.2)
```

In the remaining branch `R>=2` and `0<theta_r<1` for every `r`.  Put

```text
E=span{phi_1,...,phi_R},
Z_j=M_(U^(-b_j)f)U^(-(b_j-a_j)),
J_j=s^(-1/2)Z_j|_E,
C_(i,j)=J_i^*J_j,       G_j=C_(j,j),
Pi_j=J_jG_j^(-1)J_j^*.                                (0.3)
```

For late `j`, `Pi_j` is the orthogonal projection onto `ran J_j`.
R-847 gave three legal rows and the one-projection decomposition

```text
Theta=Theta^2+Theta(I-Theta).                          (0.4)
```

R-855 determines the complete finite and growing-row ledger.

1. There is one infinite subsequence of literal packet rows whose two
   packet times are pairwise increasingly separated and on whose tails

   ```text
   G_j ->I,             C_(i,j)->Theta                 (0.5)
   ```

   uniformly over selected pairs with both row names late.  Hence blocks
   of any fixed size, and arbitrarily slowly growing blocks with any
   prescribed finite accuracy load, are legal.
2. Take endpoints `j_0,j_m` and the `m-1` intervening range projections.
   For a binary word `epsilon` in `{P,Q}^(m-1)`, where `P` means `Pi` and
   `Q` means `I-Pi`, let `p(epsilon),q(epsilon)` be its numbers of `P,Q`.
   Then

   ```text
   W_epsilon
    :=J_(j_0)^* X_(epsilon_1,j_1)...X_(epsilon_(m-1),j_(m-1))J_(j_m)

      ->Theta^(p(epsilon)+1)(I-Theta)^q(epsilon).       (0.6)
   ```

   The sum of all `2^(m-1)` paths is exactly `C_(j_0,j_m)` before taking
   a limit, and hence their limiting sum is `Theta`.  For four rows this
   is the explicit identity

   ```text
   Theta=Theta^3+2Theta^2(I-Theta)+Theta(I-Theta)^2.    (0.7)
   ```

   Every individual path tends to zero exponentially as `m->infinity`,
   while their coherent sum does not.
3. The distinction is quantified exactly.  If

   ```text
   p_S=Tr(Theta^2)=sum_r theta_r^2,
   S_m=sum_epsilon ||limit W_epsilon||_HS^2,
   ```

   then

   ```text
   S_m=sum_r theta_r^2[theta_r^2+(1-theta_r)^2]^(m-1)
       ->0,                                             (0.8)

   ||sum_epsilon limit W_epsilon||_HS^2=p_S>0.         (0.9)
   ```

   Thus the aggregate off-diagonal path coherence tends to `p_S`, not
   to zero.  In Schmidt coordinate `r`, the normalized path weights are
   exactly a binomial law with `Q`-frequency `1-theta_r`.  Boundedly many
   wanderer returns carry asymptotically no mass; a linear number of them
   carries essentially all of `theta_r`.
4. Projecting a new row on the **whole span** of `N` earlier packet ranges
   also does not exhaust it.  The ideal `N`-row block Gram has, in Schmidt
   coordinate `r`, eigenvalues

   ```text
   1-theta_r                 with multiplicity N-1,
   1+(N-1)theta_r            with multiplicity 1.      (0.10)
   ```

   The squared compression of the new row onto that span tends to

   ```text
   d_N(theta_r)=N theta_r^2/[1+(N-1)theta_r] ->theta_r,
   ```

   while the Schur residual tends to `1-theta_r`, not zero.
5. When `|f|^2=s`, the normalized packets are unitaries on the ambient
   Hilbert space.  The exact relative-unitary cocycle turns (0.6) into a
   literal insertion of the fixed coefficient projections `P` and
   `P^perp`.  A countable common-plus-private family of isometries extends
   to ambient unitaries and realizes the whole ledger, including the
   cocycle.  Consequently neither finite Gram positivity, projection
   products, Schur complements, Bessel bounds, nor the abstract unitary
   cocycle releases the accumulated return.
6. At general modulus, with `V_j=s^(-1/2)Z_j` and
   `D_j=V_jV_j^*=M_(U^(-b_j)|f|^2/s)`, a chain of relative packets obeys
   the exact identity

   ```text
   product_(t=0)^(m-1)(V_(j_t)^*V_(j_(t+1)))
    =V_(j_0)^* [product_(t=1)^(m-1) D_(j_t)] V_(j_m). (0.11)
   ```

   Thus longer composition accumulates, rather than removes, the moving
   `|f|^2` carriers.  Replacing their product by the identity is a
   growing multiple-correlation release, not a consequence of ordinary
   twofold mixing.

The sharp sufficient residual exposed here is

### `G_graph-origin-multirow-return-decoherence`

Use the special weighted-Koopman form

```text
V_j=U^(-b_j)M_(f/sqrt(s))U^(a_j)                      (0.12)
```

and the fact that every displayed scalar time belongs to one mixing
zero-entropy action to force, on some legal growing blocks, either

```text
sum_(epsilon!=eta) Re Tr(W_epsilon^*W_eta) ->0,        (0.13)
```

or the stronger frame estimate

```text
||sum_epsilon W_epsilon||_HS^2
 <=K_m sum_epsilon||W_epsilon||_HS^2+o(1),
K_m beta^(m-1)->0,
beta=max_r[theta_r^2+(1-theta_r)^2]<1.                 (0.14)
```

Either statement contradicts (0.8)--(0.9).  A subexponential `K_m` is
enough.  R-855 proves neither statement.  It proves that any hypothetical
attained rank-at-least-two obstruction must sustain exponentially many
mutually coherent wanderer-return paths.  The paths are Hilbert-space
projection histories, not atoms of a measurable partition, so zero
Kolmogorov--Sinai entropy supplies no Shannon bound on their number.

This is a rigorously scoped terminal firewall.  It is not a same-one-`T`
counterexample, does not prove threefold mixing, and does not close the
theorem-wide compiler and arbitrary-arity gates.

---

## 1. One legal subsequence supports every finite row tree

R-847 proves full weak-operator convergence

```text
J_j ->J_infinity,        J_infinity phi_r=sqrt(theta_r)psi_r. (1.1)
```

For fixed `i`, finite dimensionality of `E` therefore gives

```text
L_i:=lim_(k->infinity)C_(i,k)=J_i^*J_infinity,
L_i ->J_infinity^*J_infinity=Theta.                    (1.2)
```

Let `delta_n` decrease to zero as fast as desired.  Recursively choose a
row name `k_n`.  First require

```text
||G_(k_n)-I||<delta_n,      ||L_(k_n)-Theta||<delta_n. (1.3)
```

There are only finitely many old names, so convergence in the second
index also allows

```text
||C_(k_t,k_n)-L_(k_t)||<delta_n       for every t<n.   (1.4)
```

The two packet times of row `k` are `-b_k` and
`-(b_k-a_k)`.  Each escapes every fixed integer, and their within-row
difference has absolute value `|a_k|`.  The same recursive choice can
therefore make both new packet times farther than `n` from all old packet
times and farther than `n` from one another.  Consequently all scalar
packet-time differences escape on the selected family.

For `t<n`, (1.3)--(1.4) imply

```text
||C_(k_t,k_n)-Theta||<delta_t+delta_n.                 (1.5)
```

Thus every tail block of fixed length converges uniformly to the ideal
block ledger.  For a block length `m` which itself grows, first list its
finitely many matrix products and inverses and then choose the tail so
late that all of them have any prescribed accuracy.  In particular the
total error may be made `o(4^(-m))`; exponential path counting creates no
diagonal-selection obstruction.  This is a triangular selector, not a
uniform mixing rate.

---

## 2. The exact binary projection tree

Fix a block `j_0,...,j_m`.  For each intermediate row put

```text
P_t=Pi_(j_t),       Q_t=I-P_t.                         (2.1)
```

For a word `epsilon` choose `X_(epsilon_t,j_t)=P_t` or `Q_t` and define
`W_epsilon` by (0.6).  If a product retains projections at the ordered
set `S={t_1<...<t_l}`, direct use of
`Pi_j=J_jG_j^(-1)J_j^*` gives

```text
J_(j_0)^* Pi_(j_(t_1))...Pi_(j_(t_l))J_(j_m)
 =C_(j_0,j_(t_1))G_(j_(t_1))^(-1)
  C_(j_(t_1),j_(t_2)) ...
  G_(j_(t_l))^(-1)C_(j_(t_l),j_m).                    (2.2)
```

Along a legal idealizing block, (2.2) tends to `Theta^(l+1)`.  Now expand
every `Q_t=I-P_t`.  If the original word contains `p` letters `P` and `q`
letters `Q`, the subset expansion gives

```text
lim W_epsilon
 =sum_(A subset {Q positions})(-1)^|A| Theta^(p+|A|+1)
 =Theta^(p+1)(I-Theta)^q.                              (2.3)
```

This proves (0.6).  No multiplication of weak limits occurs: for each
fixed word, (2.2) is an exact finite matrix identity before the limit.

Distributivity and `P_t+Q_t=I` give the second exact identity

```text
sum_(epsilon in {P,Q}^(m-1))W_epsilon
 =J_(j_0)^*J_(j_m)=C_(j_0,j_m).                       (2.4)
```

Summing (2.3) gives

```text
Theta[Theta+(I-Theta)]^(m-1)=Theta.                   (2.5)
```

For three rows, (2.5) is R-847's
`Theta=Theta^2+Theta(I-Theta)`.  For four rows it is (0.7).

Let

```text
rho=max_r max(theta_r,1-theta_r)<1.                   (2.6)
```

Every one of the `2^(m-1)` limiting path matrices has norm at most
`rho^(m-1)`.  Hence every fixed itinerary disappears as its length grows.
The failure of release is entirely an accumulated-path phenomenon.

---

## 3. Trace, Bessel, and binomial ledgers

Because all path limits in (2.3) are diagonal, summing their squared
Hilbert--Schmidt norms is elementary:

```text
S_m
 =sum_(p=0)^(m-1) binom(m-1,p)
    sum_r theta_r^(2p+2)(1-theta_r)^(2(m-1-p))

 =sum_r theta_r^2[theta_r^2+(1-theta_r)^2]^(m-1).     (3.1)
```

Every bracket is strictly below one.  This proves (0.8).  On the other
hand (2.5) gives

```text
||sum_epsilon lim W_epsilon||_HS^2
 =||Theta||_HS^2=Tr(Theta^2)=p_S.                     (3.2)
```

For growing blocks selected with sufficiently small total approximation
error, define

```text
Coherence_m
 =sum_(epsilon!=eta) Re Tr(W_epsilon^*W_eta).
```

The polarization identity, (3.1), and (3.2) give the exact asymptotic
certificate

```text
Coherence_m
 =||sum_epsilon W_epsilon||_HS^2
   -sum_epsilon||W_epsilon||_HS^2
 ->p_S>0.                                               (3.3)
```

Thus it would be incorrect to say that the sum of individual path
energies stays equal to the purity.  That sum tends to zero; the purity
survives entirely in cross terms between distinct paths.

There is also an exact Bessel identity before compression to the endpoint.
For the projection word

```text
X_epsilon=P_1/Q_1 ... P_(m-1)/Q_(m-1),
```

successively summing the leftmost binary choice gives

```text
sum_epsilon X_epsilon^*X_epsilon=I,
sum_epsilon ||X_epsilon xi||^2=||xi||^2.              (3.4)
```

Also `sum_epsilon X_epsilon=I`.  Hence the full path tree has neither an
energy excess nor a missing-vector defect.  The positive number in (3.3)
is created by coherent recombination after compression back to the first
packet range.  Ordinary Bessel bounds allow this.

Finally fix one Schmidt coordinate `r` and group paths by the number `q`
of `Q` choices.  Their total limiting coefficient is

```text
binom(m-1,q) theta_r^(m-q)(1-theta_r)^q
 =theta_r P[Bin(m-1,1-theta_r)=q].                    (3.5)
```

Thus, after division by the total `theta_r`, path weight is precisely a
binomial probability distribution.  Standard binomial concentration
shows that for every fixed `epsilon>0`, all but `o(theta_r)` of the weight
has

```text
|q/(m-1)-(1-theta_r)|<epsilon.                         (3.6)
```

In particular every bounded-return truncation tends to zero.  Repeating
the three-row decomposition finitely many times cannot close the branch;
the hypothetical obstruction forces a tree with linearly many wanderer
choices.

---

## 4. The simultaneous `N`-range Schur complement

Let `mathcal J_N:E^N->L2` be the row operator

```text
mathcal J_N(x_1,...,x_N)=sum_(t=1)^N J_(j_t)x_t.       (4.1)
```

For a fixed idealizing `N`-row block, its Gram tends to

```text
mathcal G_N
 =I_N tensor (I-Theta)+11^* tensor Theta.             (4.2)
```

In Schmidt coordinate `r`, this is

```text
(1-theta_r)I_N+theta_r 11^*.                          (4.3)
```

Its eigenvalues are exactly (0.10), and

```text
det(mathcal G_N)
 =product_r (1-theta_r)^(N-1)[1+(N-1)theta_r]>0.      (4.4)
```

Thus there is no finite-`N` Gram obstruction.  Since the smallest
eigenvalue is bounded below by `min_r(1-theta_r)>0`, the difference
directions remain uniformly nondegenerate even as `N` grows.

Add one new row whose cross Gram with all `N` old rows tends to `Theta`.
The projection onto the span of the old ranges is

```text
mathcal P_N=mathcal J_N(mathcal J_N^*mathcal J_N)^(-1)
                         mathcal J_N^*.                (4.5)
```

The inverse of (4.3) on the all-ones direction has eigenvalue
`1/[1+(N-1)theta_r]`.  Therefore

```text
J_new^*mathcal P_NJ_new
 ->D_N=diag(N theta_r^2/[1+(N-1)theta_r]).             (4.6)
```

The complementary Schur residual is

```text
I-D_N
 =diag((1-theta_r)(1+N theta_r)/[1+(N-1)theta_r])
 ->I-Theta.                                            (4.7)
```

The span of arbitrarily many old packet ranges captures the fixed common
part `Theta` of a new row, but leaves the full private part `I-Theta`.
This is exactly the behavior of the common-plus-wanderer dilation; adding
more ranges creates new private directions instead of exhausting the
ambient Hilbert space.

---

## 5. Constant modulus and the full relative-unitary cocycle

Assume `|f|^2=s` and put

```text
V_j=s^(-1/2)Z_j=U^(-b_j)M_(f/sqrt(s))U^(a_j).          (5.1)
```

Every `V_j` is unitary, `J_j=V_j|_E`, and, if `P` projects onto `E`,

```text
Pi_j=V_jPV_j^*,             I-Pi_j=V_j(I-P)V_j^*.    (5.2)
```

Let `R_(i,j)=V_i^*V_j`.  Then

```text
R_(i,j)R_(j,k)=R_(i,k)                                (5.3)
```

exactly.  Conjugating a path to the fixed coefficient space gives

```text
W_epsilon
 =P R_(j_0,j_1) P_(epsilon_1) R_(j_1,j_2)
      ... P_(epsilon_(m-1))R_(j_(m-1),j_m)P,          (5.4)
```

where `P_P=P` and `P_Q=I-P`.  Summing the two choices at every stage and
using (5.3) recovers `PR_(j_0,j_m)P`; retaining only `P` gives the dying
core `Theta^m`; all other words are the accumulated returns.

The exact cocycle therefore organizes the return tree but does not erase
it.  This is not only a formal positive Gram observation.  On

```text
H=E_common direct_sum (direct_sum_(j>=1) E_j) direct_sum H_extra
```

identify the coefficient space `E` with one fixed `R`-dimensional
subspace of the infinite-dimensional summand `H_extra`, and define

```text
J_jx=Theta^(1/2)x in E_common
     +(I-Theta)^(1/2)x in E_j.                         (5.5)
```

Then

```text
J_j^*J_j=I,             J_i^*J_j=Theta  (i!=j).       (5.6)
```

Every `J_j:E->H` extends to a unitary `V_j:H->H`, after taking
`H_extra` infinite dimensional.  The resulting relatives automatically
obey (5.3), and (5.4) realizes every formula in Sections 2--4.  Moreover
the private coordinate in (5.5) tends weakly to zero, so `J_j` has the
correct nonzero weak common limit.

This countable unitary dilation has no one-parameter Koopman action, no
multiplication operators and no scalar-power graph rows.  It is therefore
not a dynamical counterexample.  It proves the exact scope boundary:
ambient unitarity plus the relative cocycle and all finite range geometry
do not imply release; the special form (5.1) must be used.

---

## 6. General modulus accumulates moving carriers

For arbitrary bounded `f`, keep `V_j=s^(-1/2)Z_j` and put

```text
g=|f|^2/s,          D_j=V_jV_j^*=M_(U^(-b_j)g).       (6.1)
```

For a chain of rows, associativity gives the exact telescoping-with-loss
identity

```text
(V_(j_0)^*V_(j_1))(V_(j_1)^*V_(j_2))...
 (V_(j_(m-1))^*V_(j_m))

 =V_(j_0)^*(V_(j_1)V_(j_1)^*)...
                 (V_(j_(m-1))V_(j_(m-1))^*)V_(j_m)

 =V_(j_0)^* M_[product_(t=1)^(m-1)U^(-b_(j_t))g]
              V_(j_m).                                (6.2)
```

At constant modulus `g=1`, (6.2) reduces to the cocycle.  In general,
ordinary mixing says each fixed translate of `g-1` becomes weakly
orthogonal to fixed tests, and pairwise-separated averages of such
translates can be made small.  It does not replace the growing product in
(6.2) by one, especially between the two moving endpoint packets.

The projection tree itself remains exact at general modulus because it
uses `Pi_j=J_jG_j^(-1)J_j^*` and `G_j->I`; Sections 2--4 did not assume
unitarity.  Formula (6.2) identifies the additional literal obstruction
which appears if one tries to use direct relative-operator composition.

---

## 7. Why zero entropy and row counting do not yet release the tree

The `P/Q` histories in Section 3 are products of noncommuting orthogonal
projections on `L2`.  They are not indicator functions of disjoint atoms,
conditional expectations onto finite partitions, or factors of the base
dynamics.  Their binomial weights are algebraic matrix coefficients, not
probabilities of a stationary symbolic process.  Kolmogorov--Sinai
entropy therefore supplies no inequality limiting the `2^(m-1)` histories.

This is consistent with both entropy firewalls already audited in R-847:
a mixing zero-entropy system can have maximal entropy per sample on a
sufficiently sparse selector, and a static pairwise-independent catalogue
can repeat one common secret with only logarithmic total entropy.  Neither
statement constructs the literal graph rows, but both rule out the two
naive Shannon estimates which would otherwise be applied to (3.5).

Likewise, pairwise separation of all scalar packet times controls every
fixed two-observable correlation.  The cross terms in (3.3) are a growing
family of moving projection words.  Setting their aggregate to zero is a
uniform higher-order release, precisely (0.13), and cannot be inferred by
multiplying weak limits.

---

## 8. Exact residual and scope

The multirow consequences are now exhaustive at the Hilbert/cocycle
level:

```text
one middle range
  ->positive bridge Theta(I-Theta);                     PROVED

any fixed finite projection path
  ->positive polynomial Theta^(p+1)(I-Theta)^q;         PROVED

path length ->infinity
  ->every individual path and total individual HS mass vanish; PROVED

all paths coherently recombined
  ->endpoint purity Tr(Theta^2) survives in cross terms; PROVED

span of N old ranges, N->infinity
  ->new-row residual tends to I-Theta, not zero;         PROVED

abstract ambient relative-unitary cocycle
  ->all of the above remains realizable;                 PROVED

literal weighted-Koopman scalar-power origin
  ->aggregate return decoherence (0.13)/(0.14);          OPEN

same-one-T graph counterexample;                         NONE
threefold or all-orders mixing theorem;                  OPEN.
```

Thus more rows do sharpen the terminal obstruction: the missing mass is
not a single wanderer which merely failed to escape at the next row.  It
is an exponentially branching, asymptotically purely coherent return
tree.  Proving a subexponential coherence bound from (0.12), or directly
releasing the accumulated carrier/product tree, would close this attained
rank-at-least-two branch.  No current identity in the frozen chain supplies
that bound.
