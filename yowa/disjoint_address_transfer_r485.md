# R-485: one-depth transfer at the disjoint `2r`-address endpoint

## 0. Scope and verdict

Fix `r>=5`, put

```text
O=[r] times {0,1},        |O|=2r,
W_d=[r]^d,                N_d=r^d,                  (0.1)
```

and orient the two endpoints in every one of the `r` role pairs.  The
factor `2^r` from these orientations cancels the factor `2^r` in the
quadratic expansion.  Thus the exact coefficient of the injective
`2r`-endpoint sum is `N_d^(-r)`, not merely an asymptotically equivalent
normalization.

R-478 and R-482 reduce the first unknown quadratic moment to this
injective sum.  This note peels one address coordinate and gives the exact
finite transfer.  The conclusions are as follows.

1. Write an injective word map as

   ```text
   phi(x)=(theta(x),psi(x)),
   theta:O->[r],       psi:O->W_(d-1).               (0.2)
   ```

   Then `phi` is injective exactly when `psi` is injective on every fiber
   of `theta`.  If `psi` is not globally injective, its kernel has fewer
   than `2r` blocks.  The R-478 canonical-injection argument, with the
   row labels in each kernel block kept distinct, gives a negative power
   of `N_(d-1)`.  Hence every such tail collision is a certified
   `v<2r` remainder.

2. For globally distinct tails, the newest-coordinate label map has the
   following complete classification.

   * A constant map deletes the coordinate.  The `r` constant maps give
     the exact multiplier `r^(1-r)`.
   * A map with image size between `2` and `r-1` factors, by the proper
     slab law, into injective moments of degrees strictly below `2r`.
   * A surjection whose fibers are not all of size two has a singleton.
     The subcritical cases are covered by the R-446 singleton-role
     estimate; the only heavy compositions are

     ```text
     (r+1,1,...,1),             (r,2,1,...,1),        (0.3)
     ```

     already closed in R-457.  Thus these maps give lower-moment or
     vanishing forcing terms.
   * The sole new letter is an all-fiber-two map.  Its fibers are a
     labeled perfect matching of the `2r` occurrences, and its exact
     output is a top interaction of `r` possibly rematched quadratic
     injective polynomials.

3. The last item does not give a scalar depth recurrence.  After one
   all-fiber-two letter, the two factors in a new quadratic role carry
   different outer histories.  The chronological coefficient remembers
   the entire word of labeled perfect matchings.  This is the exact
   `HA` obstruction analogous to the pre-R-172 `HM` term in R-161: the
   licensed innermost rule controls a non-all-two letter only when it is
   the innermost surviving letter.  No pair-sector version of R-172 is
   available to delete an outer non-all-two letter after an inner
   all-two transfer.

4. The complete **positive occurrence** transfer is not spectrally
   contractive under the physical normalization.  The all-fiber-two
   alphabet has size

   ```text
   n_r=(2r)!/2^r=r!(2r-1)!!.                         (0.4)
   ```

   There is a reachable state with `2r` distinct word endpoints which is
   outside every simultaneous two-transversal coloring.  It is absorbing
   under addition of further all-two axes.  The exact positive transition
   matrix on rematching states therefore has

   ```text
   rho=n_r,
   rho/r^r=(2r)!/(2^r r^r)>1.                        (0.5)
   ```

   At `r=5` the normalized Perron multiplier is `36.288`.  This is an
   exact support/counting statement, not a proved spectral value of the
   signed physical coefficient field.

The smaller number `(2r-1)!!<r^r` from R-479 is the row sum after one
has fixed a transversal coloring.  The missing `r!` is not a harmless
one-time multiplicity: a new labeled rematching is created at every
physical address axis.  R-479 sees the same cost as a growing trace
dimension.  The one-depth recursion therefore does not close the
disjoint endpoint.  A successful continuation must prove a new dynamic
cancellation or attenuation on the nontransversal rematching sector; it
cannot follow from the occurrence transfer spectrum alone.

---

## 1. Exact oriented normalization

For one role, the two-cell part of the centered square is

```text
q_d^(2)
 =N_d^(-1)sum_(u!=v)J_uh J_vh
 =(2/N_d)sum_(e={u,v})K_e(h tensor h).               (1.1)
```

Give the two occurrences in role `i` names `(i,0)` and `(i,1)`.  Since
the integrand is unchanged when these two names are exchanged,

```text
(2/N_d)^r sum_(e_0,...,e_(r-1))
 =N_d^(-r)sum_(phi:O->W_d),                          (1.2)
```

with the appropriate equality restrictions on both sides.  In
particular the disjoint-edge part is exactly

```text
D_d
 =N_d^(-r)sum_(phi:O hookrightarrow W_d) Gamma_d(phi),
                                                               (1.3)
```

where `Gamma_d(phi)` denotes the physical chronological coefficient with
the two occurrences `(i,0),(i,1)` placed in target role `i`.  Contractivity
gives `|Gamma_d(phi)|<=C_h`, but no termwise decay is asserted.

Use the recursive word convention

```text
W_d=[r] times W_(d-1).
```

For `phi` in (1.3), define `theta` and `psi` by (0.2).  If
`F_j=theta^(-1){j}`, then

```text
phi injective
 iff psi|_(F_j) is injective for every j.             (1.4)
```

Indeed two complete words with different first labels are distinct, and
two words with the same first label are distinct exactly when their tails
are distinct.  Since `N_d^(-r)=r^(-r)N_(d-1)^(-r)`, (1.3) has the exact
one-coordinate split

```text
D_d=r^(-r)sum_(theta:O->[r]) mathcal F_(d-1)(theta), (1.5)
```

where `mathcal F_(d-1)(theta)` sums the tail maps satisfying (1.4), with
all outer row parameters frozen in their licensed chronological order.
There are no asymptotics in (1.4)--(1.5).

---

## 2. Tail kernels and the exact collision remainder

Let `pi=ker psi`.  Condition (1.4) is

```text
pi meet ker theta=hat 0,                              (2.1)
```

where `hat 0` is the discrete partition of `O`.  Thus every block of
`pi` contains at most one occurrence of each `theta` label and in
particular has size at most `r`.

Split

```text
mathcal F_(d-1)(theta)
 =mathcal I_(d-1)(theta)+mathcal C_(d-1)(theta),     (2.2)
```

where `mathcal I` uses globally injective `psi` and `mathcal C` is the
sum over the partitions

```text
pi!=hat 0,       pi meet ker theta=hat 0.             (2.3)
```

This is a disjoint decomposition by the actual equality kernel, not an
inclusion--exclusion formula.

### Proposition 2.1 (every tail collision is subcritical)

For each fixed `theta` and each `pi` in (2.3), put

```text
v=|pi|,
t=number of blocks B in pi with |B|=r.               (2.4)
```

After the exact normalization `N_(d-1)^(-r)`, the contribution of `pi`
is bounded by

```text
C_(r,h,theta,pi) N_(d-1)^((v+t)/2-r).                (2.5)
```

Every exponent in (2.5) is negative.  Consequently

```text
sum_theta mathcal C_(d-1)(theta)=o(1).               (2.6)
```

The bound is uniform in the frozen outer row parameters.

#### Proof

For a block `B in pi`, the one-tail-cell line function is

```text
G_(B,m)=product_(x in B)U^(p_(theta(x))(m))f_x,      (2.7)
```

where the `f_x` include the already frozen outer translates.  By (2.1),
the row labels in (2.7) are distinct.  Hence its mean tends to zero when
`|B|<r`, by the certified lower-order mixing, while a block of size `r`
may have a bounded top mean.

Center the functions (2.7) at finite `m`.  The canonical injective
statistic on the `v` tail blocks has order `v<=2r-1`, so R-478 Lemma 4.1,
audited in R-482, bounds its unnormalized sum by `O(N_(d-1)^(v/2))`.
If `q<=t` full blocks are replaced by their scalar means, extend the
injection to those `q` scalar vertices.  This costs `O(N_(d-1)^q)` and
leaves a canonical statistic of order `v-q`, for the total power

```text
N_(d-1)^((v+q)/2).                                   (2.8)
```

The worst choice is `q=t`, proving (2.5).

If `t=0`, then `v<=2r-1`.  If `t=1`, one full block consumes `r` of the
`2r` occurrences, so `v<=r+1`.  If `t=2`, the two full blocks consume all
occurrences and `v=2`.  Therefore the three worst exponents are

```text
-1/2,              1-r/2,              2-r,         (2.9)
```

respectively.  They are negative for `r>=5`.  Only finitely many
`theta,pi` occur.  Multilinear uniform boundedness makes the estimate
uniform in the shifted bounded `f_x`, proving (2.6).  QED.

Notice that a block of `pi` may contain the two occurrences of one target
role.  This causes no gap: their newest labels must then be different by
(2.1), and (2.7) is simply a bounded one-cell lower-Hoeffding payload.
Thus Proposition 2.1 covers both genuine repeated tail edges and the
one-cell terms produced when a role pair collapses after the coordinate
is deleted.

---

## 3. The fiber-polynomial formula

For a nonempty `F subset O`, define the oriented injective polynomial on
the tail grid

```text
P_(d-1,F)(f_x:x in F)
 =N_(d-1)^(-|F|/2)
   sum_(z:F hookrightarrow W_(d-1))
       product_(x in F)J_(z(x))f_x.                 (3.1)
```

The condition in (1.4) is separate in the fibers `F_j`.  Hence the sums
over those fibers are independent finite sums.  At the finite newest row
parameter `m`, one has the exact identity

```text
mathcal F_(d-1)(theta;m)
 =int_(eta_(d-1)) product_(j in im theta)
    S_(d-1)^(p_j(m)) P_(d-1,F_j) d eta_(d-1).       (3.2)
```

The product of the normalizations in (3.1) is `N_(d-1)^(-r)`.  Repeated
tail addresses belonging to different fibers are deliberately allowed
on the right of (3.2), exactly as required by (1.4).

Take the selected row limit with all outer parameters fixed.  Let
`lambda_(d-1)` be the resulting `r`-fold proper-product graph joining of
the tail system.  Then

```text
mathcal F_(d-1)(theta)
 =int product_(j in im theta)P_(d-1,F_j)(x_j)
       d(lambda_(d-1))_(im theta).                  (3.3)
```

Equation (3.3) is the exact one-depth transfer.  It does not exchange the
newest row limit with any outer row limit.

### 3.1 Constant maps

If `theta` is constant, its sole fiber is `O`.  Then (1.4) already forces
`psi` to be globally injective, so `mathcal C=0`.  The common row
translate disappears by invariance and

```text
mathcal F_(d-1)(theta)=mathcal I_(d-1),              (3.4)
```

the same generalized `2r`-endpoint state with one fewer address axis.
There are `r` constant maps.  Together with `r^(-r)` in (1.5), they give

```text
alpha_(2r)=r^(1-r).                                  (3.5)
```

### 3.2 Proper-image maps

Suppose `2<=k=|im theta|<=r-1`, and write

```text
n_j=|F_j|,              sum_j n_j=2r.                (3.6)
```

The used `k` slabs have product law.  Therefore (3.3) is exactly

```text
mathcal F_(d-1)(theta)
 =product_(j in im theta) int P_(d-1,F_j)deta_(d-1). (3.7)
```

If some `n_j=1`, its factor is zero because `f_x` is centered.  Otherwise
every `n_j` lies between `2` and `2r-2`.  Thus (3.7) is a product of
already classified injective moments of degrees below `2r`.  By (2.2),
the globally injective-tail term is this lower-moment product minus a
certified `v<2r` collision remainder.

For the physical `2r`-cumulant ledger, (3.7) is exactly one of the lower
partition products and cancels there.  This is why the one-row cumulant
expansion can say that only constants and surjections remain.  The raw
disjoint summand need not vanish term by term; its correct classification
is ``lower moment'', not ``zero by independence.''

### 3.3 Surjections which are not all-fiber-two

Now `k=r`.  Proper marginals give

```text
mathcal F_(d-1)(theta)
 =product_(j<r)int P_(d-1,F_j)deta_(d-1)
  +Delta_(lambda_(d-1))(
      P_(d-1,F_j)^0:j<r).                           (3.8)
```

If `(n_0,...,n_(r-1))!=(2,...,2)`, its average being two forces at least
one singleton.  The product term in (3.8) is therefore zero, and the top
term has a linear role.

If `max_j n_j<=r-1`, R-446 Lemma 3.3 applies after the exact partition
expansion of (3.1).  If a fiber is heavy, positivity of all `n_j` and
their sum `2r` leave only (0.3).  The first heavy pattern is handled by
rerooting at the heavy role and using the R-442 adjoint on the `r-1`
remote singleton roles.  The second is handled by the exact one-cell/
two-cell decomposition in R-457: the one-cell part has an extra
`N^(-1/2)`, while the two-cell part is orthogonal after rerooting at a
singleton.  The remaining Holder exponents are at most `2r-1`.

Consequently every non-all-two surjection contributes the already
certified error

```text
E_(d-1)(theta)->0.                                   (3.9)
```

This remains true for distinct tails by subtracting Proposition 2.1.

### 3.4 The all-fiber-two letter

Let

```text
mathcal M_r={theta:O->[r]:|theta^(-1){j}|=2 for all j}.
                                                               (3.10)
```

For `theta in mathcal M_r`, write

```text
theta^(-1){j}={x_j,y_j},
Q_(d-1,j)^theta
 =N_(d-1)^(-1)sum_(u!=v)J_uf_(x_j)J_vf_(y_j).       (3.11)
```

Two distinct persistent cells have product law, so every polynomial in
(3.11) is centered.  Formula (3.8) becomes

```text
mathcal F_(d-1)(theta)
 =Delta_(lambda_(d-1))(
      Q_(d-1,0)^theta,...,Q_(d-1,r-1)^theta).       (3.12)
```

The two functions in a pair (3.11) generally carry different outer
histories.  Thus (3.12) is a rematched quadratic top form, not a copy of
the original diagonal state.

Combining (1.5), (2.2), and this section gives the exact one-depth ledger

```text
D_d
 =r^(1-r)D_(d-1)
  +r^(-r)sum_(theta in mathcal M_r)
       mathfrak R_(d-1)(theta)
  +L_(d-1)+E_(d-1)+C_(d-1),                        (3.13)
```

in the generalized chronological sector field.  Here `mathfrak R` is
the rematched top form (3.12), `L` consists only of the lower-moment
products (3.7), `E->0` is (3.9), and `C->0` is the collision sum (2.6).
In the centered cumulant ledger `L` cancels with the lower partition
terms.  Equation (3.13), including the rematching of the two endpoint
payloads, is the strongest scalar statement supplied by one coordinate.

---

## 4. Chronological words and the failed recursion

Let

```text
iota(i,epsilon)=i                                    (4.1)
```

be the original target-role pairing.  For maps
`theta_1,...,theta_d:O->[r]`, the literal finite monomial is

```text
H_(iota,theta_1,...,theta_d)(m_0,...,m_d)
 =product_(x=(i,epsilon) in O)
   h o T^[p_(iota(x))(m_0)
          +sum_(a=1)^d p_(theta_a(x))(m_a)].        (4.2)
```

Its coefficient is obtained in the displayed chronological order, with
`m_d` evaluated first.  Let `C(Theta)` denote the selected ordered
coefficient for the word `Theta=(theta_1,...,theta_d)`.  For a row
coefficient vector with equal normalized weights, the formal partition
transfer is the right-shift operator

```text
(mathcal L C)(Theta)
 =r^(-r)sum_(theta:O->[r])C(Theta theta).            (4.3)
```

Split the alphabet into constants, proper-image maps, non-all-two
surjections, and `mathcal M_r`.  At the licensed innermost letter,
Sections 2--3 give

```text
mathcal L=r^(1-r)I+mathcal H+mathcal A,              (4.4)

(mathcal A C)(Theta)
 =r^(-r)sum_(theta in mathcal M_r)C(Theta theta),    (4.5)
```

where `mathcal H` has only lower-moment, vanishing, and tail-collision
outputs.

This is directly analogous to R-161's pre-face-reduction decomposition
`L=alpha I+H+beta M`.  The innermost slab law controls `mathcal A mathcal
H C`, whose innermost nonconstant letter belongs to `mathcal H`.  It does
not control

```text
mathcal H mathcal A C,                               (4.6)
```

whose inner all-two letter has already produced the moving top form
(3.12).  Applying (3.3) again to the preceding axis would treat those
moving top-synergy tests as fixed tests and would exchange the ordered
limits.  R-161 could delete its corresponding `HM` term only by invoking
R-172's dynamic same-source arbitrary-face theorem.  R-172 concerns
`r` single-cell factors; it supplies no identity for the `2r`-cell
quadratic top form (3.12).

Therefore (4.4) is a genuine one-depth transfer, not an iterable scalar
recurrence.  In particular one may not conclude that every coordinate
of a surviving word is constant or all-fiber-two.

---

## 5. A disjoint two-axis rematching state outside every Gram catalogue

The two-axis obstruction in R-479 proves non-tensorization, but its
displayed maps can share complete word addresses.  The following variant
lies exactly in the R-478 endpoint `v=2r`.

Write

```text
a_i=(i,0),        b_i=(i,1),       i in Z/rZ.        (5.1)
```

The original role matching is

```text
P_0={{a_i,b_i}:i in Z/rZ}.                           (5.2)
```

Define two all-fiber-two address maps through their fibers:

```text
Q_1={{b_i,a_(i+1)}:i in Z/rZ},                      (5.3)

Q_2={{a_0,a_1},{b_0,b_1}}
     union {{a_i,b_i}:2<=i<=r-1}.                   (5.4)
```

Give the `r` pairs in either matching arbitrary distinct labels in
`[r]`; this produces maps `theta_1,theta_2 in mathcal M_r`.

### Proposition 5.1 (critical and nontransversal)

The `2r` address pairs

```text
(theta_1(x),theta_2(x)),       x in O,               (5.5)
```

are all distinct.  Nevertheless no partition of `O` into two
transversal layers meets every edge of `P_0,Q_1,Q_2` once in each layer.

#### Proof

Two occurrences have the same address in (5.5) exactly when they form an
edge of both `Q_1` and `Q_2`.  No edge in (5.3) occurs in (5.4), so
`Q_1 meet Q_2` is discrete.  Hence (5.5) is injective.

A two-transversal representation is equivalent to a coloring
`chi:O->{0,1}` for which the endpoints of every edge in each of
`P_0,Q_1,Q_2` have opposite colors.  But

```text
a_0 -- b_0 -- a_1 -- a_0                            (5.6)
```

uses successively an edge of `P_0`, an edge of `Q_1`, and an edge of
`Q_2`.  It is an odd cycle, so such a coloring does not exist.  QED.

Thus this pattern occurs in the physical disjoint all-two sum but in no
Gram entry formed from two word transversals.  Appending any further
all-fiber-two address coordinate preserves injectivity, because the
first two coordinates already separate all occurrences.  It also
preserves the odd-cycle obstruction, because adding constraints cannot
make (5.6) bipartite.  Hence (5.3)--(5.4) is the root of a full invariant
rematching subtree inside the exact `v=2r` sector.

---

## 6. Exact finite state equations

There are two independent finite ledgers: equality of complete addresses
and compatibility of the two transversal layers.  Both show that the
disjoint restriction leaves the full all-two branching rate.

### 6.1 Equality-state transfer

Ignore labels momentarily and view an all-two map as a perfect matching
of `O`.  After matchings `Q_1,...,Q_a`, two occurrences have the same
length-`a` address precisely when their pair is an edge common to every
`Q_b`.  Thus the nonsingleton equality state is the partial matching

```text
S_a=Q_1 intersection ... intersection Q_a.          (6.1)
```

Appending `Q` gives the exact update

```text
S_(a+1)=S_a intersection Q.                          (6.2)
```

Let `k=|S_a|`.  By symmetry it suffices to record `k`.  The number of
labeled all-two maps which take a fixed `k`-edge state to an
`ell`-edge state is

```text
K_(k,ell)
 =binom(k,ell) r!
   sum_(j=0)^(k-ell)(-1)^j binom(k-ell,j)
      (2(r-ell-j)-1)!!,       0<=ell<=k.             (6.3)
```

Use the convention `(-1)!!=1`.  To prove (6.3), choose the `ell` old
edges which are retained, force them into the new perfect matching, and
use inclusion--exclusion to forbid each of the other `k-ell` old edges.
Finally label the `r` new matching edges in `r!` ways.

Every row sum of `K` is

```text
n_r=r!(2r-1)!!=(2r)!/2^r.                           (6.4)
```

The state `k=0`, which is exactly the `2r`-distinct-address state, is
absorbing and

```text
K_(0,0)=n_r.                                         (6.5)
```

Since `K` is triangular and nonnegative,

```text
rho(K)=n_r.                                          (6.6)
```

For example, at `r=5` its first two rows are

```text
k=0:       113400,
k=1:       100800, 12600,                            (6.7)
```

and every row sums to `113400`.

### 6.2 Rematching-state transfer

For the Gram question, retain the parity constraints imposed by the
original matching and all address matchings.  A consistent state is a
partition of `O` into graph components together with the relative
`F_2` color of the vertices in each component.  Write `bot` when the
constraints contain an odd cycle.

Appending a labeled matching adds the equations

```text
chi(x)+chi(y)=1             for every new edge {x,y}. (6.8)
```

This gives a finite deterministic update.  Let `A_(s,t)` be the number
of labeled matchings which take state `s` to state `t`.  Then

```text
sum_t A_(s,t)=n_r.                                   (6.9)
```

The inconsistent state is absorbing:

```text
A_(bot,bot)=n_r.                                     (6.10)
```

Proposition 5.1 reaches `bot` while the equality state is already zero.
Consequently the transition matrix restricted to reachable disjoint
states contains the state `(0,bot)` and satisfies

```text
rho(A_disjoint)=n_r.                                 (6.11)
```

Equations (6.3) and (6.8)--(6.11) are exact finite rematching equations.
They do not identify coefficients with functions of these coarse states;
the chronological coefficient can distinguish two histories in the same
state.  Rather, they are the exact positive occurrence transfer which any
finer coefficient state must cover.

---

## 7. Spectral comparison and counterfield

The all-two alphabet size is (6.4).  Under the exact address
normalization, the Perron multiplier of either complete positive state
transfer is

```text
q_r=n_r/r^r=(2r)!/(2^r r^r).                        (7.1)
```

It is greater than one.  Indeed

```text
q_2=3/2,
q_(r+1)/q_r=(2r+1)(r/(r+1))^r>1,                    (7.2)
```

because `(1+1/r)^r<3<2r+1` for `r>=2`.

By contrast, the R-479 class operator has

```text
rho(W)=(2r-1)!!<r^r.                                 (7.3)
```

It fixes one of the `r!` transversal matching labels and acts only on the
other.  At tensor depth R-479 recovers the omitted factor as `(r!)^d`
Gram energies.  A sequential quotient would have to discard a fresh
`r!` at each axis.  Proposition 5.1 shows why that quotient is not
physical: once the union of the matchings is nonbipartite, there is no
transversal state on which `W` can act at all.  Even after forgetting the
labels, every transition in the quotient has multiplicity `r!`, giving
the value `n_r` in (6.4).

There is a simple bounded counterfield to a purely transfer-theoretic
decay claim.  Start at the disjoint inconsistent state of Proposition
5.1.  On every length-`a` continuation in its `n_r`-ary all-two subtree,
assign the same scalar coefficient

```text
c_a=q_r^(-a).                                        (7.4)
```

Then `|c_a|<=1`, but its exactly normalized aggregate is

```text
r^(-ra)n_r^a c_a=1                                  (7.5)
```

at every depth.  Equivalently, attach the same centered unit vector to
every history with amplitude `q_r^(-a/2)`; the resulting level Gram
matrix is positive semidefinite, rank one, and has diagonal at most one.
Symmetry averaging preserves (7.5).

This field is also consistent with the uniform Walsh-energy scale of
R-483.  The physical coefficient of one history includes `r^(-ra)`, so
the sum of squared coefficients over the `n_r^a` continuations is

```text
n_r^a r^(-2ra)q_r^(-2a)=n_r^(-a).                  (7.5a)
```

Passing from oriented histories to squarefree vertex sets changes this
by at most the fixed multiplicity `(2r)!`.  Thus Parseval energy does not
remove the diffuse coherent stress.

This counterfield is not claimed to be the hierarchy of a mixing
automorphism.  Its precise implication is that bounded coefficients,
Gram positivity, permutation symmetry, endpoint distinctness, and the
exact occurrence transfer do not yield a strict normalized contraction.
A one-`T` theorem could still force cancellations among the histories,
but that theorem is additional dynamic input and is not contained in
R-467, R-478, R-479, or the R-161 partition algebra.

---

## 8. Quantifier and circularity audit

1. The factor `N_d^(-r)` is exact: unordered-pair orientation and the
   coefficient `(2/N_d)^r` are handled together in (1.2).
2. The row parameter in (3.2) is taken only after the tail sums are
   formed and with every outer parameter fixed.  No ordered limits are
   interchanged.
3. Proposition 2.1 uses moment bounds only through order `2r-1`.  Its
   three degree ledgers are the audited R-478 ledgers and never invoke
   the unknown `2r`-th moment.
4. A proper-image raw moment is classified as a product of lower moments.
   It is called zero only in the cumulant ledger after the exact lower
   partition terms are included.
5. Every non-all-two surjection has a singleton.  The two heavy
   compositions in (0.3) exhaust, rather than sample, the cases with a
   fiber of size at least `r`.
6. The all-two output (3.12) retains the two outer endpoint histories.
   They are not silently identified with one common quadratic payload.
7. The explicit pattern (5.3)--(5.4) has `2r`, not merely rolewise,
   distinct complete endpoints.  Its obstruction is a literal odd
   cycle before any limiting operation.
8. The matrices in Section 6 count the complete physical labeled
   matching alphabet.  Dividing their entries by `r!` would change the
   exact occurrence sum.
9. The counterfield (7.4) is an implication stress, not a claimed bad
   off-diagonal joining.  The remaining open problem is precisely a
   dynamic one-`T` cancellation theorem on this rematching field.

## 9. Registered conclusion

The one-depth address transfer succeeds as a classification theorem:
tail collisions reduce to `v<2r`, proper-image maps reduce to lower
moments, non-all-two surjections reduce by the certified singleton/heavy
estimates, and constants have multiplier `r^(1-r)`.  The unique new
one-step output is the rematched all-fiber-two quadratic top form
(3.12).

It does not succeed as a depth contraction.  A critical two-axis
nontransversal state exists, remains inside the `2r`-distinct sector
under all future all-two coordinates, and carries the exact positive
occurrence branching radius `(2r)!/2^r>r^r`.  Thus the desired
spectral-radius inequality is false for the complete positive
rematching majorant.  This does not prove that the signed coefficient
field of a one-`T` hierarchy has that radius.  The endpoint isolated by
R-478 remains open, with the missing input localized to dynamic
cancellation or attenuation on the invariant nontransversal rematching
sector.
