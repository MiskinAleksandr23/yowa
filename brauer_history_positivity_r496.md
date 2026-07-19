# R-496: Brauer and GNS positivity on the all-fiber-two history tree

## 0. Scope and verdict

Fix `r>=5`.  Write

```text
O=[r] times {0,1},
M_r={labeled perfect matchings of O},
m_r=(2r-1)!!,
n_r=|M_r|=r!m_r=(2r)!/2^r,
q_r=n_r/r^r>1.                                      (0.1)
```

R-485 and R-490 exhibit a two-axis word with `2r` distinct complete
addresses whose role matching and two address matchings contain an odd
triangle.  Every continuation by a letter of `M_r` stays disjoint and
nontransversal.  The present note asks whether positivity on that invariant
history tree supplies a smaller Hilbert/GNS transfer norm than the positive
occurrence norm `q_r`.

There are two different answers.  Abstract Brauer, partition, planar, and
ordinary moment positivity do **not** contract.  An actual one-`T` pair
hierarchy has one extra piece of GNS structure: all coefficients at a fixed
depth are entries of one rectangular contraction.  Its Hilbert--Schmidt
budget **does** contract the all-two subtree.  The exact conclusions are
these.

1. For perfect matchings `P,Q` of `O`, let `ell(P,Q)` be the number of
   alternating cycles in their union, with a common doubled edge counted as
   one cycle.  The Brauer cup Gram matrix

   ```text
   B_delta(P,Q)=delta^ell(P,Q)                       (0.2)
   ```

   has, for every partition `lambda` of `r`, eigenvalue

   ```text
   beta_lambda(delta)
     =product_((i,j) in lambda)(delta+2j-i-1),       (0.3)
   ```

   with multiplicity `f^(2lambda)`.  For nonnegative `delta` it is positive
   semidefinite exactly when

   ```text
   delta in {0,1,...,r-2} union [r-1,infinity).      (0.4)
   ```

   In particular `B_1` is the all-ones rank-one matrix: its only nonzero
   eigenvalue is `beta_(r)(1)=m_r`.

2. Normalize every cup to norm one and allow the `r!` labelings of one
   matching to be coherent, as positivity permits.  The exact normalized
   cup-sum norm is

   ```text
   kappa_r(delta)
    =(r!/r^r)
      [m_r product_(j=0)^(r-1)(delta+2j)/delta^r]^(1/2).
                                                               (0.5)
   ```

   It decreases with `delta`, but

   ```text
   inf_(delta>0) kappa_r(delta)^2
      =(r!)^2m_r/r^(2r)>1                 (r>=5).    (0.6)
   ```

   Thus even the infinite-loop limit, in which the *unlabeled* matchings
   become orthogonal, does not contract the complete coherently labeled
   alphabet.  At `delta=1`, (0.5) is exactly `q_r`.

3. The partition-algebra injection idempotent is an honest positive
   projection, but it acts as the identity on the R-485 state.  It records
   equality of complete addresses, not the odd-cycle obstruction.  Exterior
   and signed representations do have smaller or zero eigenvalues, but the
   physical quadratic expansion is symmetric under every within-pair swap
   and has positive weight on every address labeling.  Alternating therefore
   projects onto a different sector rather than cancelling the target.

4. There is an explicit all-depth positive functional which satisfies the
   exact `delta=1` Brauer/partition diagram products, reflection positivity,
   all proper-role product laws, depth consistency, label and axis symmetry,
   and the odd-cycle support constraint, while retaining normalized endpoint
   one.  Put

   ```text
   eta_r=q_r^(-1)=r^r/n_r.                           (0.7)
   ```

   At each depth take an independent pure-top `r`-sign vector with density

   ```text
   2^(-r)(1+eta_r product_i x_i).                    (0.8)
   ```

   Assign every length-`a` matching history the same top sign `Z_a`, the
   product of the first `a` pure-top increments.  Then

   ```text
   E Z_a=eta_r^a,
   E Z_aZ_b=eta_r^|a-b|,
   G_a=(E Z_aZ_a)_(w,v)=11^*,
   r^(-ra)sum_(w in M_r^a)E Z_a=1.                  (0.9)
   ```

   The raw normalized append map has norm `q_r`; its conditional-expectation
   compression has eigenvalue exactly `q_r eta_r=1`.  Hence there is no
   strict contraction in the abstract diagram GNS space.

5. The functional in item 4 cannot be a physical pair cochannel.  If
   `M_d=binom(r^d,2)`, the one-`T` pair compression is a contraction

   ```text
   B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
   ||B_d||_HS^2<=M_d.                               (0.10)
   ```

   Cauchy--Schwarz over the at most `n_r^d` all-two oriented histories gives

   ```text
   |D_d^(A^d)|
    <=C_(r,h)[sqrt(n_r)/r^(r-1)]^d,                 (0.11)

   sqrt(n_r)/r^(r-1)<1                 (r>=5).       (0.12)
   ```

   The R-485 odd-cycle subtree is included.  The abstract functional has
   squared coefficient mass exponentially larger than (0.10), which
   pinpoints its first physical failure.

The functional in item 4 is a genuine commutative probability functional,
but it is **not** asserted to be the hierarchy of one fixed mixing
transformation.  It deliberately identifies coefficient vectors attached to
different deterministic word addresses and violates (0.10).  A physical
one-`T` hierarchy also has additive time provenance, lower-order mixing for
fixed orbit tests, and the R-151/R-172 chronological cochannel identities.
Those are not diagram positivity identities.  The calculation therefore has
a sharp verdict:

```text
abstract diagram positivity does not contract;
the shared physical pair-cochannel GNS budget does contract
the all-fiber-two nontransversal history sector.                 (0.13)
```

---

## 1. The universal GNS ledger

Let `mathcal H` be a Hilbert space and let `(v_theta)_(theta in M_r)` be
unit vectors representing the children of one fixed all-two history.  The
normalized child sum is

```text
S=r^(-r)sum_(theta in M_r)v_theta.                   (1.1)
```

Every actual probability-space construction gives such Gram vectors after
putting the relevant monomials in `L2`; every positive moment functional
gives them in its GNS completion.

### Lemma 1.1 (the exact average-coherence threshold)

Put `n=n_r` and

```text
gamma_bar
 =1/[n(n-1)] sum_(theta!=tau) Re <v_theta,v_tau>.    (1.2)
```

Then

```text
||S||^2=r^(-2r)n[1+(n-1)gamma_bar],                 (1.3)

-1/(n-1)<=gamma_bar<=1.                             (1.4)
```

Consequently `||S||<1` holds exactly when

```text
gamma_bar<gamma_r^*,

gamma_r^*=[r^(2r)/n_r-1]/(n_r-1)
         =[r^(2r)-n_r]/[n_r(n_r-1)].                (1.5)
```

#### Proof

Expand the square in (1.1).  This gives (1.3).  Nonnegativity of the square
gives the lower bound in (1.4), and Cauchy--Schwarz gives the upper bound.
Solving (1.3) for `||S||<1` gives (1.5).  QED.

The two extremal tests are exact:

```text
orthogonal children:       ||S||=sqrt(n_r)/r^r<1,
rank-one children:         ||S||=n_r/r^r=q_r>1.     (1.6)
```

The first strict inequality holds because the all-fiber-two maps form a
proper subset of all `r^(2r)` maps `O->[r]`.  Positivity permits both
extremes.  At `r=5`,

```text
n_5=113400,
q_5=36.288,
gamma_5^*=35099/46761624=0.0007505941... .           (1.7)
```

Thus an `L2` route needs an extremely strong *average off-diagonal
decorrelation* at the first relevant arity.  Positive semidefiniteness says
nothing of that kind.

For physical monomials the Gram identity is exact.  If `Y_theta` is the
bounded top-synergy monomial produced by the child `theta`, then

```text
G_(theta,tau)=int conjugate(Y_theta)Y_tau dmu        (1.8)
```

is PSD and obeys every equality caused by commutativity and equality of its
integer exponents.  However, an off-diagonal entry in (1.8) contains up to
`4r` orbit factors and moving outer histories.  Mixing through order `r-1`
does not make it small.  The numerical condition (1.5) is therefore a new
physical assertion, not a consequence of the least-failed-order hypothesis.

### 1.1 The extra physical GNS identity: one rectangular contraction

The preceding child-vector Gram is not the largest positivity structure
available in the one-`T` hierarchy.  Put

```text
W_d=[r]^d,              N_d=r^d,
E_d=binom(W_d,2),       M_d=|E_d|=binom(N_d,2).      (1.9)
```

Normalize the scalar pair payload and insert it in every orthogonal pair
block from R-457.  In any one target orientation, compression of the
physical cochannel gives one contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)).            (1.10)
```

If `c_d(e_0,...,e_(r-1))` is its matrix entry, then

```text
sum_(e_0,...,e_(r-1))|c_d(e_0,...,e_(r-1))|^2
 =||B_d||_HS^2
 =sum_(e_0)||B_d delta_(e_0)||_2^2
 <=M_d.                                              (1.11)
```

This is finite-dimensional GNS/Bessel positivity plus the fact that all
columns belong to the **same** contractive cochannel.  A separately chosen
Gram matrix at every history node does not imply (1.11).

### Proposition 1.2 (physical all-two contraction)

Let `D_d^(A^d)` be the physical disjoint contribution whose `d` address
letters all belong to `M_r`.  Then

```text
|D_d^(A^d)|
 <=2^((r-1)/2)C_h beta_r^d,

beta_r=sqrt(n_r)/r^(r-1)<1.                         (1.12)
```

#### Proof

There are at most `n_r^d` oriented all-two word maps.  Forgetting the two
endpoint orientations in the `r` target roles maps every disjoint word to
one matrix entry of (1.10), with multiplicity exactly `2^r`.  The exact
oriented coefficient is `N_d^(-r)`.  Therefore Cauchy--Schwarz and (1.11)
give

```text
|D_d^(A^d)|
 <=C_h N_d^(-r)n_r^(d/2)(2^rM_d)^(1/2)
 <=2^((r-1)/2)C_h N_d^(1-r)n_r^(d/2),               (1.13)
```

which is (1.12).  At `r=5`,

```text
beta_5=sqrt(113400)/625=0.5388... .                 (1.14)
```

Moreover

```text
beta_(r+1)/beta_r
 =sqrt((2r+1)/(r+1))(r/(r+1))^(r-1)<1              (1.15)
```

for `r>=5`.  Thus (1.14) proves the strict inequality for every relevant
`r`.  QED.

No chronological limits are exchanged in this proof.  They have already
been taken in the construction of the fixed-depth cochannel `B_d`.  The
odd-cycle root merely selects some of its entries and is covered by the same
square budget.

### Corollary 1.3 (exact failure of the abstract rank-one field)

On the odd-cycle continuation tree, the functional of Section 4 assigns
coefficient `eta_r^a` to `n_r^a` oriented histories.  Since an unordered
matrix entry has only `2^r` orientations, its squared matrix mass is at
least

```text
2^(-r)n_r^a eta_r^(2a)
 =2^(-r)[r^(2r)/n_r]^a.                             (1.16)
```

The physical budget at the corresponding depth grows only as `O(r^(2a))`.
Their exponential ratio is

```text
r^(2r-2)/n_r=beta_r^(-2)>1.                         (1.17)
```

Thus the positive functional violates (1.11) exponentially.  This is more
precise than saying that it lacks one-T provenance: (1.11) is the first
finite physical identity which rejects it.

---

## 2. The Brauer matching module

### 2.1 Exact products and loop weights

The Brauer category `Br_delta` has as a basis of `Hom(k,l)` the pair
partitions of `k+l` boundary points.  Reflecting a diagram vertically is
the involution `*`.  To compose `D_1:k->l` and `D_2:l->m`, stack them,
remove every connected component wholly contained in the middle row, and
retain the induced pairing `D_2 circle D_1` on the exterior boundary.  If
`b(D_2,D_1)` middle components are removed, then the exact product is

```text
D_2D_1=delta^b(D_2,D_1) (D_2 circle D_1).           (2.1)
```

A perfect matching `P` of `O` is a cup diagram `0->2r`.  Closing `P^*Q`
gives one loop for every component of `P union Q`.  Hence the cup Gram is
exactly

```text
<P,Q>_delta=delta^ell(P,Q).                          (2.2)
```

There are `m_r` matchings.  Fixing `P`, the row sum in (2.2) is

```text
sum_Q delta^ell(P,Q)
 =delta(delta+2)(delta+4)...(delta+2r-2).            (2.3)
```

One direct induction proves (2.3).  On adding the last reference pair,
either the new matching retains it, creating a new loop with weight
`delta`, or its two endpoints are inserted into one of the `r-1` old
matching edges in either orientation.  These `2(r-1)` alternatives retain
the old loop count.  Thus the row sum is multiplied by
`delta+2(r-1)`.

### Theorem 2.1 (complete Brauer cup spectrum)

Let `lambda` run over the partitions of `r`.  On the permutation module of
perfect matchings of `2r` points, `B_delta` has eigenvalues

```text
beta_lambda(delta)
 =product_((i,j) in lambda)(delta+2j-i-1),           (2.4)
```

with multiplicity

```text
f^(2lambda)=(2r)!/product_(b in 2lambda)hook(b).     (2.5)
```

The multiplicities sum to `(2r-1)!!`.

#### Proof

Let `H_r=(S_2)^r semidirect S_r` be the stabilizer of a reference matching.
The matching module is `Ind_(H_r)^(S_(2r)) 1`.  Successively symmetrizing
inside the `r` pairs and then among the pairs gives the multiplicity-free
decomposition

```text
C[matchings]=direct_sum_(lambda partition r) S^(2lambda).       (2.6)
```

The kernel (2.2) is invariant under `S_(2r)`, so it is scalar on every
summand.  Adjoin one cup and follow the Young branching path.  If the new
box of `lambda` is `b=(i,j)`, closing the new cup contributes

```text
delta+2(j-1)-(i-1)=delta+2j-i-1.                    (2.7)
```

Here `delta` is the direct new loop, the `2(j-1)` terms are the two
splicings through earlier pairs in the same row, and the `i-1` terms are
the row antisymmetrizer exclusions.  Multiplication along the branching
path gives (2.4), independently of the path.  The dimension of the summand
is the hook-length value (2.5).  Finally (2.6) gives the multiplicity sum.
QED.

For `r=5` the complete list is as follows.

| `lambda` | `beta_lambda(delta)` | multiplicity |
|---|---:|---:|
| `(5)` | `delta(delta+2)(delta+4)(delta+6)(delta+8)` | `1` |
| `(4,1)` | `delta(delta-1)(delta+2)(delta+4)(delta+6)` | `35` |
| `(3,2)` | `delta(delta-1)(delta+1)(delta+2)(delta+4)` | `90` |
| `(3,1,1)` | `delta(delta-1)(delta-2)(delta+2)(delta+4)` | `225` |
| `(2,2,1)` | `delta(delta-2)(delta-1)(delta+1)(delta+2)` | `252` |
| `(2,1,1,1)` | `delta(delta-1)(delta-2)(delta-3)(delta+2)` | `300` |
| `(1^5)` | `delta(delta-1)(delta-2)(delta-3)(delta-4)` | `42` |

The multiplicities add to `945=m_5`.

### Corollary 2.2 (the exact nonnegative positivity set)

For `delta>=0`, `B_delta` is PSD exactly for the values in (0.4).

#### Proof

If `delta=D` is an integer with `0<=D<=r-2`, any partition with more than
`D` rows contains `(D+1,1)` and hence has a zero factor in (2.4); every
partition with at most `D` rows has only positive factors.  If
`delta>=r-1`, all factors are nonnegative.

Conversely, suppose `k<delta<k+1` for an integer `0<=k<=r-2`.  The hook

```text
lambda=(r-k-1,1^(k+1))                              (2.8)
```

has exactly one negative first-column factor `delta-(k+1)` and all its
other factors are positive.  Its eigenvalue is negative.  QED.

At `delta=1`, every entry of (2.2) equals one directly.  Equivalently, all
partitions except `(r)` contain the box `(2,1)` and acquire the zero factor
`delta-1`, while

```text
beta_(r)(1)=1*3*...*(2r-1)=m_r.                     (2.9)
```

This is the rank-one scalar-loop quotient.

### 2.2 Coherent labels defeat every loop parameter

For `delta>0`, normalize the cup vectors by

```text
u_P=delta^(-r/2)P,
<u_P,u_Q>=delta^(ell(P,Q)-r).                        (2.10)
```

Every matching has `r!` bijective labelings by `[r]`.  Abstract positivity
does not require the corresponding coefficient vectors to be orthogonal.
Take the maximally coherent admissible representation in which every
labeling of `P` is represented by the same `u_P`.  Using (2.3),

```text
||r^(-r)sum_(theta in M_r)u_(P(theta))||^2
 =(r!)^2/r^(2r)
   m_r product_(j=0)^(r-1)(delta+2j)/delta^r.        (2.11)
```

This proves (0.5).  Since

```text
product_(j=0)^(r-1)(delta+2j)/delta^r
 =product_(j=0)^(r-1)(1+2j/delta)                   (2.12)
```

decreases to one, the infimum is (0.6).  It remains to check its strict
inequality.  At `r=5`,

```text
(5!)^2 9!!/5^10=108864/78125=1.3934592.             (2.13)
```

If `A_r=(r!)^2(2r-1)!!/r^(2r)`, then

```text
A_(r+1)/A_r=(2r+1)(r/(r+1))^(2r)>1                 (2.14)
```

for `r>=5`, because `(1+1/r)^r<3` makes the reciprocal factor less than
`9<2r+1`.  Hence (2.13) proves (0.6) for every `r>=5`.

At `delta=1`, (2.11) is `q_r^2`, exactly the positive occurrence norm.
At `delta->infinity`, different *unlabeled* matching cups become
orthogonal, but the `r!` coherent label copies leave norm

```text
r!sqrt(m_r)/r^r>1.                                  (2.15)
```

Thus a favorable loop weight is not enough.  A successful physical proof
must decorrelate labeled histories as well as matching diagrams.

Proposition 1.2 supplies that control without changing the Brauer loop
parameter: it embeds all parents and children into one rectangular matrix
and spends one Hilbert--Schmidt budget across them.  The coherent cup norm
(2.11) is a local GNS norm at one node, so there is no contradiction between
(2.15) and the physical decay (1.12).

---

## 3. Partition, exterior, and coloring routes

### 3.1 Partition products and the positive `delta=1` character

For a partition diagram `pi:k->l`, composition is defined by the same
stacking rule as in Section 2, now allowing blocks of arbitrary size.  If
`b(pi,sigma)` components disappear in the middle,

```text
d_pi d_sigma=delta^b(pi,sigma)d_(pi circle sigma),
d_pi^*=d_(vertical reflection of pi).               (3.1)
```

At `delta=1` there is a one-dimensional star representation

```text
chi_1(d_pi)=1               for every pi.            (3.2)
```

Indeed (3.1) is multiplicative when every loop has weight one.  For
`x=sum_pi c_pi d_pi`,

```text
chi_1(x^*x)=|sum_pi c_pi|^2>=0.                     (3.3)
```

The representation is compatible with adding vertical strings and with
closing boundary points.  It is therefore an all-depth reflection-positive
partition/Brauer functional.  It is precisely the diagram source of the
rank-one stress below.

There are two loop parameters in the present problem which must not be
identified.

- An address-color partition algebra may have parameter `D=N=r^d`, because
  a closed free address label has `D` choices.
- A scalar probability/GNS contraction loop has the norm of the contracted
  scalar state; after normalization it may have parameter one.

No one-`T` identity equates these parameters.  Treating the large address
alphabet as a large GNS dimension silently assumes the desired
orthogonality.

### 3.2 The injection idempotent does not see nontransversality

Let `D` be a positive integer and let `Pi_k` be the partition lattice of
`[k]`.  For `pi in Pi_k`, define on `[D]^k`

```text
E_pi(x)=1_(pi refines ker x).                        (3.4)
```

Partition-lattice inversion gives the exact multiplication projection

```text
I_inj(x)=1_(ker x=hat 0)
 =sum_(pi in Pi_k)mu(hat 0,pi)E_pi(x),               (3.5)

mu(hat 0,pi)
 =product_(B in pi)(-1)^(|B|-1)(|B|-1)!.            (3.6)
```

Thus

```text
I_inj^2=I_inj=I_inj^*,
tr_D(I_inj)=(D)_k/D^k.                              (3.7)
```

Take `k=2r`.  In the R-485 odd-triangle state the two first address
coordinates already give `ker x=hat 0`, so `I_inj=1`.  Every later all-two
coordinate preserves this.  The partition projection therefore removes
collisions already handled by R-478, but gives exactly zero attenuation on
the remaining history tree.

### 3.3 Exterior and signed eigenvalues live in the wrong sector

The most column-like isotype in the untwisted matching module is
`lambda=(1^r)`.  Formula (2.4) gives its exact eigenvalue

```text
beta_(1^r)(delta)=delta(delta-1)...(delta-r+1).      (3.8)
```

It vanishes at the scalar loop value `delta=1`.  This looks attractive,
but the positive matching sum is the row isotype `(r)`, whose eigenvalue is

```text
beta_(r)(delta)=delta(delta+2)...(delta+2r-2).       (3.9)
```

The latter is the Perron component, not (3.8).

There is an even simpler physical symmetry obstruction.  Exchanging the two
occurrences `(i,0),(i,1)` in one quadratic role leaves the integrand
unchanged.  Hence the physical vector is fixed by every within-pair
transposition.  The exterior factor `1-s_i` annihilates that symmetric
vector.  Introducing it changes the observable; it does not prove that the
original positive sum vanishes.

Likewise, on the label-permutation module the signed eigenvalue of the
R-479 class operator is

```text
theta_sign=(-1)^(r-1)(2r-3)!!,                      (3.10)
```

whose absolute ratio to the trivial eigenvalue `(2r-1)!!` is
`1/(2r-1)`.  But every labeled address map occurs with coefficient `+1`.
The target lies in the trivial label representation, while alternating
label signs project it away.

### 3.4 The odd cycle is a three-diagram obstruction

For a perfect matching `P` of `O`, put on the auxiliary color cube
`{+-1}^O`

```text
c_P(chi)=product_({x,y} in P)(1-chi_x chi_y)/2.      (3.11)
```

This is the indicator that every edge of `P` is bichromatic.  For a graph
`G` which is the union of matchings,

```text
E_chi product_(P in G)c_P(chi)
 =2^(-2r) times #{proper two-colorings of G}.        (3.12)
```

It equals `2^(c(G)-2r)` when `G` is bipartite with `c(G)` components and
equals zero when `G` has an odd cycle.

The union of any *two* perfect matchings is a union of alternating even
cycles.  Hence every pairwise Brauer Gram test is compatible.  For the
R-485 matchings

```text
P_0={{a_i,b_i}},
Q_1={{b_i,a_(i+1)}},
Q_2={{a_0,a_1},{b_0,b_1}}
    union {{a_i,b_i}:2<=i<=r-1},                    (3.13)
```

the product `c_(P_0)c_(Q_1)c_(Q_2)` is zero because of the triangle
`a_0-b_0-a_1-a_0`.

Equation (3.12) explains exactly what an exterior or two-color planar model
deletes: it retains only histories admitting two common transversal layers.
The physical occurrence indexed by (3.13) contains no auxiliary factor
`c_P`.  Its complete addresses are distinct and its monomial is present.
Multiplying it by the zero in (3.12) would replace the physical sum by the
smaller R-479 catalogue.

---

## 4. An all-depth positive functional with endpoint one

This section strengthens the rank-one PSD stress to a single consistent
probability functional at all depths.

Put

```text
eta=eta_r=r^r/n_r in (0,1).                          (4.1)
```

On `{+-1}^r` let `nu_eta` have density relative to uniform counting
measure

```text
dnu_eta/dnu_0(x)=1+eta product_(i<r)x_i.             (4.2)
```

It is strictly positive.  Its Walsh moments are

```text
E product_(i in I)X_i=0       (empty!=I proper [r]),
E product_(i<r)X_i=eta.                              (4.3)
```

Take independent vectors `X_a=(X_(a,i))_(i<r)` with law `nu_eta`,
`a=1,2,...`, and define

```text
H_(a,i)=product_(b=1)^a X_(b,i),
Xi_b=product_(i<r)X_(b,i),
Z_a=product_(i<r)H_(a,i)=product_(b=1)^a Xi_b,
Z_0=1.                                               (4.4)
```

### Theorem 4.1 (consistent pure-top rank-one hierarchy)

The variables in (4.4) have the following exact properties.

1. Every proper subfamily of `(H_(a,i))_(i<r)` is iid fair.  The full
   vector has the pure-top law `nu_(eta^a)`.
2. For all `a,b>=0`,

   ```text
   E Z_a=eta^a,
   E Z_aZ_b=eta^|a-b|.                              (4.5)
   ```

3. If `F_a=sigma(X_b:b<=a)`, then

   ```text
   E(Z_(a+1)|F_a)=eta Z_a.                          (4.6)
   ```

4. Assign to every matching word `w in M_r^a` the history observable

   ```text
   V_w=Z_a.                                         (4.7)
   ```

   Then every finite moment matrix of all the `V_w` is positive.  At one
   level its Gram matrix is the rank-one matrix `11^*`; across levels,

   ```text
   <V_w,V_v>=eta^|a-b|,
       w in M_r^a, v in M_r^b.                      (4.8)
   ```

5. The exactly normalized endpoint is retained at every depth:

   ```text
   r^(-ra)sum_(w in M_r^a) E V_w
     =r^(-ra)n_r^a eta^a=1.                         (4.9)
   ```

#### Proof

For a nonempty proper `I subset [r]`, independence across `b` and (4.3)
give

```text
E product_(i in I)H_(a,i)
 =product_(b=1)^a E product_(i in I)X_(b,i)=0.       (4.10)
```

All nontrivial proper Walsh coefficients therefore vanish, so the proper
marginal is uniform product.  The full Walsh coefficient is `eta^a`,
proving item 1.  The signs `Xi_b` are iid with mean `eta`.  Cancelling the
common squared factors in `Z_aZ_b` gives (4.5), and independence of
`Xi_(a+1)` gives (4.6).  Items 4 and 5 follow from the concrete probability
realization and (4.5).  QED.

The cross-depth scalar matrix

```text
K_D=(eta^|a-b|)_(0<=a,b<=D)                         (4.11)
```

is not merely formally PSD.  For `0<eta<1`,

```text
det K_D=(1-eta^2)^D,                                (4.12)
```

and its inverse is `(1-eta^2)^(-1)` times the tridiagonal matrix with
off-diagonal entries `-eta`, endpoint diagonal entries `1`, and interior
diagonal entries `1+eta^2`.  Thus the construction is a nondegenerate
all-depth moment functional before the history-label duplication.

### 4.1 Exact GNS transfer

On the one-dimensional level span generated by `Z_a`, backward summation
over the children gives

```text
A_a Z_a
 :=r^(-r)sum_(theta in M_r)V_(w theta)
 =q_r Z_(a+1).                                      (4.13)
```

Therefore

```text
||A_a||=q_r>1.                                      (4.14)
```

Compressing back to the old sigma-algebra gives, by (4.6),

```text
E(A_aZ_a|F_a)=q_r eta Z_a=Z_a.                      (4.15)
```

Thus even the positive conditional GNS transfer has peripheral eigenvalue
one.  The decreasing individual coefficient `eta^a` is exactly balanced by
the `n_r^a` positive histories.

At `r=5`,

```text
eta_5=5^5/113400=125/4536=0.0275573192... .          (4.16)
```

### 4.2 Exact diagram extension

Tensor the probability space above with the one-dimensional diagram
representation `chi_1` from (3.2).  For a history word choose any product
`D_w` of its matching/partition generators and put

```text
widetilde V_w=chi_1(D_w)Z_|w|=Z_|w|.                (4.17)
```

For every diagram polynomial `A` and bounded probability polynomial `F`,

```text
Phi((A tensor F)^*(A tensor F))
 =|chi_1(A)|^2 E|F|^2>=0.                           (4.18)
```

All diagram products, erased-loop weights, reflections, inclusions, and
closures are exact at `delta=1`.  Permuting axes, matchings, or edge labels
does not change (4.17).  Restricting the index set to the R-485 odd-cycle
root and all its continuations changes none of (4.5)--(4.15).  Hence this is
an explicit all-depth positive functional on the critical history sector,
not a separately chosen PSD matrix at each level.

---

## 5. Mandatory stress tests

### 5.1 Hard and noisy parity

If `eta=1` in (4.2), each scale increment is hard even parity:

```text
product_i X_(a,i)=1.                                (5.1)
```

Every proper role marginal is still iid fair, while every `Z_a=1`.  This
maximally coherent hierarchy has the rank-one Gram and its normalized
positive endpoint grows as `q_r^a`.

For `0<eta<1`, (4.2) is the full-support noisy-parity law.  Choosing
`eta=q_r^(-1)` yields the stationary normalized endpoint (4.9).  Thus
adding noise to a pure-top law does not by itself force contraction; the
attenuation can exactly balance the history entropy.

The standard hard tensor-parity array of R-467 gives a different test: its
Gram matrix on the *coordinatewise-transversal* catalogue is the identity,
so nontrivial cycle traces vanish there.  It does not assign a transversal
Gram entry to (3.13).  Orthogonality in that smaller catalogue therefore
does not contradict the rank-one positive functional on the invariant
nontransversal subtree.

### 5.2 Rank-one PSD

At level `a`, there are `n_r^a` histories and

```text
G_a=1_(n_r^a)1_(n_r^a)^*,
spec(G_a)={n_r^a,0,...,0}.                           (5.2)
```

The mean vector is `eta^a 1`.  Centering the history variables changes the
Gram to

```text
(1-eta^(2a))11^*,                                   (5.3)
```

which remains PSD and rank one.  Hence neither centering, diagonal bounds,
permutation averaging, nor passage to covariance removes the coherent
direction.

### 5.3 The odd-cycle history

Take the explicit root `(Q_1,Q_2)` from (3.13).  It has `2r` distinct
complete addresses.  For every continuation word `u in M_r^a`, define

```text
V_(Q_1,Q_2,u)=Z_a.                                  (5.4)
```

Then the relative continuation endpoint is exactly one by (4.9).  The
auxiliary two-color product (3.12) is zero at the root, whereas the positive
functional gives

```text
E V_(Q_1,Q_2,u)=eta^a>0.                            (5.5)
```

This is consistent: the coloring projector is not a physical factor of the
history monomial.  The test confirms that pairwise Brauer loops and full
moment positivity do not manufacture a common transversal coloring.  It is
nevertheless excluded from an actual one-`T` hierarchy by the shared
Hilbert--Schmidt budget (1.11), not by the coloring projector.

### 5.4 Large address rank

One might set the loop parameter equal to the address count `D=r^d` and
hope that `delta->infinity` makes histories orthogonal.  Equations
(2.11)--(2.15) give the sharp audit.  Even at `delta=infinity`, coherent
label copies have normalized norm greater than one for every `r>=5`.
The injection projection (3.5) is already one on the root.  Therefore large
address rank plus partition positivity still needs a new label-coherence
estimate.

---

## 6. Positive-density exceptional letters and sharpness of the HS budget

The physical estimate (1.12) closes the all-`A` tree, but a single global
Hilbert--Schmidt budget cannot close the entire address alphabet.  This can
be quantified and stressed by an explicit contraction supported only on
disjoint edge tuples.

### 6.1 The exact entropy threshold

Split the coordinate-map alphabet into

```text
L_0=n_r+r,                    (constant or all-two),
L_1=r^(2r)-L_0.               (exceptional H letters).          (6.1)
```

The number of length-`d` words with `k` exceptional letters is at most

```text
binom(d,k)L_0^(d-k)L_1^k.                            (6.2)
```

For a density `epsilon`, put

```text
g_r(epsilon)
 =H(epsilon)+(1-epsilon)log L_0+epsilon log L_1,

H(epsilon)=-epsilon log epsilon
            -(1-epsilon)log(1-epsilon).              (6.3)
```

The Cauchy--Schwarz proof of (1.12) contracts every type band for which

```text
g_r(epsilon)<(2r-2)log r.                            (6.4)
```

At zero density this is the strict inequality `L_0<r^(2r-2)` from R-499.
Once (6.4) is reversed, the cardinality square root can exhaust the whole
`M_d=O(r^(2d))` Hilbert--Schmidt budget.  For example, at `r=5` the first
solution of equality in (6.4) is

```text
epsilon_5^*=0.1742263121... .                        (6.5)
```

This number is a counting/HS threshold, not a claim that coefficients at
that density survive physically.

There is also an exact locally allowed high-density family.  Fix the
R-485 separating suffix `Q_1,Q_2` and one exceptional letter `theta_0`
which splits every `Q_1` edge.  Every word

```text
theta_1 ... theta_(d-3) theta_0 Q_1 Q_2,
                 theta_j in H,                      (6.5a)
```

is still injective, because the fixed suffix already separates the `2r`
occurrences.  It passes the R-494 monochromatic-edge zero and has exact
cardinality `L_1^(d-3)`.  Moreover

```text
L_1=r^(2r)-n_r-r>r^(2r-2).                          (6.5b)
```

The `delta=1` partition character assigns every word in (6.5a) the same
positive diagram vector.  Thus partition positivity supplies no hidden
support reduction at positive exceptional density; only a further physical
coefficient identity could do so.

### 6.2 A disjoint flat contraction with normalized endpoint one

Fix `N>=2r`, put `E=binom([N],2)` and `M=binom(N,2)`, and let `R` be the
set of ordered `(r-1)`-tuples of pairwise vertex-disjoint edges.  Join
`e in E` to `y=(e_1,...,e_(r-1)) in R` when `e,e_1,...,e_(r-1)` are
pairwise vertex-disjoint.  This bipartite graph is biregular, with degrees

```text
d_L=(N-2)_(2r-2)/2^(r-1),
d_R=binom(N-2r+2,2).                                 (6.6)
```

Let `A:ell_2(E)->ell_2(R)` be its incidence matrix.  The row/column Schur
bound and the two constant vectors give the exact norm

```text
||A||=sqrt(d_Ld_R).                                  (6.7)
```

For `0<t<=1`, the matrix

```text
B_N=t A/sqrt(d_Ld_R)                                 (6.8)
```

is therefore a contraction.  Every nonzero entry is indexed by a disjoint
unordered `r`-edge tuple, and hence by exactly `2^r` oriented injective word
maps.  Its complete oriented sum under the physical normalization is

```text
N^(-r)2^r sum_(e,y)(B_N)_(y,e)
 =N^(-r)2^r t M sqrt(d_L/d_R).                       (6.9)
```

Choose

```text
t=t_N
 =N^r/[2^rM] sqrt(d_R/d_L).                          (6.10)
```

Then (6.9) equals one exactly.  Moreover

```text
t_N->2^(-r/2)<1,                                    (6.11)
```

so (6.8) is a contraction for all sufficiently large `N`.  It also obeys
the one-matrix square budget:

```text
||B_N||_HS^2=t_N^2 M/d_R<=M.                         (6.12)
```

The support is the full disjoint endpoint, not a collision stress.  When an
injective word is read coordinate by coordinate, a uniformly typical
letter is exceptional with limiting frequency `L_1/r^(2r)>0`; in fact this
frequency is close to one at `r=5`.  Thus (6.8)--(6.12) test precisely the
positive-density regime left after (6.4).

This contraction has a canonical GNS positivity completion.  Since
`||B_N||<=1`,

```text
G_N=[[I_E,B_N^*],[B_N,I_R]]>=0.                      (6.13)
```

Tensor (6.13) with the partition character `chi_1` of (3.2).  The result
satisfies reflection positivity, every `delta=1` Brauer/partition product,
all endpoint-injection constraints, and the universal physical-sized
Hilbert--Schmidt budget, while (6.9) is one.  It is an abstract Hilbert
cochannel, not a Markov cochannel of one transformation.  Its purpose is
exact: no Brauer, partition, or pairwise GNS positivity identity adds decay
beyond (1.11) on a dense exceptional sector.

### 6.3 The local physical identity which is still missing

The stress (6.8) occupies the fully transverse pair-to-pair corner.  Let
`CalK_(d+1)` be the physical quadratic pair isometry, let
`P_pitchfork` project onto edges whose endpoints lie in different newest
faces, and let `C_(j,d+1)` be the physical cochannel in target orientation
`j`.  The exact local corner is

```text
X_(j,d+1)
 =(P_pitchfork^(tensor(r-1)))
   (CalK_(d+1)^*)^(tensor(r-1))
   C_(j,d+1)CalK_(d+1)P_pitchfork.                  (6.14)
```

R-151 says that its projection to every tensor power of one monochromatic
face is zero.  Positivity only says `||X_(j,d+1)||<=1`.  An exact
pair-sector analogue of R-172 would be the local operator identity

```text
X_(j,d+1)=0                 for every d,j.           (6.15)
```

This is the additional physical identity which would delete a non-all-two
letter immediately outside an inner all-two run.  Together with the
licensed innermost `H` estimate, it would remove every chronological word
containing `H`.  It is an operator-corner statement, not a request for a
global mixing modulus or for uniformity over moving tests.

A quantitative substitute would need an exact filtered `S_2` intertwining,
not merely an isolated operator-norm bound.  If each exceptional coordinate
gave a multiplicative Hilbert--Schmidt loss `kappa`, summing (6.2) would
contract whenever

```text
sqrt(L_0)+kappa sqrt(L_1)<r^(r-1),

kappa<kappa_r^*
 :=[r^(r-1)-sqrt(L_0)]/sqrt(L_1).                   (6.16)
```

At `r=5`, `kappa_5^*=0.0927781...`.  No Brauer/partition eigenvalue proves
such a filtered intertwining, and R-151 alone leaves (6.14) free.

---

## 7. Abstract positivity versus a physical one-`T` hierarchy

The counterfunctional proves a statement of implication, not a dynamical
counterexample.  The distinction is exact.

It satisfies:

- a single positive unital commutative probability functional at all
  depths;
- all finite Hankel and Gram inequalities for the displayed history
  observables;
- exact Brauer and partition stacking, reflection, and loop identities at
  `delta=1`;
- bounded sign observables, all proper-role product marginals, and a pure
  top coefficient;
- exact depth multiplication, the conditional law (4.6), all label/axis
  symmetries, and the complete odd-cycle continuation tree;
- the physical normalization `r^(-ra)` and endpoint value one.

It does not supply:

- the shared rectangular cochannel identity (1.10)--(1.11);
- one fixed centered observable `h` and one fixed mixing automorphism `T`
  with every leaf equal to `h o T^t`;
- the additive exponent formula

  ```text
  t_x=p_(iota(x))(m_0)+sum_a p_(theta_a(x))(m_a);   (7.1)
  ```

- twofold and lower-order mixing for fixed tests at distinct complete word
  addresses;
- the R-151 forward and adjoint cochannel identities, or the R-172
  arbitrary-function off-axis product law;
- the chronological rule that freezes every outer payload before taking the
  next inner row limit.

Indeed (4.7) deliberately represents every deterministic matching word of
one length by the same GNS vector.  Positivity permits this; distinct
integer addresses do not by themselves make their top-synergy products
orthogonal.  The physical square budget (1.11) does rule it out.  On dense
exceptional histories, the flat contraction (6.8) shows that one must then
use a further local identity such as (6.15), not another application of
abstract positivity.

The Brauer model also does not encode the full probability multiplication
table automatically.  In a general commutative probability space, joining
two diagram blocks can produce a higher moment `E h^k`, not merely a power
of one loop parameter.  Imposing the Brauer relation is therefore a model
or quotient.  The fact that even this rigid positive quotient has a
noncontracting character makes the no-go stronger, not weaker.

---

## 8. Exact frontier

The all-fiber-two question itself is closed.  Abstract diagram positivity
has the noncontracting functional of Section 4, but an actual one-`T`
hierarchy satisfies the stronger shared-cochannel identity (1.11), and
Proposition 1.2 gives exponential decay on the complete odd-cycle subtree.
There is no need to prove a local child-Gram decorrelation such as (1.5).

The universal one-matrix estimate is also sharp at the next frontier.
Equations (6.6)--(6.13) give a disjoint, symmetric, positive contraction
with normalized endpoint one on a dense exceptional sector.  Thus the
following implications are now separated exactly:

```text
Brauer/partition/reflection positivity
  -/-> all-A contraction;

physical shared pair-cochannel HS budget
  => all-A and low-H-density contraction
  -/-> dense-H contraction;

local transverse identity X_(j,d+1)=0
  => deletion of the remaining chronological HA corner.       (8.1)
```

The exact quantitative alternative to the last line is a filtered
Hilbert--Schmidt intertwining with loss below `kappa_r^*` in (6.16).  Merely
bounding each transverse corner by one, or asking qualitative mixing to be
uniform over its moving vectors, restates no usable identity.

**Registered conclusion.**  The Brauer cup spectrum, loop positivity set,
coherent-label norm, partition injection projection, signed/exterior
eigenvalues, and odd-cycle coloring obstruction are exact.  An explicit
consistent noisy-parity/GNS functional retains normalized endpoint one but
violates the physical square budget by the exact factor (1.17).  The actual
one-`T` Hilbert--Schmidt identity contracts the all-fiber-two nontransversal
history tree at rate `sqrt(n_r)/r^(r-1)<1`.  Abstract positivity plus that
one global budget is still sharp on positive-density exceptional histories;
closing those requires the local transverse pair-cochannel identity (6.15)
or its filtered `S_2` version, not another Brauer/partition argument.
