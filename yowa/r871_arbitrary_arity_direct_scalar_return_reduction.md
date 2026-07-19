# R-871: arbitrary least failed order has a simple multi-packet scalar normal form

## 0. Verdict

**DIRECT ALL-FINITE-ARITY CHANNEL REDUCTION / NORM-ONE EDGE CLOSED / NO
LEGAL DESCENT TO THE TWO-PACKET R-870 GATE / STRICT MULTI-PACKET SCALAR
SCHUR RELEASE OPEN.**

Let `r>=3` be the least failed mixing order of an invertible mixing
automorphism `T`, and put `s=r-1`.  After the Pinsker-first localization,
the factor remains mixing of every order at most `s`, has zero entropy, and
has a nonproduct `r`-fold graph cluster

```text
lambda_j=(Id,T^(n_(1,j)),...,T^(n_(s,j)))_*mu ->lambda,       (0.1)

min_(0<=a<b<=s)|n_(a,j)-n_(b,j)| ->infinity,
n_(0,j)=0.                                                    (0.2)
```

Every proper marginal of `lambda` is product.  Define

```text
K:L2(mu^s)->L2(mu),
Kv=E_lambda[v(x_1,...,x_s)|x_0],
H=L2_0(mu),                 K_top=K|_(H^(tensor s)).           (0.3)
```

Then

```text
lambda!=mu^(s+1) iff K_top!=0.                                (0.4)
```

Consequently there are fixed bounded centered nonzero functions
`phi_1,...,phi_s` such that

```text
v=phi_1 tensor ... tensor phi_s,            Kv!=0.            (0.5)
```

The literal graph packets

```text
L_jv=product_(a=1)^s U^(n_(a,j))phi_a,
xi_j=L_jv/||v||_2,
eta=Kv/||v||_2,
theta=||eta||_2^2 in (0,1]                                  (0.6)
```

obey, after one recursively selected fully separated subsequence,

```text
||xi_j||_2^2 ->1,
sup_(N<=i<k)|<xi_i,xi_k>-theta| ->0.                          (0.7)
```

This is the arbitrary-arity extension of the valid core of R-865.  The two
branches are as follows.

1. If `theta=1`, then

   ```text
   product_a phi_a(x_a)=Kv(x_0)             lambda-a.s.,       (0.8)
   L_jv ->Kv strongly in L2(mu).                              (0.9)
   ```

   The rank-one-across-all-roles decoder is impossible on a mixing
   zero-entropy base.  The proof is an `s`-input extension of R-823's
   Haar-coset argument and is given in Section 4.  Thus the norm-one edge is
   closed for every finite `r`, not only for triples.
2. If `0<theta<1`, the rank-one Hilbert projections onto the `xi_j` give
   exactly the same scalar `P/Q` tree as in R-865.  Already three late rows
   have the Schur residual

   ```text
   R_(i,j,k)=<xi_i,(I-P_j)xi_k>
      =C_(i,k)-C_(i,j)C_(j,k)/G_j
      ->theta(1-theta)>0.                                    (0.10)
   ```

   The scalar algebra is arity-free, but its literal carrier is not: every
   `xi_j` is a product of `s` moving orbit packets.  For `s>2`, the repaired
   two-packet R-870 gate does not apply.

The exact residual is therefore the family of gates

### `G_graph-origin-s-packet-scalar-Schur-release`, `s>=3`

> On one invertible mixing zero-entropy transformation which is mixing of
> order `s`, fixed nonzero `phi_1,...,phi_s in L_infinity intersect L2_0`,
> and one tail-fully-separated signed sequence of the literal packets in
> (0.6), exclude a strict tail Gram parameter `0<theta<1`.  Equivalently,
> derive from same-one-`T` chronology a release incompatible with the fixed
> three-row residual (0.10), or with its longer `P/Q` coherent-return tree.

Proper-product lower faces do not reduce this gate to `s=2`.  They imply the
opposite typing fact: every proper-face channel is expectation onto
constants, hence every centered/full-top response using fewer than all `s`
remote roles is zero.  Grouping roles produces a moving observable or
changes the carrier to a Cartesian-power graph; neither is the
fixed-observable two-packet syntax of R-870.  The noisy `s`-parity law in
Section 7 is an exact finite firewall to any descent based only on proper
faces.

Thus R-871 bypasses the compiler at every fixed least failed order only
**conditional on the corresponding multi-packet scalar gate**.  It does not
deduce those gates from R-870, does not prove the induction step, and proves
neither multiple mixing nor Rokhlin's theorem.

---

## 1. Pinsker first, and the least-order ledger

Suppose `T` first fails mixing at order `r`.  There are fixed bounded
centered `f_0,...,f_s`, a signed row satisfying (0.2), and a subsequence on
which

```text
|int f_0 product_(a=1)^s U^(n_(a,j))f_a dmu|>=delta>0.         (1.1)
```

Apply the fixed-arity relative-K theorem over the completed Pinsker factor
before choosing the channel or its tensor.  Conditional expectations of the
same fixed readers retain (1.1).  Replace `T` by that nonproduct factor.
It is still standard, invertible and mixing, has entropy zero, and inherits
mixing of every order below `r` from the original system.

Take a cluster of the same graph rows.  If a proper subset of its `r`
coordinates has size `q<=s`, its row is still fully separated.  Mixing of
order `q` makes that marginal `mu^q`.  Hence

```text
every proper marginal of lambda is product.                       (1.2)
```

This is the only place least-order induction is used in the static channel
typing.  It is also what later gives the same-row norm in Section 3.

The order of operations is mandatory:

```text
localize to the zero-entropy nonproduct Pinsker factor
 ->form its r-cluster lambda
 ->define K
 ->choose the fixed simple tensor v.                              (1.3)
```

Projecting a tensor chosen on the ambient system afterward would not retain
its response and is not used.

---

## 2. Nonproductness lives exactly in the full remote top

Decompose

```text
L2(mu^s)=direct_sum_(A subset {1,...,s}) H_A,
H_A=(tensor_(a in A)H) tensor (tensor_(a notin A)C1).             (2.1)
```

For every nonempty proper `A` and `h_A in H_A`, (1.2) gives

```text
K h_A=0.                                                         (2.2)
```

Constants map to constants.  Therefore, if `K_top=0`, `K` agrees with the
product conditional operator on every algebraic rectangle.  Density and a
monotone-class argument give `lambda=mu^(s+1)`.  Conversely the product law
obviously kills the top.  This proves (0.4) without any cluster ergodicity or
weak mixing assumption.

Put `B=L_infinity(mu) intersect H`.  The algebraic span of simple tensors

```text
phi_1 tensor ... tensor phi_s,             phi_a in B,          (2.3)
```

is dense in `H^(tensor s)`.  If `K` killed every such tensor, continuity
would kill `K_top`.  Hence one fixed simple tensor satisfies (0.5).  No
finite-sum selection issue remains: if the image of a finite sum is nonzero,
one summand has nonzero image.

Every factor is nonzero and

```text
||v||_2=product_a||phi_a||_2,
||L_jv||_infinity<=product_a||phi_a||_infinity.                  (2.4)
```

The remote marginal is `mu^s`, so `K` is a contraction.  Also

```text
int Kv dmu=int v dmu^s=product_a int phi_a dmu=0.                (2.5)
```

Thus `0<theta<=1`, `Kv` is fixed, bounded, centered and nonzero, and every
literal packet uses only the fixed observables selected in (0.5).

---

## 3. Same-row norm and one fully separated tail Gram selector

Graph convergence gives, for each fixed bounded test `g`,

```text
<g,L_jv> -><g,Kv>,                                             (3.1)
```

so `xi_j->eta` weakly.  The same-row squared norm is

```text
||L_jv||_2^2
 =int product_(a=1)^s U^(n_(a,j))|phi_a|^2 dmu
 ->product_a||phi_a||_2^2=||v||_2^2.                           (3.2)
```

Equation (3.2) uses the already known `s`-fold mixing and only fixed squared
observables.  It is not a `2s`-fold assertion.

For each fixed `i`, weak convergence supplies

```text
ell_i=lim_(k->infinity)<xi_i,xi_k>=<xi_i,eta>,
ell_i -><eta,eta>=theta.                                      (3.3)
```

Let `epsilon_m downarrow 0`.  Recursively choose `k_m` so late that

```text
| ||xi_(k_m)||_2^2-1 |<epsilon_m,
|ell_(k_m)-theta|<epsilon_m,
|<xi_(k_t),xi_(k_m)>-ell_(k_t)|<epsilon_m       (t<m).         (3.4)
```

At the same step make every new physical packet time `n_(a,k_m)` at
distance at least `m` from all old selected packet times and make all new
within-row distances at least `m`.  Each new time escapes zero, all within-
row differences escape, and only finitely many old times are forbidden, so
this is legal for arbitrary signed rows.

For `t<m`,

```text
|<xi_(k_t),xi_(k_m)>-theta|<epsilon_t+epsilon_m.                (3.5)
```

Relabeling gives (0.7).  A block size and entry accuracy are frozen before
placing that block in the tail.  No mixing rate and no different subsequence
for different paths are used.  Crossed inner products contain `2s` moving
factors, but (3.3)--(3.5) derive them from weak convergence; no unproved
`2s`-fold mixing is invoked.

---

## 4. The norm-one edge closes at every arity

Assume `theta=1`.  Conditional Pythagoras gives

```text
||v(x_1,...,x_s)-Kv(x_0)||_(L2(lambda))^2
 =||v||_2^2-||Kv||_2^2=0,                                  (4.1)
```

which is (0.8).  Weak convergence (3.1), the norm limit (3.2), and
`||Kv||_2=||v||_2` give strong convergence (0.9).

R-823 states its rank-one theorem for two remote roles.  It cannot simply be
cited at arity `s`; nevertheless its proof extends exactly as follows.

Write `f=Kv`.  For each `i`, condition the squared modulus of

```text
f(x_0)=product_(a=1)^s phi_a(x_a)                            (4.2)
```

on the `s-1` remote roles `x_(-i)`.  The marginal
`(x_0,x_(-i))` is product and the full remote marginal is `mu^s`, hence

```text
||f||_2^2
 =||phi_i||_2^2 product_(a!=i)|phi_a(x_a)|^2       a.e.       (4.3)
```

The constant is positive.  A product of independent nonnegative functions
which is a positive constant is constant in every factor.  Varying `i`
(and using `s>=2`) shows

```text
|phi_a|=c_a>0 for every a,          |f|=product_a c_a.          (4.4)
```

Normalize to unit phases and take complete orbit processes in
`mathbb K=(S^1)^Z`:

```text
A_a=(phi_a(T^n x)/c_a)_(n in Z),
F=(f(T^n x)/product_a c_a)_(n in Z).                           (4.5)
```

Under the product remote law the `A_a` are independent.  On that product
space define the decoder process

```text
C=product_a A_a.                                               (4.6)
```

The countable orbit translates of (4.2) show that `law(C)=law(F)`.  More
precisely, joint laws of `C` with any proper remote subcollection equal the
corresponding joint laws of `F` and that subcollection under `lambda`.

For each `i` put `B_i=product_(a!=i)A_a`.  Then `A_i` and `B_i` are
independent.  Equality (4.2), together with the proper product marginals
`(x_0,x_i)` and `(x_0,x_(-i))`, gives

```text
C independent of A_i,               C independent of B_i.      (4.7)
```

Apply R-823 Lemma 4.1 to the pairwise-independent product triple
`C=A_iB_i`.  The laws of `A_i`, `B_i`, and `C` are Haar measures on cosets
of one closed subgroup `L_i<=mathbb K`.  Moreover `L_i` is the translation
stabilizer of `law(C)`.  Since the law of `C` is common to every `i`,

```text
L_i=L for all i.                                              (4.8)
```

Stationarity makes `L` shift invariant and makes the shift preserve every
relevant coset.  Each `A_i` coset system is a factor of `T`, hence mixing
and zero entropy.  Its Cartesian square and difference map give
`(L,Haar,shift)` as a mixing zero-entropy compact abelian factor.  The
compact-group entropy theorem used in R-823 forces `L` to be trivial.

If `L` is trivial, each stationary `A_i` law is a Dirac mass at a shift-
fixed phase sequence.  Thus `phi_i` is a nonzero constant, contradicting
its centering.  Therefore

```text
theta=1 is impossible for every finite s>=2.                    (4.9)
```

This is a genuine extension of the R-823 argument, not an arity grouping of
the original graph row.

---

## 5. The strict scalar tree and its smallest residual

Assume `0<theta<1` and use the selector from Section 3.  Put

```text
G_j=||xi_j||_2^2,
P_j=|xi_j><xi_j|/G_j,             Q_j=I-P_j.                    (5.1)
```

For three late indices, exact rank-one projection multiplication gives

```text
<xi_i,Q_jxi_k>
 =C_(i,k)-C_(i,j)C_(j,k)/G_j
 ->theta-theta^2=theta(1-theta).                               (5.2)
```

Thus the obstruction is already present before any growing tree.

For endpoints `j_0,j_m` and a word in the intermediate `P/Q` projections,
if the word has `p` retained projections and `q` complements, the late-block
limit is

```text
W_epsilon ->theta^(p+1)(1-theta)^q.                            (5.3)
```

Finite distributivity before taking limits gives

```text
sum_epsilon W_epsilon ->theta,
sum_epsilon |W_epsilon|^2
 ->theta^2[theta^2+(1-theta)^2]^(m-1)->0.                     (5.4)
```

The endpoint energy `theta^2` therefore survives only through coherent
cross-history terms.  The simultaneous old-span calculation is likewise

```text
G_N=(1-theta)I_N+theta 11^*,
d_N=N theta^2/[1+(N-1)theta] ->theta,
1-d_N ->1-theta.                                             (5.5)
```

All formulas depend only on the scalar ideal Gram.  Their algebra is
identical for every `s`.  But the graph-origin premise capable of excluding
that Gram must see the literal form

```text
xi_j=product_(a=1)^s U^(n_(a,j))phi_a / product_a||phi_a||_2. (5.6)
```

For `s=2`, (5.6) is precisely the corrected zero-entropy centered syntax
under attack in R-870.  For `s>=3`, it is a new multi-packet syntax.  A proof
that uses only abstract Gram matrices or the global projections `P_j` would
also apply to the standard common-plus-private Hilbert model and is false.
The missing input must use the same-one-`T` physical chronology.

The minimal exact gate is the no-strict-Gram assertion in Section 0.  A
stronger sufficient Schur formulation would prove that same-one-`T`
chronology forces the left side of (5.2) to vanish along some legal late
triple.  Either formulation contradicts (5.2); neither is proved here.

---

## 6. Why proper faces do not descend to R-870

Fix `s>2`.  For any proper set `A subsetneq {1,...,s}`, (1.2) gives

```text
E_lambda[product_(a in A)g_a(x_a)|x_0]
 =product_(a in A)int g_a dmu.                                (6.1)
```

In particular, for centered functions the top channel of the root and any
two selected remote roles is zero.  A nonzero two-packet tensor cannot be
extracted from `K_top`; all `s` roles are essential.

Testing or conditioning on the other roles does not repair this:

* deleting any one role lands in (6.1) and kills the response;
* inserting fixed readers in the deleted roles still uses all `s` roles,
  so it has not descended;
* selecting those readers from the row makes them moving observables, which
  violates the fixed-reader quantifier;
* translating by one packet time writes

  ```text
  xi_j=U^(n_(1,j))[phi_1 product_(a=2)^s
           U^(n_(a,j)-n_(1,j))phi_a]/||v||,                    (6.2)
  ```

  but the bracket depends on `j`; lower-order mixing actually makes its
  fixed-test correlations escape rather than compactifies it;
* grouping a set of roles into a point of `X^A` replaces the single base by
  a Cartesian power and the diagonal graph by a moving singular carrier.
  Unless all internal offsets are fixed, which contradicts full separation,
  the group is not one fixed observable moved by one scalar power.

Therefore no legal map from (5.6) to the two fixed functions of R-870 has
been produced.  Lower-order productness certifies the full-top arity wall;
it is not an induction mechanism across it.

---

## 7. Noisy parity is the exact static arity firewall

Let `Y_1,...,Y_s` be independent fair signs, let `B` be an independent sign
with `E B=rho`, `0<rho<1`, and put

```text
X=B product_(a=1)^sY_a.                                      (7.1)
```

Every proper subfamily of `(X,Y_1,...,Y_s)` is independent and fair.  For
the full top character `v(Y)=product_aY_a`, however,

```text
E[v(Y)|X]=rho X,
theta=||Kv||_2^2/||v||_2^2=rho^2 in (0,1).                   (7.2)
```

Every proper-face conditional channel is expectation onto constants, so its
restriction to centered responses (and in particular to every nonempty
Hoeffding sector) is zero.  Hence static proper faces and a strict scalar top
channel coexist with no centered two-role descendant.

The iid-time lift is mixing and positive entropy, not a zero-entropy
separated scalar-power graph cluster.  It is not a counterexample to the
gate.  It is a sharp firewall to an attempted descent using only conditional
expectation, positivity, stationarity, or the proper-product marginal table.

---

## 8. Final ledger

```text
least failed order r + Pinsker-first localization
 ->mixing zero-entropy factor, lower orders retained;             PROVED

proper-product nonproduct r-cluster
 ->nonzero full-top K:L2(mu^(r-1))->L2(mu);                       PROVED

K_top!=0
 ->one fixed bounded centered simple tensor across all roles;    PROVED

literal (r-1)-packet vectors
 ->same-row norm one + fully separated tail Gram theta;          PROVED

theta=1
 ->exact simple-product decoder + strong graph convergence;       PROVED

theta=1 at arbitrary finite arity + zero entropy
 ->common Haar-coset contradiction;                               PROVED

0<theta<1
 ->three-row residual theta(1-theta) + scalar P/Q tree;           PROVED

s=2 strict syntax
 ->corrected two-packet R-870 gate;                               OPEN

s>=3 strict syntax
 ->G_graph-origin-s-packet-scalar-Schur-release;                  OPEN

proper lower faces
 ->legal fixed-observable descent from s packets to two;          NO ARROW

grouping / Cartesian-power / moving-reader shortcut;              REJECTED

compiler route at each fixed r, conditional on its scalar gate;   BYPASSED
unconditional arbitrary-arity induction / universal theorem;      OPEN
same-one-T counterexample;                                        NONE.
```

The new positive result is the all-arity closure of the norm-one edge.  The
remaining obstruction is not abstract norm attainment and not a hard secret;
it is the strict scalar coherent return of a literal full-top multi-packet.
For `r>3`, proving only the two-packet gate does not reach it.
