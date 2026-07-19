# R-656: synchronized tree capacity, spectral hardening, and Lucas collisions

## 0. Scope and verdict

Fix a least failed order

```text
r=s+1>=3
```

and a signed separated graph row

```text
p(m)=(0,p_1(m),...,p_s(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                (0.1)
```

whose graph joinings converge to a nonproduct joining `lambda` with every
proper marginal product.  Mark the root coordinate and disintegrate

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),       y in X^s.     (0.2)
```

Write

```text
QH(x)=int H(y)kappa_x(dy),
C=Q^*:L2(mu)->L2(mu^s),
A=QC=C^*C on H_0=L2_0(mu).                            (0.3)
```

Then `C(H_0)` lies in the full centered tensor
`H_0^(tensor s)` and `C|H_0` is nonzero.  This note compares three
objects which must not be conflated:

```text
(i)  independent-input tensor powers of the channel;
(ii) conditionally independent full remote blocks sharing one root;
(iii) physical scalar-sum trees in which several row scales are equal. (0.4)
```

The strongest surviving results are the following.

1. There is an exact quantitative hardening formula for (ii).  If
   `||f||_2=1`, `a=<Af,f>`, `b=||Af||_2`, `g=Cf`, and
   `S_k=sum_(j=1)^k g(Y^j)` in the `k`-arm conditional-iid star, then

   ```text
   ||S_k||_2^2=k a+k(k-1)b^2,
   <f,S_k>=k a,
   Corr(f,S_k)=sqrt(k)a/sqrt(a+(k-1)b^2).             (0.5)
   ```

   Choosing `f` in an arbitrarily thin positive spectral band of `A`
   makes `a/b` arbitrarily close to one.  Consequently the centered
   maximal correlation of the shared-root `k`-replica channel tends to
   one for every nonzero `C`.  The qualitative replica-recovery fact was
   already present in R-115 and the complete-row/missing-role capacity
   dichotomy in R-381; (0.5) is the new spectral-band quantitative form.

2. Independent-input tensor powers do not harden.  If
   `alpha=||C|H_0||`, the centered maximal correlation of the `k`-fold
   product channel is exactly `alpha`, not a number tending to one.
   Norm attainment is also unchanged by a finite product.  Thus the two
   tensor constructions in (0.4) have opposite norm behavior.

3. The star in (0.5) is licensed by ordinary **iterated** graph limits for
   each fixed `k`.  At the sigma-algebra level, if every selected arm-face
   is proper, its conditional law given the root is constant.  The union
   of all such faces is therefore independent of the root.  Any
   informative projection of the licensed star contains all `s` roles of
   at least one arm, hence at least `r=1+s` labeled readers including the
   root.  This is an exact arity threshold, not an estimate.

4. If the `d` tree levels are partitioned into scale classes of sizes
   `d_1,...,d_k`, leaf words collapse syntactically by their digit-count
   vectors.  The exact number of formal multiset profiles and the exact
   multiplicity of a profile are

   ```text
   K_Pi=product_c binom(d_c+s-1,s-1),
   mult(n)=product_c d_c!/(product_i n_(c,i)!).       (0.6)
   ```

   This is an upper bound for the number of actual scalar times; it is
   equality precisely when the relevant bounded Freiman map is injective.

5. For a character of prime exponent `p`, the number of profiles whose
   multiplicity survives modulo `p` is

   ```text
   L_p(Pi)=product_c product_(q>=0)
             binom(d_(c,q)+s-1,s-1),                 (0.7)
   ```

   where `d_c=sum_q d_(c,q)p^q` is the base-`p` expansion.  This is the
   multinomial Lucas no-carry criterion.  In particular, for one fully
   synchronized class of depth `d=p^q`, exactly `s` profiles survive:
   the pure words with count vectors `p^q e_i`.

6. If `C chi=rho chi^(tensor s)` for a normalized character, the legally
   ordered independent depth-`d` Markov tree has

   ```text
   C_d chi=rho^N_d chi^(tensor s^d),
   N_d=1+s+...+s^(d-1)=(s^d-1)/(s-1).                (0.8)
   ```

   Every strict soft coefficient `0<|rho|<1` attenuates.  Pulling the leaf
   monomial in (0.8) back to a synchronized collision diagonal gives the
   Lucas cancellations in (0.7), but it does **not** pull back the Markov
   tree law.  On a nonatomic space the collision diagonal and the
   independent leaf law are mutually singular.

No synchronization/compression inequality follows.  In the soft parity
model, shared-root replicas harden exactly as repeated noisy observations,
whereas merging all replica indices leaves only one noisy observation.
Deleting any one role makes the signal exactly zero.  More generally, the
index couplings attached to two different level partitions are
asymptotically total-variation distance one after even one merge.

The missing statement would have to compare a Fubini/iterated graph law
with a common-index collision law while retaining a fixed top coefficient
and producing fewer than `r` fixed separated readers.  Static Markov,
tensor, parity, and collision data do not imply it.  Any such statement
valid for every least-order off-diagonal cluster would already contradict
minimality and therefore has theorem strength.  This route does not prove
multiple mixing.

All finite identities are checked by
`verify_r656_synchronized_tree_capacity.py`.

---

## 1. Least-order operator ledger

Put `U^n f=f o T^n`.  Subtracting one time from every entry of a failed
row gives (0.1); no sign assumption is made.  Pairwise separation says

```text
|p_i(m)| -> infinity,
|p_i(m)-p_j(m)| -> infinity.                         (1.1)
```

Pass to a subsequence on which the graph joinings converge:

```text
lambda_m=(Id,T^(p_1(m)),...,T^(p_s(m)))_*mu ->lambda. (1.2)
```

Minimality of `r` gives

```text
(pi_I)_*lambda=mu^I for every proper
I subset {0,1,...,s}.                                (1.3)
```

In particular, the remote marginal is `mu^s`, so the maps in (0.3) are
Markov contractions.  If `E_J` is conditional expectation onto a proper
set of remote roles `J proper subset [s]`, then

```text
E_J C f=(int f dmu)1.                                (1.4)
```

Thus

```text
C(H_0) subset H_0^(tensor s).                        (1.5)
```

Moreover `C|H_0!=0`, since `C|H_0=0` would make every rectangle moment of
`lambda` equal its product value.  Diagonal invariance gives

```text
C U^n=(U^n)^(tensor s) C              for all n in Z. (1.6)
```

Nothing below turns (1.4)--(1.6) alone into `C|H_0=0`.

---

## 2. The shared-root star is an honest ordered graph limit

For a bounded coordinate rectangle (and then a finite linear combination)
`H_j` on `X^s`, write

```text
H_j(T^p x)=H_j(T^(p_1)x,...,T^(p_s)x).               (2.1)
```

For a fixed integer `k>=1`, consider the genuine graph array

```text
Law_mu(x,(T^(p_i(m_j))x)_(1<=i<=s,1<=j<=k)).        (2.2)
```

### Proposition 2.1 (ordinary iterated star limit)

In the order `m_k` first, then `m_(k-1)`, ..., then `m_1`, the array
(2.2) converges to

```text
Lambda^[k](dx,dy^1,...,dy^k)
 =mu(dx) product_(j=1)^k kappa_x(dy^j).              (2.3)
```

Equivalently,

```text
lim_(m_1) ... lim_(m_k)
 int h(x) product_j H_j(T^(p(m_j))x)dmu(x)
 =int h(x) product_j QH_j(x)dmu(x).                  (2.4)
```

Here every displayed limit is an ordinary limit along the chosen graph
subsequence.  The order in (2.4) means that the rightmost/`m_k` limit is
taken first.

#### Proof

Freeze `m_1,...,m_(k-1)`.  The factor

```text
h(x) product_(j<k) H_j(T^(p(m_j))x)
```

is one fixed bounded root test.  Graph joining convergence (1.2) sends
the `m_k` limit to the same integral with `H_k(T^p x)` replaced by
`QH_k(x)`.  Repeat with `m_(k-1)`, and continue.  The resulting moment is
the right side of (2.4), which is exactly the rectangle moment of (2.3).
Finite linear combinations give convergence on the rectangle algebra.
That algebra determines a joining on the standard probability space, so
its unique limit is (2.3).  This last statement is convergence in the
joining topology; it does not assert that restriction of an arbitrary
`L2(mu^s)` equivalence class to every finite graph is bounded.  `QED`

### 2.2 One ordinary diagonal for fixed `k`

For a fixed `k` and a countable determining family, the iterated limit can
be diagonalized.  At stage `N`, choose `m_1(N)` far enough out for the
outer limit, then choose `m_2(N)` far enough out for the next frozen
stage, and so on, while requiring

```text
min |p_i(m_j(N))-p_l(m_h(N))|>N
```

over all distinct physical times, including zero.  This is possible
because every `|p_i(m)|` tends to infinity and there are only finitely
many previously frozen powers.  The resulting fixed-`k` time tuples are
pairwise separated and converge ordinarily to (2.3).

This diagonalization is not uniform in `k`, in a moving decoder, or in a
partition that later identifies two `m_j`.  It licenses (2.3), not a
common-index law.

---

## 3. A quantitative spectral-band hardening lemma

Let `C_[k]` be the Bayes operator for (2.3):

```text
C_[k] f(y^1,...,y^k)=E[f(X)|Y^1=y^1,...,Y^k=y^k].   (3.1)
```

Let

```text
alpha_k=||C_[k]:L2_0(mu)->L2_0(Law(Y^1,...,Y^k))||. (3.2)
```

### Theorem 3.1 (exact linear-decoder energy)

Take a real `f in H_0` with `||f||_2=1` and `a=<Af,f>>0`.  Put

```text
g=Cf,       b=||Af||_2,
S_k=sum_(j=1)^k g(Y^j).                              (3.3)
```

Then

```text
||g||_2^2=a,
E[f(X)g(Y^j)]=a,
E[g(Y^j)g(Y^l)]=b^2             (j!=l),             (3.4)
```

and consequently

```text
||S_k||_2^2=k a+k(k-1)b^2,
E[f(X)S_k]=k a,                                      (3.5)

alpha_k >= sqrt(k)a/sqrt(a+(k-1)b^2).                (3.6)
```

For this fixed `f`, the right side tends to `a/b`.

#### Proof

Since `A=C^*C`,

```text
||g||_2^2=<Cf,Cf>=<Af,f>=a.                          (3.7)
```

Also

```text
E[g(Y^j)|X]=Qg(X)=QCf(X)=Af(X).                      (3.8)
```

The arms are conditionally independent given `X`.  Therefore, for
`j!=l`,

```text
E[g(Y^j)g(Y^l)]=E[(Af(X))^2]=b^2.                   (3.9)
```

Bayes adjointness gives `E[f(X)g(Y^j)]=a`.  Summing diagonal and
off-diagonal terms proves (3.5).  Finally `S_k` is measurable with respect
to the observations, so

```text
||C_[k]f||_2
 >= |<C_[k]f,S_k>|/||S_k||_2
 =  |E[fS_k]|/||S_k||_2,                            (3.10)
```

which is (3.6).  `QED`

### Corollary 3.2 (every nonzero top channel hardens in shared-root norm)

If `C|H_0!=0`, then

```text
lim_(k->infinity) alpha_k=1.                         (3.11)
```

#### Proof

The positive contraction `A` is nonzero.  Fix `epsilon>0`.  The positive
axis is the union of the multiplicative bands

```text
[t,(1+epsilon)t]
```

over a countable geometric grid.  At least one corresponding spectral
projection of `A` is nonzero.  Choose a unit vector `f` in its range.  If
the band endpoints are `t` and `(1+epsilon)t`, then

```text
a=<Af,f> >=t,
b=||Af||_2 <=(1+epsilon)t,
a/b >=1/(1+epsilon).                                (3.12)
```

Theorem 3.1 gives `liminf_k alpha_k>=1/(1+epsilon)`.  Since every Bayes
operator is a contraction and `epsilon` is arbitrary, (3.11) follows.
`QED`

This proof uses one fixed `f` after choosing a spectral band and one
linear statistic `S_k`.  It does not appeal to finite entropy, a finite
generator, compactness of the channel, or attainment of `||C||`.

### 3.3 Full-block norm versus rolewise rectangle tests

The statistic `g=Cf` in (3.3) is one function of the complete `s`-tuple
`Y^j`; it is not one single rolewise rectangle.  Theorem 3.1 is first an
identity internal to the limit law (2.3).  For fixed `f`, fixed `k`, and a
fixed error tolerance, the observation statistic `S_k` can be approximated
in the `L2` space of that limit law by a finite sum of bounded coordinate
rectangles.  Its covariance and norm are then approximated by finitely
many ordinary rectangle moments, which Proposition 2.1 transfers to a
diagonalized graph array.  Thus a fixed finite approximation is legal, but
it uses functions of all `ks` physical roles and supplies no lower-arity
rectangle.  There is no uniform transfer for the exact graph restriction
of `g`, or for an approximation moving with `k` and the graph stage.

### 3.4 What was and was not new

The qualitative fact that infinitely many conditional replicas identify
the response kernel `x |-> kappa_x` was already established in R-115.
R-381 established the finite-star complete-row/missing-role dichotomy and
the binary noisy-XOR posterior.  The new content here is the universal
formula (3.5)--(3.6), which derives hardening for an arbitrary nonzero
`C` from a thin spectral band of `C^*C`, and the exact comparison with the
two tensor and synchronization operations below.

---

## 4. Independent-input tensor powers do not harden

Let one independent input-output pair have Bayes operator

```text
C: C1 direct_sum H_0(X) -> C1 direct_sum H_0(Y),
C1=1.                                                (4.1)
```

Put `alpha=||C|H_0||`.

### Proposition 4.1 (maximal-correlation tensorization)

For every finite `k>=1`, the centered maximal correlation of `k`
independent copies is

```text
||(C^(tensor k))|L2_0(X^k)||=alpha.                  (4.2)
```

If `0<alpha<1`, the norm in (4.2) is attained if and only if the norm of
`C|H_0` is attained.  If `alpha=1`, a finite tensor power attains norm one
if and only if `C|H_0` attains norm one.

#### Proof

The Hoeffding decomposition is the orthogonal direct sum

```text
L2_0(X^k)=direct_sum_(empty!=I subset [k])
          tensor_(j in I) H_0(X_j),                 (4.3)
```

with constants on coordinates outside `I`.  On the `I` summand,
`C^(tensor k)` has norm `alpha^|I|`.  The maximum over nonempty `I` is
`alpha`, attained already on a singleton coordinate.  If a vector attains
that maximum when `0<alpha<1`, all components with `|I|>=2` are strictly
contracted below `alpha`; a nonzero singleton component must attain the
one-copy norm.  When `alpha=1`, equality in a finite tensor factor requires
equality in each nonconstant one-copy factor, so the same conclusion
holds.  `QED`

The product in Proposition 4.1 has `k` independent inputs.  The star in
Theorem 3.1 has one shared input and `k` conditionally independent
outputs.  Confusing them reverses the conclusion.

---

## 5. Attained and unattained norm-one endpoints

### Proposition 5.1 (the common-factor criterion)

For an arbitrary probability coupling `(X,Y)`, the centered Bayes
operator has an attained norm one if and only if there are nonconstant
centered functions `f(X)` and `h(Y)` with

```text
f(X)=h(Y) almost surely.                             (5.1)
```

#### Proof

The Bayes operator is the orthogonal projection of `f(X)` onto
`L2(Y)`.  Equality of norms in the projection inequality holds exactly
when `f(X)` already belongs to `L2(Y)`.  Centering excludes constants.
`QED`

In the least-order top channel, (1.4) implies that a nonconstant `h(Y)` in
(5.1) cannot be measurable with respect to a proper remote face.  Hard
parity and, more generally, finite quasigroup laws realize this all-role
norm-one endpoint abstractly.

Norm one need not be attained.  Here is a top-face example.  Let every
coordinate take values in `F_2`.  For each `n>=1`, take independent fair
bits `Y_(1,n),...,Y_(s,n)` and an independent noise bit `E_n` with

```text
E[(-1)^E_n]=rho_n,
0<rho_n<1,                 rho_n ->1.                (5.2)
```

Set

```text
X_n=E_n+sum_i Y_(i,n) mod 2.                         (5.3)
```

Across `n` take products.  Every proper remote face is independent of
`X=(X_n)`, and for the Walsh coordinate `chi_n(x)=(-1)^x_n`,

```text
C chi_n=rho_n product_i chi_n(Y_i).                  (5.4)
```

Thus `||C|H_0||=1`.  In the Walsh basis every nonconstant finite character
has singular coefficient equal to a finite product of numbers strictly
below one.  Every nonzero centered `L2` function is a square-summable
combination of such characters, so equality of norms is impossible.
Hence the norm is one and is unattained.  This model is an abstract
top-face channel, not an asserted off-diagonal limit of a mixing
automorphism; it falsifies any static compactness claim that norm one must
be attained.

---

## 6. The exact arity threshold in the licensed star

For arm `j`, choose a set of roles `J_j subset [s]`, and observe only

```text
Z=(Y_i^j : i in J_j, 1<=j<=k).                       (6.1)
```

### Proposition 6.1 (proper faces carry exactly zero root information)

If every `J_j` is proper, then under `Lambda^[k]`

```text
Law(X,Z)=mu tensor Law(Z).                           (6.2)
```

In fact

```text
Law(Z|X=x)=product_j mu^(J_j)                        (6.3)
```

for almost every `x`.

#### Proof

The `(X,Y^j_(J_j))` marginal of one arm is product by (1.3).  Therefore
the `J_j` projection of `kappa_x` is the constant measure `mu^(J_j)` for
almost every `x`.  Conditional independence of the arms in (2.3) gives
(6.3), which is independent of `x`.  `QED`

Consequently any observation sigma-algebra correlated with the root must
contain all `s` roles of at least one arm.  In particular, fewer than `s`
remote labeled variables are independent of the root.  Including the
root, the first possible informative arity is exactly

```text
1+s=r.                                               (6.4)
```

This statement concerns the conditional-iid law (2.3).  If two physical
row indices are synchronized, their variables are identified and the
conditional-iid premise is destroyed before Proposition 6.1 can be used.
One variable cannot be counted simultaneously as two independent arm
roles.

### 6.2 Tree cut capacity

The analogous independent Markov tree has a sharper labeled-leaf
threshold.

### Proposition 6.2 (complete labeled leaf cut)

In the depth-`d` conditionally independent Markov tree generated by
`kappa`, every proper subset of the `s^d` labeled leaves is independent of
the tree root.

#### Proof

Induct on `d`.  At depth one this is exactly (1.3).  At depth `d+1`, split
the selected leaves among the `s` child branches.  Since the total leaf
set is proper, at least one child branch has a proper selected leaf set.
By induction, the conditional law of the observations in every such
incomplete branch is constant in that branch's child state.  Only the
complete branches can retain dependence on their immediate child states.
Their set of child roles is proper.  The joint conditional law of those
child states given the parent is the constant product marginal by (1.3),
and the branch kernels are conditionally independent.  Hence the entire
selected-leaf law is constant in the parent.  `QED`

Thus all `s^d` labeled leaves are necessary for root information in the
independent top-only tree.

This is a statement about the conditionally independent Markov tree.  A
synchronized scalar graph can identify many leaves, but that identification
changes the law rather than compressing an independent tree decoder.

---

## 7. Exact leaf counts for a partition of the levels

Let the depth levels `{1,...,d}` be partitioned into nonempty classes

```text
Pi={B_1,...,B_k},        d_c=|B_c|.                  (7.1)
```

All levels in `B_c` use the same scalar row `p(m_c)`.  A labeled leaf is a
word

```text
w=(w_1,...,w_d) in [s]^d                            (7.2)
```

with formal scalar address

```text
tau_Pi(w)=sum_(t=1)^d p_(w_t)(m_[t]),                (7.3)
```

where `[t]` is the class containing `t`.  Define its classwise digit counts

```text
n_(c,i)(w)=#{t in B_c:w_t=i},
sum_i n_(c,i)=d_c.                                  (7.4)
```

### Proposition 7.1 (profile count and multiplicity)

Two words with the same array `(n_(c,i))` have the same scalar address.
The number of formal profiles is

```text
K_Pi=product_(c=1)^k binom(d_c+s-1,s-1).             (7.5)
```

The number of labeled words in a profile `n` is

```text
m_Pi(n)=product_(c=1)^k
        binom(d_c;n_(c,1),...,n_(c,s)).              (7.6)
```

In particular,

```text
sum_n m_Pi(n)=s^d.                                   (7.7)
```

#### Proof

Commutativity of integer addition makes (7.3) depend only on (7.4).
For each class, weak compositions of `d_c` into `s` parts are counted by
stars and bars.  Once the counts are fixed, the digits can be assigned to
the `d_c` labeled levels in the multinomial number of ways in (7.6).
Different classes multiply independently.  Summing (7.6) is the
multinomial theorem applied in every class.  `QED`

### 7.2 Formal profiles versus actual scalar times

Let

```text
Phi_Pi(n)=sum_(c,i)n_(c,i)p_i(m_c).                  (7.8)
```

Then the exact number of actual scalar leaf times is

```text
|Phi_Pi(Profile(Pi))| <=K_Pi.                        (7.9)
```

Equality holds if and only if `Phi_Pi` is injective on the finite profile
box.  Pairwise separation of each row does not imply this bounded Freiman
injectivity when `s>=3`.  For example, the separated row

```text
(p_1(m),p_2(m),p_3(m))=(N_m,2N_m,3N_m),
N_m->infinity                                        (7.10)
```

has persistent profile relations such as

```text
p_1+p_3=2p_2.                                       (7.11)
```

With all levels at distinct scales, one may choose a superlacunary
subsequence recursively so that the newest within-row gap dominates the
finite diameter of every earlier address catalogue.  This makes all
labeled words distinct.  With repeated levels, a relation such as (7.11)
is internal to one scale and no superlacunary choice removes it.

Conversely, for any one finite profile box there is an exact scalar
Freiman model: choose a base larger than twice every allowed digit range
and assign the finitely many formal generators distinct powers of that
base.  Then (7.8) is injective and preserves exactly the named additions.
This finite embedding says nothing about one fixed orbit row through
unbounded depths.

---

## 8. Multinomial Lucas survival for exponent-`p` characters

Let `p` be prime and let `chi` be a character satisfying `chi^p=1`.
Start with the labeled leaf monomial

```text
product_(w in [s]^d) chi(x_w).                       (8.1)
```

Pull it back along the formal collision map which identifies all leaves
having one profile `n`.  Proposition 7.1 gives

```text
product_n chi(x_n)^m_Pi(n).                          (8.2)
```

A profile survives if `m_Pi(n)` is nonzero modulo `p`.

Write the base-`p` digits

```text
d_c=sum_(q>=0)d_(c,q)p^q,
n_(c,i)=sum_(q>=0)n_(c,i,q)p^q.                     (8.3)
```

### Theorem 8.1 (Lucas count)

The profile `n` survives modulo `p` if and only if, for every class `c`
and every digit position `q`,

```text
sum_i n_(c,i,q)=d_(c,q).                             (8.4)
```

Equivalently, the additions of the `n_(c,i)` to `d_c` have no base-`p`
carries.  The exact number of surviving profiles is

```text
L_p(Pi)=product_c product_(q>=0)
        binom(d_(c,q)+s-1,s-1).                     (8.5)
```

For a surviving profile, its exponent modulo `p` is

```text
m_Pi(n) = product_(c,q)
 binom(d_(c,q);n_(c,1,q),...,n_(c,s,q))  mod p.      (8.6)
```

#### Proof

The multinomial Lucas theorem gives (8.6).  A digit multinomial is nonzero
modulo `p` exactly when its lower digits sum to the upper digit, which is
(8.4).  Since `0<=d_(c,q)<p`, every weak composition in (8.4) is a valid
digit choice, and stars and bars gives
`binom(d_(c,q)+s-1,s-1)` choices.  Digits and classes are independent,
which proves (8.5).  `QED`

### Corollary 8.2 (the `p`-power collapse)

For one synchronized class and depth `d=p^q`,

```text
L_p=s.                                               (8.7)
```

The survivors are exactly

```text
n=p^q e_i,                 1<=i<=s,                  (8.8)
```

and every surviving coefficient is one modulo `p`.

The corollary leaves `s` remote scalar times, typically

```text
p^q p_1(m),...,p^q p_s(m),                           (8.9)
```

plus the root.  They remain pairwise separated for fixed `q`, but their
total arity is `1+s=r`, not less than `r`.  Moreover the original defect
along `p(m)` gives no coefficient along the dilated row `p^q p(m)`.

If distinct profiles in (8.2) have an additional scalar collision, their
exponents must first be added modulo `p`.  Extra collisions can merge
several surviving profiles and can cancel them when their nonzero residues
sum to zero; profiles whose multiplicities are all divisible by `p` cannot
revive.  Thus the number of surviving actual times is at most (8.5), with
possible further cancellation.  Formula (8.5) is exact for the profile
diagonal, and for actual times under the injectivity condition in Section
7.2.

---

## 9. Independent-tree attenuation and the illegal pullback

Define the independent Markov tree coproducts recursively by

```text
C_1=C,
C_(d+1)=(C^(tensor s^d)) C_d:
         L2(mu)->L2(mu)^(tensor s^(d+1)).            (9.1)
```

Each occurrence of `C` in (9.1) is licensed by a separate ordered graph
scale.

### Proposition 9.1 (exact character attenuation)

If `||chi||_2=1` and

```text
C chi=rho chi^(tensor s),                            (9.2)
```

then

```text
C_d chi=rho^N_d chi^(tensor s^d),
N_d=1+s+...+s^(d-1).                                (9.3)
```

#### Proof

The statement is (9.2) at depth one.  Applying `C` to each of the `s^d`
leaf factors multiplies the coefficient by `rho^(s^d)`.  Hence

```text
N_(d+1)=N_d+s^d,
```

which solves to (9.3).  `QED`

For `0<|rho|<1`, the coefficient tends to zero at the rate

```text
|rho|^((s^d-1)/(s-1)).                               (9.4)
```

This is the independent synergy-tree attenuation already isolated in
R-096.  It is included here only to compare it exactly with the Lucas
collision count.

One may algebraically pull the tensor monomial in (9.3) back along a
collision map and then use Section 8.  What cannot be pulled back is the
probability law that made (9.1) true.  The map

```text
(x_w)_w |->(x_[w])_w                                 (9.5)
```

is a diagonal restriction, not a bounded operation on the independent
leaf `L2` space in a nonatomic model.

The depth-`d` independent tree leaf marginal is `mu^(s^d)`.  Indeed it is
`mu^s` at depth one.  Inductively, the immediate child roots have product
law `mu^s`; conditional branch independence and integration of each branch
against its own child root therefore multiply the `s` depth-`d` leaf
marginals.

### Proposition 9.2 (collision diagonal is singular)

Let the collision profile classes have multiplicities `m_1,...,m_K`.
Under the product leaf law `mu^(s^d)`, the probability of all forced
equalities is

```text
product_(a=1)^K q_(m_a),
q_1=1,
q_l=sum_(x atom of mu) mu({x})^l       for l>=2.     (9.6)
```

Every synchronized physical leaf law assigns those equalities probability
one.  Therefore

```text
d_TV(synchronized leaf law,mu^(s^d))
 >=1-product_a q_(m_a).                              (9.7)
```

If `mu` is nonatomic and any collision class has size at least two, the
right side is one.

#### Proof

Under the product law, equality of the `m_a` independent variables in
class `a` has probability `q_(m_a)`, and disjoint classes are independent.
The synchronized law is supported on their intersection.  The event gives
(9.7).  `QED`

A nontrivial mixing probability-preserving automorphism is nonatomic: an
atom has a finite orbit of equal-mass atoms, producing a nontrivial finite
factor incompatible with mixing.  Hence total singularity is the relevant
case here.

---

## 10. Index partitions are not a continuous interpolation

Take `d` index slots and sample their scale labels from `{1,...,N}`.  A
partition `Pi` prescribes equality within each block and independent
uniform labels between blocks.  Denote this coupling by `P_Pi^N`.

### Proposition 10.1 (exact partition-coupling distance)

If `Pi` is coarser than `Sigma`, then

```text
d_TV(P_Pi^N,P_Sigma^N)=1-N^(|Pi|-|Sigma|).           (10.1)
```

#### Proof

`P_Pi^N` is uniform, with mass `N^(-|Pi|)`, on the `N^|Pi|` assignments
constant on every `Pi` block.  `P_Sigma^N` gives each such assignment mass
`N^(-|Sigma|)`.  The total common mass is therefore
`N^|Pi| N^(-|Sigma|)`, and total variation is one minus common mass.
`QED`

In particular the fully synchronized diagonal and the independent index
coupling have distance

```text
1-N^(1-d) ->1.                                       (10.2)
```

A random partition only forms a convex mixture of these distinct
couplings.  There is no continuity parameter that permits a correlation
known in the independent/Fubini coupling to be transported to the
diagonal.  Passing to an average would in any case give Cesaro or
random-index information, not the required ordinary limit along every
separated tuple.

### 10.2 Exact soft-parity discontinuity

Let a fair sign `S` be observed through an `s`-role parity block

```text
Z_j=product_(i=1)^s Y_i^j,
P(Z_j=z|S=t)=(1+rho tz)/2,       0<|rho|<1.           (10.3)
```

For distinct conditionally independent arms, the posterior based on
`Z_1,...,Z_k` tends to `S` and Theorem 3.1 gives maximal correlation
tending to one.  If all physical indices are synchronized, then

```text
Z_1=...=Z_k                                           (10.4)
```

and the observation sigma-algebra is just `sigma(Z_1)`; its maximal
correlation remains `|rho|`.  If any one of the `s` roles is deleted, the
remaining variables are exactly independent of `S`.

Thus even in the cleanest top channel, synchronization does not preserve
the hardening energy.  It reduces `k` replicas to one replica, and one
replica still needs all `s` remote readers.  This is sharper than a mere
failure of a general pairwise-independent joining lemma: it compares the
same soft top channel under the two precise index couplings.

---

## 11. Algebraic and finite-catalogue stresses

### 11.1 Hard parity and quasigroups

For `G=F_p`, take `Y_1,...,Y_s` independent uniform and put

```text
X=-sum_i Y_i+E,                                      (11.1)
```

where `E` is independent noise.  Every proper marginal of
`(X,Y_1,...,Y_s)` is product.  For a character `chi`,

```text
C chi=E[chi(E)] product_i conjugate(chi(Y_i)).        (11.2)
```

This gives every strict soft coefficient allowed by a noise law, and the
hard parity endpoint when `E=0`.  Replacing addition by any finite
`s`-ary quasigroup gives a hard all-role secret-sharing law.  These models
show that positivity, proper faces, and even an attained norm-one top
factor do not by themselves perform order descent.

### 11.2 A primitive all-orders-mixing completion of one finite shape

Let `G=Z/qZ` and choose one finite scalar catalogue

```text
0=d_0<d_1<...<d_(r-2)<d_(r-1)=K.                    (11.3)
```

On the state space `G^K`, append a symbol `z` to a past
`x=(x_0,...,x_(K-1))` with probability

```text
P(z|x)=q^(-1)[1+theta(
 q 1_(z+sum_(j=0)^(r-2)x_(d_j)=0)-1)],              (11.4)

-1/(q-1)<theta<1,       theta!=0.                   (11.5)
```

Every transition is positive.  Summing over the possible predecessor
`x_0` gives one, so the uniform state measure is stationary.  Any target
word can be appended in `K` steps, and a constant word has a positive
self-loop; hence the finite-state chain is primitive.  Its two-sided
shift is mixing of all orders.  The selected scalar sites have the exact
law

```text
P((X_(d_j))_(j=0)^(r-1)=a)
=q^(-r)[1+theta(q1_(sum_j a_j=0)-1)].                (11.6)
```

Every proper selected marginal is product and the full top coefficient is
nonzero.

Together with the finite base/Freiman embedding in Section 7.2, this says
that any one isolated collision catalogue can occur with a pure-top defect
inside a system which is itself mixing of all orders.  The chain, memory,
observable, and embedding change with the catalogue.  It is not a
counterexample and does not realize an infinite escaping family in one
fixed system.  It does rule out a contradiction based only on one finite
Lucas or collision diagram.

### 11.3 Higher-rank and provenance audit

Ledrappier-type algebraic actions realize persistent hard parity shapes in
rank two, not for a scalar `Z` automorphism.  Finite Freiman models realize
arbitrarily large but finite scalar diagrams, with moving models.  Neither
may be used as a counterexample here.  Conversely, an identity proved only
for those algebraic models cannot be imported into an arbitrary mixing
`Z` action.

---

## 12. Quantifier and convergence audit

1. **Signed times.**  All graph limits use the signed row (0.1).  Only
   absolute pairwise differences enter.  Scalar sums of independent
   levels must be checked anew; pairwise separation of the base row does
   not imply separation of every bounded integer combination.

2. **Normalization.**  Subtracting one time translates all sets by the
   same measure-preserving power and is valid for negative and positive
   times.  No ordering of the signed powers is used in the operator
   formulas.

3. **Ordinary versus iterated convergence.**  Proposition 2.1 uses honest
   ordinary limits one index at a time.  For fixed `k`, a diagonal sequence
   realizes the resulting law.  There is no exchange of two limit orders
   and no assertion about the common diagonal `m_1=...=m_k`.

4. **Moving tests.**  Corollary 3.2 first chooses a spectral-band `f`, then
   fixes a finite `k`, and only then realizes the corresponding star.  A
   proof by letting `k` grow with the graph stage would require uniformity
   over the moving statistic `S_k`; none is asserted.

5. **Physical collisions.**  Sections 7--8 count a formal pullback of a
   leaf monomial.  They do not identify the synchronized graph law with an
   independent tree law.  Proposition 9.2 shows why that identification is
   maximally discontinuous.

6. **Arbitrary configurations.**  The formulas concern rows built from
   one chosen failed row.  Even at the `p`-power Lucas endpoint, the
   resulting dilated row remains an `r`-tuple, and no conclusion for every
   separated `r`-tuple follows.

7. **Every finite order.**  All formulas are uniform for every finite
   `s>=2`.  They do not supply an induction from `r` to `r+1`.  The base
   case `r=2` is exactly the assumed mixing hypothesis.

8. **Static countermodels.**  Soft parity, quasigroups, and the unattained
   norm-one product channel are tests of intermediate operator claims.
   They are not claimed to be off-diagonal limits of one mixing scalar
   automorphism.

---

## 13. Exact surviving lemma and exact gap strength

The new surviving mechanism is:

```text
nonzero least-order C
 -> an honestly licensed fixed-k shared-root star
 -> the exact spectral-band lower bound (3.6)
 -> maximal correlation arbitrarily close to one.   (13.1)
```

The same law has the exact all-role threshold:

```text
informative star projection
 -> contains a complete s-role arm
 -> at least r readers including the root.           (13.2)
```

Synchronized trees can reduce the number of formal leaf variables from
exponential to polynomial, and Lucas cancellation can reduce an
exponent-`p` leaf monomial at depth `p^q` to `s` remote characters.  But
the root then gives exactly `r` readers, the relevant row is dilated, and
the synchronized law is singular to the law supporting (13.1).

Therefore the first unresolved statement is a **dynamical provenance
inequality**, specific to all common-index scalar off-diagonal limits of
one fixed mixing `Z` automorphism, which simultaneously:

```text
(a) compares a licensed Fubini star/tree with a synchronized collision;
(b) retains a fixed nonzero coefficient under that comparison;
(c) outputs at most s-1 remote fixed observables at pairwise-separated
    scalar times;
(d) is uniform enough for an ordinary, not averaged or subsequential,
    mixing limit.                                    (13.3)
```

Static channel theory cannot supply (13.3): Proposition 6.1 and the soft
parity model falsify the corresponding assertion before dynamical
provenance is added.  If (13.3) held for every least-order cluster, its
output would be a nonproduct joining of arity below `r`, contradicting
minimality.  Thus in that universal form it is sufficient for the desired
order-`r` conclusion and has theorem strength.

No theorem in this note proves (13.3), so no multiple-mixing conclusion is
claimed.
