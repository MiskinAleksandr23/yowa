# R-153: correlated cocycle synchronization and dyadic compact obstructions

## 0. Scope

This note removes every iid and Markov hypothesis from the orbit-capacity
calculation of R-147.  There are two complementary statements.

1.  For an arbitrary stationary `Z^s`-valued cocycle, Frobenius-simplex
    alignment is bounded by its product-law capacity plus the total
    variation dependence of the successive block sums.
2.  In the skew model used in R-147, mixing already makes every fixed
    displacement atom escape.  Consequently, persistent simplex alignment
    must move to unbounded Frobenius scales.  Reduction modulo powers of two
    then produces a **fixed nonzero character correlation** in a finite
    compact cocycle extension.  Equivalently, some dyadic finite extension
    of the base is not mixing.

The second statement is a synchronization-versus-compactness theorem.  It
uses neither independence nor any quantitative mixing rate.  It also
isolates exactly what a correlated non-affine construction would have to
do: the original skew may be mixing only while its dyadic compact cocycle
extension retains a non-Rajchman character.

---

## 1. Stationary cocycles and the delta-orbit hypothesis

Fix `r=s+1>=3`, put `Gamma=Z^s`, and let `B` be an invertible
measure-preserving transformation of `(Omega,P)`.  Let

```text
c:Omega -> Gamma
```

be measurable and define the bilateral cocycle

```text
Q_0=0,
Q_n=sum_(t=0)^(n-1)c o B^t                         (n>0),
Q_n=-sum_(t=n)^(-1)c o B^t                         (n<0).    (1.1)
```

Thus

```text
Q_(n+m)=Q_n+Q_m o B^n.                              (1.2)
```

Let `S` be a probability-preserving `Gamma`-action on `(Y,nu)` and form

```text
A(omega,y)=(B omega,S^(c(omega))y).                  (1.3)
```

The noisy simplex field of R-140 has a centered unit vector `xi=X_0`
satisfying the exact delta coefficient

```text
<xi,S^g xi>=1_(g=0),             g in Gamma.         (1.4)
```

We retain (1.4) as the only fiber hypothesis in this note.

### Lemma 1.1 (mixing forces fixed-atom escape)

If `A` is mixing and (1.4) holds, then, for every fixed `a in Gamma`,

```text
P(Q_n=a) ->0                         as |n|->infinity. (1.5)
```

#### Proof

Regard `xi` and `S^(-a)xi` as functions on `Omega times Y`.  Their means
are zero, while (1.4) and Fubini give

```text
<xi,(S^(-a)xi) o A^n>
 =integral <xi,S^(Q_n-a)xi> dP
 =P(Q_n=a).                                           (1.6)
```

Mixing of `A` makes the left side tend to zero.  The bilateral definition
(1.1) treats positive and negative `n` identically.  QED.

---

## 2. The maximally general total-variation capacity bound

Order the tested times and translate the first one away:

```text
n_0<n_1<...<n_s,
d_j=n_j-n_(j-1),
D_j=Q_(n_j)-Q_(n_(j-1))=Q_(d_j) o B^(n_(j-1)).       (2.1)
```

Let `kappa` be the joint law of `(D_1,...,D_s)` and let `p_j` be its
`j`th marginal.  No independence, Markov, finite-memory, or mixing
assumption is made here.

Write

```text
W={w_0,...,w_s}={0,e_1,...,e_s}.                     (2.2)
```

Let `E subset Gamma^s` be the fixed set of increment tuples for which the
ordered path endpoints form a translated Frobenius simplex.  Explicitly,

```text
E=union_(pi in Sym(r), k>=0)
  {(2^k(w_(pi(j))-w_(pi(j-1))))_(j=1)^s}.            (2.3)
```

Thus the simplex-alignment event is exactly

```text
(D_1,...,D_s) in E.                                  (2.4)
```

### Lemma 2.1 (product capacity)

For arbitrary probability laws `p_1,...,p_s` on `Gamma`,

```text
(tensor_(j=1)^s p_j)(E)
 <=r! min_(1<=ell<=s) product_(j ne ell)||p_j||_infinity.  (2.5)
```

#### Proof

Fix a vertex permutation `pi` and a coordinate `ell`.  As `k` varies,

```text
2^k(w_(pi(ell))-w_(pi(ell-1)))                       (2.6)
```

are distinct nonzero lattice vectors.  Hence

```text
sum_(k>=0) product_(j=1)^s
 p_j(2^k(w_(pi(j))-w_(pi(j-1))))
 <=product_(j ne ell)||p_j||_infinity
   sum_(k>=0)p_ell(2^k(w_(pi(ell))-w_(pi(ell-1))))
 <=product_(j ne ell)||p_j||_infinity.               (2.7)
```

Sum over at most `r!` permutations and minimize in `ell`.  QED.

Use the convention

```text
||rho-sigma||_TV=sup_C |rho(C)-sigma(C)|.            (2.8)
```

### Theorem 2.2 (correlated orbit capacity)

For every stationary cocycle and every ordered time tuple,

```text
kappa(E)
 <=||kappa-tensor_j p_j||_TV
   +r! min_ell product_(j ne ell)||p_j||_infinity.   (2.9)
```

This is immediate by applying (2.8) to the one fixed event `E` and then
Lemma 2.1.  In particular, if simplex alignment has liminf at least `c`
and the product capacity tends to zero, then

```text
liminf ||kappa-tensor_j p_j||_TV >=c.                (2.10)
```

Pinsker's inequality and the chain rule give the quantitative consequence

```text
D_KL(kappa || tensor_j p_j)>=2||kappa-tensor_jp_j||_TV^2,
D_KL(kappa || tensor_j p_j)
 =sum_(j=2)^s I(D_j;D_1,...,D_(j-1)).                (2.11)
```

Thus, after taking a subsequence and fixing one of the finitely many cuts,
some adjacent long block has mutual information at least

```text
2c^2/(s-1)-o(1)                                      (2.12)
```

with its predecessors.  This dependence is for moving block sums, not for
fixed endpoint observables; (2.12) does not silently invoke a uniform
mixing estimate.

### Lemma 2.3 (dependence-or-common-atom dichotomy)

Suppose `kappa(E)>=c`.  Then at least one of the following holds.

```text
(i)  ||kappa-tensor_j p_j||_TV >=c/2;                (2.13)

(ii) for some pi in Sym(r) and k>=0,
     p_j(2^k(w_(pi(j))-w_(pi(j-1))))
       >= c^2/(16(r!)^2)       for every j.          (2.14)
```

#### Proof

If (i) fails, the product law gives `E` mass at least `c/2`.  For some
`pi`,

```text
sum_k product_j p_j(2^k(w_(pi(j))-w_(pi(j-1))))
 >=gamma:=c/(2r!).                                   (2.15)
```

For brevity write the probabilities in (2.15) as `a_j(k)`.  Outside
`K={k:a_1(k)>=gamma/2}`, the sum of the products is at most `gamma/2`,
because `sum_k product_(j=2)^s a_j(k)<=1`.  Also `|K|<=2/gamma`.
Consequently some `k in K` has

```text
product_j a_j(k)>=gamma^2/4.                         (2.16)
```

Every factor is at least the product, which is exactly the lower bound in
(2.14).  QED.

Theorem 2.2 and Lemma 2.3 are purely distributional.  They remain true for
arbitrarily correlated, nonintegrable, infinite-memory stationary
cocycles.

---

## 3. Synchronization forces a dyadic compact obstruction

We now use mixing of the actual skew `A`, but still impose no hypothesis on
the dependence of the increments.

### Theorem 3.1 (simplex synchronization versus compact mixing)

Assume (1.4) and assume that `A` is mixing.  Suppose there are ordered time
tuples

```text
n_0^(m)<...<n_s^(m),
min_(i<j)|n_i^(m)-n_j^(m)| ->infinity,               (3.1)
```

for which

```text
liminf_m P({Q_(n_0^(m)),...,Q_(n_s^(m))}
                is a translate of 2^k W for some k)>=c>0. (3.2)
```

Then there are an integer `L>=1`, a nontrivial character

```text
chi:Gamma/2^L Gamma -> unit circle,                  (3.3)
```

one successive-gap index `j`, and a subsequence such that

```text
liminf_m Re integral chi(Q_(d_j^(m))) dP >0.         (3.4)
```

In particular, the finite compact cocycle extension

```text
C_L(omega,z)=(B omega,z+c(omega) mod 2^L Gamma)      (3.5)
```

on `Omega times Gamma/2^L Gamma` is not mixing.

#### Proof

Subtracting `Q_(n_0)` translates all sites and, by (1.2) and invariance of
`P`, changes neither their shape nor the laws of the successive block
sums.  Let `E_m` denote the event in (3.2), and let `K_m` be its unique
Frobenius scale.

Fix `L`.  The event `E_m intersect {K_m<L}` is a finite union, over
`pi in Sym(r)` and `0<=k<L`, of exact increment configurations.  Bounding
each configuration by its first marginal and using Lemma 1.1 with
`d_1^(m)->infinity` gives

```text
P(E_m intersect {K_m<L})->0.                         (3.6)
```

On `E_m intersect {K_m>=L}`, every successive increment is divisible by
`2^L`.  Therefore, for every `j`,

```text
liminf_m P(Q_(d_j^(m)) in 2^L Gamma)>=c.             (3.7)
```

Put `H_L=Gamma/2^L Gamma`, of order `h=2^(Ls)`.  Choose `L` so large that
`hc>1`.  Fourier inversion of the point mass at zero gives

```text
P(Q_d=0 mod 2^L Gamma)
 =h^(-1) sum_(chi in dual(H_L)) integral chi(Q_d)dP. (3.8)
```

By (3.7), the sum of the real parts over nontrivial characters has liminf
at least `hc-1`.  Since the character set is finite, for one fixed
nontrivial `chi` and a subsequence,

```text
liminf Re integral chi(Q_(d_j^(m)))dP
 >=(hc-1)/(h-1)>0.                                   (3.9)
```

For `F(omega,z)=chi(z)`, which has mean zero on the finite fiber,

```text
<F,F o C_L^d>=integral chi(Q_d)dP.                   (3.10)
```

Equations (3.9)--(3.10) contradict mixing of `C_L`.  QED.

### 3.2 Equivalent 2-adic formulation

Embed `Gamma` densely in the compact group `Z_2^s`.  Along the subsequence
in Theorem 3.1, take a weak limit `rho` of the laws of any one `D_j` on
`Z_2^s`.  Equation (3.7) says

```text
rho(2^L Z_2^s)>=c                  for every L.       (3.11)
```

The subgroups decrease to `{0}`, so `rho({0})>=c`.  Hence `rho` is not
Haar measure.  Fourier uniqueness supplies one fixed nontrivial continuous
character with nonzero coefficient, which is precisely (3.4).  This
shows that the obstruction is an atom at the identity in a compact
2-adic limit, rather than an artifact of choosing a different character
at every scale.

### Corollary 3.2 (a broad non-Markov sufficient condition)

Under (1.4), if `A` is mixing and the finite extensions `C_L` are mixing
for arbitrarily large `L`, then the probability of Frobenius-simplex
alignment tends to zero along every pairwise-separated time tuple.

This conclusion requires no independence, Markov property, moment bound,
integrability, or mixing rate for the cocycle.

---

## 4. The cohomologous-to-constant branch is completely closed

Suppose

```text
c=g+b o B-b                                             (4.1)
```

for a fixed `g in Gamma` and a measurable `b:Omega->Gamma`.  Then

```text
Q_n=ng+b o B^n-b                                      (4.2)
```

for every signed integer `n`, and the coordinate change

```text
Psi(omega,y)=(omega,S^(-b(omega))y)                   (4.3)
```

conjugates `A` to

```text
B times S^g.                                          (4.4)
```

### Lemma 4.1 (rank-one drift cannot trace a full simplex)

Let `s>=2`, let `g in Z^s` be nonzero, and let `K subset Z^s` be finite.
There is `N=N(g,K)` such that, whenever

```text
min_(i<j)|n_i-n_j|>N,
```

no set of the form

```text
{n_i g+k_i:0<=i<=s},             k_i in K,            (4.5)
```

is a translate of `2^ell W` for any `ell>=0`.

#### Proof

Otherwise take a contradicting sequence with minimum gap tending to
infinity.  Pass to a subsequence on which the finite vertex assignment and
all `k_i` are fixed.  For a reference vertex, the equations have the form

```text
(n_i-n_0)g+(k_i-k_0)=2^ell(w_(pi(i))-w_(pi(0))).      (4.6)
```

Pass to the quotient `Z^s/Zg`.  The simplex differences generate a
rank-`s` subgroup, so at least one of their images in this rank-`s-1`
quotient has infinite order.  For that difference, (4.6) forces `ell` to
belong to a finite set, since the left quotient class belongs to the fixed
finite set `K-K`.  After another subsequence `ell` is fixed.  Equation
(4.6) then makes every `(n_i-n_0)g` fixed, contrary to the divergent
integer gaps and `g ne 0`.  QED.

### Proposition 4.2 (cohomologous drift alternative)

If (4.1) holds with `g ne 0`, then Frobenius-simplex alignment has
probability tending to zero along every pairwise-separated tuple.  If
`g=0` and the fiber is nontrivial, the skew is conjugate to `B times Id`
and is not mixing.

#### Proof

Given `epsilon>0`, choose finite `K subset Gamma` with

```text
P(b in K)>1-epsilon.                                  (4.7)
```

By the union bound, at any `r` times all `b o B^(n_i)` lie in `K` outside
an event of probability at most `r epsilon`.  The common term `-b` in
(4.2) only translates the sites.  Lemma 4.1 excludes alignment on the good
event for all sufficiently separated tuples.  Its probability is thus at
most `r epsilon`; let `epsilon` tend to zero.  The assertion for `g=0`
follows from (4.4).  QED.

For reference, the standard measurable coboundary tightness theorem has
the following exact form in the present setting: if `B` is ergodic and the
laws of

```text
Q_n-ng,                    n>=1,                      (4.8)
```

are uniformly tight in `Z^s`, then there is a measurable `b` for which
(4.1) holds.  Conversely, (4.1) makes (4.8) uniformly tight.  Thus
Proposition 4.2 also closes every cocycle whose partial sums are uniformly
tight after subtraction of an integer drift.  Tightness merely along one
subsequence is not being strengthened to the all-`n` hypothesis (4.8).

---

## 5. Stress tests and exact frontier

1. **Iid diffuse walk.**  Every finite dyadic quotient walk is mixing, so
   Corollary 3.2 recovers qualitative vanishing.  R-147 gives the sharper
   convolution-norm rate.
2. **Uniformly mixing Markov increments.**  The same finite quotient test
   applies even without the conditional product estimate of R-147.
3. **Telescoping coboundary.**  The synchronized example
   `c=b o B-b` makes every compact extension conjugate to a product with
   the identity rotation.  Theorem 3.1 detects exactly this failure, and
   Proposition 4.2 records that the original skew is not mixing.
4. **Nonzero deterministic drift.**  The finite quotient extensions are
   periodic and nonmixing, so their failure alone is not sufficient for
   alignment.  Lemma 4.1 supplies the missing rank obstruction and makes
   the alignment vanish.
5. **Arbitrary long memory.**  The proofs of Theorems 2.2 and 3.1 never
   condition on a boundary state and never factor a joint block law.  They
   therefore apply unchanged to stationary cocycles of infinite memory.

The surviving correlated-cocycle mechanism is now precise.  It must be
non-tight modulo every constant drift and must produce a non-Rajchman
character in some dyadic compact cocycle extension, even though the skew
through the regular/delta-coefficient fiber remains mixing.  Mixing of the
original skew does not automatically pass to that separate compact
extension: doing so would require a uniform approximation of finite
characters by regular-representation vectors, and ordinary mixing gives
only fixed-vector, not moving-vector, control.  No such implication is
used above.

---

## 6. Quantifier and circularity audit

1. The time tuple is first ordered; pairwise separation implies every
   successive positive gap tends to infinity.  A common time translation
   uses (1.2) and does not lose negative original times.
2. `E` in (2.3) is one fixed measurable relation.  The infinite scale sum
   is controlled by summing one probability coordinate, not by a hidden
   uniform estimate.
3. Lemma 1.1 uses only twofold mixing of the fixed skew and fixed fiber
   observables.  It is not higher-order mixing in disguise.
4. The bounded-scale part in (3.6) is a finite union before the limit is
   taken.  The number of terms depends on fixed `L`, never on `m`.
5. The compact character in (3.4) is fixed after a subsequence in a finite
   character group.  It is not a moving Fourier mode.
6. Corollary 3.2 is a sufficient hypothesis for the cocycle route, not an
   assertion that every mixing skew has mixing dyadic extensions.
7. Proposition 4.2 is uniform over the measurable transfer because its
   approximation error is the time-independent tail probability in
   (4.7).
