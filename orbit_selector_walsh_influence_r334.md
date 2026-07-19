# R-334: Walsh influence of orbit selectors and the escaping-phase boundary

## 0. Scope and outcome

Let `(Omega,beta,S)` be the fair two-sided Bernoulli shift and let `R` be
an invertible probability-preserving element of `[S]` whose orbits are the
whole `S`-orbits.  As in R-021 and R-200, write

```text
R^n omega=S^(p_omega(n))omega,
p_omega:Z->Z.                                          (0.1)
```

Almost surely `p_omega` is a bijection, and for all signed integers

```text
p_(R^t omega)(n)=p_omega(n+t)-p_omega(t),              (0.2)

p_(S^a omega)(n)
 =p_omega(p_omega^(-1)(a)+n)-a.                        (0.3)
```

This note reopens the orbit-equivalence route only with a quantitative
invariant of the content-selection cells.  For an ordered tuple `n` and a
range tuple `k`, put

```text
C_(n,k)={p_omega(n_i)=k_i for every i},
q(n,k)=beta(C_(n,k)).                                  (0.4)
```

If `A_i` are fixed nonempty finite Walsh shapes and the translated shapes
`k_i+A_i` are disjoint, define

```text
X_(A,k)=chi_(disjoint union_i(k_i+A_i)),
a_A(n,k)=E[1_(C_(n,k)) X_(A,k)],
e_A(n,k)=a_A(n,k)^2/q(n,k),                            (0.5)
```

with `0/0=0`.  The new invariant is the normalized cell energy `e_A`.
It has four exact properties.

1. `q` is doubly stochastic on ordered distinct tuples.  The signed matrix
   `a_A` has zero column sums and its row sum is the selected Walsh
   correlation.
2. `e_A` is a positive doubly **sub**stochastic matrix:

   ```text
   sum_k e_A(n,k)<=1,       sum_n e_A(n,k)<=1.          (0.6)
   ```

   Hence a row correlation of modulus at least `delta` forces at least
   `delta^2` of normalized Walsh energy in that row.
3. On a cell, `a_A(n,k)` is literally the top Walsh coefficient of
   `1_(C_(n,k))`.  Flipping any coordinate of the fixed anchored Walsh
   shape gives a stronger unnormalized conclusion: if `L_n=p_omega(n)` is
   the categorical range tuple, then

   ```text
   P(L_n(omega)!=L_n(omega with that bit flipped))
      >= |the good selected Walsh correlation|.        (0.7)
   ```

   Thus a persistent pure top row cannot diffuse away from every fixed
   coordinate of the anchor cylinder.
4. Cellwise rerooting preserves `q,a_A,e_A` exactly under simultaneous
   subtraction of any selected domain and range root.  This includes all
   negative times and the two rerooting laws (0.2)--(0.3).

The invariant nevertheless does not produce a compact or eigen factor.
Along distinct bad rows, its canonical signed and unsigned range vectors
are weakly null in one fixed `ell^2` space, while their matched inner
products stay nonzero.  R-329's almost-delta extraction applies exactly
and produces an escaping equality tag, not an aligned phase.  The two-root
cycle identity only changes the root **inside one tuple**; it preserves the
tuple's full gap vector and gives no deterministic transport between two
different row stages.  The missing equation is a deterministic,
sign-preserving cross-stage intertwiner.  Actual covariance uses the
random translation `p_omega(t)` and does not supply one.

This failure is tested by an exact mixing example.  A finite-cylinder
full-group involution `P` gives

```text
R=P S P^(-1).                                          (0.8)
```

Then `R` is Bernoulli and hence mixing of all orders, belongs to `[S]`, has
the same orbits, and satisfies every identity above.  Nevertheless one
fixed origin bit changes `p_omega(n)` with probability at least `3/128`
for every sufficiently large `|n|`.  Thus persistent fixed-coordinate
influence of the selector is not a two-point obstruction.  A majority-block
variant makes every individual coordinate influence tend to zero across a
family of exact Bernoulli conjugates, showing that covariance and mixing
alone also allow genuinely diffuse selectors.

The exact boundary is therefore:

```text
persistent bad Walsh row
  => positive normalized cell energy
  => fixed anchor-coordinate resampling influence
  => an escaping almost-delta phase tag,

but not

  => one fixed R-translate phase or a compact/eigen factor.             (0.9)
```

The last implication needs a cross-stage sign/coherence equation not
contained in p.m.p. mass transport, pair mixing, or the full cocycle laws.

---

## 1. Least-order cylinder and Walsh reduction

Assume that `R` is mixing through order `r-1`, where `r>=3` is a least
possibly failed order.  Pair mixing is the only mixing input when `r=3`.
After a common translation of each row and passage to a subsequence, take

```text
n^(m)=(0,n_1(m),...,n_(r-1)(m)),
min_(i!=j)|n_i(m)-n_j(m)|->infinity.                   (1.1)
```

The usual centering and finite-cylinder approximation give real cylinder
functions

```text
f_i in L^infinity(beta),
E f_i=0,              ||f_i||_infinity<=1,             (1.2)
```

with finite coordinate supports `D_i` and, for some `rho>0`,

```text
|E product_(i<r) f_i o R^(n_i(m))|>=rho               (1.3)
```

on the retained subsequence.  Minimality makes every proper-role limit
product; the calculation below uses only (1.1)--(1.3).

Write the exact Walsh expansions

```text
f_i=sum_(emptyset!=A subset D_i) fhat_i(A) chi_A,
b_i=sum_(emptyset!=A subset D_i)|fhat_i(A)|,
B=product_i b_i.                                       (1.4)
```

Here `chi_A(omega)=product_(j in A)(-1)^(omega_j)`.
Every `A` occurring in (1.4) is nonempty because `f_i` is centered.

Call a range tuple `k` good if the larger windows `k_i+D_i` are pairwise
disjoint, and denote this fixed set of tuples by `K_good`.  R-021's exact
escape identity and the cocycle difference formula imply

```text
epsilon_m
 :=P((p(n_i(m))+D_i)_i are not pairwise disjoint)->0.  (1.5)
```

Indeed, a collision puts one cocycle difference in one fixed finite set,
and there are only finitely many role pairs.  No positivity or ordering of
the times is used.

On a good cell, substituting (1.4) in (1.3) gives

```text
Gamma_m^good
 =sum_(A_0,...,A_(r-1))
    [product_i fhat_i(A_i)] tau_A(n^(m)),               (1.6)

tau_A(n)=sum_(k in K_good) a_A(n,k).                   (1.7)
```

The discarded integrand has modulus at most one, so

```text
|Gamma_m^good|>=rho-epsilon_m.                         (1.8)
```

For all late `m`, (1.6)--(1.8) imply

```text
max_A |tau_A(n^(m))|>=rho/(2B).                        (1.9)
```

There are finitely many shape tuples.  A further subsequence therefore
fixes one tuple `A=(A_0,...,A_(r-1))`, one sign, and a number

```text
delta=rho/(2B)>0                                      (1.10)
```

such that

```text
|tau_A(n^(m))|>=delta                                  (1.11)
```

for every retained `m`.  This is the fully quantified passage from a
finite cylinder witness to one pure top Walsh shape.  Nothing is averaged
in `m`; it is an ordinary subsequence of the original ordinary bad row.

---

## 2. The normalized cell-energy theorem

Let

```text
Z_ne^r={ordered r-tuples of distinct integers}.         (2.1)
```

For `n,k in Z_ne^r`, the cells (0.4) satisfy pointwise

```text
sum_k 1_(C_(n,k))=1,
sum_n 1_(C_(n,k))=1.                                   (2.2)
```

Thus

```text
sum_k q(n,k)=1,             sum_n q(n,k)=1.            (2.3)
```

Fix the nonempty shapes `A_i`.  For a good `k`, put

```text
K_A(k)=disjoint union_(i<r)(k_i+A_i),
X_(A,k)=chi_(K_A(k)).                                  (2.4)
```

All expectations below are real.  The complex version uses
`|a_A|^2/q`.

### Theorem 2.1 (signed transport and positive Walsh energy)

For the arrays in (0.4)--(0.5):

```text
sum_(k in K_good)|a_A(n,k)|<=1,
sum_n |a_A(n,k)|<=1,                                   (2.5)

sum_(k in K_good)a_A(n,k)=tau_A(n),
sum_n a_A(n,k)=0                    (k in K_good),      (2.6)

sum_(k in K_good)e_A(n,k)<=1,
sum_n e_A(n,k)<=1                    (k in K_good).     (2.7)
```

Moreover,

```text
|tau_A(n)|^2
 <=[sum_(k in K_good)q(n,k)]
      [sum_(k in K_good)e_A(n,k)]
 <=sum_(k in K_good)e_A(n,k).                          (2.8)
```

#### Proof

The absolute bounds (2.5) follow from `|a_A(n,k)|<=q(n,k)` and (2.3).
The first identity in (2.6) is the definition.  For fixed good `k`, the
cells `(C_(n,k))_n` partition `Omega`, while `X_(A,k)` is a nonconstant
Bernoulli character.  Hence

```text
sum_n a_A(n,k)=E X_(A,k)=0.                            (2.9)
```

Put

```text
theta_A(n,k)=a_A(n,k)/q(n,k)                           (2.10)
```

on positive cells and zero otherwise.  Since it is a conditional mean of
a sign, `|theta_A|<=1`.  For a fixed row,

```text
sum_k e_A(n,k)=sum_k q(n,k)theta_A(n,k)^2<=sum_kq(n,k)=1.
                                                               (2.11)
```

For a fixed column `k`, let `N_k(omega)` be the unique domain tuple with
`p_omega(N_k)=k`.  Then

```text
sum_n e_A(n,k)
 =||E(X_(A,k)|sigma(N_k))||_2^2
 <=||X_(A,k)||_2^2=1.                                  (2.12)
```

Finally (2.8) is Cauchy--Schwarz applied to
`a_A=sqrt(q) (a_A/sqrt(q))`.  QED.

Thus the signed zero-column matrix of R-200 has a canonical positive
square which retains every persistent row with no cancellation.  It is
important that the normalization is by the exact cell mass.  The
unnormalized square `sum_k a_A(n,k)^2` can tend to zero when the row is
spread over more and more cells.

### 2.1 Exact Walsh and Efron--Stein form

For a good cell let `h_(n,k)=1_(C_(n,k))`.  Parseval gives the literal
identity

```text
a_A(n,k)=hhat_(n,k)(K_A(k)).                           (2.13)
```

For a coordinate `j`, let `omega^(j)` denote `omega` with bit `j` flipped
and define

```text
D_jh=(h(omega)-h(omega^(j)))/2,
Inf_j(h)=||D_jh||_2^2
        =sum_(E contains j) hhat(E)^2.                 (2.14)
```

Consequently, for every `j in K_A(k)`,

```text
a_A(n,k)^2<=Inf_j(h_(n,k)),
e_A(n,k)<=Inf_j(h_(n,k))/q(n,k).                       (2.15)
```

Equations (2.13)--(2.15) are the exact Walsh-influence decomposition of
the content-selection cell.  They do not use an optional-stopping
filtration.

---

## 3. A fixed anchor bit must influence the selector

Anchor the domain row at `n_0=0`.  Since `p_omega(0)=0`, only columns with
`k_0=0` have positive mass.  Let

```text
L_n(omega)=(p_omega(n_0),...,p_omega(n_(r-1)))         (3.1)
```

be the categorical selector.  For `j in A_0`, define its flip influence

```text
I_j(L_n)=P(L_n(omega)!=L_n(omega^(j))).                 (3.2)
```

### Theorem 3.1 (top correlation forces fixed-coordinate influence)

For every anchored row and every `j in A_0`,

```text
I_j(L_n)>=|tau_A(n)|.                                  (3.3)
```

Equivalently, in terms of the event influences (2.14),

```text
2 sum_k Inf_j(1_(C_(n,k)))
   =I_j(L_n)
   >=|tau_A(n)|.                                       (3.4)
```

If coordinate `j` is independently resampled instead of flipped, its
probability of changing `L_n` is `I_j(L_n)/2`.

#### Proof

Condition on every Bernoulli coordinate except `j`, and denote the two
possible selector labels by `L_+` and `L_-`.  Remove the factor at `j` from
`chi_(A_0)`.  For a label `L`, let `F(L)` be the remaining anchor character
times the selected remote characters, multiplied by the indicator that
`L` is good.  Thus `F(L)` takes values in `{-1,0,1}`.

If `L_+=L_-`, goodness is the same for the two samples.  On a good label,
every remote shape is disjoint from `D_0`, so none of the remote characters
uses coordinate `j`.  Therefore `F(L_+)=F(L_-)`, and the conditional
average of the full character, which is

```text
[F(L_+)-F(L_-)]/2,                                    (3.5)
```

is zero.  If the labels differ, the modulus of (3.5) is at most one.
Taking expectation proves (3.3).

When the categorical label changes, exactly two cell indicators change
between zero and one.  Their two squared `D_j` increments sum to `1/2`.
When the label is unchanged the sum is zero.  This proves the equality in
(3.4).  QED.

Combining (1.11) and (3.3), every coordinate in the one fixed finite set
`A_0` has selector influence at least `delta` on every retained bad row.
This rules out the strongest diffuse-selector escape in which every fixed
anchor-coordinate influence tends to zero.

It does **not** give a fixed observable whose remote `R`-translates retain
a two-point correlation.  The influenced object is the moving,
countable-valued partition `sigma(L_(n^(m)))`; pair mixing places no
uniform restriction on such a triangular array.

---

## 4. Exact two-root covariance of the energy

For a role `s`, define simultaneous rerooting by

```text
root_s(n)_i=n_i-n_s,
root_s(k)_i=k_i-k_s.                                   (4.1)
```

### Proposition 4.1 (cellwise two-root transport)

For every signed `n,k` and every role `s`,

```text
q(n,k)=q(root_s(n),root_s(k)),                         (4.2)

a_A(n,k)=a_A(root_s(n),root_s(k)),                     (4.3)

e_A(n,k)=e_A(root_s(n),root_s(k)).                     (4.4)
```

The good-window condition is invariant under the same range translation.

#### Proof

On `C_(n,k)`, one has

```text
R^(n_s)omega=S^(k_s)omega.                             (4.5)
```

Put `eta=R^(n_s)omega`.  Formula (0.2) sends the cell bijectively and
measure preservingly to

```text
C_(root_s(n),root_s(k)).                               (4.6)
```

Since `eta=S^(k_s)omega` on the cell,

```text
chi_(disjoint union_i(k_i+A_i))(omega)
 =chi_(disjoint union_i(k_i-k_s+A_i))(eta).            (4.7)
```

Changing variables proves (4.2)--(4.4).  QED.

The root maps have the exact cycle law

```text
root_t(root_s(n,k))=root_t(n,k),                       (4.8)
```

where the second root is interpreted using its coordinates after the first
rerooting.  Thus there is no hidden sign holonomy inside one tuple: the
sign of `a_A`, its magnitude, and its normalized energy survive every
finite composition of root changes.

This is the full benefit of the two-root identities.  Every root change
preserves the complete collection of pairwise domain gaps.  It cannot map
one stage `n^(m)` to another stage `n^(l)` unless the two gap configurations
are already congruent up to a common translation and a role permutation.
Arbitrary separated bad rows have no such recurrence.

In particular, Proposition 4.1 lets one apply Theorem 3.1 with **any** role
as anchor: reroot at `(n_i,k_i)` and every coordinate of `A_i` has the same
quantified influence for the rerooted categorical selector.  The resulting
partitions still depend on `m`; role symmetry is not cross-stage coherence.

---

## 5. The R-329 almost-delta audit

The energy package can be fed exactly into R-329.  Its output is the
opposite of a common phase.

Keep the anchored distinct rows `n^(m)` from (1.11), and use the fixed
Hilbert space

```text
H=ell^2({k in K_good:k_0=0}).                          (5.1)
```

Define canonical signed and unsigned vectors

```text
w_m(k)=sqrt(q(n^(m),k)),

v_m(k)={a_A(n^(m),k)/sqrt(q(n^(m),k)), q(n^(m),k)>0;
        0,                              q(n^(m),k)=0.}  (5.2)
```

Theorem 2.1 gives

```text
||w_m||_2<=1,             ||v_m||_2<=1,
<v_m,w_m>=tau_A(n^(m)),
||v_m||_2^2>=|tau_A(n^(m))|^2>=delta^2.                (5.3)
```

For each fixed column `k`, the column bounds give

```text
sum_m |w_m(k)|^2<=sum_n q(n,k)<=1,
sum_m |v_m(k)|^2<=sum_n e_A(n,k)<=1.                   (5.4)
```

The rows `n^(m)` are eventually distinct.  Hence every fixed coordinate of
both vectors tends to zero.  Boundedness in `ell^2` and approximation by
finite-support vectors show

```text
w_m ->0 weakly,              v_m ->0 weakly.           (5.5)
```

R-329, Lemma 3.1, now applies with `x_m=v_m`, `y_m=w_m`, and weak limit
zero.  Fully quantitatively, for every `N`, `epsilon`, and starting index
`M`, there are

```text
M<=m_1<...<m_N                                          (5.6)
```

such that

```text
|<v_(m_i),w_(m_i)>-c|<epsilon,
|<v_(m_i),w_(m_j)>|<epsilon             (i!=j),         (5.7)
```

after first taking a subsequence on which `tau_A(n^(m))->c` with
`|c|>=delta`.  A Hilbert ultrapower contains the exact marker

```text
<vhat_i,what_j>=c delta_(i,j).                         (5.8)
```

Thus the p.m.p. row/column sums do not make the cell phase tight.  They
force each fixed column to carry only summable energy, so infinitely many
bad rows produce a gliding hump.  The normalized energy removes
cancellation inside one row but creates precisely R-329's escaping matched
label across rows.

### 5.1 The missing sign/coherence equation

To turn (5.8) into a compact or eigen factor one would need more than the
root identities (4.2)--(4.8).  One exact sufficient form would be a family
of **deterministic** label unitaries `V_t` induced by standard powers of
`R`, satisfying

```text
V_(t+u)=V_t V_u,

||V_(t_m)v_m-v_*||_2+||V_(t_m)w_m-w_*||_2 ->0          (5.9)
```

for fixed nonzero vectors `v_*,w_*`.  At the coefficient level, the
corresponding sign equation would have to preserve both magnitude and
orientation:

```text
q_(m')(B_t k)=q_m(k),
a_(m')(B_t k)=zeta_t a_m(k),                           (5.10)
```

where `B_t` is a deterministic bijection of the range-label space,
`|zeta_t|=1`, and the `B_t,zeta_t` obey the same composition law.
Precompactness plus (5.9)--(5.10) would give a fixed compact orbit; mixing
would then force its nonconstant part to vanish.

Actual cocycle covariance is instead

```text
p_(R^t omega)(n)=p_omega(n+t)-p_omega(t).              (5.11)
```

Its label transport subtracts the **random** value `p_omega(t)`.  On a
cell containing the time `t`, this value can be fixed and Proposition 4.1
results.  Between unrelated row stages it is not fixed.  A sign table would
need the quenched identity

```text
sgn a_(m')(k+p_omega(t)1)=zeta_t sgn a_m(k)            (5.12)
```

on every common cell refinement, together with the analogous equations for
`q` and `|a|`.  Neither (0.2) nor measure preservation says (5.12): `a` is
an averaged conditional Walsh coefficient, and conditional expectations
do not multiply under composition.  Allowing `B_t` to depend on
`p_omega(t)` merely restores the original adaptive selector and does not
define a unitary on the fixed label Hilbert space.

There is an even earlier domain obstruction.  A common power can compare
two rows only if, after a role permutation,

```text
n_i(m')=n_(pi(i))(m)+t             for every i.         (5.13)
```

After anchoring, (5.13) says that the two gap vectors are identical.
Two-root composition never changes a gap vector.  Therefore it cannot
supply (5.9) for an arbitrary bad sequence.  This is the exact
sign/coherence failure, not a loss caused by Cesaro averaging.

---

## 6. An exact Bernoulli mixing conjugacy stress

The following example tests the invalid implication

```text
fixed-coordinate selector influence => failure of mixing.             (6.1)
```

Let `S` be the left shift and put

```text
A={omega_0=0, omega_1=1},
B=S A={omega_(-1)=0, omega_0=1}.                       (6.2)
```

The sets are disjoint.  Define

```text
P omega={S omega,      omega in A;
         S^(-1)omega, omega in B;
         omega,       otherwise.}                     (6.3)
```

Then `P` is a p.m.p. full-group involution: it swaps `A` and `B` and fixes
their complement.  Its cocycle is

```text
q(omega)=1_A(omega)-1_B(omega).                        (6.4)
```

Set

```text
R=P S P.                                               (6.5)
```

Because `P` preserves each `S`-orbit, `R` lies in `[S]` and has exactly the
same orbit relation.  It is conjugate to `S`, so it is Bernoulli and mixing
of all orders.  Its orbit enumeration is explicitly

```text
p_omega(n)=n+q(omega)+q(S^(n+q(omega))omega)           (6.6)
```

for every signed `n`.  Hence it is an exact one-cycle selector satisfying
all p.m.p., row/column, and two-root covariance identities.

Flip coordinate zero.  From (6.4), direct enumeration of
`(omega_(-1),omega_0,omega_1)` gives

```text
P(q(omega)!=q(omega^(0)))=3/4.                         (6.7)
```

For `|n|>=4`, the five coordinates `[n-2,n+2]` are disjoint from
`[-1,1]`.  On the event that all five remote coordinates are zero, the
last cocycle term in (6.6) is zero both before and after the origin flip,
for every possible value of the first `q`.  This event has probability
`2^(-5)` and is independent of (6.7).  Therefore

```text
P(p_omega(n)!=p_(omega^(0))(n))>=3/(4*32)=3/128        (6.8)
```

for every `|n|>=4`.

Thus one fixed Bernoulli coordinate has persistent influence on selectors
at arbitrarily remote deterministic `R`-times, while `R` remains mixing of
all orders.  The influence conclusion of Theorem 3.1 cannot by itself be
promoted to a nonmixing phase.

There is also a literal persistent moving phase.  For `|n|>=4`, put

```text
Q_n(omega)=q(S^(n+q(omega))omega).                     (6.9)
```

The local variable `q(omega)` and `Q_n` are independent and have the same
law

```text
P(q=-1)=1/4,       P(q=0)=1/2,       P(q=1)=1/4.       (6.10)
```

This follows by conditioning on `q`: every possible remote three-bit block
is disjoint from `[-1,1]` and has the same Bernoulli law.  Define the
selector-label phase

```text
Phi_n(omega)=sgn(p_omega(n)-n)=sgn(q(omega)+Q_n(omega)),
sgn(0)=0.                                               (6.11)
```

Direct convolution of the three-point law gives

```text
E[q Phi_n]
 =1/16+1/8+1/8+1/16=3/8.                              (6.12)
```

Thus one fixed centered finite cylinder has correlation `3/8` with a
phase which is a deterministic function of the moving cell label
`p_omega(n)`, for every remote `n`.  This still does not contradict mixing:
the functions `Phi_n` are not standard `R^n`-translates of one fixed
observable.  It is an exact finite-cylinder version of the moving phase
produced by the signs of the coefficients `a_A(n,k)`.

### 6.1 Direct failure of deterministic phase transport

Formula (6.6) also tests (5.9)--(5.12).  Choose large `t,n` so the finite
coordinate blocks at `0,t,n+t` are disjoint.  On positive-probability
cylinders one may impose

```text
q(omega)=0,
q(S^(n+t)omega)=0,                                    (6.13)
```

while independently choosing

```text
q(S^t omega)=0   or   q(S^t omega)=1.                 (6.14)
```

In both cases

```text
p_omega(n+t)=n+t,                                     (6.15)
```

but `p_omega(t)` equals respectively `t` or `t+1`.  Consequently (0.2)
gives

```text
p_(R^t omega)(n)=n       or       n-1                 (6.16)
```

on two positive sets having the same label (6.11).  No deterministic
permutation of the `p(n+t)` label can implement the rerooting.  The random
recentering in (5.11) is essential even in this finite-cylinder Bernoulli
conjugate.

The random recenterings do obey the exact cocycle composition law, but
they form a measured groupoid action depending on `omega`; they are not the
fixed Hilbert representation required by (5.9).  This example has no
compact factor, so the distinction is substantive.

### 6.2 A diffuse exact mixing family

The fixed influence in (6.8) is not forced by covariance alone.  Let `N`
be odd, let `F_N` be majority on an `N`-bit block, choose `L` larger than
the block diameter, and put

```text
Z_j=F_N o S^(jL),
A_N={Z_0=-1,Z_1=+1},
B_N=S^L A_N={Z_(-1)=-1,Z_0=+1}.                       (6.17)
```

Swap `A_N` with `B_N` by `S^L` and `S^(-L)`, fixing the complement.  This
gives a p.m.p. full-group involution `P_N`.  Set

```text
R_N=P_N S P_N.                                        (6.18)
```

Every `R_N` is again Bernoulli, belongs to `[S]`, has the same orbits, and
satisfies all of Sections 2--4.  A bit changes its majority label only when
the other `N-1` bits are tied, with probability

```text
alpha_N=2^(-(N-1)) binom(N-1,(N-1)/2)=O(N^(-1/2)).    (6.19)
```

The cocycle of `P_N` depends on only three such block labels.  For remote
`n`, a union bound over the finitely many possible local and remote blocks
in the analogue of (6.6) gives

```text
sup_j P(p^(N)_omega(n)!=p^(N)_(omega^(j))(n))
 <=3 alpha_N ->0.                                     (6.20)
```

The constant `3` is inessential; the point is the exact `N^(-1/2)`
diffusion.  Thus exact p.m.p. one-cycle covariance and even Bernoulli
mixing permit selectors whose sensitivity is spread over growing finite
blocks.  Theorem 3.1 says that a hypothetical persistent bad Walsh row
cannot use (6.16) at its fixed anchor shape; it does not say that mixing
selectors in general have localized cocycles.

---

## 7. Ordinary-limit, signed-time, and validity audit

1. Every cocycle and rerooting identity is pointwise on one conull set and
   holds for all positive and negative integers.  Common row translation is
   a change of variables by a signed power of `R`.
2. The only truncation is the good-window event (1.5), whose probability
   tends to one along the original ordinary separated sequence.  There is
   no Cesaro or density-one replacement.
3. All row and column exchanges use nonnegative `q,e` or absolutely
   summable `a`; Tonelli and Cauchy--Schwarz apply exactly.
4. The normalized energy is bounded by the cell mass, `e_A(n,k)<=q(n,k)`.
   It may escape to moving columns or spread over diffuse columns.  The
   column budget nevertheless makes the vectors in Section 5 weakly null.
5. The fixed-coordinate lower bound (3.3) is unnormalized and cannot be
   hidden in increasingly rare cells.  What moves is the categorical
   target partition, not the anchor coordinate.
6. Rerooting transports a cell by the genuine equality
   `R^(n_i)=S^(k_i)` on that cell.  No false deterministic translation of
   the other index is inserted.
7. The stresses (6.5) and (6.14) are literal p.m.p. full-group generators
   with one-cycle cocycles.  They are not arbitrary random bijections.
   Their mixing is exact because they are conjugate to the Bernoulli shift.
8. Neither stress has a persistent bad top correlation.  Producing one
   while retaining mixing would be a counterexample to Rokhlin's problem;
   it is not claimed here.

---

## 8. Exact frontier

For a least-order bad row and a finite Bernoulli cylinder witness, the
orbit-selector route now yields a genuinely quantitative invariant:

```text
sum_k a_A(n,k)^2/q(n,k)>=delta^2,                      (8.1)
```

with `delta=rho/(2 product_i b_i)`, together with the fixed-coordinate
resampling bound

```text
I_j(L_n)>=delta                  for every j in A_0.   (8.2)
```

Both statements respect full cocycle covariance, exact p.m.p. row/column
sums, arbitrary signed rows, and ordinary convergence.  They rule out a
hypothetical bad selector whose entire dependence diffuses away from every
coordinate of the fixed anchor cylinder.

The same identities force the canonical phase vectors to be weakly null
across stages and hence recover R-329's almost-delta marker.  Two-root
composition preserves that marker inside each row; it does not identify
different row labels.  The exact next missing assertion is a deterministic
cross-stage equation of the form (5.9)--(5.10), or an equivalent theorem
showing that the oriented resampling phases from (3.5) are standard
`R`-translates of one fixed nonconstant vector.  Pair mixing would then
exclude them.  Equations (5.11)--(5.12) show why ordinary cocycle covariance
does not provide this: its translation is random and content-dependent.

The Bernoulli conjugacy stress proves that even persistent influence of one
fixed coordinate on all remote selectors does not imply a compact or eigen
factor.  The majority variant proves that diffuse exact mixing selectors
also satisfy every mass-transport identity.  Therefore no eigenfactor may
be inferred without the missing deterministic intertwining equation.

**Status.**  The Walsh-energy and resampling consequences are proved.  A
diffuse bad selector is excluded only in the precise anchor-coordinate
sense (8.2); diffuse range-label energy and escaping stage phases remain
possible.  Eliminating the latter, or constructing it with a persistent
top row in a mixing `R`, is exactly the unresolved multiple-mixing step.
