# R-512: conditional-square reflection positivity, its protected hierarchy plane, and the late-mask boundary

## 0. Outcome

Let an ordinary separated PI cluster of arity `q=t+1` be disintegrated at
one role as

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),          y in X^t,
QF(x)=int F(y)kappa_x(dy).                              (0.1)
```

R-425 deletes the anchor from two conditionally iid arms and obtains the
even-arity PI cluster

```text
rho(dy^0,dy^1)=int kappa_x(dy^0)kappa_x(dy^1)dmu(x),
R=2t.                                                   (0.2)
```

The extra structure in (0.2) is stronger than one positive top
coefficient.  If `Theta` exchanges the two complete arms, then

```text
rho o Theta^(-1)=rho,
int conjugate(F(y^0))F(y^1)drho=||QF||_2^2>=0.         (0.3)
```

This note proves the following exact propagation theorem.

* In the literal ordered same-row hierarchy of the amplified row, (0.3)
  survives at **every depth across the oldest innermost arm split**.  The
  proof is a finite-map pushforward followed by one weak limit; it does
  not exchange limits.
* It does not follow on the newly adjoined outer axis.  The first missing
  statement is already a depth-two equality between the two opposite
  iterated limits.  Thus there is one protected reflection plane, not an
  independently swappable plane on every address axis.
* On the physical pair sector, the full coefficient tensor has an exact
  `t`-roles-versus-`t`-roles flattening

  ```text
  0<=G_d<=I.                                           (0.4)
  ```

  Together with every one-role cochannel contraction this gives

  ```text
  Tr_(all arm roles except j)(G_d^2)<=I.               (0.5)
  ```

  These are genuine new constraints on the R-505 coefficient field.
* They do not make a one-collision mask positive.  Such a mask has zero
  diagonal and a nonzero off-diagonal entry, hence an indefinite `2 by 2`
  principal block.  Schur restriction and all-two realignment do not
  preserve (0.4).  A quantified random-projection stress below satisfies
  (0.4), (0.5), the R-505 Hilbert--Schmidt budget, arm exchange, and a
  nonvanishing bounded masked sum supported entirely on `v=2R-1`.
  It is an abstract tensor stress, not a graph hierarchy.
* Repeating R-425 does not give a Boolean cube of guaranteed arm swaps.
  The old swap has no fixed role, so rerooting at the next anchor destroys
  its guaranteed stabilizer.  At every finite stage the only universal
  symmetry of the new output is its newest two-arm swap, and every such
  swap preserves the number of equality blocks.

While this audit was in progress, R-516 closed the physical late-collision
endpoint by a different mechanism.  Its exact common-tail mask has nuclear
cost `R^(-(ell-1)/2)` after one fixed physical rerooting.  The R-516 Schur
and target types are correct; it never identifies the one-role target cut
with the protected arm cut.  Thus reflection positivity is a valid
all-depth structural theorem, but it is neither the reason for the R-516
closure nor a positive-rematching operation.

In particular, R-516 gives the scalar quadratic endpoint `K_d->0`.  The
combination of that scalar convergence with (0.4) yields no contradiction:
`K_d` is not the protected-arm quadratic form, and a nonzero positive
operator may vanish on the tested moving sector.  A finite conditional-
square Markov example in Section 7 makes this separation exact.

---

## 1. Base reflection positivity

Assume every proper coordinate marginal of `lambda` is product.  R-425
gives, simultaneously for every proper `I subsetneq [t]`,

```text
(pi_I)_*kappa_x=mu^I                 for a.e. x.       (1.1)
```

Consequently both complete arm marginals of `rho` are `mu^t`, every
proper individual-coordinate marginal is product, and arm exchange is a
measure symmetry.  Define the arm correlation operator

```text
P_0:L2(mu^t)->L2(mu^t),
<F,P_0G>=int conjugate(F(y^0))G(y^1)drho.             (1.2)
```

By (0.2),

```text
P_0=Q^*Q,
P_0=P_0^*,                 0<=P_0<=I,
P_0 1=1.                                                (1.3)
```

The inequality `P_0<=I` is conditional-expectation contractivity.  If
bounded centered individual tests `f_1,...,f_t` are chosen and

```text
F=product_(i=1)^t f_i,
```

then the amplified full-top coefficient is exactly

```text
rho(conjugate(F) tensor F)=||QF||_2^2.                (1.4)
```

Nonproductness of `lambda` permits a choice for which (1.4) is strictly
positive.  Formula (1.3), rather than only this one scalar, is what can be
transported through the hierarchy.

---

## 2. The protected innermost reflection plane propagates

Use the amplified role set

```text
A={0,1} times [t],                   |A|=R=2t,         (2.1)
```

and let `tau(epsilon,i)=(1-epsilon,i)`.  Let `p(m)` be the single
separated `R`-row selected by the R-425 diagonal and let

```text
eta_0=mu,
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d                 (2.2)
```

be its literal ordered hierarchy.  A point of the depth-`d+1` space,
grouped by its oldest innermost label, is

```text
z=(z_(epsilon,i))_((epsilon,i) in A),
z_(epsilon,i) in Omega_d.                             (2.3)
```

Every proper family of these `R` innermost slabs has product law.  In
particular each complete `t`-slab arm has marginal

```text
nu_d=eta_d^(tensor t).                                (2.4)
```

Let `P_d^arm` be the arm correlation operator of `eta_(d+1)` on
`L2(nu_d)`.

### Theorem 2.1 (ordered all-depth reflection positivity)

For every `d>=0`,

```text
(Theta_d)_*eta_(d+1)=eta_(d+1),
P_d^arm=(P_d^arm)^*,
0<=P_d^arm<=I.                                       (2.5)
```

Equivalently, for every bounded `F on Omega_d^t`,

```text
int conjugate(F(z_(0,*)))F(z_(1,*))deta_(d+1)(z)>=0. (2.6)
```

Here `Theta_d` exchanges the two complete families of oldest innermost
slabs.

#### Proof

The case `d=0` is (1.3).  R-151's orientation ledger says that one finite
outer graph step acts separately and identically on every innermost slab:

```text
(z_(epsilon,i)) ->
 (Phi_m z_(epsilon,i))_((epsilon,i) in A),            (2.7)
```

where `Phi_m=Gamma_m^(d-1)` is a deterministic map from `Omega_(d-1)` to
`Omega_d`.  Suppose (2.6) holds at depth `d-1`.  At the finite stage in
(2.7), its reflected quadratic form at a bounded continuous target `F`
is

```text
int conjugate(F(Phi_m^(tensor t)z_(0,*)))
              F(Phi_m^(tensor t)z_(1,*))deta_d(z)
 >=0.                                                (2.8)
```

The finite pushforward also commutes literally with `Theta_d`.  Taking
the one prescribed outer weak limit preserves both the nonnegative scalar
in (2.8) and the exchange identity.  Density extends the result from
bounded continuous tests to `L2`.  The marginals (2.4) make the resulting
correlation operator Markov and contractive.  This proves (2.5)--(2.6).
QED.

Only one limit was taken in the induction step.  No relative product of a
weak limit was formed, and the two R-425 replica indices were not moved
past any hierarchy index.

---

## 3. The first stronger reflection statement is unlicensed

Theorem 2.1 concerns the oldest innermost label.  It does not say that the
newest outer label may also be reflected.  The distinction appears at
depth two.

For a bounded grid test write

```text
I_(m,n)(f)=int product_(a,b in A)
 f_(a,b)(T^(p_a(m)+p_b(n))x)dmu(x).                  (3.1)
```

With the hierarchy convention of (2.2), the physical depth-two value is

```text
L_12(f)=lim_n lim_m I_(m,n)(f).                      (3.2)
```

For each fixed `n`, base arm reflection in the `m`-row proves

```text
L_12((f_(tau a,b))_(a,b))=L_12(f).                  (3.3)
```

This is exactly the `d=1` instance of Theorem 2.1.  Applying base
reflection to the outer `b`-row instead controls

```text
lim_m lim_n I_(m,n)(f),                              (3.4)
```

and would yield outer reflection for (3.2) only after asserting

```text
lim_n lim_m I_(m,n)(f)=lim_m lim_n I_(m,n)(f).       (3.5)
```

Equation (3.5) is the missing filtered double-limit interchange.  The
inner test in the second limit moves with the first row parameter, so
qualitative mixing gives no uniform estimate.  The elementary WOT warning
`U^n->0` but `U^(-n)U^n=I` is the corresponding operator obstruction.

Thus the exact propagation ledger is

```text
oldest innermost arm plane:       proved at every depth,
new outer arm plane:              already unproved at depth two,
independent swaps on all d axes:  not available.     (3.6)
```

---

## 4. Exact pair-sector consequence

Fix depth `d`, put

```text
W_d=[R]^d,
N=R^d,
E_d=binom(W_d,2),
M=|E_d|.                                               (4.1)
```

Let `k_e=K_e xi` be the normalized physical pair vector in the block
indexed by `e`.  The pair-block construction makes `(k_e)_(e in E_d)` an
orthonormal family.  For an arm multi-index

```text
bold e=(e_1,...,e_t) in E_d^t
```

put

```text
v_(bold e)=k_(e_1) tensor ... tensor k_(e_t).         (4.2)
```

Define the arm matrix

```text
G_d(bold e,bold f)
 =int product_(i=1)^t k_(e_i)(z_(0,i))
       product_(i=1)^t k_(f_i)(z_(1,i))deta_(d+1).   (4.3)
```

For complex payloads the first product is conjugated.  Theorem 2.1 gives
the exact compression identity

```text
G_d=[<v_e,P_d^arm v_f>]_(e,f),
G_d=G_d^*,                       0<=G_d<=I.           (4.4)
```

This is the positive `t`-versus-`t` flattening of the same order-`R`
coefficient tensor whose one-role flattening is R-505's `B_(d,a)`.

There is also an exact compatibility between the flattenings.  Regard
`G_d` as an order-`2t` tensor and flatten one first-arm role `j` against
the other `2t-1` roles.  If this matrix is `B_j`, then

```text
B_j^*B_j=Tr_([t] minus {j})(G_dG_d^*)
         =Tr_([t] minus {j})(G_d^2).                 (4.5)
```

The same formula holds for a second-arm target.  Every physical rerooted
cochannel is a contraction, so

```text
Tr_([t] minus {j})(G_d^2)<=I_M,
||G_d||_(S_2)^2<=M.                                  (4.6)
```

The last line is precisely the R-505 Hilbert--Schmidt budget, now
supplemented by positivity of a different flattening.  Equations
(4.4)--(4.6) are the complete unconditional payoff from the amplified
two-arm structure on the pair sector.

---

## 5. Why the one-collision mask is not in the positive cone

Let `mathcal S` be any nonempty arm-symmetric mask supported on the first
collision shell.  In arm indices it has

```text
mathcal S_(e,e)=0,
mathcal S_(e,f)!=0                  for some e!=f.    (5.1)
```

The principal block on `{e,f}` is

```text
[[0,z],[conjugate(z),0]],                            (5.2)
```

with eigenvalues `+-|z|`.  Hence the mask is indefinite.  Arm exchange
makes it self-adjoint; it does not make it positive.  Entrywise
multiplication by such a mask need not preserve (4.4).

This is exactly the type of the late R-505/R-506 selectors.  The
exact-kernel restriction is a signed Moebius sum of equality masks, and an
all-two letter realigns the current occurrence matching.  Neither
operation is a positive compression in the fixed arm flattening.  Thus

```text
G_d>=0   does not imply   mathcal S Schur G_d>=0.     (5.3)
```

The scalar two-state quotient in R-505 already records the same boundary:
its nonconstant all-two eigenvalue is `-1/(2R-2)`.  A positive Gram
operator may put spectral mass on either sign sector of an indefinite
selector.

### 5.1 A reflection-positive Hall-scale tensor stress

The failure is not only a `2 by 2` observation.  The following abstract
stress retains all the norm constraints in (4.4)--(4.6).

Fix even `R=2t>=6`, let `V=[N]`,

```text
H_N=ell_2(binom(V,2)),       M=binom(N,2),
K_N=H_N^(tensor t),          D=M^t.                  (5.4)
```

Let `A_N` be the ordered `t`-tuples of mutually disjoint edges.  Let
`S_N` consist of ordered pairs `(e,f) in A_N^2` whose endpoint sets meet
in exactly one vertex.  Then

```text
|A_N|=(N)_R/2^t,
Delta_N=R^2 (N-R)_(R-1)/2^t,
|S_N|=|A_N|Delta_N.                                  (5.5)
```

Here `Delta_N` is the degree: choose the common vertex in `R` ways, the
other `R-1` vertices, and a labeled matching of the new `R`-set.

### Proposition 5.1 (PSD masked-collision stress)

For every fixed `t>=3` and all sufficiently large `N`, there are a real
orthogonal projection `P_N on K_N` and a real symmetric mask `W_N` such
that

```text
rank P_N<=M/64,
0<=P_N<=I,
Tr_(all but j)P_N<=I       for every 1<=j<=t,        (5.6)

|W_N(e,f)|<=1,
supp W_N subset S_N,
N^(-R)|Tr(P_NW_N)|>=c_R>0.                           (5.7)
```

Consequently every one-role flattening of the order-`2t` tensor `P_N` is
a contraction, `||P_N||_(S_2)^2<=M`, and yet its normalized bounded
one-collision masked sum does not vanish.

#### Proof

Take a Haar-random rank

```text
m=floor(M/64)                                        (5.8)
```

orthogonal projection `P` on the real `D`-space `K_N`.  Haar invariance
gives

```text
E Tr_(all but j)P=(m/M)I_M.                          (5.9)
```

Writing the projection as a normalized Gaussian Stiefel matrix, a
one-quarter net in `S^(M-1)` followed by the chi-square bound for its
`M^(t-1)`-dimensional fibers gives, for a universal `c>0`,

```text
Pr{max_j ||Tr_(all but j)P-(m/M)I||>1/4}
 <=2t exp(-c M^(t-2)).                               (5.10)
```

Thus (5.6) holds with probability tending to one.  Notice that the
restriction `t>=3`, automatically satisfied by amplified `R>=6`, is what
makes the net cost subcritical.

For two distinct coordinate vectors `a,b in K_N`, the exact second Haar
moment is

```text
E P_(a,b)^2
 =m(D-m)/[D(D-1)(D+2)].                              (5.11)
```

The fourth orthogonal-Weingarten expansion is at most fifteen times the
square of (5.11).  Interpolation therefore gives

```text
E|P_(a,b)|
 >=(E P_(a,b)^2)^(3/2)/(E P_(a,b)^4)^(1/2)
 >=sqrt(m)/(2sqrt(15)D)                              (5.12)
```

for all large `N`.  Equations (5.5), (5.12), and `D=M^t` imply

```text
E sum_((e,f) in S_N)|P_(e,f)|
 >=c'_R N^R.                                        (5.13)
```

The exceptional probability in (5.10) is exponentially small, whereas
the sum in (5.13) is polynomially bounded.  Hence some projection
satisfies both (5.6) and at least half of (5.13).  Fix it and put

```text
W_N(e,f)=1_((e,f) in S_N) sign(P_N(e,f)).            (5.14)
```

The shell and the projection are symmetric, so `W_N` is symmetric, and

```text
Tr(P_NW_N)=sum_((e,f) in S_N)|P_N(e,f)|.             (5.15)
```

This proves (5.7).  Finally, flattening the tensor `P_N` at role `j`
gives a matrix `B_j` with

```text
B_j^*B_j=Tr_(all but j)(P_N^2)
         =Tr_(all but j)P_N<=I,                      (5.16)
```

and `||P_N||_(S_2)^2=rank P_N<=M`.  QED.

Proposition 5.1 is the reflection-positive analogue of the R-505 Hall
stress.  It is deliberately an operator implication stress.  Its mask is
not asserted to be the exact physical `HA` mask, its projection is not
asserted to be a conditional expectation of a probability joining, and
there is no projectively compatible one-`T` hierarchy behind it.  Its
force is exact: positivity of the arm flattening, all target contraction
budgets, and membership in `v=2R-1` do not control an arbitrary bounded
history mask.

---

## 6. Repeated lifts do not accumulate guaranteed swaps

Suppose a PI law of arity `r_n` has a guaranteed role-symmetry group
`G_n`, choose an anchor `a_n`, and apply R-425.  The next role set is

```text
{0,1} times ([r_n] minus {a_n}),
r_(n+1)=2(r_n-1).                                    (6.1)
```

The universally inherited symmetries are

```text
<new arm swap> times Stab_(G_n)(a_n).                (6.2)
```

For the first conditional square, the guaranteed group is generated by
a fixed-point-free arm swap.  Its stabilizer at every role is trivial.
Therefore the second application is guaranteed only its **new** arm swap,
not the old one.  Inductively, absent extra accidental symmetries of the
input joining, every output has one guaranteed `C_2`, not `C_2^n`.

The arities still obey

```text
r_n=2^n(r_0-2)+2,                                    (6.3)
```

but symmetry rank does not obey the same amplification.  Moreover every
role permutation `sigma` acts on an occurrence address map `phi` by
precomposition and satisfies

```text
|ker(phi o sigma^(-1))|=|ker phi|.                   (6.4)
```

Thus even a larger accidental role group preserves `v`.  A one-collision
history is moved to another one-collision history; it never acquires a
second collision.  On the protected arm matrix its partner coefficient is
the conjugate Gram entry, not an antisymmetric negative.  Orbit summation
therefore supplies no cancellation theorem.

There is also an ordered-limit obstruction to comparing different
amplification stages.  The hierarchy of the newly amplified row
interleaves the two replica indices at each address depth.  The
conditional square of the old completed hierarchy groups two whole grids.
Identifying the two constructions would repeat (3.5) at every depth.

---

## 7. Finite positive Markov stresses and the meaning of `K_d->0`

The logical gap between a positive top Gram mode and a vanishing tested
coefficient already has a finite probability realization.  Let every
remote role carry two independent fair signs and choose centered full
tensors

```text
F(y)=product_i y_(i,1),
G(y)=product_i y_(i,2).                              (7.1)
```

Let the anchor be a fair sign `X` and, for `0<epsilon<=1`, put

```text
kappa_x(dy)=mu^t(dy)[1+epsilon xF(y)].               (7.2)
```

Every incomplete remote marginal is product.  The deleted square is the
finite Markov joining

```text
rho(dy,dz)=mu^t(dy)mu^t(dz)
            [1+epsilon^2F(y)F(z)].                  (7.3)
```

Its arm operator satisfies

```text
P F=epsilon^2F,
P G=0,                                               (7.4)
```

on the centered full sector.  Thus it has a strictly positive Gram top
coefficient and an exactly vanishing orthogonal top coefficient.  Iid
copies over `Z` give a stationary mixing diagonal joining with the same
formulas.  It is not a separated off-diagonal cluster of its Bernoulli
marginal shift, so it is an implication stress, not a counterexample to
the graph theorem.

A hard version comes from R-506 Section 6.  In its finite group law,

```text
F(Y_1,...,Y_s)=product_i chi_(v_i)(Y_i)
              =chi_(v_0)(X_0)                       (7.5)
```

almost surely.  Applying the R-425 deleted square to that law gives

```text
F(Y^0)=F(Y^1) a.s.,
rho(F tensor F)=1,                                   (7.6)
```

while all proper coordinate marginals remain product.  The construction
is a genuine finite conditional square and a positive unital Markov
channel.  Its stationary Bernoulli lift again fails exactly the one-`T`
off-diagonal graph equation.

These examples explain why the R-516 conclusion

```text
K_d->0                                               (7.7)
```

does not conflict with Theorem 2.1.  The scalar `K_d` is
`<C_dq_d,q_d^(tensor(R-1))>` for one moving flat quadratic payload.  It is
not `<F,P_d^arm F>` for the inherited full-arm witness, and it does not
determine the positive operator `P_d^arm`.  Even vanishing of a genuine
positive quadratic coefficient along moving or orthogonal vectors would
not imply that the operator is zero, as (7.4) shows.

R-515's correction therefore remains exact: `K_d->0` gives Gaussian joint
moments through degree `2R` by the stable cumulant recursion.  It does not
construct a state-preserving positive map from common words to independently
rematched words, does not give all moments in one fixed hierarchy, and
does not contradict the existence of the base PI row.

---

## 8. Independent type audit of the R-516 closure

R-516 fixes a suffix partition `pi` and chooses once a physical target role
`a=a(pi)`.  In the unique-collision case, `a` is disjoint from the
collision pair.  It then uses the already completed ordered-pair cochannel

```text
Btilde_(d,a):ell_2(W_d^2)
 ->ell_2(W_d^2)^(tensor(R-1)),
||Btilde_(d,a)||<=1.                                 (8.1)
```

The normalized one-digit masks in this fixed cut have exact trace norms

```text
unrestricted:             1,
constant on the pair:     R^(-1/2),
separating the pair:      sqrt(1-1/R).               (8.2)
```

On the base support `pi<=ker psi`, a coarser equality selector is one of:

```text
a row projection,
a column projection,
a direct sum of disjoint common-label rectangles.    (8.3)
```

All three are contractive Schur idempotents on operator and trace class.
Partition-lattice inversion therefore costs

```text
sum_(rho in Part([v]))|mu(hat 0,rho)|=v!,            (8.4)
```

with no change of target cut.  This verifies the R-516 bound

```text
||W_(d,ell,pi)||_(S_1)
 <=R v! R^(-(ell-1)/2),                              (8.5)
```

and, for one collision, its sharper separating factor from (8.2).

The protected arm cut of Sections 2--4 is `t` roles versus `t` roles;
the R-516 cut is one role versus `R-1` roles.  R-516 never identifies
them, never applies a Schur multiplier to `G_d`, and never reroots after
the multiplier is formed.  Hence there is no arm-orientation or
realignment defect in its proof.  The argument pairs one tensor-product
address mask against one completed physical cochannel, so no ordered
limits are exchanged.

Accordingly R-516 closes the physical late chamber and the complete
disjoint quadratic endpoint independently of reflection positivity.  The
abstract stress in Proposition 5.1 is not a counterexample: its arbitrary
mask need not contain the long Cartesian run of common-tail equality
digits whose nuclear norm supplies (8.5).

---

## 9. Quantifier and status audit

1. Theorem 2.1 uses ordinary weak limits and one finite outer pushforward
   at a time.  No Cesaro, ultrafilter-only, or exchanged-limit conclusion
   is substituted.
2. Reflection positivity is proved for arbitrary bounded complete-arm
   tests, not only the inherited scalar witness.
3. The protected plane is the oldest innermost role axis.  Section 3
   explicitly records the first unproved outer-plane identity.
4. Equations (4.4)--(4.6) use the same physical coefficient tensor in two
   different, correctly typed flattenings.
5. Proposition 5.1 is labeled abstract.  It proves an implication boundary
   for Gram positivity and contraction budgets, not physical nondecay.
6. The repeated-lift audit concerns symmetries guaranteed for every PI
   input.  Additional accidental symmetries are not denied, but (6.4)
   shows they still preserve collision multiplicity.
7. The finite Markov examples are genuine probability laws.  Their iid
   stationary lifts are rejected precisely at one-`T` graph origin.
8. The R-516 audit retains one target orientation for each fixed
   partition and confirms its Schur and nuclear types independently.

**Status.**  Completed exact all-depth protected-arm reflection theorem,
PSD/partial-trace pair flattening, repeated-lift symmetry audit, abstract
reflection-positive Hall stress, finite Markov noncontradiction, and
independent support of the R-516 late-collision nuclear closure.
