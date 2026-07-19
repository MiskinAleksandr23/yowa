# R-174: local Fourier tags, the exact tagged-row frame, and the role-standardization boundary

## 0. Scope and outcome

Work in the homogeneous least-order binary normal form of R-141 and apply
the asymmetric threshold regularization of R-170 first.  Thus `r>=3`, the
stationary sign process `G_n` is fair and mixes through every order below
`r`, and for pairwise-separated Laurent rows

```text
p_m=sum_(i=0)^(r-1)u^(n_i(m)),
Delta_m=min_(i!=j)|n_i(m)-n_j(m)| ->infinity,
muhat(p_m)->rho!=0.                                    (0.1)
```

In addition one may suppose that

```text
c_2=muhat(1+u)=E G_0G_1!=0,
c_3=muhat(1+u+u^2)=E G_0G_1G_2!=0,                    (0.2)
```

and that every periodic translation stabilizer is trivial.  This note
tests whether the two fixed local coefficients in (0.2) can serve as
asymmetric orbit tags, standardize the role permutations in an
off-diagonal cluster joining, and thereby create either a common-target
collision or a coefficient of order below `r`.

There is a useful exact positive statement, but it stops at a sharp
threshold.

1. After taking one ordinary subsequence, every fixed Laurent perturbation
   has a simultaneous limit.  If `lambda` is the resulting `r`-fold
   off-diagonal cluster joining, then

   ```text
   lim_m muhat(p_m+sum_i u^(n_i(m))q_i)
    =product_i muhat(1+q_i)
      +lambda(product_i(chi_(1+q_i)-muhat(1+q_i))).    (0.3)
   ```

   For a perturbation in only one role, all other roles are fair, so the
   product-of-means term is zero.  The local mean of the inserted block is
   projected out exactly; what remains is a new full `r`-role centered
   response.  Nonzero local Fourier mass is therefore not multiplied into
   the bad coefficient.
2. Put

   ```text
   q_2=1+u,                 q_3=1+u+u^2.               (0.4)
   ```

   For every role `i`, the two locally perturbed full-row characters have
   inner products `c_2,c_3` with the original row character, while their
   mutual inner product is exactly zero because `q_2+q_3=u^2`.  For
   different roles their Gram entries tend to `c_a c_b`.  The complete
   limiting `2r` by `2r` Gram matrix is explicit, and projection onto its
   span gives the sharp frame inequality (3.16) below.
3. The frame forces a nonzero tagged response only above the threshold

   ```text
   |rho|>sqrt((1-c_2^2-c_3^2)/
                    (1+(r-1)(c_2^2+c_3^2))).          (0.5)
   ```

   A least-order coefficient can be attenuated arbitrarily while preserving
   all hypotheses, and R-170 can make both tags nonzero but arbitrarily
   small.  Hence (0.5) is not a universal order-reduction mechanism.
4. The two tags are a complete **exact** gauge for periodic flips: their
   translated phase fields reconstruct every bit of the flip.  They are
   not a quantitative gauge.  A period-`L` flip with one nonzero bit has
   average pair- and triple-tag discrepancies only `4|c_2|/L` and
   `6|c_3|/L`, although the corresponding full process laws are singular
   in the R-170 normal form.
5. There is an explicit stationary, `S_r`-symmetric noisy-parity joining
   whose proper role marginals are the appropriate independent products,
   whose full top moment and both local tags are nonzero, and whose two
   tagged-row responses in every role are zero.  The full joining is not
   product.  It is a static joining audit, not an alleged off-diagonal
   cluster of its all-order-mixing marginal.

Thus the tags kill the exact periodic-flip gauge, but they do not label the
roles of a cluster joining and do not replicate the bad coefficient into a
fixed-target response row.  The strongest surviving target is an
origin-sensitive theorem forcing transverse response mass beyond (0.3),
or an unbounded family of certified local tags.  Either assertion is new
order-reduction input; it is not supplied by the two coefficients in
(0.2).

---

## 1. Simultaneous local limits and the cluster joining

Write a Laurent polynomial over `F_2` as

```text
q=sum_k epsilon_k u^k,
chi_q(X)=product_(epsilon_k=1)G_k,
muhat(q)=E chi_q.                                      (1.1)
```

Addition of polynomials is symmetric difference of supports, so

```text
chi_q chi_a=chi_(q+a).                                 (1.2)
```

Let `mu` be the law of the whole process and let `lambda_m` be the law on
`(supp mu)^r` of

```text
(sigma^(n_0(m))X,...,sigma^(n_(r-1)(m))X).             (1.3)
```

After passing to one subsequence, `lambda_m` converges weakly on all
cylinders to a joining `lambda`.  Since the Laurent ring and the cylinder
algebra are countable, this one subsequence simultaneously gives ordinary
limits for every fixed finite family of Laurent perturbations used below.
It retains (0.1).

For every proper role set `J proper [r]`,

```text
(pi_J)_*lambda=mu^(tensor J).                          (1.4)
```

Indeed, for fixed cylinder functions in the roles of `J`, all their
inter-role displacements are the differences `n_i(m)-n_j(m)` plus fixed
integers.  They still escape in absolute value, and mixing of order
`|J|<r` applies.  No order, positivity, or one-sidedness of the original
times is used.

The selected top coefficient is

```text
lambda(product_i G_0(x_i))=rho.                       (1.5)
```

The joining in (1.3)--(1.5) is not called product: only its proper role
marginals have been identified.

---

## 2. Exact identities for locally perturbed rows

Fix Laurent polynomials `q_0,...,q_(r-1)` before sending `m` to infinity.
At every finite stage,

```text
p_m+sum_i u^(n_i(m))q_i
 =sum_i u^(n_i(m))(1+q_i),                             (2.1)
```

and hence

```text
muhat(p_m+sum_i u^(n_i(m))q_i)
 =int product_i chi_(1+q_i)(x_i)d lambda_m.            (2.2)
```

Put

```text
b_i=chi_(1+q_i),              delta_i=E_mu b_i.
```

Expanding `b_i=delta_i+(b_i-delta_i)`, every nonempty
proper centered sector vanishes under (1.4).  The empty and full sectors
are the only survivors.  This proves the promised identity

```text
L(q_0,...,q_(r-1))
 :=lim_m muhat(p_m+sum_i u^(n_i(m))q_i)
 =product_i delta_i
  +int product_i(b_i-delta_i)d lambda.                 (2.3)
```

This is a top-cumulant identity, not a factorization of `lambda`.

### 2.1 One locally perturbed role

If only role `i` is perturbed, take `q_j=0` for `j!=i`.  Then
`b_j=G_0` and `delta_j=0` in those roles, so

```text
L_i(q):=lim_m muhat(p_m+u^(n_i(m))q)
 =int [chi_(1+q)-muhat(1+q)](x_i)
       product_(j!=i)G_0(x_j)d lambda.                 (2.4)
```

Equivalently, define the coalition response

```text
K_i(x_i)=E_lambda(product_(j!=i)G_0(x_j)|x_i).         (2.5)
```

Then

```text
E_mu K_i=0,       ||K_i||_2<=1,
<G_0,K_i>=rho,
L_i(q)=<chi_(1+q)-muhat(1+q),K_i>.                    (2.6)
```

In particular

```text
|L_i(q)|<=sqrt(1-|muhat(1+q)|^2).                     (2.7)
```

Formula (2.4) is the exact tag-erasure identity.  A nonzero local block
mean contributes only to a proper role sector and is killed; its centered
block remains in all `r` roles and is not covered by lower-order mixing.

For the two proposed tags (0.4), (2.1) reads explicitly

```text
p_m+u^(n_i)q_2
 =sum_(j!=i)u^(n_j)+u^(n_i+1),                         (2.8)

p_m+u^(n_i)q_3
 =sum_(j!=i)u^(n_j)+u^(n_i+1)+u^(n_i+2).               (2.9)
```

Thus (2.8) is an `r`-site row with one role shifted by one.  Equation
(2.9) has `r-1` singleton roles and one fixed adjacent-pair block: it is
still a correlation of `r` pairwise-separated fixed block observables.
Neither is a lower-order coefficient.

### 2.2 The sharp one-tag scalar interval

There is also a finite-stage constraint which does not use the cluster
limit.  Put

```text
A_m=chi_(p_m),
B_(i,q,m)=chi_(u^(n_i(m))q),
s_(i,q,m)=E A_mB_(i,q,m).
```

The two signs have means `rho_m=muhat(p_m)` and
`gamma_q=muhat(q)`.  Positivity of their four joint atoms gives exactly

```text
|rho_m+gamma_q|-1
 <=s_(i,q,m)
 <=1-|rho_m-gamma_q|.                                 (2.10)
```

Consequently, along any convergent subsequence,

```text
|L_i(q)|>=(|rho|+|gamma_q|-1)_+.                      (2.11)
```

The lower bound is nontrivial only at a coefficient threshold.  Mere
nonvanishing of `gamma_q` supplies no nonzero perturbed-row response.

---

## 3. The exact two-tag collision and the complete `2r` frame

For `a in {2,3}` and every role `i`, define the unit signs

```text
R_(i,a,m)=chi_(p_m+u^(n_i(m))q_a),
s_(i,a,m)=E R_(i,a,m).                                (3.1)
```

Pass to the simultaneous subsequence of Section 1 and write

```text
s_(i,a)=lim_m s_(i,a,m),
v=(c_2,c_3),                    t=||v||_2^2.           (3.2)
```

The two tag characters satisfy pointwise

```text
chi_(q_2)chi_(q_3)=chi_(u^2)=G_2.                     (3.3)
```

Since `E G_2=0`, their joint sign law also gives

```text
|c_2|+|c_3|<=1.                                       (3.4)
```

Both coefficients are nonzero, so in particular `0<t<1`.

Let `A_m=chi_(p_m)`.  Character cancellation and stationarity give the
following identities for every `m`, with no limiting argument:

```text
<A_m,R_(i,2,m)>=c_2,
<A_m,R_(i,3,m)>=c_3,
<R_(i,2,m),R_(i,3,m)>=E G_(n_i(m)+2)=0.               (3.5)
```

For `i!=j`, twofold mixing of the two fixed local block observables gives

```text
<R_(i,a,m),R_(j,b,m)>
 =muhat(u^(n_i(m))q_a+u^(n_j(m))q_b)
 ->c_a c_b.                                           (3.6)
```

This remains true for arbitrary negative and interlaced `n_i(m)`, since
only `|n_i(m)-n_j(m)|->infinity` is used.

### 3.1 A same-role sharp inequality

For a fixed `i`, the two vectors in (3.5) are orthonormal.  Project both
`A_m` and the constant vector `1` onto their span and pass to the limit.
One obtains

```text
|rho-c_2s_(i,2)-c_3s_(i,3)|
 <=sqrt(1-t)sqrt(1-s_(i,2)^2-s_(i,3)^2).              (3.7)
```

In particular, the exact lower-order collision (3.3) does not force either
tagged coefficient to be nonzero: `s_(i,2)=s_(i,3)=0` is compatible with
`|rho|<=sqrt(1-t)`.

### 3.2 Projection onto all roles

The limiting Gram matrix `Gamma` of the `2r` vectors `R_(i,a,m)` has
`2` by `2` blocks

```text
Gamma_(ii)=I_2,
Gamma_(ij)=v v^T                  (i!=j).              (3.8)
```

Equivalently,

```text
Gamma=I_r tensor (I_2-vv^T)+J_r tensor vv^T.          (3.9)
```

It is positive definite because `t<1`.  Put

```text
D=1+(r-1)t,
bar s=(1/r)sum_i s_i,
s_i=(s_(i,2),s_(i,3)),
d_i=s_i-bar s.                                        (3.10)
```

The squared norm of the projection of the constant vector onto the tag
frame is

```text
Q(s)=s^T Gamma^(-1)s
 =r bar s^T(I_2+(r-1)vv^T)^(-1)bar s
  +sum_i d_i^T(I_2-vv^T)^(-1)d_i
 <=1.                                                 (3.11)
```

The correlation vector of `A_m` with the frame is `1_r tensor v`.  Solving
the two-dimensional common-role block gives

```text
Gamma^(-1)(1_r tensor v)
 =1_r tensor (v/D),                                   (3.12)

||Proj_R A||_2^2=rt/D,                                (3.13)

||A-Proj_R A||_2^2=(1-t)/D.                           (3.14)
```

Moreover

```text
<Proj_R A,Proj_R 1>
 =(1/D)sum_i v dot s_i
 =(r/D)v dot bar s.                                   (3.15)
```

Cauchy--Schwarz on the two orthogonal residuals now proves the complete
tag-frame inequality

```text
|rho-(r/D)v dot bar s|
 <=sqrt((1-t)/D)sqrt(1-Q(s)).                         (3.16)
```

This is the sharp Hilbert-space consequence of the complete pairwise Gram
ledger for the two local tags and the original top coefficient.  In
particular,

```text
s_i=0 for every i
        is not excluded by this frame whenever
|rho|<=kappa_(r,v):=sqrt((1-t)/D).                     (3.17)
```

Only if `|rho|>kappa_(r,v)` does (3.16) force

```text
v dot bar s!=0.                                       (3.18)
```

It still does not select one role: the matrix (3.9), the constraint
(3.16), and the conclusion (3.18) are invariant under every permutation
of `[r]`.

### 3.3 Why the threshold cannot be normalized away

Append an independent iid sign process of nonzero mean `theta` and replace
`G_n` by its product with that sign.  The new homogeneous observable is
still fair, all available mixing orders are preserved, and the top
coefficient is multiplied by `theta^r`.  Its adjacent and triple
coefficients are multiplied by `theta^2` and `theta^3`.  Alternatively, in
the R-170 threshold lift take the two positive parameters small while
avoiding the finitely many forbidden zeroes.  In either construction all
three coefficients stay nonzero and can be made arbitrarily small.

Thus no universal least-order argument can assume (0.5).  The exact frame
is a conditional large-coefficient lemma, not an induction step.

---

## 4. What the tags do and do not standardize

### 4.1 Exact periodic-flip reconstruction

Let `h` be a periodic bit configuration and `mu_h=(tau_h)_*mu`.  For every
integer `n`,

```text
E_(mu_h)chi_(u^nq_2)
 =(-1)^(h_n+h_(n+1))c_2,                              (4.1)

E_(mu_h)chi_(u^nq_3)
 =(-1)^(h_n+h_(n+1)+h_(n+2))c_3.                     (4.2)
```

Since both coefficients are nonzero, the two phase fields reconstruct
`h` pointwise:

```text
(-1)^(h_(n+2))
 ={E_(mu_h)chi_(u^nq_2)/c_2}
  {E_(mu_h)chi_(u^nq_3)/c_3}.                         (4.3)
```

In particular, equality `mu_h=mu` forces `h=0`.  This recovers the exact
trivial-stabilizer argument of R-170 in a stronger coordinate form.

It is not uniform.  Let `h^(L)` have period `L` and exactly one `1` per
period.  Among the `L` adjacent pairs, exactly two see an odd flip; among
the `L` consecutive triples, exactly three do.  Hence

```text
(1/L)sum_(n=0)^(L-1)
 |E_(mu_(h^(L)))chi_(u^nq_2)-c_2|=4|c_2|/L,           (4.4)

(1/L)sum_(n=0)^(L-1)
 |E_(mu_(h^(L)))chi_(u^nq_3)-c_3|=6|c_3|/L.           (4.5)
```

After translating `h^(L)`, it vanishes on every prescribed fixed window
once `L` is large.  Thus every finite tag test can agree exactly while the
flip is nonzero.  In the R-170 normal form `mu_(h^(L))` is nevertheless
singular to `mu` by the ergodic equal-or-singular dichotomy.  The tag field
is an exact infinite decoder, not a fixed-window or quantitatively stable
selector.

### 4.2 No origin, direction, or role label

Stationarity makes the tag vector the same at every origin.  Reflection of
the two supports is only a translate:

```text
muhat(1+u^(-1))=c_2,
muhat(1+u^(-1)+u^(-2))=c_3.                           (4.6)
```

Hence these two scalar characters do not orient positive versus negative
time either.  The word "asymmetric" in the R-170 lift refers to breaking
binary flip symmetry, not to choosing an orbit origin or direction.

Likewise, every coordinate marginal of `lambda` is the same law `mu`, so

```text
int chi_(q_a)(x_i)d lambda=c_a
                  for every i and a in {2,3}.         (4.7)
```

The map `i |->(c_2,c_3)` is constant.  Permuting the roles preserves all
local marginal tag data and the whole Gram ledger (3.8).  The only
role-dependent objects are the conditional coalition responses `K_i` in
(2.5), and probing them produces the new top-order coefficients
`s_(i,a)`.  Treating those responses as already equal to `rho`, or as
already distinct enough to label the roles, is precisely the missing
off-diagonal-origin theorem.

---

## 5. Mandatory static and noisy-parity audits

### 5.1 The three-sign Fourier audit

Let `A,B_2,B_3` be abstract signs with density relative to the uniform
law

```text
1+rho A+c_2B_2+c_3B_3.                                (5.1)
```

It is nonnegative whenever

```text
|rho|+|c_2|+|c_3|<=1.                                 (5.2)
```

Fourier orthogonality gives

```text
E A=rho,       E B_a=c_a,
E AB_2=E AB_3=E B_2B_3=0.                             (5.3)
```

Defining the singleton sign to be `B_2B_3` respects the algebraic relation
(3.3).  Thus positivity, the bad scalar, the two nonzero tag scalars, and
the exact lower-order tag collision do not force either tagged response.
Condition (5.2) loses no generality for a universal threshold argument,
because the attenuation in Section 3.3 makes all named coefficients as
small as desired.

This is only a finite moment audit.  The following process model retains
stationarity, full proper role laws, and the R-170 stabilizer property.

### 5.2 An `S_r`-symmetric stationary noisy-parity joining

For each `t in Z`, let

```text
Z_t=(Z_t^0,...,Z_t^(r-1))
```

have the sign density

```text
2^(-r)(1+theta product_i z_i),        0<|theta|<1,     (5.4)
```

and make these vectors iid in `t`.  Every proper set of role paths is a
family of independent fair Bernoulli processes, while

```text
E product_i Z_0^i=theta.                              (5.5)
```

For each role `i`, independently take one copy `L^i` of the centered
primitive Markov sign process used in R-170, with

```text
ell_2=E L_0^iL_1^i=1/5,
ell_3=E L_0^iL_1^iL_2^i=-6/25,                        (5.6)
```

and iid uniform threshold variables.  Choose `a,b>0`, `a+b<1`, and define
`Y_t^i` conditionally independently by

```text
E(Y_t^i|Z,L)=aZ_t^i+bL_t^i.                           (5.7)
```

Let `Lambda` be the joint law of the `r` resulting role processes and
`mu_Y` their common marginal.  Then:

```text
E Y_0^i=0,                                             (5.8)

E_(mu_Y)Y_0Y_1=b^2/5=:c_2^Y!=0,                       (5.9)

E_(mu_Y)Y_0Y_1Y_2=-6b^3/25=:c_3^Y!=0,                (5.10)

E_Lambda product_iY_0^i=a^r theta!=0.                 (5.11)
```

Every proper role marginal of `Lambda` is the corresponding independent
product of copies of `mu_Y`.  The full joining is not product, by (5.11).
The construction and (5.4) are invariant under every permutation of the
roles.

For every role `i`, the two tagged responses are exactly

```text
E_Lambda[Y_1^i product_(j!=i)Y_0^j]=0,                (5.12)

E_Lambda[Y_1^iY_2^i product_(j!=i)Y_0^j]=0.           (5.13)
```

Indeed, after the role-`i` time-zero sign is canceled, no time slice
contains all `r` of the `Z` roles; every surviving `Z` sector has zero
mean.  A sector using only the `L` variables factorizes from at least one
centered time-zero role, and also vanishes.  Equations (5.12)--(5.13) are
exactly the responses to `q_2,q_3` in (2.8)--(2.9).

The marginal `mu_Y` has trivial periodic translation stabilizer.  A
nonconstant periodic flip reverses some adjacent pair character and is
detected by (5.9); a constant-one flip reverses the triple character and
is detected by (5.10).  Moreover `mu_Y` mixes of all orders, since it is a
factor of a product of an iid process, the primitive Markov process, and
an iid threshold process.

Consequently `Lambda` is not asserted to be an off-diagonal cluster of
`mu_Y`: all-order mixing of `mu_Y` would make every genuinely separated
`r`-fold off-diagonal limit product, contradicting (5.11).  The model
proves exactly that proper role products, stationarity, positivity,
nonzero local tags, trivial periodic stabilizers, and `S_r`-symmetric
joining geometry do not standardize roles.  A theorem excluding it must
use the actual one-generator off-diagonal provenance.

---

## 6. Fixed-target and lower-order collision ledger

There is already one literal fixed target in Section 3: the original row
sign `A_m`.  All `2r` tagged rows satisfy

```text
<A_m,R_(i,a,m)>=c_a.                                  (6.0)
```

Thus the local tags do build a fixed-target frame, but the certified
coefficients in that frame are `c_2,c_3`, not the bad scalar
`rho=<1,A_m>`.  The desired standardization would have to transfer this
frame from target `A_m` to the constant target, whose coefficients are the
unknown responses `s_(i,a)=<1,R_(i,a)>`.  Inequality (3.16) is the exact
limit of what the complete pairwise Gram ledger says about that transfer.

The two tags do create one exact lower-order collision:

```text
R_(i,2,m)R_(i,3,m)=G_(n_i(m)+2),
E R_(i,2,m)R_(i,3,m)=0.                               (6.1)
```

This is only a family of two predictors for each fixed role, and their
means `s_(i,2),s_(i,3)` are not certified by `rho`.  Bessel therefore gives
the finite constraint (3.7), not vanishing of `rho`.  For different roles,
the product has two separated local blocks and (3.6) tends to `c_a c_b`,
not to zero.  Centering and using all roles produces exactly the finite
frame (3.16), still invariant under `S_r`.

The general sufficient statement is the following.

### Lemma 6.1 (unbounded orthogonal tag criterion)

Fix one role `i`.  Suppose that, for every fixed `N`, there are fixed
Laurent tags `a_1,...,a_N` such that

```text
muhat(a_j+a_k)=0                    (j!=k),             (6.2)

lim_m muhat(p_m+u^(n_i(m))a_j)=z_j.                    (6.3)
```

Then

```text
sum_(j=1)^N |z_j|^2<=1.                                (6.4)
```

Hence a uniform bound `|z_j|>=delta>0` for arbitrarily large `N` is
impossible.

#### Proof

The characters `chi_(p_m+u^(n_i(m))a_j)` are unit vectors.  Their pairwise
inner products are exactly `muhat(a_j+a_k)` by cancellation of the common
row.  They are therefore orthonormal under (6.2), and Bessel against the
constant vector gives (6.4).  QED.

The known tags provide only `N=2`, because `q_2+q_3=u^2` is a centered
monomial.  Neither nonvanishing coefficient in (0.2) supplies a third tag,
let alone an unbounded family satisfying both (6.2) and a lower bound in
(6.3).

There is a second obstruction to importing the certified rows of R-172.
Stationarity certifies only a common translation

```text
muhat(u^t p_m)=muhat(p_m).                             (6.5)
```

It does not certify a rolewise local change

```text
p_m |-> p_m+u^(n_i(m))q.                               (6.6)
```

The latter coefficient is exactly the new response (2.4).  Constant outer
children in an ordered sum grid preserve `rho` only as common translates;
after common-target normalization the complete rows coincide.  Nonconstant
children give transverse coefficients of the form (6.6), which (5.12)--
(5.13) show may all vanish in the static axioms.

Thus a successful local-tag standardization theorem must prove at least
one genuinely new clause:

```text
(A) an unbounded family of certified tags satisfying Lemma 6.1;

(B) a lower bound for some transverse response L_i(q) in terms of rho
    which survives arbitrary attenuation;

(C) an off-diagonal-origin rule selecting and aligning the role-dependent
    K_i while retaining one common target.                            (6.7)
```

The two scalar coefficients `c_2,c_3`, trivial periodic stabilizers, and
the exact frame identities prove none of (A)--(C).

---

## 7. Quantifier, signed-time, and provenance audit

1. The original bad row is first thinned once so that `lambda_m->lambda`
   on a countable cylinder algebra.  All fixed Laurent perturbations then
   have simultaneous ordinary limits.  No tag or observable depends on
   `m` after it is selected.
2. Every `q_i` has fixed finite support.  Once
   `Delta_m` exceeds the sum of the relevant support diameters, the local
   clusters in distinct roles are disjoint.  All formulas remain valid
   before that point by the character identity (1.2).
3. Negative and interlaced `n_i(m)` cause no change.  Laurent monomials
   encode signed shifts, and every use of mixing is through an absolute
   escaping difference.
4. The exact inner products in (3.5) and (6.1) are finite-stage identities.
   The cross-role limits in (3.6) use only ordinary twofold mixing of two
   fixed block observables.
5. Formula (2.3) uses product laws only on proper role marginals.  Neither
   `lambda` nor the noisy-parity joining `Lambda` is declared product.
6. The static laws in Section 5 are adversarial audits of the named local
   axioms.  They are not substituted for an actual separated off-diagonal
   cluster.  The exact remaining gap is explicitly classified as
   off-diagonal-origin input.
7. No finite-row affinity is promoted to equality of full laws, no moving
   tag is inserted into qualitative mixing, and no role permutation is
   identified with a periodic source flip.

---

## 8. Exact frontier

The local pair/triple coefficients of R-170 do more than merely prove
`H_d=0`: their full translated phase fields reconstruct every periodic
flip, and the two associated perturbations generate the explicit frame
(3.8)--(3.16).  This is the strongest rigorous local-tag statement.

It still cannot standardize the roles.  The tags have the same marginal
values in every role, are insensitive to orbit origin and reflection, and
their pure-top contributions are centered by (2.3).  The only exact
collision between the two known tagged rows has a zero singleton boundary,
while their two response coefficients can both vanish in the symmetric
noisy-parity model.  The finite frame yields only the large-coefficient
threshold (0.5), which arbitrary attenuation defeats.

Accordingly the proposed branch does not prove full multiple mixing.  It
reduces the missing mechanism to one precise statement: actual
one-generator off-diagonal provenance must replicate a nonzero transverse
tagged response into an unbounded fixed-target family, or otherwise force
one of (6.7).  Deriving that statement would be an order-lowering theorem;
it is not a consequence of local asymmetry or trivial translation
stabilizers alone.
