# R-788: strict cofinal two-leaf graph-product gate

## 0. Status

This note states, with all quantifiers visible, a precise sufficient
infinitary lemma isolated by R-784--R-787.  It also proves that the lemma
kills every R-786 marked scalar already represented by the fixed single-`Q`
packet below.  It does **not** prove the lemma, prove that this packet
exhausts all mirror-reader sectors, or prove the universal theorem.

The informal phrase

```text
two diverging complete branches become independent
```

means decay of the covariance of their **complete conditional squares**,
with all four conditional replicas retained in one legal realization from
one fixed cofinal graph sequence.  Numerical separation of endpoint times
is part of the hypothesis ledger, but is not itself called independence.

All graph times below may be positive or negative.  Only their absolute
pairwise differences are used.

---

## 1. Fixed graph-origin data

Let `T` be an invertible mixing p.m.p. transformation of `(X,mu)`.  Fix an
integer `r>=3` and one signed graph sequence

```text
n_j=(n_(0,j),...,n_(r-1,j)) in Z^r,
min_(p!=q)|n_(p,j)-n_(q,j)| -> infinity.            (1.1)
```

After one common translation take `n_(0,j)=0` and suppose

```text
kappa_j=(id,T^(n_(1,j)),...,T^(n_(r-1,j)))_*mu
          weakly -> kappa.                          (1.2)
```

In the least-bad-order application every proper coordinate marginal of
`kappa` is product.  Choose coordinate zero as the source and put

```text
R=X^(r-1),          nu=mu^(r-1),
U_R=U^(tensor (r-1)).                               (1.3)
```

Disintegrate

```text
kappa(dz,da)=mu(dz) kappa_z(da)                    (1.4)
```

and let the fixed conditional Markov operator be

```text
Q:L2(R,nu)->L2(X,mu),
(QF)(z)=int_R F(a)kappa_z(da),
Q U_R=U Q.                                         (1.5)
```

Neither `Q`, the observables below, nor the original graph sequence may
depend on the later Cantor depth or on a selected branch.

### 1.1 The common-sequence four-replica origin certificate

Write

```text
Gamma_j(x)=(T^(n_(1,j))x,...,T^(n_(r-1,j))x).      (1.6)
```

The fourfold anchor-relative product is

```text
kappa^[4](dz,da_1,...,da_4)
 =mu(dz) product_(v=1)^4 kappa_z(da_v).             (1.7)
```

The required graph-origin tag is that (1.7) is retained through one legal
nested/diagonal selection of four rows of the **same** sequence `(Gamma_j)`:

```text
(x,Gamma_(j_(1,l))(x),...,Gamma_(j_(4,l))(x))_*mu
       weakly -> kappa^[4],                         (1.8)
```

with every pair of noncommon physical graph times in (1.8) tending apart.
The order of the nested choices is fixed before diagonalization.  Formula
(1.8) is an origin certificate, not permission to replace the four rows by
four unrelated joining copies when a product or square is evaluated.

The all-order R-235 conditional-iid star theorem supplies this forward
same-anchor realization; R-237 gives its explicit triple specialization and
ordinary separated diagonalization.  More precisely, all `4(r-1)+1` times
consisting of the common anchor and the four remote rows are pairwise
separated.  This is a certificate for every fixed finite replica catalogue,
not uniform convergence on the moving Cantor leaf tests below.  The missing
lemma must use the certificate before splitting the four rows into separate
WOT limits.

For the moving leaves the licensed quantifier order is triangular.  First
fix `d` and the finite `(x,y)` and polarized tensor catalogue occurring in
(5.3).  Then choose four nested indices from the same original sequence so
late that all those moments approximate `kappa^[4]` within a prescribed
`delta_d->0`.  At the same choices require, term by term, pairwise
separation of the actual times

```text
0,
n_(p,j_(1,d))+x,       n_(p,j_(1,d))+C_d-x,
n_(p,j_(2,d))+x,       n_(p,j_(2,d))+C_d-x,
n_(p,j_(3,d))+y,       n_(p,j_(3,d))+C_d-y,
n_(p,j_(4,d))+y,       n_(p,j_(4,d))+C_d-y,        (1.9)
```

for `1<=p<r`, after identical repeated labels inside one tensor monomial
are grouped.  This simultaneous finite request is legal: after `d` is
fixed, all endpoint offsets are finite, while every within-row difference
and every new row time escapes; the R-235/R-237 diagonalization may impose
an avoidance margin larger than `2C_d+d`.  What is not licensed is choosing
one graph stage first and then asking it to control all later depths, or
deducing a uniform moving-test WOT estimate from (1.8).

---

## 2. One fixed Cantor leaf packet

Put

```text
C_d=sum_(j=0)^(d-1)3^j,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
W_(d-1)={sum_(j=0)^(d-2)omega_j3^j:omega_j in {0,1}},
N_d=|W_(d-1)|=2^(d-1).                              (2.1)
```

Fix once and for all a bounded symmetric finite-projective tensor

```text
xi in L_infinity(R) tensor_alg L_infinity(R).      (2.2)
```

For `x in W_(d-1)` define the complete physical leaf input

```text
A_(d,x)^xi
 =Delta^*(U_R^x tensor U_R^(C_d-x))xi,             (2.3)
```

where `Delta^*(f tensor g)=fg`, extended linearly.  No summand or
coefficient of `xi` may depend on `(d,x)`.

Let

```text
S(q)=|q|^2-int_X|q|^2dmu,
Y_(d,x)=S(Q A_(d,x)^xi) in L2_0(mu),
b_d=N_d^(-1)sum_(x in W_(d-1))Y_(d,x).             (2.4)
```

Boundedness of `xi` and the Markov `L_infinity` contraction give one
depth-independent `L_infinity`, hence `L2`, bound for all `Y_(d,x)`.

Equivalently, on `Omega={0,1}^N` with fair product law, set

```text
x_d(omega)=sum_(j=0)^(d-2)omega_j3^j,
Y_d(omega)=Y_(d,x_d(omega)),
b_d=E_Omega Y_d.                                   (2.5)
```

For independent paths `omega,eta`, the four endpoint times

```text
x_d(omega), C_d-x_d(omega),
x_d(eta),   C_d-x_d(eta)                            (2.6)
```

are pairwise separated almost surely.  This is an arithmetic consequence
of balanced-ternary dominance.  It does not yet control the grouped
conditional-square covariance below.

---

## 3. The strict lemma

For two leaves define

```text
mathcal C_d(x,y)=<Y_(d,x),Y_(d,y)>_(L2(mu)).        (3.1)
```

The natural strong formulation is the following.

### `G_cofinal-two-leaf-square-product` (strong form)

For every choice of the fixed data in Sections 1--2 which comes from the
least-bad-order graph compiler and satisfies the common-sequence origin
certificate (1.8),

```text
E_(omega,eta)|mathcal C_d(x_d(omega),x_d(eta))|
       ->0.                                        (3.2)
```

Here the expectation is over two independent Cantor paths only.  The
inner product in (3.1) is still evaluated in the one common source space
and, when spatialized, through the one common four-replica graph compiler.

Because the covariances are uniformly bounded, (3.2) is equivalent to
convergence of `mathcal C_d` to zero in Cantor-pair probability plus uniform
integrability.  The still stronger almost-sure assertion after no thinning
is not needed.

### Minimal averaged form

The exact conclusion needed by the proof is only

```text
E_(omega,eta)mathcal C_d(x_d(omega),x_d(eta)) ->0. (3.3)
```

Indeed

```text
E_(omega,eta)mathcal C_d
 =<E_omega Y_d,E_eta Y_d>
 =||b_d||_2^2.                                    (3.4)
```

Thus (3.3) is exactly `||b_d||_2->0`.  The strong form (3.2) implies
(3.3), but absolute covariance decay is stronger than logically necessary.
It is the clean meaning of asymptotic two-branch square independence.

---

## 4. Why this closes the current residual

Let `m in L2_0(mu)` be the one fixed inherited mark.  The midpoint identity
from R-786 uses the unrerooted response

```text
H_d(xi):=U^(-M_d)b_d.
```

It is therefore

```text
<U^(-M_d)m,H_d(xi)>=<m,b_d>.                       (4.1)
```

If either (3.2) or the minimal statement (3.3) holds, then by (3.4)

```text
|<U^(-M_d)m,H_d(xi)>|
 =|<m,b_d>|
 <=||m||_2||b_d||_2 ->0.                          (4.2)
```

This contradicts a persistent nonzero singleton/midpoint scalar once the
least-bad-order reduction has represented that scalar by the fixed data of
Sections 1--2.  The finite-projective definition (2.3) keeps all cross terms
of the square already compiled into `xi`, so (4.2) does not discard its
mixed tensor summands.  It does not by itself identify two different `P/Q`
mirror readers or prove that every remaining compiler sector has the
single-`Q` form (2.3)--(2.4).

Consequently the minimal averaged lemma, proved with the exact graph-origin
typing above, closes this represented R-786 branch.  Necessity,
exhaustiveness over the other frozen mirror/reader branches, and propagation
through the full least-order induction are separate audits; this note does
not declare the universal theorem proved.

---

## 5. The four-replica full-top term which must be controlled

For short notation write

```text
A_x=A_(d,x)^xi,       q_x(z)=int A_x(a)kappa_z(da),
alpha_x=int|q_x|^2dmu.                             (5.1)
```

Then

```text
mathcal C_d(x,y)
 =int |q_x(z)|^2|q_y(z)|^2dmu(z)-alpha_x alpha_y. (5.2)
```

The first term in (5.2) is exactly

```text
int A_x(a_1)conjugate(A_x(a_2))
     A_y(a_3)conjugate(A_y(a_4))
     dkappa^[4](z,a_1,a_2,a_3,a_4).                (5.3)
```

Thus the desired decay is a statement about two complete leaves, four
conditional remote replicas and one common source anchor.  Every proper
original-coordinate marginal may be product and all four endpoint times
in (2.6) may be separated while (5.3) remains a full fiber-top moment.

The graph-origin proof must compare (5.3) with `alpha_x alpha_y` before the
four common-sequence rows in (1.8) are replaced by four separate weak
limits.  Multiplication and squaring are not WOT-continuous, so pointwise
WOT convergence of the individual graph maps does not prove (3.2) or
(3.3).

---

## 6. What is not being assumed

The strict gate does not make any of the following invalid substitutions.

1. **Arithmetic separation is not grouped productness.**  Equation (2.6)
   controls integers.  It does not make the endpoint--endpoint marginal in
   the relative square product; that marginal is another full-top
   correlation.
2. **Proper original faces are not complete branch faces.**  Each branch
   contains the whole protected remote packet.  Deleting one original role
   and separating two complete packets are different operations.
3. **One WOT limit is not its square.**  From `G_jF weakly ->QF` one cannot
   infer `|G_jF|^2 weakly ->|QF|^2`.
4. **Finite graph identities are not cofinal uniformity.**  R-785 satisfies
   every fixed finite catalogue of multiplicativity, covariance, reroot and
   cycle identities while retaining the covariance through any prescribed
   finite depth; its data change with the cutoff.
5. **Abstract compactness is not graph release.**  Weak leaf-law compactness,
   separability, Bessel amplitudes and sweeping-out all permit a common
   centered-square secret unless the fixed-payload graph origin is used.

---

## 7. Logical position

At the universal level, multiple mixing would make every separated graph
cluster product, hence `Q` would kill the centered top sector and every
`Y_(d,x)` would vanish.  Therefore the desired theorem implies the gate.

Conversely, for any branch of the frozen compiler which has already reached
the representation in Sections 1--2, the minimal gate (3.3) gives (4.2) and
contradicts its retained witness.  It is a sufficient terminal analytic
statement for that branch.  The frozen chain has not proved that it is
necessary, exhaustive over every `P/Q` mirror-reader sector, or a
characterization independent of the compiler; nor is it a proof already
available from twofold mixing.

The open problem is now the implication

```text
one fixed cofinal multiplicative same-T graph origin
+ all signed physical pairwise gaps diverge
+ all proper original faces are product

    => complete two-leaf square covariance (3.3) vanishes.   (7.1)
```

R-785 shows that no finite-depth version of the premises proves a uniform
bound.  R-786 shows that weak compactness and Cantor branching do not prove
it.  R-787 identifies a local spectral conclusion only after one assumes a
grouped endpoint product face; that grouped face is already the missing
full-top release in (7.1).

No proof of (7.1), no universal multiple-mixing theorem and no dynamical
counterexample is claimed here.
