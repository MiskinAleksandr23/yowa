# R-440: the Ellis/Fubini square, synchronized dilation, and the cochannel interchange boundary

## 0. Verdict

Let `T` be mixing and suppose, at a least potentially failed order, that a
root-proper graph row has a nonproduct proper-product cluster.  The
independent Ellis square and the conditional/Bayes square of that cluster
are different typed operations.

For `r=3`, write the cluster as

```text
lambda=lim_m (Id,T^(a_m),T^(b_m))_*mu,
min(|a_m|,|b_m|,|a_m-b_m|)->infinity.                 (0.1)
```

Distinguish role zero and let

```text
C:L2(mu)->L2(mu^2),
Cf(x_1,x_2)=E_lambda(f(X_0)|X_1=x_1,X_2=x_2)          (0.2)
```

be its cochannel.  On centered functions `C` takes values in the pure
Hoeffding top sector.  If `C!=0`, then its Bayes square

```text
P=C^*C                                                     (0.3)
```

is a nonzero positive self-adjoint contraction.

The second, independently indexed application of the graph row is instead
represented on the centered cochannel fiber by

```text
Q_m=(U^(-a_m) tensor U^(-b_m))C|H:H->H tensor H.      (0.4)
```

R-427's literal directional product theorem gives

```text
Q_m ->0 in WOT on H,
```

whereas unitarity gives the exact same-index identity

```text
Q_m^*Q_m=C^*C=P!=0.                                   (0.5)
```

Thus the full typed square-zero ledger does not say `C^2=0`; that expression
is not even typed.  It says that a sequence of remote Koopman translates of
`C` is weakly null while its dagger energy stays fixed.

Synchronized dilation is a third operation.  Put

```text
tau_(mn)(f,g,h)
 =int f U^(a_m+a_n)g U^(b_m+b_n)h dmu.                (0.6)
```

Then

```text
lim_m lim_n tau_(mn)=0,
lim_n lim_m tau_(mn)=0,                               (0.7)
```

but the synchronized row is

```text
tau_(mm)=int f U^(2a_m)g U^(2b_m)h dmu.               (0.8)
```

and is not determined by (0.7).  At finite time, powers of one `T` give
the exact symmetric grid identity `tau_(mn)=tau_(nm)`.  After taking weak
limits, this yields the two Fubini values, not the diagonal value.  This is
the precise limit-order divergence.

The natural internal identities for a branching map,

```text
(C tensor I)C=(I tensor C)C,                          (0.9)

(C^* tensor I)(I tensor C)
 =CC^*
 =(I tensor C^*)(C tensor I),                        (0.10)
```

are not consequences of graph origin.  More strongly, binary noisy parity
has a nonzero pure-top `C` satisfying both (0.9) and the dagger Frobenius
law (0.10), so even postulating them does not contradict `C!=0`.  A
nonassociative Latin-square joining shows that proper-product marginals do
not imply either law.

R-151 supplies a different and genuine naturality statement across the
ordered outer-face filtration:

```text
C_dJ_d=(J_d tensor J_d)C_(d-1),
C_d^*(J_d tensor J_d)=J_dC_(d-1)^*.                   (0.11)
```

It transports `P`, iterated branching, and any associator defect; it does
not set them to zero and does not identify the two depth axes.  The actual
one-`T` finite grid is transpose-covariant, but passing from that equality
to an internal coassociativity law would exchange nested limits or require
continuity of conditional kernels/relative products.

Consequently this route does not prove order descent.  A sufficient new
theorem would have to identify the synchronized diagonal with the Fubini
square for graph-origin rows, or provide a reduced dagger representation in
which (0.5) can be passed to the limit.  Both are exactly theorem-strength
forms of the missing synchronized-square continuity.

---

## 1. The typed cochannel ledger at `r=3`

Put

```text
calH=L2(mu),             H=L2_0(mu),
U^n f=f o T^n.                                           (1.1)
```

Every pair marginal of `lambda` is `mu^2`.  Hence the conditional
expectation in (0.2) is a well-defined positive unital contraction

```text
C:calH->calH tensor calH.                              (1.2)
```

Its Bayes adjoint is the forward conditional kernel:

```text
C^*g(x_0)=E_lambda(g(X_1,X_2)|X_0=x_0).               (1.3)
```

Both maps preserve constants and integrals.  Pairwise independence gives,
for every `f in H`,

```text
(E tensor I)Cf=0,
(I tensor E)Cf=0,                                     (1.4)
```

where `E` is projection to constants.  Thus

```text
C:H->H tensor H.                                      (1.5)
```

The joining is invariant under the diagonal action, so

```text
CU=(U tensor U)C,
U^*C^*=C^*(U^* tensor U^*).                           (1.6)
```

For the other two target roles, use the canonical tensor reorderings and
write `C_1,C_2`.  All three are flattenings of one trilinear form:

```text
<C_0f_0,f_1 tensor f_2>
 =<C_1f_1,f_0 tensor f_2>
 =<C_2f_2,f_0 tensor f_1>
 =int f_0f_1f_2 dlambda.                              (1.7)
```

Equation (1.7) is a genuine parastrophic compatibility.  It is not a
coassociativity equation: the latter composes one selected flattening with
itself and introduces a new level of conditional sampling.

Finally,

```text
P=C^*C:H->H,
<Pf,f>=||Cf||_2^2.                                    (1.8)
```

Therefore

```text
C|H!=0  iff  P|H!=0.                                  (1.9)
```

This elementary positive square is the robust way to test any proposed
dagger interchange.

### 1.1 Finite Markov-kernel form

Let the base alphabet be `A`, `|A|=n`, with uniform measure.  Since the
remote pair is uniform, write

```text
k(x|y,z)=P(X_0=x|X_1=y,X_2=z).                        (1.10)
```

The proper-marginal conditions are exactly

```text
sum_x k(x|y,z)=1,
sum_z k(x|y,z)=1,
sum_y k(x|y,z)=1.                                    (1.11)
```

The first is stochasticity; the last two express the two anchor/remote
product marginals.  The operators are

```text
Cf(y,z)=sum_x k(x|y,z)f(x),                           (1.12)

C^*g(x)=n^(-1)sum_(y,z)k(x|y,z)g(y,z),               (1.13)

Pf(x)=n^(-1)sum_(y,z,x')
           k(x|y,z)k(x'|y,z)f(x').                   (1.14)
```

The transition matrix in (1.14) is symmetric and stochastic.  It is zero
on `H` only when every posterior in (1.10) is uniform, equivalently when
`lambda=mu^3`.

---

## 2. What the independent Ellis square means for `C`

Let `B_t` be the root action on three-fold joinings:

```text
B_(t_0,t_1,t_2)eta
 =((T^t_0) tensor (T^t_1) tensor (T^t_2))_*eta.       (2.1)
```

If `eta` has product remote marginal and cochannel `C_eta`, then the
cochannel after this action is

```text
C_(B_t eta)
 =(U^(-t_1) tensor U^(-t_2)) C_eta U^t_0.             (2.2)
```

This follows by testing against `f_1 tensor f_2`; no continuity of
conditional expectation is used.

Normalize `t_0=0` and take `t_m=(0,a_m,b_m)`.  Since `lambda` is a
proper-product joining, R-427 Lemma 4.2 gives

```text
B_(t_m)lambda ->mu^3.                                 (2.3)
```

Combining (2.2)--(2.3) gives

```text
Q_m=(U^(-a_m) tensor U^(-b_m))C ->0                  (2.4)
```

in the weak operator topology on `H->H tensor H`.

There is also a direct Hilbert proof.  For centered `f,g,h`,

```text
<Q_mf,g tensor h>
 =<Cf,U^a_m g tensor U^b_m h>.                        (2.5)
```

Elementary tensor tests and twofold mixing make the tensor on the right
weakly null in `H tensor H`; density handles an arbitrary `Cf`.

Let `p` be the corresponding directional Ellis cluster, so

```text
p Delta=lambda,
p^2 Delta=Pi.                                         (2.6)
```

The cochannel content of the second equation is (2.4).  It is not
`C^2=0`.  Indeed `C^2` has no type, while

```text
Q_m^*Q_m
 =C^*(U^a_m tensor U^b_m)
      (U^(-a_m) tensor U^(-b_m))C
 =C^*C=P                                              (2.7)
```

for every `m`.  Thus one fixed graph-origin defect produces a WOT-null
sequence with exactly constant nonzero dagger energy.

The other same-index product is

```text
Q_mQ_m^*
 =(U^(-a_m) tensor U^(-b_m))
   CC^*(U^a_m tensor U^b_m),                          (2.8)
```

and likewise need not converge strongly.  Positivity, boundedness, and
ordinary adjoints supply no product continuity in WOT.

### 2.1 A sufficient dagger-interchange theorem

Suppose a new graph-origin theorem implied, for every sequence (2.4),

```text
WOT-lim_m Q_m^*Q_m
 =(WOT-lim_m Q_m)^*(WOT-lim_m Q_m).                   (2.9)
```

Then (2.4), (2.7), and (2.9) would give `P=0`, hence `C=0` by (1.9).
This would prove the desired order step.

Equation (2.9) is not a formal property of WOT, Markov operators, or one
unitary generator.  In the present notation (2.7) is itself the exact
counterledger: if a nonzero least-order cluster exists, the relevant
sequence violates (2.9) maximally.

---

## 3. Synchronized dilation and the finite-time equality

For fixed bounded tests put

```text
tau_(mn)(f,g,h)
 =int f(x)g(T^(a_m+a_n)x)h(T^(b_m+b_n)x)dmu(x).       (3.1)
```

First send `n` to the cluster row while `m` is fixed.  By (0.1)--(0.2),

```text
lim_n tau_(mn)(f,g,h)
 =<Cf,U^a_m g tensor U^b_m h>
 =<Q_mf,g tensor h>.                                  (3.2)
```

Then (2.4) gives

```text
lim_m lim_n tau_(mn)=0.                               (3.3)
```

The reversed order has the same value.  This is the scalar form of
`p^2=c_Pi`.

The synchronized dilation retains one index:

```text
tau_(mm)(f,g,h)
 =int f U^(2a_m)g U^(2b_m)h dmu.                      (3.4)
```

After a subnet, let its joining cluster have cochannel `C_[2]`.  Then

```text
<C_[2]f,g tensor h>=lim_m tau_(mm)(f,g,h).            (3.5)
```

Equations (3.3) and (3.5) are not linked by an iterated-limit theorem.

### 3.1 The complete finite grid

Define the graph map

```text
Gamma_m x=(T^t_i(m)x)_(i=0,1,2),
t(m)=(0,a_m,b_m).                                     (3.6)
```

Apply one row coordinatewise to another.  The resulting `3 by 3` grid is

```text
Gamma_m^(times 3) Gamma_n x
 =(T^(t_i(m)+t_j(n))x)_(i,j).                         (3.7)
```

If `sigma(i,j)=(j,i)`, commutativity of powers of one `T` gives the exact
finite-time identity

```text
Gamma_m^(times 3) Gamma_n
 =sigma Gamma_n^(times 3) Gamma_m.                    (3.8)
```

Let `delta` select the diagonal cells `(0,0),(1,1),(2,2)`.  Then

```text
delta Gamma_m^(times 3)Gamma_n
 =(Id,T^(a_m+a_n),T^(b_m+b_n)),                       (3.9)
```

so (3.8) implies `tau_(mn)=tau_(nm)`.  The independent Ellis square takes
two nested limits of (3.9).  The synchronized square restricts (3.9) to
`n=m` before taking a limit.  Symmetry of a bounded matrix does not identify
its Fubini limit with its diagonal limit; `1_(m=n)` is the elementary
stress.

Thus the genuine one-`T` interchange is (3.8).  The unsupported step would
be

```text
lim_m delta_*eta_(m,m)
 =lim_m lim_n delta_*eta_(m,n),                       (3.10)
```

or an equivalent continuity theorem for diagonal evaluation.

### 3.2 Recovering the original bad row from a half row

For ordered adjacent gaps, pass to one parity vector and write

```text
g_m=2h_m+e.                                           (3.11)
```

Let `D` send adjacent gaps to absolute times and let `p_h` be an Ellis
cluster of the half rows `Dh_m`.  If `C_sync` is the synchronized
cochannel along `2Dh_m`, while the original joining has cochannel `C`, then

```text
C=(tensor_(j=1)^2 U^(-(De)_j)) C_sync.                (3.12)
```

The fixed tensor unitary in (3.12) preserves nonzeroness.  On the other
hand,

```text
p_h^2=c_Pi.                                           (3.13)
```

Therefore a diagonal/Fubini identity for this half row would force
`C_sync=0` and hence `C=0`.  Notice that `p_hDelta` itself may already be
product.  Its internal cochannel can therefore contain no information
about the synchronized defect.  This is another reason why coassociativity
of the first-coordinate cochannel of `p_h` cannot replace (3.10).

### 3.3 The R-432 all-power tower in cochannel types

For a quotient row `h_m^[q]`, R-432 retains in one compact object

```text
p_(q,n)=lim_m A_(nD h_m^[q]),             n>=1.       (3.14)
```

The independent product law is an equality of maps on the graphical hull:

```text
p_(q,n)p_(q',n)=c_Pi.                                 (3.15)
```

If `K_(q',n)` denotes the cochannel of the joining
`p_(q',n)Delta`, then evaluating (3.15) at `Delta` says that the cochannel
obtained after applying the first Ellis map to that joining is zero.  It
does **not** say

```text
K_(q,n)^*K_(q',n)=0                                   (3.16)
```

or any other Hilbert composition of the two flattenings.

The synchronized dilation is coordinate selection in the all-power tower:

```text
delta_q(pbar_q)_1=p_(q,q).                            (3.17)
```

After the fixed residue correction, `p_(q,q)Delta` has the original bad
cochannel.  There is no current map from `K_(q,1)` to the cochannel of
`p_(q,q)Delta`; indeed `K_(q,1)` may be zero.  Retaining all coordinates
separately is exactly how R-432 avoids the ill-typed identification of
algebraic powers with synchronized powers.

---

## 4. Candidate internal branching identities

Since all three roles have the same marginal, the following compositions
are type-correct:

```text
B(C)=(C tensor C)C:calH->calH^(tensor 4),             (4.1)

L(C)=(C tensor I)C:calH->calH^(tensor 3),
R(C)=(I tensor C)C:calH->calH^(tensor 3).             (4.2)
```

The usual coassociativity equation is `L(C)=R(C)`.  With the Bayes adjoint,
the dagger Frobenius candidates are

```text
(C^* tensor I)(I tensor C)
 =CC^*
 =(I tensor C^*)(C tensor I)                         (4.3)
```

on `calH tensor calH`.  The special law would be

```text
C^*C=I.                                               (4.4)
```

None of (4.2)--(4.4) follows from (1.4), (1.6), or (1.7).

The reason is probabilistic as well as algebraic.  The forward kernel
`C^*` samples the remote pair conditionally on an anchor.  Composing it at
two vertices creates a conditionally independent Markov tree.  The
finite grid (3.7) instead puts every cell on the same orbit of one source
point.  Shared-source grid composition and fresh-branch kernel composition
are different couplings.

At finite graph time the remote marginal is the singular graph law

```text
(T^a,T^b)_*mu,                                        (4.5)
```

not `mu^2`.  Its deterministic conditional pullback is a unitary between
`L2(mu)` and `L2((T^a,T^b)_*mu)`, but it is not an operator
`L2(mu)->L2(mu^2)`.  Identifying all finite graph cochannels with one fixed
product Hilbert space is therefore a domain error.  That fixed product
space appears only after the proper marginal has converged.

Likewise, conditional kernels and relative products are nonlinear in a
joining and are not weakly continuous.  Passing (3.8) through conditional
expectations to obtain (4.2) or (4.3) would add precisely such a continuity
theorem.

### 4.1 What would actually force vanishing

Coassociativity alone does not force `C=0`.  Even coassociativity together
with the full dagger Frobenius law does not.  The typed positive statement
that would force vanishing is an identification of the independent Ellis
square with the Bayes square `P=C^*C`, or equivalently a reduced dagger
interchange such as (2.9).  Since the independent square is product on the
centered sector, that identification would give

```text
C^*C=0  implies C=0.                                  (4.6)
```

No current graph, face, or rerooting identity makes that identification.

---

## 5. Finite-kernel and positivity stresses

### 5.1 XOR and noisy parity satisfy the strongest naive identities

Let `A={-1,+1}`, let `chi(x)=x`, and put

```text
k_rho(x|y,z)=2^(-1)(1+rho xyz),       |rho|<=1.       (5.1)
```

This is the binary noisy-parity joining.  Every pair marginal is product,
and

```text
C1=1 tensor 1,
Cchi=rho chi tensor chi,                              (5.2)

C^*(chi tensor chi)=rho chi,
C^*(chi tensor 1)=C^*(1 tensor chi)=0.               (5.3)
```

On the Walsh basis, direct substitution gives

```text
(C tensor I)C=(I tensor C)C,                          (5.4)

(C^* tensor I)(I tensor C)
 =CC^*
 =(I tensor C^*)(C tensor I),                        (5.5)

C^*C chi=rho^2 chi,
(C tensor C)C chi=rho^3 chi^(tensor 4).              (5.6)
```

For `rho=1`, this is hard XOR and `C^*C=I`.  For every `rho!=0`, it is a
nonzero positive pure-top cochannel satisfying coassociativity and the
dagger Frobenius law.  Hence those identities, even together, cannot be
the desired contradiction.

### 5.2 A nonassociative Latin joining violates coassociativity

Let `A=Z/3Z`, take `Y,Z` independent uniform, and put

```text
X=Y-Z.                                                (5.7)
```

Every pair among `(X,Y,Z)` is independent, and the cochannel is the
positive unital isometry

```text
Cf(y,z)=f(y-z).                                       (5.8)
```

But

```text
((C tensor I)Cf)(x,y,z)=f((x-y)-z),
((I tensor C)Cf)(x,y,z)=f(x-(y-z)),                  (5.9)
```

which are not equal.  For example, a nontrivial character distinguishes
them.  The dagger Frobenius law also fails: in the standard delta basis,
the first expression in (4.3) and `CC^*`, applied to `1_((0,1))` and
evaluated at `(0,1)`, differ by `1/3`.

Thus proper-product privacy does not secretly contain an associative or
Frobenius algebra.

### 5.3 A positive stochastic square-zero map need not be zero

Let `Pi` be the `4 by 4` matrix all of whose entries are `1/4`, and put

```text
K=
[ 1/2  1/2  0    0   ]
[ 0    0    1/2  1/2 ]
[ 1/4  1/4  1/4  1/4 ]
[ 1/4  1/4  1/4  1/4 ].                              (5.10)
```

The matrix is positive, row stochastic, and column stochastic, and a
direct multiplication gives

```text
K^2=Pi.                                               (5.11)
```

On the centered subspace, `N=K-Pi` is nonzero and

```text
N^2=0,                  N^*N!=0.                      (5.12)
```

This is the finite Markov analogue of a nonzero Ellis remainder whose
independent square is product.  Ordinary order positivity does not give
dagger reducedness.

### 5.4 A stationary mixing noisy-parity stress

Let `T` be the Bernoulli shift on `{+1,-1}^Z` and couple three process
copies by applying (5.1) independently at every time coordinate.  This is
a stationary proper-product joining of a mixing system.  For a Walsh
character `chi_F=product_(n in F)x_n`,

```text
Cchi_F=rho^|F| chi_F tensor chi_F.                    (5.13)
```

Consequently `C` is nonzero, `T`-equivariant, coassociative, and dagger
Frobenius.  For every separated pair `(a_m,b_m)`, the operators (0.4) are
WOT-null while

```text
Q_m^*Q_m=C^*C.                                        (5.14)
```

This stress has a genuine mixing Koopman generator and every static kernel
identity considered above.  It is not asserted to be an off-diagonal
cluster of that same `T`; supplying that singular graph tag with a
persistent defect is the original problem.

---

## 6. What the R-151 hierarchy does to branching identities

For `r=3`, R-151 gives at every depth

```text
C_d:H_d->H_d tensor H_d,
J_d:H_(d-1)->H_d,                                     (6.1)

C_dJ_d=(J_d tensor J_d)C_(d-1),
C_d^*(J_d tensor J_d)=J_dC_(d-1)^*.                   (6.2)
```

Put

```text
P_d=C_d^*C_d,
B_d=(C_d tensor C_d)C_d,                              (6.3)

D_d=(C_d tensor I)C_d-(I tensor C_d)C_d.             (6.4)
```

Iterating (6.2) gives the exact persistent-face identities

```text
P_dJ_d=J_dP_(d-1),                                    (6.5)

B_dJ_d=J_d^(tensor 4)B_(d-1),
B_d^*J_d^(tensor 4)=J_dB_(d-1)^*,                    (6.6)

D_dJ_d=J_d^(tensor 3)D_(d-1).                        (6.7)
```

Thus the dynamic forward/adjoint package transports posterior energy,
parallel branching, and the associator defect.  It does not make `P_d`,
`B_d`, or `D_d` vanish.  In particular, if the base cochannel is
noncoassociative, (6.7) embeds that defect at every depth; if it is noisy
parity, (6.5)--(6.6) transport its nonzero powers.

The cochannel `C_d` is taken across the oldest innermost slabs, while
`J_d` is the newest outer face.  Equations (6.2) express transverse
naturality of that face.  They are not an equality between the two depth
axes.  The finite `3 by 3` grid identity (3.8) becomes, after ordered
limits, one hierarchy and the transpose of the reverse-ordered hierarchy.
Identifying them would be the axis-exchange/limit-commutation theorem that
R-151 explicitly does not assume.

The stationary noisy-parity tower in R-151 Section 6 gives an exact
projective mixing model with (6.2), nonzero `P_d`, and coefficients tending
to one on new layers.  It lacks the common one-orbit graph recursion, but
it shows that privacy, positivity, equivariance, adjoints, and face
naturality do not imply the desired interchange.

---

## 7. Audit appendix: R-438 and R-442

### 7.1 R-438 complete-grid fourth law

The claimed R-438 identity passes the orientation and domain audit.  At
finite depth the uniform complete-grid average is

```text
R_(m_d)...R_(m_1)h,
R_m=r^(-1/2)sum_(i<r)U^(p_i(m)).                      (7.1)
```

All `R_m` commute because they are polynomials in one Koopman operator.
With the outer scales fixed, commutativity rewrites (7.1) as `R_(m_1)z`
for one fixed centered `z`.  The actual innermost limit may therefore use
the one-row fourth identity before any outer limit is taken.  This neither
swaps nested limits nor asks for a mixing estimate uniform in `z`.

The tensor-power regrouping used for the common statistic is also typed:
the base joining for `T^(tensor s)` is `lambda^(tensor s)`, and its ordered
hierarchy is `eta_d^(tensor s)`.  The independent statistic is then handled
role by role with a depth-uniform `L4` bound.  No full-space outer-face
orthogonality is used.

This valid restricted result does not prove (3.10).  The uniform grid sum
has a coefficient tensor invariant under every depth-axis permutation.
An arbitrary marked graph correlation, a conditional kernel, or the
diagonal cell selector in (3.9) does not have that symmetry.  R-438 repairs
the physical fourth law for this special statistic, not synchronized
square continuity of the complete graph hull.

### 7.2 R-442 persistent-word rerooting

The claimed R-442 identity also passes the typed-domain audit, assuming
the already certified all-target forward equations of R-394:

```text
C_(b,d)J_u=J_u^(tensor s)C_(b,0).                     (7.2)
```

For

```text
M_(a,v)=tensor_(i!=a)J_(v_i),                         (7.3)
```

rerooting the multilinear form at one remote role `b` puts `J_(v_b)` on
every other leg.  If another remote word differs, the exact factor

```text
J_(v_b)^*J_(v_c)=0                                    (7.4)
```

occurs on the persistent base space `H_0`.  If none differs, pairing the
remaining target leg against `V_d^perp` is zero.  Hence the output lies in
`V_d`; its persistent projections then give

```text
C_(a,d)^*M_(a,v)=0                  for v nonconstant,

C_(a,d)^*M_(a,(u,...,u))
 =J_uC_(a,0)^*.                                       (7.5)
```

No orthogonality of complete newest-outer face spaces appears, and no
ordered limit is exchanged.  The result eliminates the R-426 residual for
one-cell-per-remote-role persistent inputs.  Its direction is
independent-to-common, with the diagonal attenuation coefficient; it does
not identify the Ellis square with `C^*C` and does not construct the
missing common-to-independent positive map.

---

## 8. General arity and the exact reopen criteria

For `r=s+1`, the cochannel has type

```text
C:H->H^(tensor s).                                    (8.1)
```

For a normalized row `t_0=0`, put

```text
Q_m=(tensor_(j=1)^s U^(-t_j(m)))C.                    (8.2)
```

The proper remote marginal and twofold mixing give

```text
Q_m->0 in WOT,
Q_m^*Q_m=C^*C.                                        (8.3)
```

R-427/R-432 supply the same distinction coherently for every synchronized
integer dilation: independent powers annihilate, while the common-index
dilation may retain the original defect after a fixed residue correction.
Nothing in the all-power tower changes (8.3).

There are three genuinely sufficient reopen criteria.

1. **Diagonal/Fubini graph theorem.**  Prove (3.10), or just its rectangle
   coefficients, for the quotient half rows carrying a bad cluster.
2. **Dagger-reduced graph representation.**  Represent the directional
   Ellis ideal faithfully so that independent multiplication becomes
   operator multiplication, inversion becomes Hilbert adjoint, and the
   nonzero response energy is represented by `C^*C`.  Square-zero would
   then force zero.
3. **Strong conditional-kernel continuity.**  Prove enough convergence of
   the singular graph conditionals or their relative products to justify
   (2.9).  Ordinary weak joining convergence is insufficient.

Internal coassociativity, the dagger Frobenius law, positivity, all target
rerootings, R-151 face naturality, and all-power divisor coherence are not
substitutes for any of these criteria.

## 9. Quantifier and provenance audit

1. Every use of mixing freezes the test functions before an exponent
   escapes.  No moving-test estimate is inserted into (3.3).
2. The independent product always means two Fubini-ordered copies of the
   index.  The synchronized dilation always retains one common index.
3. Finite graph cochannels are kept on their actual singular remote graph
   spaces.  They are never silently treated as operators into `L2(mu^s)`.
4. Bayes adjoints are taken only after a limiting joining with product
   remote marginal has been fixed.
5. Role rerooting inside one innermost proper-product joining is allowed;
   permutation of chronological depth axes is not.
6. The XOR, Latin, stochastic, and stationary noisy-parity examples are
   implication stresses.  None is claimed to be a bad off-diagonal cluster
   of one fixed mixing transformation.
7. R-438's scalar complete-grid commutation and R-442's persistent-word
   vanishing are retained in full; neither supplies diagonal evaluation on
   the complete graph hull.
8. No PID, full-space outer orthogonality, synchronized-square continuity,
   or positive common-to-independent comparison is assumed.

**Status.**  The independent Ellis square, synchronized dilation, Bayes
posterior square, internal branching compositions, and R-151 face recursion
have been separated with exact domains.  The one-`T` graph origin supplies
the finite transpose identity (3.8), but no derived coassociativity or
dagger-interchange identity connecting its diagonal limit to the Fubini
square.  Nonzero pure-top cochannels remain compatible with every currently
certified identity; no unrestricted order descent is obtained.
