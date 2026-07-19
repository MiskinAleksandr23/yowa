# R-568: independent audit of the R-566 homogeneous Fourier square

## 0. Verdict

The main origin-preserving reduction in R-566 is correct.  If `T` first
fails mixing at order `r`, its least-order off-diagonal cluster can be
passed through a finite Cartesian/Bernoulli extension to one fixed fair
sign `Z`, used in every role, such that

```text
E product_(i<r) Z o R^(n_i(m)) ->rho>0,
E product_(n in A) Z o R^n >=0       for every finite A subset Z.   (0.1)
```

The same signed separated tuple is retained, the convergence remains an
ordinary graph-joining limit, and the product automorphism remains mixing
through every lower order already known for `T`.

All five requested ledgers have the following status.

1. `lambda times lambda` is exactly the ordinary off-diagonal cluster of
   `T times T`, after the harmless regrouping of the two copies by roles.
2. Analytic symmetrization is lawful because it is used only to form a
   symmetric real multilinear functional.  Polarization gives one fixed
   bounded real `H`; its diagonal tensor is permutation invariant, so its
   value under the symmetrized joining is exactly its value under the
   original unsymmetrized product cluster.
3. Two-sided Bernoulli rounding gives one literal fair sign/set.  Its
   correlation identity is exact for every tuple of distinct signed
   integers, before any limit.
4. A second coordinatewise product square squares every Walsh coefficient.
   It preserves one product automorphism, ordinary origin, mixing, and all
   lower mixing orders.
5. The primitive recurrence formula

   ```text
   phi_P(Pq)=rho^wt(q),       phi_P(a)=0 for a notin (P)       (0.2)
   ```

   is exact for normalized nonmonomial `P` and `0<rho<1`.  The finite
   register is primitive.  The endpoint cases and a Laurent unit require
   the qualifications recorded below.

Fourier nonnegativity does **not** imply FKG, positive association, support
monotonicity, or a Griffiths character inequality.  This failure already
occurs in literal mixing coordinatewise-square processes.  Entropy under
convolution does become more uniform, but that inequality is in the wrong
direction and supplies no quotient-length-free lower bound.  The strongest
multi-shape consequence remains the Bochner density/order-raising theorem
of R-404.  Using compatibility of all changing `P_m` inside one fixed
mixing law would be a genuinely new theorem; it is not obtained from
`phi>=0`.

R-566 is therefore a clean alternative and refinement of the R-141
homogeneous reduction, not a new order-descent mechanism.

---

## 1. Product graph origin is exact

Let

```text
Gamma_m(x)=(T^(n_0(m))x,...,T^(n_(r-1)(m))x),
lambda_m=(Gamma_m)_*mu ->lambda.                       (1.1)
```

For `S=T times T`, its graph map on `Y=X times X` is

```text
Gamma_m^S(x,x')
 =((T^(n_i(m))x,T^(n_i(m))x'))_(i<r).                 (1.2)
```

If `J:(X^r) times (X^r)->(X times X)^r` regroups the two
copies by roles, then at every finite row

```text
(Gamma_m^S)_*(mu times mu)=J_*(lambda_m times lambda_m). (1.3)
```

Product of probability measures is continuous in the joining topology:
first check products of bounded cylinder tests and then use their density.
Consequently

```text
(Gamma_m^S)_*(mu times mu) ->J_*(lambda times lambda)  (1.4)
```

along the same ordinary subsequence.  No averaged joining, independent
time copy, or external action has been introduced.  Arbitrary negative
times are unchanged.

If every proper marginal of `lambda` is `mu^I`, the corresponding marginal
of (1.4) is

```text
J_*[(mu^I) times (mu^I)]=(mu times mu)^I.              (1.5)
```

Finally, if `T` mixes at order `k`, rectangle correlations show that
`T times T` mixes at order `k`; approximation extends the statement to all
bounded tests.  This proves item (i), including its lower-order scope.

## 2. Analytic symmetrization and the return to `eta`

Put `nu=mu times mu`, `eta=J_*(lambda times lambda)`, and

```text
F_i(x,x')=f_i(x)f_i(x').                               (2.1)
```

The functions are real and centered because

```text
int F_i dnu=(int f_i dmu)^2=0.                         (2.2)
```

For a role permutation `pi`,

```text
int product_i F_i(y_i)d(pi_*eta)
 =[int product_i f_i(x_(pi(i)))dlambda]^2,             (2.3)
```

up to replacing `pi` by its inverse, which does not change the average.
Thus every summand in the symmetrized value is a real square and the
identity summand is `c^2>0`.

Let

```text
B(H_0,...,H_(r-1))
 =int product_i H_i(y_i)d(bar eta)-product_i int H_i dnu. (2.4)
```

This is a symmetric real `r`-linear form and
`B(F_0,...,F_(r-1))>0`.  Polarization can be made completely explicit.
The polynomial

```text
p(t_0,...,t_(r-1))
 =B(sum_j t_jF_j,...,sum_j t_jF_j)                    (2.5)
```

has coefficient `r! B(F_0,...,F_(r-1))` on
`t_0...t_(r-1)`, so it is not identically zero.  Choose one fixed real
vector `t` outside its zero set and put `H=sum_j t_jF_j`.  This `H` is one
bounded real function and `B(H,...,H)!=0`.

If one argument in (2.4) is constant, the two terms agree because the
corresponding proper marginal of `bar eta` is product.  Subtracting the
mean of `H` therefore leaves its diagonal `B` value unchanged.  A fixed
nonzero rescaling gives

```text
int H dnu=0,                     ||H||_infinity<=1.    (2.6)
```

Most importantly,

```text
(y_0,...,y_(r-1)) |-> product_i H(y_i)                (2.7)
```

is permutation invariant.  Hence

```text
int product_iH(y_i)deta
 =int product_iH(y_i)d(bar eta)!=0.                   (2.8)
```

The symmetrized measure is never asserted to be a graph cluster; it has
disappeared before the dynamical conclusion.  This proves item (ii).

The checker includes a nonexchangeable `F_3` Latin joining.  Six typed
permutation correlations are `-2` or `-14/3`; their product-square average
is `428/27`.  The explicit polarized choice `H=F_0+F_1+F_2` has diagonal
value `432` under both `eta` and `bar eta`.

## 3. Exact signed Bernoulli rounding

On the two-sided iid space use

```text
G(y,omega)=2 1_(omega_0<=(1+H(y))/2)-1.               (3.1)
```

Then `E(G|y)=H(y)` and `EG=0`.  For any distinct signed integers
`a_0,...,a_(s-1)`, condition on the base point `y`.  The factors use the
distinct noise coordinates `omega_(a_i)`, so

```text
E_omega product_i G(R^(a_i)(y,omega))
 =product_i H(S^(a_i)y).                              (3.2)
```

Integrating `y` proves the exact correlation identity.  Negative indices
are ordinary coordinates of `[0,1]^Z`; no one-sided convention occurs.
Separated tuples are eventually distinct, so discarding finitely many rows
is harmless.

The set `{G=1}` is one fixed measurable set of measure `1/2`, and the same
`G` is used at every role.  Proper product marginals of `eta`, together
with the independent noise coordinates, make every proper limiting sign
marginal fair product.  Fourier inversion on `{+-1}^r` therefore gives the
limiting law

```text
P(G_i=epsilon_i, i<r)
 =2^(-r)(1+gamma product_i epsilon_i),                (3.3)
```

where `gamma!=0`.  The phrase "limiting law" should be included in R-566
around its formula (3.4); finite rows need not already have pure-top law.

Products with the Bernoulli shift preserve every already known mixing
order by the same rectangle argument as in Section 1.  This proves item
(iii).

## 4. The Fourier square and what it really supplies

Take two independent copies of the rounded system and put

```text
Z_n=G_nG'_n.                                           (4.1)
```

For every finite support `A`,

```text
E product_(n in A)Z_n
 =(E product_(n in A)G_n)^2>=0.                       (4.2)
```

This is a literal convolution square of stationary process laws on the
Boolean compact group.  The new transformation is the one automorphism
`R times R`; its graph joining is the product of the two ordinary graph
joinings, exactly as in (1.3).  Product mixing preserves every lower order,
the singleton coefficient remains zero, and the bad coefficient becomes
`gamma^2>0`.  Thus item (iv) is correct.

Pointwise Fourier nonnegativity should not be renamed positive association.
It says only that the character kernel

```text
K(a,b)=phi(a+b)                                        (4.3)
```

is entrywise nonnegative; positive definiteness of this kernel already
holds for every stationary sign law, with or without (4.2).

## 5. Exact primitive recurrence scope

Normalize a Laurent polynomial by a monomial so that

```text
P=1+...+u^D,                 D>=1.                    (5.1)
```

Let iid syndrome signs `W_n` have mean `rho`, with `0<rho<1`, and solve

```text
C_(u^nP)(X)=W_n.                                      (5.2)
```

Choose the initial `D` bits uniformly.  Given a register of `D` consecutive
bits and the next syndrome, the nonzero endpoint coefficient determines
the next bit.  Because both syndrome values have positive probability,
one can prescribe the next `D` bits arbitrarily in `D` steps.  The
`D`-step transition matrix is strictly positive.  The one-step matrix is
doubly stochastic, so the uniform register law is stationary.  The process
is therefore primitive finite-state Markov and mixing of all orders.

Multiplication by nonzero `P` is injective in the Laurent domain.  A Walsh
character is constant on a syndrome fiber exactly when its polynomial is
in `(P)`.  Hence

```text
phi_P(a)=0                         if a notin (P),
phi_P(Pq)=E C_q(W)=rho^wt(q).      (5.3)
```

All coefficients are nonnegative.  The process is fair because a monomial
does not belong to the proper ideal `(P)`.  It is itself a literal Fourier
square: take the same recurrence with syndrome mean `sqrt(rho)` in two
independent copies and multiply their coordinates.  The product syndrome
has mean `rho`, and the product of two independent uniform initial
registers is uniform.

The hypotheses in this paragraph matter.  If `P` is a Laurent unit, the
coordinate need not be fair.  At `rho=1` the syndrome is deterministic and
the finite register is not a nontrivial mixing stress.  R-566 should state
"normalized nonmonomial `P` and `0<rho<1`" with formula (5.4).  Its intended
least-order application already satisfies these restrictions.

For the concrete polynomial

```text
P=1+u+u^2,
q_k=(1+u)(1+u^3+...+u^(3(k-1))),                     (5.4)
```

one has

```text
Pq_k=1+u^(3k),             wt(q_k)=2k,
phi_P(1+u^(3k))=rho^(2k)->0.                          (5.5)
```

This verifies item (v) and gives the exact binomial-weight stress.

## 6. Fourier nonnegativity is not FKG or monotonicity

### 6.1 A primitive mixing FKG countercheck

For the recurrence `P=1+u+u^2`, the first three coordinates have law

```text
P(X_0=x_0,X_1=x_1,X_2=x_2)
 =2^(-3)(1+rho x_0x_1x_2).                            (6.1)
```

Take the increasing events

```text
A={X_2=+1},
B={X_0=+1 or X_1=+1}.                                (6.2)
```

Then

```text
P(A)=1/2,
P(B)=3/4,
P(A intersection B)=(3-rho)/8<3/8=P(A)P(B).          (6.3)
```

Thus this primitive, mixing, all-orders-mixing Fourier-square process is
not even positively associated.  A fortiori, nonnegative Walsh
coefficients do not imply an FKG conclusion.

The same model rules out support-inclusion monotonicity in both directions:

```text
phi(1+u)=0<phi(1+u+u^2)=rho,
phi(P+u^3P)=rho^2<rho=phi(P).                          (6.4)
```

Adding a site can raise a coefficient, while adding one disjoint translated
block can lower it.

### 6.2 No Griffiths character inequality

There is also no universal inequality

```text
phi(a+b)>=phi(a)phi(b).                               (6.5)
```

Let `epsilon_n` be iid fair signs and define the balanced three-block
factor `G_n=g(epsilon_n,epsilon_(n+1),epsilon_(n+2))`, where `g=+1` on

```text
---, --+, -++, +++
```

and is `-1` on the other four inputs.  Exact enumeration gives

```text
EG_0=0,
E G_0G_1=1/4,
E G_0G_1G_2=1/4.                                     (6.6)
```

This is a stationary two-dependent Bernoulli factor.  For its coordinate
square `Z=GG'`, all Fourier coefficients are squares and hence nonnegative,
but with

```text
a={0,1},              b={0,1,2},
a+b={2},
```

one has

```text
phi(a)=phi(b)=1/16,
phi(a+b)=phi({2})=0<1/256.                            (6.7)
```

This countercheck also has literal one-automorphism mixing provenance.

## 7. Entropy and the R-404 boundary

There is a valid but unhelpful entropy monotonicity.  On every finite
window `F`, the Fourier-square law is a group convolution

```text
Law(Z_F)=Law(G_F)*Law(G_F).                           (7.1)
```

Convolution is a doubly stochastic averaging, so

```text
H(Z_F)>=H(G_F),
D(Law(Z_F)||Haar)<=D(Law(G_F)||Haar).                 (7.2)
```

It smooths the process at the same time that it changes the defect from
`gamma` to `gamma^2`.  It gives no lower bound on a selected remote
coefficient.

The primitive recurrence makes the limitation quantitative.  Its entropy
rate is exactly

```text
h_2((1+rho)/2),                                      (7.3)
```

because the `X` name and the iid syndrome name differ only by the finite
initial register.  This fixed entropy rate coexists with (5.5), whose
binomial endpoint coefficient decays exponentially in quotient weight.
Therefore no entropy inequality depending only on `rho`, stationarity,
mixing, and Fourier nonnegativity can pay an unbounded binomial quotient.

For supports `a_1,...,a_M` with `phi(a_j)>=rho`, Bochner positivity gives

```text
sum_(i!=j)phi(a_i+a_j)>=M^2rho^2-M.                   (7.4)
```

Fourier nonnegativity makes every summand nonnegative.  A rooted version is
obtained by averaging rows: for some `i`,

```text
sum_(j!=i)phi(a_i+a_j)>=M rho^2-1.                    (7.5)
```

For `0<=tau<rho^2`, this gives at least

```text
[M rho^2-1-tau(M-1)]/(1-tau)                         (7.6)
```

neighbors with coefficient greater than `tau`, when the numerator is
positive.  This is only the star form of R-404's Bochner density theorem.
The supports `a_i+a_j` have higher order; (7.4)--(7.6) do not create a
monomial or bounded-weight binomial boundary.

R-404 already uses all changing shapes in one fixed process and identifies
the exact surviving conjunction:

```text
one fixed mixing Fourier state
+ infinitely many escaping top supports with fixed soft bias.           (7.7)
```

The recurrence stress with fixed `P` proves that no one-support inequality
works.  Changing `P` changes the stagewise stress, so it does not disprove a
theorem exploiting the full compatibility in (7.7).  Conversely, global
Fourier nonnegativity supplies no such compatibility theorem: FKG, GKS,
support monotonicity, and length-free entropy control have just been
refuted.  Any successful inequality special to the family `P_m` would go
beyond R-404 and would constitute the missing order-descent theorem, not a
consequence already present in R-566.

## 8. Corrections and strongest surviving lemma

The R-566 proof needs no change in Sections 1--4.  Four wording/scope
corrections are recommended.

1. Formula (3.4) describes the **limiting** binary row law, not necessarily
   every finite row law.
2. Formula (5.4) should assume a normalized nonmonomial `P` and
   `0<rho<1` when calling the finite-register realization fair, primitive,
   and mixing.
3. Section 6's sentence that one observable removes the role-assignment
   difference between the two base cyclic bijections is false if read
   before the potentials are expanded.  The potentials

   ```text
   g_i=sum_k w_k U^(k h_i)G
   ```

   still depend on the signed outgoing gaps, and the two base terms place
   `g_i` versus `g_(i-1)` at a vertex.  Homogeneity removes only the typing
   of the underlying `G` after full expansion; R-563's internal-cloud
   obstruction remains unchanged.
4. The unordered-set uniqueness statement for a "superlacunary row" in
   Section 6 needs an explicit generic/superincreasing condition relative
   to the growing `N`, or should be omitted.  R-563's coefficient-mass
   theorem does not require this uniqueness.

The strongest surviving statement is:

**Theorem 8.1 (origin-preserving homogeneous Fourier-square normal form).**
If an invertible probability-preserving `T` first fails mixing at order
`r`, then a finite Cartesian/Bernoulli product extension `R`, mixing through
order `r-1`, has one centered sign `Z` and the same ordinary signed
separated row sequence such that its top correlation tends to a positive
number and every finite orbit-Walsh coefficient of `Z` is nonnegative.
Every proper separated correlation still has its product limit.  All graph
joinings in the construction are ordinary off-diagonal clusters of the one
product automorphism in force at that stage.

This is a useful normal-form refinement and a more direct origin-preserving
version of the R-141 reduction.  Its strongest positivity consequence is
the R-404 Bochner propagation (7.4), which raises arity.  No FKG,
monotonicity, entropy, or binomial-quotient descent follows.

## 9. Verification

`verify_r568_homogeneous_square_audit.py` checks exactly:

1. the finite-row product graph-joining/regrouping identity with signed
   times;
2. proper marginals, square symmetrization, an explicit real polarization,
   and equality of diagonal `eta`/`bar eta` values;
3. exact conditional Bernoulli rounding at signed times;
4. coordinatewise convolution-square Fourier coefficients;
5. primitive recurrence, uniform register stationarity, formula (5.3),
   and the binomial quotient (5.5);
6. the literal recurrence-square FKG failure, two-way support
   nonmonotonicity, and the two-dependent square failure of (6.5).

The checker passes.
