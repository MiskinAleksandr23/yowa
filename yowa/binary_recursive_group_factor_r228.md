# R-228: binary recursive marginals, syndrome secrets, and the group-factor endpoint theorem

## 0. Outcome

This note attacks the extra condition left open by R-221: the threefold
joining at one level must itself become the marginal law at the next level,
with all transverse binary faces retained.

There are two exact results.

1.  A soft `3 by 3` binary law can satisfy all row/column marginal,
    pair-face, forward-channel, and adjoint-channel identities.  It has an
    explicit hidden syndrome construction for every `|rho|<1/3`.  Thus the
    first commuting square and its positivity do not force endpoints.

2.  The most natural all-depth construction by projecting an additive hard
    group tower through one balanced Boolean function is endpoint-rigid.
    For an arbitrary compact abelian group and measurable
    `f:G->{+-1}`, the single crossed moment required by the first full
    R-151 channel is a squared autocorrelation norm.  Equality saturates
    Cauchy--Schwarz and forces

```
r_f = rho f.                                             (0.1)
```

    Fourier positivity and the value of the continuous autocorrelation at
    the group identity then give `|rho|=1`; `rho=0` is impossible in this
    factor class as well.  The only nonzero solutions are signed
    characters.

Result 2 is a genuine binary obstruction beyond the abstract Markov stress
of R-221 and includes compact/nonfinite hidden groups.  It is not a theorem
for every R-189 tower: R-187's correlated finite corrections need not have
the autocorrelation-square representation.  The exact remaining task is a
commuting all-depth syndrome coupling outside the additive Boolean-factor
class.

## 1. The exact recursive system

At level one let `eta_1=P_rho` on three fair signs:

```
eta_1(x_0,x_1,x_2)=2^(-3)(1+rho x_0x_1x_2).              (1.1)
```

At level two, write a binary square as `(X_(ij))_(i,j<3)` and define its
row and column syndromes

```
R_i=product_(j<3)X_(ij),
C_j=product_(i<3)X_(ij).                                (1.2)
```

Every deterministic square obeys

```
R_0R_1R_2=C_0C_1C_2=product_(i,j<3)X_(ij).               (1.3)
```

If complete rows and complete columns have law `P_rho` and are independent
in pairs, then the `R_i` are pairwise independent signs of mean `rho`, and
the same is true of the `C_j`.  Thus any additive independent-noise attempt
must solve (1.3) while preserving these pair laws.  If five syndromes are
chosen independently with mean `rho` and the sixth is defined by (1.3),
its mean is `rho^5`; matching its required mean gives

```
rho^5=rho.                                              (1.4)
```

This is the precise endpoint leakage in the naive noisy-addition model.
The next section shows why (1.4) is not a universal positivity theorem:
the six syndromes can be correlated without spoiling any pair face.

## 2. An explicit fixed-soft commuting square

Let

```
nu_rho(x)=(1+rho x)/2,
s=sqrt(1-rho^2),
h(x)=(x-rho)/s,
kappa=rho/s.                                            (2.1)
```

On three signs define

```
Q_rho(x_0,x_1,x_2)
 =product_(i<3)nu_rho(x_i)
    [1+kappa product_(i<3)h(x_i)].                      (2.2)
```

Every proper marginal of `Q_rho` is the corresponding product marginal.
Moreover

```
E_Q product_(i<3)x_i
 =rho^3+kappa s^3=rho.                                  (2.3)
```

For `0<=rho<=1/3`, (2.2) is nonnegative.  Indeed, putting
`a=sqrt((1-rho)/(1+rho))`, its most restrictive atom has density factor
`1-kappa/a^3`, and

```
kappa<=a^3  iff  rho<=1/3.                              (2.4)
```

The negative range follows by flipping all signs.  Strict inequality in
(2.4) gives full support.

Put `S=x_0x_1x_2`.  Equation (2.3) says that `S` has law `nu_rho`.  Each
coordinate `x_i` is independent of `S`, since

```
E(x_iS)=E(x_jx_k)=rho^2=E x_i E S,                      (2.5)
```

and two binary variables are independent exactly when their product moment
factorizes.

Now sample `S` with law `nu_rho`.  Conditional on `S`, take two independent
triples

```
R=(R_0,R_1,R_2),       C=(C_0,C_1,C_2)                  (2.6)
```

from `Q_rho` conditioned on their product being `S`.  Equivalently,

```
P(R=r,C=c)
 =1_(product r=product c)
   Q_rho(r)Q_rho(c)/nu_rho(product r).                  (2.7)
```

Given `(R,C)`, choose uniformly among the binary `3 by 3` matrices with
the prescribed row and column products.  Such matrices exist exactly by
(1.3), and there are `2^4` of them.

### Proposition 2.1

The resulting law `eta_2` has all the following properties.

* Every row and every column has law `P_rho`.
* Every pair of complete parallel rows, and every pair of complete
  parallel columns, is independent.
* In every target orientation and for every `i,j`,

```
E[X_(i0) | columns 1 and 2]=rho X_(i1)X_(i2),             (2.8)
E[X_(i1)X_(i2) | column 0]=rho X_(i0),                   (2.9)
```

  with the analogous row formulas.  Thus both the forward and adjoint
  base-to-square R-151 identities hold.
* For `|rho|<1/3`, every binary matrix has positive probability.

#### Proof

For fixed consistent syndromes, projection of the uniform parity fiber to
any two rows is the product of the two uniform row parity cosets: choose
those two rows freely and the column syndromes determine the third.  The
same statement holds for columns.  Since the `R_i` have product pair laws
under `Q_rho`, rows are independent in pairs and each has the mixture
`P_rho`; similarly for columns.

Given two complete remote columns, their values have a distribution which,
conditional on the syndromes, depends only on the two corresponding column
syndromes and not on `R`.  By (2.5), every `R_i` is independent of `S`, and
the conditional product construction (2.6) therefore makes `R_i`
independent of the entire column-syndrome vector `C`.  Hence

```
E[R_i | columns 1 and 2]=rho.                            (2.10)
```

Since `X_(i0)=R_iX_(i1)X_(i2)`, this proves (2.8).  A single target column
is likewise conditionally uniform given only its own syndrome and carries
no information about `R_i`; (2.9) follows.  Symmetry proves every other
orientation.  Strict positivity of (2.2), (2.7), and every uniform fiber
proves full support.  QED.

This construction exposes the true recursive variable: each face carries
its own biased secret, three face secrets are pairwise independent, and
only their complete coalition reveals the next secret through (1.3).
A proposed all-depth construction must couple these secret-sharing squares
on every coordinate cube consistently.  Reusing one common secret on all
faces does not work: each single face reveals it, so two faces share a
nontrivial variable and cannot be independent.

## 3. Additive hard towers and binary factors

Let `G` be a compact abelian group with Haar probability `m`, and let

```
f:G->{-1,1},       integral f dm=0.                       (3.1)
```

The additive hard square is generated by four independent Haar variables
`A,B,C,D`:

```
Y_00=A,       Y_01=B,       Y_02=A+B,
Y_10=C,       Y_11=D,       Y_12=C+D,
Y_20=A+C,     Y_21=B+D,     Y_22=A+B+C+D.                 (3.2)
```

Every group-valued row and column satisfies `Y_2=Y_0+Y_1`, and every pair
of complete parallel faces is independent.  Put

```
X_ij=f(Y_ij).                                             (3.3)
```

The visible line coefficient is

```
rho=integral_(G^2) f(x)f(y)f(x+y) dm(x)dm(y).             (3.4)
```

All static binary face properties survive the factor map.  The question is
whether its full face channel can survive softly.

Define the continuous autocorrelation

```
r(b)=integral_G f(x)f(x+b) dm(x).                         (3.5)
```

Then (3.4) is

```
rho=integral_G f(b)r(b) dm(b).                            (3.6)
```

Let `R_0` be the first visible row product and `C_1` the second visible
column product.  The shared cell cancels, and independence of `A,D`
conditional on `B=b` gives the exact square identity

```
E(R_0C_1)
 =integral_G r(b)^2 dm(b).                               (3.7)
```

No approximation or finite-group assumption occurs in (3.7).

## 4. The endpoint theorem

### Theorem 4.1

In the setting of Section 3, suppose the first full forward R-151 identity
holds for the visible cell, namely

```
E[X_00 | complete columns 1 and 2]
 =rho X_01X_02.                                          (4.1)
```

Then `|rho|=1`.  In fact `f` agrees almost everywhere with a signed
character.  There is no solution with `rho=0` in this additive Boolean-
factor class.

#### Proof

Multiply (4.1) by the remote-measurable sign
`X_01X_02C_1` and integrate.  Since every visible column has top moment
`rho`, this gives

```
E(R_0C_1)=rho E C_1=rho^2.                               (4.2)
```

Equations (3.6)--(3.7) and Cauchy--Schwarz give

```
rho^2=(integral f r dm)^2
      <=integral f^2 dm integral r^2 dm
      =integral r^2 dm=rho^2.                            (4.3)
```

Thus equality holds.  If `rho!=0`, equality in Cauchy--Schwarz yields

```
r=rho f       almost everywhere.                         (4.4)
```

If `rho=0`, (3.7) and (4.2) instead give `r=0` almost everywhere; continuity
of `r` contradicts `r(0)=integral f^2dm=1`.

Let `Gamma` be the discrete dual group and use normalized Fourier
coefficients.  The autocorrelation theorem and (4.4) give, for every
`gamma in Gamma`,

```
|f_hat(gamma)|^2=rho f_hat(gamma).                       (4.5)
```

Hence every coefficient is either zero or `rho`; in particular it is real.
Parseval gives

```
|S|rho^2=1,       S={gamma:f_hat(gamma)!=0},              (4.6)
```

so `S` is finite.  The continuous Fourier polynomial

```
g(x)=rho sum_(gamma in S)gamma(x)                         (4.7)
```

equals `f` almost everywhere.  Haar measure has full support; since
`|f|=1` almost everywhere and `g` is continuous, `|g|=1` everywhere.
At the group identity,

```
|g(0)|=|rho| |S|=1/|rho|.                                (4.8)
```

Therefore `|rho|=1`.  Equation (4.6) then gives `|S|=1`, so (4.7) is a
signed character.  QED.

The adjoint R-151 identity was not needed: a single forward crossed moment
already forces the endpoint.  The theorem covers finite groups, profinite
groups, and nonatomic compact groups uniformly.  For `G=F_2^n`, exhaustive
checks at `n=2,3` agree with the proof: among all balanced Boolean maps,
only signed nontrivial characters pass both conditional-channel tables.

## 5. What the theorem does and does not close

The hard additive group tower is the strongest obvious source of exact
commuting Cartesian refinements: associativity and commutativity make every
row/column/cube consistency automatic, and coordinatewise factors preserve
all static marginal and pair-face laws.  Theorem 4.1 proves that no hidden
compact group and no balanced nonlinear Boolean observation can turn this
mechanism into a fixed-soft binary R-189 tower.  It also pinpoints the first
failure as the nonnegative defect

```
integral r^2 dm-rho^2
 =||r-rho f||_2^2.                                      (5.1)
```

This is the group-factor analogue of the forbidden soft leakage computed
in R-201.

The identity (3.7) is not available in an arbitrary probability tower.
R-187 and Proposition 2.1 use correlated syndrome completions for which the
crossed moment is not the square norm of one translate-autocorrelation.
Consequently (5.1) cannot be imported as a universal R-189 inequality
without proving a new representation theorem.  Such a theorem would have
to show that every all-depth binary recursive marginal tower admits a
compact additive Boolean-factor model, or at least a positive square-root
factorization of all crossed channels.  That assertion is presently as
strong as the unresolved recursive compatibility and is not assumed here.

The surviving alternatives are therefore sharply separated:

* construct compatible syndrome couplings extending Proposition 2.1 to
  every cube and depth at one fixed soft `rho`; or
* derive an all-depth representation/inequality which promotes the crossed
  R-151 moment to a square as in (3.7), then apply Theorem 4.1.

Neither finite positivity, the abstract Cuntz equations, nor the external
Markov construction of R-221 supplies that promotion.

## 6. Quantifier audit

* Proposition 2.1 is an exact finite probability law, not a perturbative or
  numerical existence statement.
* Theorem 4.1 uses an arbitrary compact abelian group and a merely
  measurable balanced Boolean function; no finiteness, smoothness, or
  quantitative mixing assumption is present.
* The full remote columns occur in (4.1); replacing them by only the two
  cells in the target row would miss the leakage being tested.
* The Fourier conclusion uses continuity only after (4.4) has made `f` a
  finite Fourier polynomial almost everywhere.
* The result is a classification of one construction family, not a proof
  that every binary tower has that representation and not a proof of the
  original multiple-mixing statement.
