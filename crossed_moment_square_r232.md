# R-232: the crossed-moment square is exact but has no abstract endpoint rigidity

## 0. Verdict

The proposed GNS step separates into two statements which must not be
conflated.

1.  For the binary homogeneous line

    ```text
    P_rho(x_0,x_1,x_2)=2^(-3)(1+rho x_0x_1x_2),
    ```

    there is a canonical conditional-expectation corner `K` for which, with
    the fair unit sign `e(x)=x`,

    ```text
    K e=rho e,
    rho=<e,Ke>,
    ||Ke||_2^2=rho^2.                                  (0.1)
    ```

    Thus the desired scalar square exists already at depth one, for every
    soft `|rho|<1`.

2.  Equality in Cauchy--Schwarz in (0.1) says only `Ke=rho e`.  It does
    **not** say that `K` is isometric on `e`, that `e` lies in a
    multiplicative domain, or that `|rho|=1`.  In fact the self-adjoint
    binary-symmetric Markov operator with eigenvalue `rho` is a positive
    GNS square and satisfies (0.1) for every `0<rho<1`.

The explicit soft square of R-228 is an even sharper countermodel to the
claimed rigidity.  Every crossing complete row and complete column is
conditionally independent over their shared bit.  Consequently its crossed
row/column moment is literally the norm square in (0.1), not merely a scalar
forced to have the same numerical value.  Nevertheless the square is
strictly positive for `0<rho<1/3` and satisfies all recursive marginal,
complete pair-face, forward-channel, and adjoint-channel identities.

The same specified square extends through one further recursive level for
all sufficiently small nonzero `rho`, by the finite-dimensional correction
argument of R-187.  Hence neither the first nor the second recursive channel
level supplies the missing norm-one conclusion.

Finally, in a hypothetical all-depth tower, the full forward and adjoint
identities propagate the soft response exactly:

```text
C_d I_d e=rho (I_d e) tensor (I_d e),
C_d^*((I_d e) tensor (I_d e))=rho I_d e,
C_d^*C_d I_d e=rho^2 I_d e.                          (0.2)
```

They add no equality `||C_dI_de||=1`.  The compact-group argument of R-228
closes only because an autocorrelation has the additional positive-definite,
continuous, unit-diagonal structure `r(0)=1`.  An abstract conditional
expectation or GNS factorization has no analogue of that datum.

This note therefore blocks the universal crossed-square route in its stated
form.  It does not assert that a fixed-soft binary tower exists at all
depths, and it does not rule out a genuinely new all-depth transverse
identity.

---

## 1. The canonical binary conditional corner

Let `(X_0,X_1,X_2)` have law `P_rho`, and let `H` be `L^2` of one fair
sign.  Its orthonormal basis is `1,e`, where `e(x)=x`.  Define the linear
contraction

```text
(K g)(b)=E[X_0 g(X_2) | X_1=b].                       (1.1)
```

This is a genuine conditional-expectation corner: pull back `g` to the
third coordinate, multiply by the unit sign on the first coordinate, and
condition to the middle coordinate.  Since every proper marginal of
`P_rho` is fair product,

```text
K1=0.                                                 (1.2)
```

Conditionally on `X_1=b`,

```text
P(X_0=u,X_2=v | X_1=b)=1/4(1+rho b u v).              (1.3)
```

Therefore

```text
(Ke)(b)=E[X_0X_2 | X_1=b]=rho b.                      (1.4)
```

Equations (1.2)--(1.4) prove (0.1).  For `rho>=0`, `K` is already a
positive self-adjoint contraction on its two-dimensional Hilbert space,
with eigenvalues `0,rho`.

### 1.1 A unital Markov and GNS version

If unitality is demanded, it does not improve the conclusion.  On the same
fair binary space define the binary-symmetric Markov operator

```text
(M_a g)(x)=sum_(y=+-1) (1+a x y)/2 g(y),              (1.5)
```

where the displayed coefficient is the transition probability, equivalently

```text
P(Y=y|X=x)=(1+a x y)/2.
```

Then

```text
M_a1=1,             M_ae=a e,                         (1.6)
M_aM_b=M_(ab).                                         (1.7)
```

For `0<rho<1`, take `Q=M_(sqrt(rho))`.  The kernel is reversible for the
fair law, so `Q^*=Q`, and

```text
Q^*Q=M_rho,                                           (1.8)
<e,Q^*Qe>=rho,       ||Q^*Qe||_2^2=rho^2.             (1.9)
```

Thus even a positive self-adjoint unital Markov operator which is literally
a posterior/GNS square has the proposed soft equality.

### 1.2 The exact Cauchy audit

The relevant inequality is

```text
|<e,Ke>|^2 <= ||e||_2^2 ||Ke||_2^2.                  (1.10)
```

Both sides of (1.10) equal `rho^2`.  Equality gives the collinearity
statement

```text
Ke=rho e.                                             (1.11)
```

It does not give equality in the contraction inequality

```text
||Ke||_2<=||e||_2.                                    (1.12)
```

For `0<rho<1`, (1.12) is strict.  In conditional-expectation language this
means precisely that the response is not hard: the sign has not entered a
multiplicative domain and is not recoverable isometrically.  The passage
from (1.11) to a hard response is therefore an invalid extra inference.

---

## 2. The explicit positive recursive square

We record the R-228 construction in a form adapted to the GNS question.
Put

```text
nu_rho(x)=(1+rho x)/2,
Q_rho(x_0,x_1,x_2)
 =1/8[1+rho sum_i x_i
        +rho^2 sum_(i<j)x_ix_j
        +rho x_0x_1x_2].                              (2.1)
```

For `|rho|<1/3`, `Q_rho` has full support.  Its moments are

```text
E X_i=rho,
E X_iX_j=rho^2                         (i!=j),
E X_0X_1X_2=rho.                                      (2.2)
```

In particular, every proper marginal is the corresponding product of
`nu_rho`, and the product secret `S=X_0X_1X_2` again has law `nu_rho`.
Moreover each individual `X_i` is independent of `S`, because

```text
E(X_iS)=E(X_jX_k)=rho^2=E X_i E S.                   (2.3)
```

Sample row and column syndrome triples `R,C` by

```text
P(R=r,C=c)
 =1_(product r=product c)
   Q_rho(r)Q_rho(c)/nu_rho(product r).                (2.4)
```

Equivalently, sample `S` with law `nu_rho`, then sample `R,C`
independently from `Q_rho` conditional on product `S`.  Given `(R,C)`,
choose a binary `3 by 3` matrix `X=(X_ij)` uniformly from the parity fiber

```text
product_j X_ij=R_i,          product_i X_ij=C_j.       (2.5)
```

The compatibility in (2.4) is necessary and sufficient, and every fiber
has `2^4` elements.

### Proposition 2.1 (the complete first recursive package)

For `|rho|<1/3`, the law `eta_2` in (2.4)--(2.5) is strictly positive and
has all the following properties.

1. Every complete row and every complete column has law `P_rho`.
2. Every two distinct complete rows are independent, and every two
   distinct complete columns are independent.
3. In every target role and both row/column orientations, the full forward
   and adjoint base-to-square channel identities hold.  On the centered
   one-site basis they read, for `{l,m}={0,1,2}\{j}`,

   ```text
   E[X_ij | complete columns l,m]=rho X_ilX_im,
   E[X_ilX_im | complete column j]=rho X_ij,           (2.6)
   ```

   and the transposed formulas hold as well.

These are equalities of the complete channel operators: the centered
one-site space and its top two-fold tensor sector are one-dimensional.

#### Proof

This is Proposition 2.1 of R-228, but the short mechanism is worth keeping
visible.  In a fixed parity fiber, projection to two complete rows is the
product of the two uniform row parity cosets; the third row is then fixed up
to the remaining column constraints.  The pair law of `(R_i,R_k)` under
`Q_rho` is `nu_rho tensor nu_rho`, proving row-pair independence and the
row marginal.  Transposition gives the column assertions.

An individual `R_i` is independent of the common product secret `S` by
(2.3).  Conditional construction (2.4) therefore makes `R_i` independent
of the whole column syndrome vector.  Since

```text
X_ij=R_i product_(t!=j)X_it,                          (2.7)
```

conditioning on the two remote complete columns gives the first formula
in (2.6).  Reversing target and remote roles gives the adjoint formula.
Symmetry gives all remaining orientations.  Strict positivity follows from
strict positivity of `Q_rho`, (2.4), and the uniform fibers.  QED.

---

## 3. The crossing faces form an actual commuting square

The preceding construction supplies more than the R-151 scalar identity.

### Proposition 3.1 (crossing conditional independence)

Fix any row `i` and column `j`, and put `B=X_ij`.  Under `eta_2`, the
complete row and complete column are conditionally independent over `B`.
Explicitly, for row value `y`, column value `z`, and their common entry
`b=y_j=z_i`,

```text
P(row i=y, column j=z)
 =1/32 (1+rho product_t y_t)(1+rho product_t z_t).    (3.1)
```

#### Proof

For fixed compatible syndromes `(R,C)`, a parity fiber has `16` elements.
Fixing `B=b` leaves `8`, so `B` is fair and independent of `(R,C)`.  Given
`B`, there are two possible row remainders having parity `R_i`, two possible
column remainders having parity `C_j`, and exactly two completions for each
of the four pairs.  Hence the row and column remainders are conditionally
independent and uniform given `(B,R,C)`.

Under (2.4), `R_i` and `C_j` are conditionally independent given `S`.
Equation (2.3) says that each has the same law `nu_rho`, independently of
`S`.  Thus `R_i,C_j` are independent with law
`nu_rho tensor nu_rho`, and they are independent of `B`.  Mixing over these
two syndromes gives

```text
P(row remainder=(u,v)|B=b)=1/4(1+rho b u v),         (3.2)
```

independently for the column remainder.  Multiplying the two conditional
probabilities and `P(B=b)=1/2` proves (3.1).  QED.

### 3.1 The crossed moment is literally the GNS norm square

Let

```text
A=product_(t!=j)X_it,
D=product_(s!=i)X_sj.                                 (3.3)
```

The row and column parities are `R_i=BA` and `C_j=BD`, so
`R_iC_j=AD`.  By Proposition 3.1 and (1.4),

```text
E[A|B]=E[D|B]=rho B=Ke(B),                            (3.4)
E(R_iC_j)=E(AD)=E[(Ke(B))^2]=||Ke||_2^2=rho^2,       (3.5)
E R_i=E[BKe(B)]=<e,Ke>=rho.                          (3.6)
```

Thus the exact positive model realizes the proposed abstract square in its
strongest natural conditional-independence form.  It does not violate the
square; it violates the claimed hard conclusion from the square.

For comparison, the forward identity alone already implies (3.5): multiply
the first formula in (2.6) by the remote-measurable sign which completes the
crossing column.  Proposition 3.1 shows that no hidden scalar coincidence is
being used.

---

## 4. Extension of this same square through level three

The explicit `eta_2` above can be retained, not replaced, while adjoining
one further recursive level.

### Proposition 4.1 (positive level-three extension)

There is an `epsilon>0` such that, for every
`0<|rho|<epsilon`, the specified laws `eta_1=P_rho` and `eta_2` from
Section 2 admit a strictly positive law `eta_3` on `{+-1}^([3]^3)` with:

* every proper innermost slab family product;
* every complete newest outer face equal in law to `eta_2`;
* every pair of complete newest outer faces independent;
* every forward and adjoint face-channel identity from `eta_2` to `eta_3`;
* all the same statements in every target orientation after the standard
  finite symmetry averaging.

#### Proof

At `rho=0`, both `eta_1` and the explicit `eta_2` are uniform product laws.
All their probabilities and conditional-expectation matrices vary
continuously with `rho` near zero.

Decompose `eta_2` into its three innermost columns.  Relative to
`eta_1^3`, write its density as `1+k_2`, with

```text
k_2 in H_1 tensor H_1 tensor H_1,
H_d=L^2_0(eta_d).                                      (4.1)
```

Let `J_a:H_1->H_2`, `a=0,1,2`, be the three complete outer-row
embeddings.  Pair independence makes their ranges mutually orthogonal.
For three independent source slabs with law `eta_2`, start with density

```text
D_3^0=1+sum_(a=0)^2 J_a^(tensor3)k_2.                 (4.2)
```

Equation (4.2) gives the desired single-face marginals and both channel
intertwiners.  It need not yet give product two-face marginals.

Put

```text
K_2=H_2 minus direct_sum_(a=0)^2 J_aH_1.              (4.3)
```

For each pair `a<b`, let `W_(ab)` be the pure Hoeffding space of the two
independent complete face algebras, and let

```text
Q_(ab):K_2->W_(ab)                                    (4.4)
```

be conditional expectation.  At `rho=0`, the combined map

```text
G |->(Q_(01)^(tensor3)G,
      Q_(02)^(tensor3)G,
      Q_(12)^(tensor3)G)                              (4.5)
```

from `K_2^(tensor3)` onto the direct sum of the three displayed target
spaces is surjective: the three pure pair sectors are mutually orthogonal,
and (4.5) is the identity on the corresponding sector and zero on the
other two.  Finite dimensionality and continuity retain surjectivity for
all sufficiently small `rho`.

The three errors of the pair-face marginals of (4.2) tend to zero with
`rho`.  Use a locally bounded right inverse of (4.5) to choose
`G_3 in K_2^(tensor3)` which cancels all three errors, and put

```text
D_3=D_3^0+G_3.                                        (4.6)
```

Membership in `K_2^(tensor3)` leaves all proper slab marginals, single
faces, and forward/adjoint channel contractions unchanged.  Equation
(4.5) gives the required pair-face products.  Moreover `D_3->1` uniformly
on the finite state space as `rho->0`; after shrinking `epsilon`, (4.6) is
strictly positive.  Averaging the chosen correction over the finite
coordinate-role symmetry group preserves every linear condition and
positivity.  QED.

This proposition is a level-three model, not an all-depth model.  Its role
is to rule out any claim that the second recursive use of both channel
orientations already upgrades (1.11) to a norm-one response.

---

## 5. One exact all-depth audit: the nested response sector

Assume conditionally that a full R-109/R-189 tower `(eta_d)_(d>=0)` exists,
with `eta_0` the fair sign law and `eta_1=P_rho`.  Let

```text
C_d:H_d->H_d tensor H_d,
A_d=C_d^*,
P_d=A_dC_d,                                            (5.1)
```

be the innermost cochannel, adjoint, and positive channel.  Let
`J_d:H_(d-1)->H_d` be a chosen newest outer-face embedding.  The full
forward and adjoint R-151 identities are

```text
C_dJ_d=J_d^(tensor2)C_(d-1),
A_dJ_d^(tensor2)=J_dA_(d-1).                          (5.2)
```

Recursive internal-marginal identification is exactly what makes every
`J_d` an isometry between the stated `L^2` spaces.  Define

```text
I_d=J_dJ_(d-1)...J_1:H_0->H_d,
f_d=I_de.                                             (5.3)
```

The base noisy-parity channel is

```text
C_0e=rho(e tensor e),
A_0(e tensor e)=rho e.                                (5.4)
```

Iterating both equations in (5.2) gives, for every depth,

```text
C_df_d=rho(f_d tensor f_d),
A_d(f_d tensor f_d)=rho f_d,
P_df_d=rho^2 f_d.                                     (5.5)
```

Since `J_d` is isometric,

```text
||f_d||_2=1,
||C_df_d||_2=|rho|,
<P_df_d,f_d>=rho^2.                                  (5.6)
```

There is no depth-dependent gain and no hidden equality
`||C_df_d||=||f_d||`.  The recursive marginal and both channel orientations
merely copy the same soft singular vector into every nested face.  This is
also visible from the reduction identity

```text
P_dJ_d=J_dP_(d-1).                                    (5.7)
```

Therefore the one natural all-depth use of recursive internal-law
identification adds no norm equality beyond `Ke=rho e`.  Other transverse
sectors could conceivably impose a new genuinely all-depth constraint, but
such a constraint is not the crossed-square/GNS calculation and is not
derived here.

---

## 6. Why the additive endpoint theorem has extra structure

For an additive compact-group factor, the analogue of `Ke` is the
autocorrelation

```text
r(b)=integral f(x)f(x+b)dm(x).                        (6.1)
```

Besides the two Hilbert identities

```text
rho=<f,r>,              E(RC)=||r||_2^2,              (6.2)
```

it satisfies facts absent from an abstract conditional channel:

* `r` is a continuous positive-definite function;
* its Fourier coefficients are nonnegative squares;
* it has the unit-diagonal normalization `r(0)=||f||_2^2=1`;
* the same Boolean function `f` both defines the convolution kernel and is
  the tested unit vector.

The R-151 crossed moment makes (6.2) an equality case and gives
`r=rho f`.  Only then do positive definiteness and `r(0)=1` force the
endpoint.  The binary operator of Section 1 instead has

```text
Ke=rho e,             ||Ke||=|rho|<1,                (6.3)
```

with no distinguished group identity at which its response must equal one.
The explicit soft commuting square in Sections 2--3 proves that the full
first recursive probability diagram does not manufacture such a point.

Thus a successful all-depth proof would have to derive a new unit-diagonal,
multiplicative-domain, or positive-definite autocorrelation structure from
off-diagonal graph origin.  Calling the ordinary GNS square by one of those
names does not supply it.

---

## 7. Quantifier and circularity audit

1. The countermodel uses any fixed `0<rho<1/3`; no limit in `rho`, depth,
   or matrix size is used at level two.
2. The level-two law is strictly positive on every one of the `2^9`
   matrices.  Every conditional operator is therefore an ordinary finite
   Markov kernel, with no null-fiber convention.
3. Proposition 3.1 is a full conditional-independence formula for every
   crossing row and column, not just the moment equality `E(RC)=rho^2`.
4. Proposition 4.1 retains the specified `eta_2`; it does not replace it by
   a different small-`rho` square.  It asserts only depth three.
5. Section 5 assumes an all-depth tower solely to audit the exact nested
   response identities.  It does not infer existence of such a soft tower.
6. Equality in Cauchy--Schwarz is used correctly: it yields collinearity,
   not equality in the contraction norm.
7. Compact-group autocorrelation positivity and evaluation at the identity
   are not consequences of an abstract self-adjoint Markov/GNS operator.
8. Nothing in this note proves or assumes that a general off-diagonal
   tower is additive, algebraic, finite entropy, finite rank, or symbolic.
