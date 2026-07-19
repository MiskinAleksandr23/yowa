# R-763: the rank-one flat projector and its polynomial self-contraction

## 0. Verdict

The rank-one projection onto the current word flat has the ideal numerical
diagonal ledger, but it does not by itself give a physical graph compiler.
There are two distinct ways to read the proposal, and each has an exact
first failure.

Let `X_1,...,X_N` be centered orthogonal word copies with
`||X_u||_2^2=sigma^2`, and put

```text
v=N^(-1/2)sum_u X_u,
P_v=|v><v|/||v||_2^2.                               (0.1)
```

As an external Hilbert compression,

```text
<X_u,P_vX_w>=sigma^2/N,
T_ext=sigma^2,
D_ext=sigma^2/N.                                   (0.2)
```

Thus the deleted grouped coefficient is
`sigma^2(1-1/N)`.  This algebra is correct.  The first typed failure is
that `P_v` is not an unweighted R-425 square: it is not unital and in
general is not positivity preserving, so it is neither a conditional
expectation nor a Markov arm operator.  Its signed kernel is not a
probability joining.  This is the external-rank-one versus bare-square gate
already isolated in R-746/R-747.

One may try to physicalize the formula by multiplying on two physical arms.
Set

```text
A_u=X_uv,
B_poly(u,w)=sigma^(-2)E[A_u(Y^0)A_w(Y^1)].          (0.3)
```

Then indeed

```text
T_poly=Re<e_N,B_poly e_N>
      =sigma^(-2)Re E[v(Y^0)^2v(Y^1)^2].           (0.4)
```

But this is a different kernel.  Its apparent rank-one positivity is the
constant self-contraction

```text
A_u=sigma^2/sqrt(N)+A_u^circ.                       (0.5)
```

Consequently

```text
B_poly(u,w)=sigma^2/N+B_circ(u,w).                  (0.6)
```

The entire external matrix in (0.2) is the product-law baseline in (0.6).
It remains present when the two arms are independent and the centered
cross kernel `B_circ` is identically zero.  Hence positivity of the raw
fourth moment detects neither the inherited nonmixing mark nor a top
proper-face response.

For Rademacher word copies the syntax is completely explicit:

```text
A_u^circ
 =N^(-1/2)sum_(a!=u)X_uX_a.                        (0.7)
```

The favorable `u,w` entry in (0.6) is produced by the self terms
`X_u^2=X_w^2=1`; the nominal edge `{u,w}` is not the occurrence support of
that monomial.  After the constant/lower-Hoeffding part is removed, the
remaining payload has `N-1` pair terms per word and projective coefficient
mass `(N-1)/sqrt(N)`.  It is outside the uniformly bounded finite-complexity
R-733 class.

There is a precise conditional same-row lemma.  Define the centered square
kernel on the actual two-arm row by

```text
B_circ(u,w)
 =sigma^(-2)E[A_u^circ(Y^0)A_w^circ(Y^1)].          (0.8)
```

If, on cofinally many actual pointwise-legal rows,

```text
T_circ>=tau>0,
D_circ=o(1),                                        (0.9)
```

and (0.8) has a same-row uniformly bounded pure-pair R-733 compiler, then
R-753 gives a positive physical all-common-edge coefficient.  The later
normalized `G_split` gate still remains open.  The raw identity (0.4)
proves none of the three hypotheses in (0.9).

Thus the polynomial idea supplies a useful exact target -- a positive
**excess fourth-moment covariance with diagonal dilution** -- but no new
arrow from the current assumptions.  It fails before `G_split`, first at
physical operator typing and, under the multiplier reading, at
constant/top-Hoeffding and uniform-payload typing.

The product and diagonal examples below are implication audits, not graph
counterexamples.  No proof or counterexample for the Rokhlin
multiple-mixing problem is claimed.

---

## 1. Exact external projection algebra

Orthogonality gives

```text
||v||_2^2=sigma^2,
<X_u,v>=sigma^2/sqrt(N).                            (1.1)
```

Therefore

```text
P_vX_w=v/sqrt(N),
B_ext(u,w):=<X_u,P_vX_w>=sigma^2/N.                (1.2)
```

For `e_N=N^(-1/2)(1,...,1)`,

```text
T_ext=<e_N,B_ext e_N>=sigma^2,
D_ext=N^(-1)sum_u B_ext(u,u)=sigma^2/N,
E_ext=T_ext-D_ext=sigma^2(1-1/N).                  (1.3)
```

This is the optimal diffuse diagonal ledger.  It uses no probability
structure.

### 1.1 Why `P_v` is not the physical square

Because `v` is centered,

```text
P_v 1=0,                                           (1.4)
```

whereas a conditional expectation or Markov arm operator preserves `1`.
More strongly, a rank-one orthogonal projection onto a sign-changing vector
need not preserve the positive cone.  If `X_1,X_2` are fair signs,
`v=(X_1+X_2)/sqrt(2)`, and `f=1_{X_1=X_2=1}`, then

```text
P_vf=(X_1+X_2)/4,                                  (1.5)
```

which is negative at `X_1=X_2=-1`.

The formal integral kernel

```text
p(x,y)=v(x)v(y)/sigma^2                             (1.6)
```

is signed and has row integral zero.  Adding the constant density gives
`1+c v(x)v(y)`, but on the Rademacher flat `||v||_infinity=sqrt(N)`.
Nonnegativity forces

```text
|c|<=1/N.                                          (1.7)
```

Thus the simplest positive-density realization attenuates the desired
rank-one coefficient by `1/N`.  A larger conditional-expectation factor can
agree with `P_v` on a special word span -- for example, conditioning iid
signs on their sum -- but then the operator is not rank one and its
nonlinear diagonal leakage must be controlled separately, exactly as in
R-748.

In the completed R-425 notation, the same distinction is

```text
external response compression: K_d^*P_vK_d,
unweighted physical square:     K_d^*K_d.           (1.8)
```

R-747 proves that on the persistent word family the second operator can be
exactly word diagonal even while the first has (1.3).  Deleting the word
diagonal is not a positive operation, so `P_v<=I` gives no comparison of
the deleted coefficients.

---

## 2. The physical polynomial is a different kernel

Let `(Y^0,Y^1)` be any coupling of two copies of the word marginal.  Work
in the real chart; finite polarization gives the corresponding complex
form.  Define `A_u` and `B_poly` by (0.3).  Since

```text
N^(-1/2)sum_u A_u=v^2,                             (2.1)
```

the full word flat is exactly (0.4).  Its diagonal is instead

```text
D_poly
 =1/(N sigma^2)sum_u
   Re E[X_u(Y^0)v(Y^0)X_u(Y^1)v(Y^1)].             (2.2)
```

There is no rank-one trace estimate for (2.2) on an arbitrary physical
coupling.  The estimate `D_ext=sigma^2/N` belongs to (1.2), not to (2.2).

Every arm has

```text
E A_u=<X_u,v>=sigma^2/sqrt(N).                     (2.3)
```

Put

```text
A_u^circ=A_u-sigma^2/sqrt(N).                      (2.4)
```

Then (0.6) holds with

```text
B_circ(u,w)
 =sigma^(-2)E[A_u^circ(Y^0)A_w^circ(Y^1)].         (2.5)
```

The two flat and diagonal ledgers split exactly:

```text
T_poly=sigma^2+T_circ,
D_poly=sigma^2/N+D_circ,                           (2.6)

T_circ
 =sigma^(-2)Re E[(v(Y^0)^2-sigma^2)
                  (v(Y^1)^2-sigma^2)],

D_circ
 =1/(N sigma^2)sum_u
   Re E[A_u^circ(Y^0)A_u^circ(Y^1)].               (2.7)
```

Thus raw fourth-moment positivity contains the fixed baseline `sigma^2`.
Only the excess covariance `T_circ` can carry nonproduct information.
Neither Cauchy--Schwarz nor `E[v_0^2v_1^2]>=0` gives a positive lower bound
on `T_circ`.

### 2.1 Product-arm firewall

If `Y^0,Y^1` are independent, then

```text
B_circ=0,
T_circ=D_circ=0,                                   (2.8)
```

while

```text
T_poly=sigma^2,
D_poly=sigma^2/N,
E_poly=sigma^2(1-1/N)>0.                           (2.9)
```

Hence the entire favorable raw ledger is already present in the product
joining of an all-orders-mixing Bernoulli system.  It cannot be the desired
top nonproduct response.

### 2.2 Diagonal-arm firewall

At the other extreme take fair Rademacher words with `sigma=1` and set
`Y^1=Y^0`.  The classical fourth-moment count gives

```text
E v^4=3-2/N.                                       (2.10)
```

Since `X_u^2=1`, equation (2.2) gives

```text
T_poly=3-2/N,
D_poly=1.                                          (2.11)
```

After centering,

```text
T_circ=2-2/N,
D_circ=1-1/N.                                      (2.12)
```

The centered signal is positive but the effective diagonal does not
vanish.  This diagonal coupling is not a pairwise-separated proper graph
row; it is only the complementary algebraic stress.  Together (2.8) and
(2.12) show that raw positivity controls neither centered response nor
diagonal dilution.

---

## 3. Self-contraction and occurrence support

For independent fair word signs,

```text
X_uv
 =N^(-1/2)X_u sum_a X_a
 =1/sqrt(N)+N^(-1/2)sum_(a!=u)X_uX_a.              (3.1)
```

The first term is exactly (2.3).  On product arms the coefficient
`B_poly(u,w)=1/N` is obtained by multiplying the first term on arm zero by
the first term on arm one.  For `u!=w`, the numerical address `{u,w}` is
therefore deceptive: the contributing monomial contains `u` twice on one
arm and `w` twice on the other, and never contains one honest two-cell
occurrence connecting `u` to `w`.

R-753 Proposition 1.1 may group any already typed numerical off-word kernel
into an all-common edge coefficient.  Its finite algebra therefore also
groups this raw constant matrix.  What it does **not** prove is that the
new edge label is the occurrence support of a centered pure two-cell
payload to which the collision/CI compiler applies.  In (3.1) the grouped
mass is a lower-Hoeffding self-collision and is removed by that compiler.

The centered term in (3.1) has an honest pair expansion, but at size `N` it
has

```text
number of terms=N-1,
coefficient ell1 mass=(N-1)/sqrt(N),
L_infinity upper scale=(N-1)/sqrt(N).               (3.2)
```

All three grow.  R-733 permits depth-dependent factors only when the number
of terms, the coefficient mass, and the factor bounds are uniform.  Thus
the centered polynomial is outside the registered terminal class.  This is
not repaired by R-761's stagewise selection: stagewise rows may change with
depth, but every selected row must still satisfy the same supportwise
payload and chronology hypotheses used downstream.

### 3.1 The exact signed multiplier does not repair the typing

There is one tempting exact interpolation between (1.2) and the quadratic
multiplier.  For iid fair signs put

```text
m_N=(v^2-1)/2+1/N.
```

The Walsh/Hoeffding expansion is

```text
v^2-1=(2/N)sum_(u<w)X_uX_w,
m_N=1/N+(1/N)sum_(u<w)X_uX_w.                     (3.3)
```

Consequently

```text
E[X_um_NX_w]=1/N                                  (3.4)
```

for every `u,w`.  Thus multiplication by `m_N` agrees with `P_v` on the
matrix of the linear word span.  It still does not agree as an operator:

```text
<1,M_(m_N)1>=E m_N=1/N,
<1,P_v1>=0.                                       (3.5)
```

Nor is (3.3) a bounded positive physical compiler.  For `N>=4`, `m_N`
takes negative values, while

```text
||m_N||_infinity=(N-1)/2+1/N.                     (3.6)
```

The elementary edge expansion in (3.3) has `M=binom(N,2)` pair terms and

```text
pair coefficient ell1 mass=M/N=(N-1)/2,
pair L2 mass squared=M/N^2=(N-1)/(2N).             (3.7)
```

Thus its Hilbert mass stays of order one while its cell-projective mass
diverges.  Writing the same expression schematically as a rank-one square
does not help: the factor `v` is a whole-flat reader with
`||v||_infinity=sqrt(N)`, not one uniformly bounded cell-local factor.
This is the exact projective-complexity alternative excluded by R-733.

### 3.2 Mark inheritance

If the multiplier `v(Y^0)v(Y^1)` is called a mark, it is created only after
both protected arms have been completed.  It is not one original
previsible mark carried unchanged through replication.  Therefore it does
not satisfy the JOINT/R-757 marked-source hypothesis.  Treating the two arm
factors as ordinary payload functions instead avoids the word “mark,” but
then (3.1)--(3.2) are exactly the constant-face and growing-complexity
failures.

The polynomial cannot pass between these two typings for free.

---

## 4. The valid same-row lemma

The useful remnant is a direct application of the factor-free R-753
entrance.

### Proposition 4.1 (centered-square same-row entrance)

At cofinally many depths let one actual pointwise R-730-legal physical row
carry real word functions `X_(d,u)`, their flat `v_d`, and two protected
arms on the same declared chronology.  Assume the centered kernel (0.8) is
evaluated entrywise on that one row and satisfies, for constants
`tau>0`, `sigma_d^2=||v_d||_2^2` bounded above and below,

```text
T_(d,circ)=Re<e_d,B_(d,circ)e_d>>=tau,
D_(d,circ)=N_d^(-1)sum_u Re B_(d,circ)(u,u)=o(1).   (4.1)
```

Then the R-753 all-common coefficient obeys

```text
liminf_d Q_(d,all)>=tau/sqrt(2).                   (4.2)
```

#### Proof

Apply R-753 Proposition 1.1 to `B_(d,circ)`.  It is a finite algebraic
grouping on the same row, so no feature factorization or branch
compatibility is used.  QED.

For the route to continue, (4.2) must also be the coefficient of one
uniformly bounded pure-pair physical compiler, and that same compiler must
satisfy the cumulative normalized release gate `G_row-release`/`G_split`.
These are extra hypotheses, not conclusions of Proposition 4.1.

The weakest polynomial-specific new input is therefore

```text
G_square-excess:
the actual same-row excess-square kernel B_circ has a uniform positive
flat response, vanishing effective diagonal, and a bounded pure-pair
compiler on the inherited chronology.                              (4.3)
```

Raw `E[v_0^2v_1^2]>0` supplies only the product baseline and proves none of
(4.3).

---

## 5. Exact handoff

The rank-one polynomial ledger is

```text
current flat v_d
 -> external rank-one matrix with T~1, D~1/N;                 PROVED

external rank-one matrix
 -> unweighted R425 / Markov arm operator;                    FALSE in
                                                               general

multiply both physical arms by v_d
 -> raw fourth-moment kernel;                                  EXACT

raw fourth-moment positivity
 -> positive centered/top excess covariance;                  FALSE

raw nominal off-word labels
 -> honest pure-pair occurrence support;                       FALSE on
                                                               self terms

centered polynomial payload
 -> uniform bounded R733 compiler;                             NOT GIVEN,
                                                               rank and mass
                                                               grow

G_square-excess
 -> positive all-common-edge coefficient;                     PROVED
                                                               conditionally

all-common coefficient
 -> normalized pair/CI endpoint;                              G_split OPEN.
```

In simple terms, the square `E[v_0^2v_1^2]` is positive for the same reason
it is positive in a completely independent product system.  The theorem
route needs the centered excess left after that trivial product part and
needs it on honest bounded pair occurrences.  Those are precisely the
facts the rank-one identity does not provide.
