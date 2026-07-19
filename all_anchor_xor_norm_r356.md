# R-356 — Fourier norms for noisy parity replicas and the exact all-anchor tensor

## 0. Checkpoint

This note records the strongest complete Fourier calculation reached before
the requested pause.  It distinguishes three objects which must not be
conflated.

1. Independent copies of a noisy-parity triple have distributed XOR norm
   exactly `|rho|` at every tensor depth.
2. A conditional replica star with one shared anchor also has distributed
   XOR norm exactly `|rho|`, even though the maximal correlation between
   the anchor and the two remote roles together tends to one.
3. The product of stars anchored at all three roles has the explicit
   triangular Fourier form (4.4) below.  The one-star proof does not
   tensorize directly because even remote-pair modes from three different
   stars can form a cycle.  No bound for that final form is asserted here.

Even a bound for Boolean XOR outputs would exclude only parity/abelian
distillation.  A general measured Latin graph need not possess a
unit-correlation test which factors as one Boolean function of each role.

---

## 1. Noisy parity and notation

All signs take values in `{+1,-1}`.  For `0<|rho|<1`, let `P_rho` be the
law of `(A,Y,Z)` with density

```text
dP_rho/dm^3 = 1+rho A Y Z,                              (1.1)
```

where `m` is the uniform sign law.  Every proper marginal is product and

```text
E[A Y Z]=rho.                                           (1.2)
```

For a function `f` on `{+1,-1}^N`, write

```text
f=sum_(S subset [N]) hat(f)(S) chi_S,
chi_S(x)=product_(k in S)x_k.                           (1.3)
```

Parseval gives `sum_S |hat(f)(S)|^2=||f||_2^2`.

---

## 2. Independent noisy-parity copies

### Theorem 2.1 (exact tensor-depth XOR norm)

Let `(A^N,Y^N,Z^N)` have law `P_rho^(tensor N)`.  If

```text
E f(A^N)=E g(Y^N)=E h(Z^N)=0,
||f||_2=||g||_2=||h||_2=1,                              (2.1)
```

then

```text
|E[f(A^N)g(Y^N)h(Z^N)]|<=|rho|.                        (2.2)
```

The constant is sharp for every `N`.

#### Proof

Character orthogonality in one coordinate gives a nonzero moment only
when the same character is chosen in all three roles.  Independence over
coordinates therefore gives

```text
E[fgh]=sum_(empty!=S subset [N])
          rho^|S| hat(f)(S)hat(g)(S)hat(h)(S).          (2.3)
```

The empty term vanishes by centering.  Since `|rho|^|S|<=|rho|`,

```text
|E[fgh]|
 <=|rho| sum_S |hat(f)(S)hat(g)(S)hat(h)(S)|
 <=|rho| ||hat(f)||_2 ||hat(g)||_2 ||hat(h)||_infinity
 <=|rho|.                                               (2.4)
```

Taking all three functions to be the same one-coordinate dictator gives
equality in absolute value.  QED.

Thus ordinary synchronous tensor powers cannot noninteractively distil a
perfect balanced XOR from the full-support noisy-parity law.

---

## 3. One shared-anchor conditional star

Let `A` be uniform.  Conditional on `A`, let the pairs
`(Y_k,Z_k)`, `1<=k<=N`, be independent with

```text
P(Y_k=y,Z_k=z | A)=1/4(1+rho A y z).                    (3.1)
```

Equivalently, take independent uniform `Y_k`, independent signs `E_k`
with mean `rho`, and put

```text
Z_k=A Y_k E_k.                                         (3.2)
```

### Theorem 3.1 (shared-anchor distributed XOR norm)

For centered norm-one functions `f(A)`, `g(Y^N)`, and `h(Z^N)`,

```text
|E[f(A)g(Y^N)h(Z^N)]|<=|rho|,                          (3.3)
```

and equality is attained by dictators.

#### Proof

The centered space of the one-bit anchor is spanned by `A`, so it is
enough to take `f=A`.  From (3.2),

```text
E[A chi_S(Y)chi_T(Z)]
 =1_(S=T) 1_(|S| odd) rho^|S|.                         (3.4)
```

Consequently

```text
E[A g(Y)h(Z)]
 =sum_(|S| odd) rho^|S| hat(g)(S)hat(h)(S).            (3.5)
```

The diagonal operator in (3.5) has norm `|rho|`; Cauchy--Schwarz proves
(3.3), and a singleton character attains equality.  QED.

This does not contradict recovery of the anchor by a **joint** decoder of
`(Y^N,Z^N)`: the products `Y_kZ_k` are iid noisy observations of `A`, so
their majority recovers `A` with error tending to zero.  Theorem 3.1 says
that the joint decoder cannot be factored into one sign function of
`Y^N` times one sign function of `Z^N` with bias exceeding `|rho|`.

---

## 4. Exact Fourier form of the all-anchor product

Take three independent copies of the star in Section 3, indexed by their
anchor role `a=0,1,2`.  In star `a`, role `a` receives `A_a` and the other
two roles receive the vectors denoted `Y_a` and `Z_a`.  Let `W_j` be the
complete superrole assembled at role `j`.

For each `a`, choose a subset `S_a subset [N]` and put
`e_a=|S_a| mod 2`.  Formula (3.4), including the even case without the
anchor factor, gives the following complete expansion.  After fixing the
orientation of `Y_a,Z_a`, define the Fourier-coordinate maps

```text
I_0(S_0,S_1,S_2)=(e_0,S_1,S_2),
I_1(S_0,S_1,S_2)=(S_0,e_1,S_2),
I_2(S_0,S_1,S_2)=(S_0,S_1,e_2),                         (4.1)
```

where each tuple lists the anchor character and the two remote-vector
characters present in that role.  Hence, for arbitrary square-integrable
`f_j(W_j)`,

```text
E product_(j=0)^2 f_j(W_j)
 =sum_(S_0,S_1,S_2 subset [N])
   rho^(|S_0|+|S_1|+|S_2|)
   product_(j=0)^2 hat(f_j)(I_j(S_0,S_1,S_2)).          (4.2)
```

The all-empty term is the product of the three means.  Every other term
contains either one odd three-role mode, or a connected collection of
even remote-pair modes, or both.

### Proposition 4.1 (the exact tensorization obstruction)

The proof of Theorem 3.1 cannot be applied separately to the three
factors in (4.2).  A function `f_j` is allowed to couple its anchor
coordinate from star `j` with its two remote vectors from the other stars.
In particular, three nonempty even sets `S_0,S_1,S_2` form a cycle of
pair modes in which every `f_j` is nonconstant although no individual
anchor character occurs.

#### Proof

If every `|S_a|` is positive and even, then `e_a=0`, while
`I_0` contains `S_1,S_2`, `I_1` contains `S_0,S_2`, and `I_2` contains
`S_0,S_1`.  Thus all three Fourier characters are nonconstant.  Such a
term is invisible to a proof which conditions on an odd anchor mode in
one preselected star.  QED.

Formula (4.2), rather than a product of the three one-star norms, is the
correct finite problem for an all-anchor local encoder.  Determining its
balanced Boolean injective norm uniformly in `N` is left open in this
checkpoint.

---

## 5. Scope audit

1. Theorems 2.1 and 3.1 are ordinary finite-dimensional inequalities and
   require no limiting or off-diagonal assumption.
2. They treat arbitrary real `L2` functions, hence in particular balanced
   Boolean local encoders.
3. The all-anchor law is not proper-product: deleting one anchor role
   leaves the even remote-pair modes of that star.  No pairwise
   independence is assumed in (4.2).
4. No estimate for the full sum (4.2) is claimed.
5. A general full measured Latin graph can be quasirandom with respect to
   separable Boolean triple tests.  Therefore a uniform XOR bound, even if
   later proved for (4.2), would not by itself exclude every Latin
   distillation.
6. None of these abstract noisy-parity laws is asserted to be a bad
   off-diagonal cluster of a mixing `Z`-automorphism.

**Status:** completed as a Fourier-calculus checkpoint; the all-anchor
injective norm and general Latin decoding remain separate questions.
