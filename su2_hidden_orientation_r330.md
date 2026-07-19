# R-330 — Hidden `SU(2)` orientations and the radial Peter--Weyl obstruction

## 0. Scope and outcome

R-325 left one compact stationarization architecture unclassified.  For a
fixed `0<c<1`, put `s=sqrt(1-c^2)` and

```text
g(z)=[[c z,-s],[s,c conjugate(z)]] in SU(2).           (0.1)
```

The defining matrix coefficient is

```text
<e_1,g(z)e_1>=c z,                                    (0.2)
```

but the projective line `[g(z)e_1]` varies with `z`; hence the saturated
stabilizer-coset theorem of R-325 does not apply.  This report asks whether
the unobserved entry in the first column can absorb the ordered cocycle
rectangles, perhaps over a new mixing clock, while (0.2) retains the physical
bad row.

The answer for this fixed-latitude family is negative, for a reason stronger
than the rectangle calculation.

1.  Mixing of a compact skew product forces the distributions of all its
    cocycle displacements to converge weakly to Haar measure.  This is an
    immediate but decisive consequence of Peter--Weyl, valid for arbitrary
    signed times.
2.  Consequently a diagonal matrix coefficient of a mixing compact cocycle
    cannot have asymptotically constant modulus `c<1` along any unbounded
    sequence.  This conclusion holds for every compact metrizable group and
    every finite-dimensional unitary representation, not only for `SU(2)`.
3.  For `SU(2)` there is a uniform finite-dimensional certificate.  If

    ```text
    x(g)=2|g_(11)|^2-1,
    P_2(x)=(3x^2-1)/2,
    ```

    then `x` and `P_2(x)` are respectively zonal coefficients of the
    three-dimensional adjoint representation and the five-dimensional
    traceless symmetric-square representation.  For every `x in [-1,1]`,

    ```text
    max(|x|,|P_2(x)|)>=1/3.                            (0.3)
    ```

    Thus if `(A_(N_m))_(11)` converges in `L2` to `c h_m`, `|h_m|=1`, at
    least one fixed nontrivial compact fiber sector has a correlation whose
    modulus tends to at least `1/3`.  The hidden off-diagonal orientations
    disappear from both witnesses.
4.  Over the physical phase factor, the first entry of the ordered rectangle
    also yields a direct nonsaturated interpolation obstruction when `c` is
    sufficiently close to one.  This is useful algebraically, but the radial
    Peter--Weyl obstruction covers every `0<c<1`, every base, and even an
    `L2`-asymptotic completion.

Therefore hidden projective orientations may or may not solve the bare
matrix-completion equations at small `c`; even if they do, the resulting
single fixed compact skew product is not mixing.  No proof based only on
twofold mixing of the physical transformation can certify it as mixing,
because an explicit fiber coefficient already fails to decay.

---

## 1. The exact hidden-orientation rectangle

Let `(W,C,nu,R)` be an invertible probability system and let
`a:W->SU(2)` be measurable.  For signed integers use

```text
A_n(w)=a(R^(n-1)w)...a(w),                            n>0,
A_0=e,
A_(-n)(w)=A_n(R^(-n)w)^(-1).                         (1.1)
```

Then

```text
A_(n+l)=A_l o R^n A_n,
A_l o R^n A_n=A_n o R^l A_l                         (1.2)
```

for all signed `n,l`.

Fix encoder times `N_m`.  Suppose, first, that

```text
(A_(N_m))_(11)=c h_m,             |h_m|=1.            (1.3)
```

Every matrix in `SU(2)` has the form

```text
[[alpha,-conjugate(beta)],[beta,conjugate(alpha)]],
|alpha|^2+|beta|^2=1.                                (1.4)
```

Hence there are arbitrary measurable hidden phases `v_m:W->S^1` such that

```text
A_(N_m)=G(h_m,v_m)
 =[[c h_m,-s conjugate(v_m)],
   [s v_m, c conjugate(h_m)]].                        (1.5)
```

Write `f^[m]=f o R^(N_m)`.  Substitution of (1.5) into the ordered rectangle

```text
A_(N_l)^[m] A_(N_m)=A_(N_m)^[l] A_(N_l)              (1.6)
```

gives the two exact complex equations

```text
c^2(h_l^[m]h_m-h_m^[l]h_l)
 =s^2(conjugate(v_l^[m])v_m-conjugate(v_m^[l])v_l),   (1.7)

v_l^[m]h_m+conjugate(h_l^[m])v_m
 =v_m^[l]h_l+conjugate(h_m^[l])v_l.                   (1.8)
```

Equation (1.7) is the first sharp compatibility condition on the hidden
orientation.  Since a difference of two unit phases has modulus at most
two, it implies

```text
c^2 ||h_l^[m]h_m-h_m^[l]h_l||_2 <=2(1-c^2).          (1.9)
```

In the nondegenerate physical phase lift of R-318, when `R` factors onto the
physical action and the two stages have been thinned as there, the left-hand
rectangle has the uniform lower bound

```text
||h_l^[m]h_m-h_m^[l]h_l||_2>=sqrt(2(1-theta)).        (1.10)
```

Thus no exact completion exists whenever

```text
c^2 sqrt(2(1-theta))>2(1-c^2).                        (1.11)
```

The same necessary inequality holds for asymptotic `L2` interpolation.  To
see this, put `alpha_m=(A_(N_m))_(11)` and suppose
`||alpha_m-c h_m||_2->0`.  The second entry has modulus
`sqrt(1-|alpha_m|^2)`, which converges in `L2` to `s` because `s>0`.
Normalize its phase off its zero set.  The `(1,1)` entry of (1.6), invariance
of `nu`, and multiplication by bounded functions then give (1.7) in `L2`
up to an error tending to zero for two large stages.  Taking norms yields
(1.9) asymptotically.

This closes the large-`c` physical-factor completion.  It does not by itself
exclude a small-`c` completion or a base whose time action does not preserve
the physical factor.  The next sections remove both restrictions as soon as
the desired skew product is required to be mixing.

---

## 2. Mixing forces Haar displacement laws

Let `K` be a compact metrizable group with Haar probability `m_K`, and form
the standard compact skew product

```text
S(w,k)=(Rw,a(w)k)                                     (2.1)
```

on `(W times K,nu times m_K)`.  Let `A_n` be its signed cocycle (1.1).

### Proposition 2.1 (Haar equidistribution of compact displacements)

If `S` is mixing, then

```text
(A_n)_*nu ->m_K weakly                                (2.2)
```

as `|n|->infinity`.  Equivalently, for every continuous `Phi:K->C`,

```text
int_W Phi(A_n(w))dnu(w)->int_K Phi(k)dm_K(k).          (2.3)
```

#### Proof

For a nontrivial irreducible unitary representation `pi` of `K`, the
Peter--Weyl matrix coefficients have Haar mean zero.  Correlating two such
fixed functions in the Haar fiber under `S^n`, and using Schur
orthogonality, shows that mixing of `S` forces

```text
int_W <p,pi(A_n(w))q>dnu(w)->0                        (2.4)
```

for every `p,q`.  For the trivial representation the integral is one.
Finite linear combinations of matrix coefficients are uniformly dense in
`C(K)`.  Equation (2.3) follows first on that dense algebra and then for all
continuous `Phi` by uniform approximation.  The definition (1.1) handles
negative times without any change.  QED.

Haar equidistribution is only a necessary condition for mixing; weighted
Peter--Weyl coefficients involving the base are also required.  It is,
however, already fatal to a fixed-latitude encoder.

### Corollary 2.2 (general diagonal fixed-modulus obstruction)

Let `pi:K->U(H)` be a finite-dimensional continuous unitary representation,
let `q` be a unit vector, and let `|N_m|->infinity`.  If, for some
`0<=c<1`,

```text
|<q,pi(A_(N_m))q>|->c in probability,                (2.5)
```

then the compact skew product (2.1) is not mixing.

#### Proof

Assume mixing.  The bounded continuous function

```text
Phi(g)=(|<q,pi(g)q>|^2-c^2)^2                         (2.6)
```

tends to zero in probability, hence in integral, on `A_(N_m)`.  Proposition
2.1 gives `int_K Phi dm_K=0`.  Haar measure has full support and `Phi` is
continuous, so `Phi` vanishes on all of `K`.  Evaluating at the identity
gives `(1-c^2)^2=0`, contrary to `c<1`.  QED.

This result is strictly outside the Cauchy-saturation theorem of R-325:
there the observed coefficient had modulus one and forced a stabilizer
coset.  Here every fixed modulus below one is excluded from a mixing compact
skew without claiming that the selected displacements approach any coset.

---

## 3. A uniform `SU(2)` certificate in dimensions three and five

For the defining representation of `SU(2)`, write

```text
alpha(g)=g_(11),
x(g)=2|alpha(g)|^2-1 in [-1,1].                       (3.1)
```

Let `V` be the real three-dimensional Hilbert space of traceless Hermitian
`2 by 2` matrices with

```text
<H,J>=(1/2)Tr(HJ).                                    (3.2)
```

Conjugation gives the adjoint representation

```text
rho_1(g)H=g H g^*.                                    (3.3)
```

For the unit vector `e=diag(1,-1)`, direct multiplication gives

```text
<e,rho_1(g)e>=x(g).                                   (3.4)
```

This three-dimensional representation has no invariant vector.

Next let `Sym^2_0(V)` be the traceless symmetric square of `V`, with the
induced five-dimensional representation `rho_2`.  If `I_V` denotes the
identity tensor and

```text
q=sqrt(3/2)(e tensor e-I_V/3),                        (3.5)
```

then `q` is a unit vector and

```text
<q,rho_2(g)q>=P_2(x(g)),
P_2(t)=(3t^2-1)/2.                                    (3.6)
```

Indeed `||e tensor e-I_V/3||^2=2/3`, and its inner product
with the corresponding tensor formed from `rho_1(g)e` is
`x(g)^2-1/3`.  The only invariant symmetric bilinear form on the adjoint
space is the scalar identity, removed by the traceless projection; hence
`rho_2` also has no invariant vector.

### Lemma 3.1 (uniform two-sector gap)

For every `t in [-1,1]`,

```text
max(|t|,|P_2(t)|)>=1/3.                               (3.7)
```

#### Proof

If `|t|>=1/3` there is nothing to prove.  If `|t|<1/3`, then
`3t^2<1/3`, so `P_2(t)<-1/3`.  QED.

### Theorem 3.2 (quantified hidden-orientation obstruction)

Let `A_n:W->SU(2)` be the cocycle of one fixed standard compact skew
product, let `|N_m|->infinity`, and suppose that for fixed `0<c<1` and
arbitrary measurable phases `h_m`,

```text
epsilon_m=||(A_(N_m))_(11)-c h_m||_2->0,
|h_m|=1.                                               (3.8)
```

Put `t_c=2c^2-1`.  Then

```text
int <e,rho_1(A_(N_m))e>dnu ->t_c,                     (3.9)

int <q,rho_2(A_(N_m))q>dnu ->P_2(t_c).                (3.10)
```

At least one of these two limits has modulus at least `1/3`.  In particular,
the compact skew product is not mixing.

#### Proof

Since all defining matrix coefficients have modulus at most one,

```text
||x(A_(N_m))-t_c||_1
 <=4 epsilon_m.                                       (3.11)
```

This proves (3.9).  On `[-1,1]`, `P_2` is `3`-Lipschitz, so

```text
||P_2(x(A_(N_m)))-P_2(t_c)||_1
 <=12 epsilon_m,                                      (3.12)
```

which proves (3.10).  Lemma 3.1 supplies the uniform gap.  If the skew were
mixing, the unweighted coefficient of every nontrivial fixed fiber
representation would tend to zero.  Both `rho_1` and `rho_2` are
invariant-free, contradicting (3.9)--(3.10).  QED.

For exact interpolation the conclusion is pointwise: the adjoint and
spin-two zonal coefficients are the constants `t_c` and `P_2(t_c)` at every
selected stage.  When `c^2=1/2`, the adjoint witness vanishes, but the
five-dimensional witness equals `-1/2`; this is precisely why a single
second-moment test would leave a false exceptional latitude.

---

## 4. Consequences for matrix completion, path expansions, and noise

### 4.1 Ordered rectangles cannot rescue mixing

Equations (1.7)--(1.8) are the full local matrix-completion conditions for
the hidden phases.  At small `c`, equation (1.7) alone does not rule out
local solutions: its right side has enough amplitude to absorb some scalar
rectangle defects.  Theorem 3.2 is deliberately independent of whether a
globally measurable family `v_m` and one generator `a` solve every
rectangle.  Any solution retains the constant radial coordinate
`|(A_(N_m))_(11)|=c`, and the adjoint/traceless-square coefficient detects
that coordinate before the hidden angle is seen.

Thus the residual question has the following exact answer.

```text
bare noncommutative completion: not classified for every small c;
completion inside one mixing compact skew: impossible for every c<1.
``` 

This is enough for the proposed contradiction architecture, which requires
the latter.

### 4.2 Free orientations and finite-state automata

The phase `v_m` in (1.5) may depend on the whole base, on all physical phase
sites, on an independent mixing clock, or on a finite-state path history.
None of these choices affects `x(A_(N_m))`.  Likewise, a unitary path
expansion which arranges destructive interference in the hidden entry but
ends with the selected amplitude `c h_m` places every selected product on
the same latitude.  Its displacement law is supported on that latitude,
whereas mixing requires convergence to three-dimensional Haar measure on
`SU(2)`.  Therefore Schur--Weyl path multiplicities and orientation
recycling cannot make all other representation sectors mix.

### 4.3 Independent noise

If independent compact noise is added but (3.8) remains true, Theorem 3.2
still applies verbatim.  If the noise randomizes the radial coordinate
enough to remove (3.8), it has also left the fixed-latitude encoder (0.1).
In particular, strict Fourier contraction gives the attenuation already
proved in R-325, while norm-one orientation recycling cannot preserve
(3.8) and simultaneously erase the two zonal witnesses.

---

## 5. Exact frontier after the obstruction

The fixed-radius `SU(2)` proposal is closed.  A materially different compact
encoder would have to satisfy at least the following necessary condition.
If `A_(N_m)` are its selected cocycle displacements and the skew is mixing,
then every continuous radial statistic of the selected matrix coefficient
must have its Haar limit.  For the defining `SU(2)` coefficient this means

```text
| (A_(N_m))_(11) |^2  converges in law to Uniform[0,1], (5.1)
```

because the first column of a Haar `SU(2)` matrix is uniform on the unit
three-sphere.  Retention of a physical phase would therefore have to come
from an angular bias coupled to the bad row while the entire radial law is
already Haar, not from the constant-latitude family (0.1).  Such a
conditional angular-bias construction would still have to solve all ordered
rectangles and all weighted Peter--Weyl mixing tests.  It is not supplied by
the nonsaturated stress of R-325.

The results here do not classify arbitrary noncompact encoders and do not
prove multiple mixing.  They give a quantified no-go theorem strictly
beyond Cauchy saturation for the only explicit hidden-orientation compact
family left by R-325.

Status: completed/registered as a radial Peter--Weyl obstruction to the
fixed-latitude hidden-`SU(2)` stationarization; no full multiple-mixing proof.
