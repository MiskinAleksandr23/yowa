# R-708 root working notes — exact bridge ledger

## 0. Current target

The desired terminal composition is not licensed by the scalar statement
`L_d -> 1` alone.  A usable exposure theorem has to output, in one literal
oldest-role cut, role-local homogeneous quadratics `Q_(d,i)` such that

```text
||Q_(d,i)||_2=1,
max_i E (|Q_(d,i)|-1)^2 -> 0,
||product_i Q_(d,i)-sigma_d||_2 -> 0,                 (0.1)
```

with all norms taken in honest fair address-cube marginals.  It must also
retain the physical occurrence typing needed to reroot a C4 role and the
global complete-address injectivity needed when every rounded payload is a
pair monomial.  Under precisely these outputs, R-703 + R-707 + R-700 and
the robust telescope in R-709 give a contradiction for `r>=5`.

The following weaker outputs are insufficient:

```text
one scalar crossed value tending one;
one abstract norm-one support functional;
one quadratic after occurrence rematricization;
one moving payload with no fixed addressed compression;
one quadratic whose marginal is a dependent eta_d slab.       (0.2)
```

R-703 Section 6 kills the second implication, R-693 kills an unlicensed
rematricized polar vector, and R-699/R-704 kill abstract payload compactness.
R-709 needs the fair cube because its arbitrary-dependent-role telescope
uses marginal `L_(2r)` hypercontractivity.

## 1. Two logically separate bridges

There are still two arrows and they must not be conflated:

```text
(E) arbitrary signed pairwise-separated bad row
      -> one fixed physical response/cut/payload family;

(Q) honest fixed R-701 response with value ->1
      -> the calibrated physical quadratics in (0.1).          (1.1)
```

R-708 presently attacks `(Q)`.  Even a complete proof of `(Q)` would leave
`(E)` unless the exposure construction is itself uniform over the moving
bad-row response and thereby proves response tightness.

## 2. Exact implication of the R-705 energy obstruction

At `r=3`, let `V` be the unnormalised quotient polynomial and, for the six
cycle edges, let `R_e` denote the squared conditional `L2` energy used in
the natural affine transport cover.  The product reference law gives

```text
sum_e E R_e = 169344.                                (2.1)
```

Two exact rank-one shape configurations have

```text
(|V|, sum_e R_e)=(1344,302592),
(|V|, sum_e R_e)=(576,59904).                        (2.2)
```

Consequently every pointwise cover

```text
|V| <= c + lambda sum_e R_e,       lambda>=0,        (2.3)
```

has expected cost at least

```text
max(1344-133248 lambda, 576+109440 lambda).
```

Its minimum occurs at `lambda=1/316` and equals

```text
72864/79 = 922.329... > 3^6=729.                    (2.4)
```

Thus no proof based only on one affine function of the summed conditional
energies can certify the required relaxed transport gap.  This does **not**
show that the transport optimum is at least `729`, and it says nothing by
itself about the stricter face-compatible program.  A surviving dual must
use genuinely configuration-dependent edge potentials, nonlinear energy
profiles, or additional face equations.

## 3. Coercivity statement that would actually suffice

A direct soft-to-terminal route would follow from a physical inequality of
the following form.  For every honest finite response tensor `K` in the
simultaneous face program, construct role-local fair-cube quadratics `Q_i`
and numbers `epsilon(K),eta(K)` satisfying

```text
1-L(K) >= Phi_r(epsilon(K),eta(K)),                  (3.1)
```

where `Phi_r(epsilon,eta)>0` whenever

```text
epsilon + r(2r-1)^r sqrt(2 eta) >= 1/256.            (3.2)
```

Equivalently, `L(K)->1` must force both the product-relation defect and the
Boolean-modulus defect to zero in the same physical cut.  Any argument that
only maximizes `E hQ` over `|h|<=1` gives `h=sgn Q` and calibrates an `L1`
support norm; it cannot force `E|Q|/||Q||_2 ->1`, as the R-703 diffuse
matching stress shows.

## 4. Immediate audit questions

1. Does the honest crossed functional admit a factorization through one
   physical conditional expectation whose operator norm is exactly one?
   R-693 shows that the known crossed normalization is not such an equality.
2. Can all simultaneous physical cuts turn the crossed scalar into a sum
   of nonnegative defects, one of which is the calibration defect in (0.1)?
   R-705 rules out the first affine conditional-energy ansatz.
3. Are the extracted pair variables functions of the actual oldest slabs,
   or only coordinates after an occurrence realignment?
4. Is the address marginal literally a fair product cube?  A generic
   `eta_d` marginal does not license Bonami hypercontractivity.
5. Is any compactness claim response-weighted?  Projectivity of the laws
   alone does not project the signed response charge (R-704).

**Status.** Working ledger only; no exposure theorem or counterstress is
claimed here.

## 5. Candidate coercivity after genuine role-factor exposure

There is a strong simplification once the raw crossed scalar has already
been converted into one honest role-factor correlation.  Let `lambda` have
product marginal on every proper role family, let every `Q_i` be a
role-local normalized homogeneous quadratic on a fair cube, and suppose

```text
sigma E_lambda product_i Q_i = 1-gamma,       sigma in {+-1}. (5.1)
```

For every target `i`, properness of the remote family gives

```text
||product_(j!=i) Q_j||_2^2=product_(j!=i)||Q_j||_2^2=1,

||Q_i-sigma product_(j!=i)Q_j||_2^2=2 gamma.         (5.2)
```

Put `a_i=E|Q_i|`.  Degree-two Bonami at `p=4` gives
`||Q_i||_4<=3`, while interpolation gives

```text
1=||Q_i||_2 <= ||Q_i||_1^(1/3)||Q_i||_4^(2/3),
a_i>=1/9.                                           (5.3)
```

Taking absolute values in (5.2), then `L1`, and using remote independence,
gives, with `delta=sqrt(2 gamma)`,

```text
|a_i-product_(j!=i)a_j|<=delta.                      (5.4)
```

Let `P=product_i a_i` and `t=sqrt(P)`.  Multiplication of (5.4) by `a_i`
shows `|a_i^2-P|<=delta`, so

```text
|a_i-t|<=9 delta.                                    (5.5)
```

Moreover

```text
|t^2-t^r|=|product_i a_i-product_i t|
 <=sum_i|a_i-t|<=9r delta.                           (5.6)
```

Since `t^2=P>=9^(-r)` and `1-t^(r-2)>=1-t`,

```text
1-a_i <= (9^(r+1)r+9) delta,
eta_i=2(1-a_i)
 <=2(9^(r+1)r+9)sqrt(2 gamma).                       (5.7)
```

Thus near-unit honest factor correlation automatically supplies the
near-Boolean calibration; no separate `E|Q_i|->1` hypothesis is needed.
After R-703 rounds `Q_i` to signs `H_i`, reroot at `i` and telescope only
over the **proper remote family**.  Independence makes every product-term
`L2` norm factor, yielding

```text
||H_i-sigma product_(j!=i)H_j||_2
 <=sqrt(2 gamma)+r sqrt(2 eta),                      (5.8)
```

where `eta=max eta_i`.  The right side is `O_r(gamma^(1/4))`.

This candidate result removes calibration and arbitrary-role-dependence
from the terminal bridge.  It does not factor the raw R-701 crossed
functional into (5.1).  That factor/exposure step remains the exact live
problem and must retain the physical oldest-role and injective-selector
typing.
