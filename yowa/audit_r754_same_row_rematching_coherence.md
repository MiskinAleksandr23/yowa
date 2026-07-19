# Independent R-754 audit: same-row rematching coherence

## 0. Verdict

**ACCEPT the corrected frozen snapshot, with the two open gates kept
separate.**  The protected Gram double count is exact, the normalization is

```text
Q_(j+1)/Q_j=kappa_j/sqrt(M),
```

and the fixed-length cumulative product theorem follows by iteration.  The
base-`B` word table has signed-gap multiplicity at most `N`, and the Bernoulli
Walsh edge family is a literal one-`T` local Gram stress with `kappa=1`.

The report now correctly does **not** identify the R-753 entrance with the
start of this Gram chain.  R-753 gives the all-common node `pi_all`; R-754's
positive Gram calculation starts at the protected node `pi_pair`.  Therefore

```text
G_pair-entry: pi_all -> protected pi_pair
G_split:      protected pi_pair -> pi_disc
```

are distinct unproved requirements.  The conditional contradiction needs
both, together with the already stated bounded compiler/collision endpoint.

The Bernoulli scope is also now correct.  The underlying separated vertex
coordinates have product fixed-arity laws, whereas the derived edge variables
are not jointly product: on every triangle

```text
Y_(uv) Y_(vw) Y_(uw)=1.
```

Thus the construction certifies a local graph-typed Gram obstruction, not a
bad nonproduct PI cluster and not a full marked R-519 compiler carrying the
R-753 entrance.

No proof or counterexample to multiple mixing follows.

Audited files:

```text
0d6d19e7369c5cccac3e7bce2f4630539103ca25899290b5b499cbf54313ed71  r754_same_row_rematching_coherence.md
5b236f7304f665bb788be854bed8c21844b77e3b353e4a3923a479fb67a6c477  verify_r754_same_row_rematching_coherence.py
```

---

## 1. Protected Gram double count

For fixed `j<t`, abbreviate

```text
z_(alpha,e)=sum_(a in E^j)h_(a,e,alpha).
```

In the raw `sigma_j` sum, the first `j` ket and bra labels are independently
summed while `e` and `alpha` are common.  Therefore

```text
sum_(a,b)<h_(a,e,alpha),h_(b,e,alpha)>
 =||z_(alpha,e)||^2.
```

Summing `e,alpha` gives `R_j=A_j`.  At `sigma_(j+1)`, the two copies of `e`
are independently summed as well, so the same expansion gives

```text
R_(j+1)=sum_alpha ||sum_e z_(alpha,e)||^2=C_j.
```

This uses only the Gram representation.  It does not require a mixing limit,
a tensor factorization, an exchange of limits, or an endpoint-disjoint mask.
The last omission is harmless only because the primary explicitly leaves
collision deletion as a separate physical step.

Cauchy gives

```text
0<=C_j<=M A_j.
```

The lower endpoint is attainable by cancellation and the value `kappa=1` is
attained by an orthogonal family.  Hence positive semidefiniteness, even with
entrywise nonnegative Gram entries, does not yield the required
`Omega(sqrt(M))` coherence.

---

## 2. Normalization and cumulative theorem

The partition `sigma_j` has `t+j` address blocks.  With all common physical
factors frozen, R-738 therefore gives

```text
Q_j=K M^(-(t+j)/2)R_j.
```

Equivalently, after incorporating `M^(-(t+j)/2)` into `K_j`,

```text
Q_j=K_j A_j,
Q_(j+1)=K_j M^(-1/2)C_j.
```

For `A_j>0`, division proves the asserted ratio.  Iterating it over a fixed
number `L` of compatible splits proves

```text
Q_L=Q_0 product_(j<L)(kappa_j/sqrt(M)).
```

Thus a positive lower bound for that product is a valid sufficient scalar
closure.  The word "weakest" in the primary is read in the stated restricted
sense: among hypotheses imposed only on the cumulative product, it avoids an
unnecessary per-split lower bound.  It is not a claim of logical necessity if
one permits compensation by an uncontrolled `Q_0`; in the protected
unit-vector setting the coefficients are uniformly bounded anyway.

The stability conclusion is also correct: for fixed `L`, uniform boundedness
of the finitely many `Q_j` and
`max_j|kappa_j/sqrt(M)-1| -> 0` make the sum of adjacent differences tend to
zero.

---

## 3. Exact base-`B` gap capacity

Let `B=2r+1` and

```text
c(w)=sum_i w_i B^i,
delta_i=v_i-u_i.
```

If two signed gaps agree, their difference is a base-`B` relation whose
coefficients have absolute value at most `2(r-1)`.  At the largest nonzero
digit, its leading magnitude is at least `B^k`, while all lower digits have
total magnitude strictly below

```text
2(r-1)(B^k-1)/(B-1)<B^k.
```

This is impossible.  Hence the numerical signed gap determines `delta`.
For fixed `delta`, coordinate `i` has exactly `r-|delta_i|` ordered
realizations, so the multiplicity is

```text
product_i(r-|delta_i|)<=r^d=N.
```

Multiplication by `L_d` preserves multiplicities and makes every nonzero
address difference at least `L_d`.  The construction is triangular; the
primary correctly does not promote it to a frozen infinite chronology.

---

## 4. Bernoulli Walsh stress and its exact scope

For distinct address times and an unordered edge `e={u,v}`,

```text
Y_e=x_(s_u)x_(s_v).
```

Then `Y_eY_g` is the Walsh character supported on the symmetric difference
of the two endpoint sets.  Its mean is zero unless `e=g`, and every `Y_e` has
norm one.  Consequently

```text
<Y_e,Y_g>=1_(e=g),
A=C=M,
kappa=1,
Q_new/Q_old=M^(-1/2).
```

This kernel is invariant under every simultaneous permutation of the edge
labels and transpose, while the address table still has the exact gap bound.
It therefore refutes a soft finite-stage inference from positivity,
second-moment label symmetry, one-row powers, and gap capacity to a
`sqrt(M)` lower coherence estimate.

Three firewalls are essential and present in the corrected primary:

1. The edge catalogue is not jointly product; triangle parity is an exact
   higher-order relation.  Productness belongs to the underlying Bernoulli
   vertex row.
2. The construction realizes the local Gram family for one split, not a full
   protected marked compiler carrying the R-753 nonproduct entrance.
3. The finite-stage address tables are not one predeclared infinite
   chronology.

Accordingly it does not disprove either `G_pair-entry`, the origin-sensitive
`G_split`, or the target theorem.

---

## 5. Independent checker coverage

`verify_audit_r754_same_row_rematching_coherence.py` independently checks:

1. the frozen primary and primary-checker hashes;
2. the full `h_(bold e)` raw sums against the `z_(alpha,e)` formulas at every
   adjacent split of small exact rational Gram systems;
3. the exact unit normalization and cumulative product for square `M`;
4. exhaustive finite base-`B` gap multiplicities and their product formula;
5. the Walsh identity kernel, its permutation symmetry, pairwise independence,
   and its nonproduct triangle identity;
6. scope guards requiring both `G_pair-entry OPEN` and `G_split OPEN` and
   forbidding a theorem/counterexample overclaim.

The checker does not and cannot certify either open origin lemma.
