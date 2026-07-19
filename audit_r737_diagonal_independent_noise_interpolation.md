# Independent hostile audit of R-737

Frozen primary artifacts:

```text
diagonal_independent_noise_interpolation_r737.md
SHA-256 858a6dfdeab7bb9c0cd7a5a1e564df1796b52ca5c2d9a7e83b4a7b5e546db2d0

verify_r737_diagonal_independent_noise_interpolation.py
SHA-256 67183085154c3a87e5c3ee88698ab2d1ce0255792ddc1e6b3ea3ddf719dd55ff

diagonal_independent_noise_interpolation_r737.sha256
SHA-256 784f924b5b9abcb879781910ce51419538263f35572641e348c82594a24b0b12
```

The frozen manifest and primary checker pass.  This audit does not modify a
frozen primary file.

## Verdict: ACCEPT

R-737 proves an exact **conditional** diagonal-to-independent closure.  It
does not prove that a marked one-`T` coefficient supplies its hypotheses.
The logical content is the following implication at fixed even amplified
arity `R=2t>=6`:

```text
positive normalized coefficient on a declared initial edge partition
+ one finite canonical-flat R-519 pair-local compiler from fixed y
+ o(1) total normalized rematching cost
 -> positive exactly N^(-R)-scaled independent-edge response
 -> collision removal -> positive complete-injective response
 -> contradiction by the uniform R-733/R-506/R-516 endpoint.       (0.1)
```

All three antecedents in (0.1) are explicit.  Uniform Boolean/address-noise
stability is used only to make degree finite; it is not identified with the
pair-local compiler or with rematching stability.  R-425/R-519 positivity is
not identified with the required initial aggregate.  The conclusion is
therefore honest, and the missing origin bridge remains labelled open.

The independent finite checker verifies the full partition-overlap formula,
the distinction between the one-block and protected pair partitions, the CI
count, the exact physical scale, the epsilon ledger, Bonami and influence
tails, and the counterstresses below.  No rejection finding remains.

---

## 1. Address partitions and their exact overlaps

For a partition `pi` of the `R` ordered edge slots, R-737 uses

```text
v_pi=M^(-|pi|/2) sum_(one edge label per block)
                         tensor_(i<=R) delta_(e_(B_pi(i))).        (1.1)
```

The map from a block-label assignment to its tensor is injective, even when
two different blocks happen to receive equal edge labels.  Consequently
there are exactly `M^|pi|` orthogonal summands and `||v_pi||_2=1`.

Let `j(pi,tau)` be the number of blocks in the equivalence relation generated
by the blocks of `pi` and `tau`.  A tensor occurs in both supports precisely
when its labels are constant on those generated blocks.  Hence

```text
<v_pi,v_tau>
 =M^(j(pi,tau)-(|pi|+|tau|)/2),
|<v_pi,v_tau>|^2
 =M^(2j(pi,tau)-|pi|-|tau|).                         (1.2)
```

The audit checker enumerates all small partitions and their actual tensor
supports before comparing with (1.2); it does not assume the formula.
Equation (1.2) gives exactly

```text
all-common versus discrete:     overlap^2=M^(1-R),
one block split:                overlap^2=M^(-1),
all-common versus pi_pair:      overlap^2=M^(1-t).    (1.3)
```

The R-519 protected Gram diagonal has

```text
pi_pair={{i,i+t}:1<=i<=t},       |pi_pair|=t,          (1.4)
```

not the one-block partition.  Its `t` underlying edges may themselves be
mutually endpoint-disjoint, but each is repeated in the ket and bra slots.
Thus it still has at most `R` distinct endpoints among the `2R` endpoints
required at the final quadratic endpoint.  R-737 never promotes (1.4) to a
positive all-common coefficient or to a CI coefficient.

Every nondiscrete partition repeats an entire unordered edge in two role
slots and therefore has zero literal CI support.  At the discrete partition,
the number of ordered `R`-tuples of unordered edges with all `2R` endpoints
distinct is

```text
(N)_(2R)/2^R.                                         (1.5)
```

Dividing (1.5) by `M^R` gives the displayed CI mass, which tends to one for
fixed `R`.  Direct enumeration at small `N,R` agrees with (1.5).

The attenuation in (1.3) applies to the canonical coordinatewise uniform
projection.  It is not a Hilbert-space no-go for arbitrary contractions:
the norm-one rank-one map `|z><b|` sends the common unit vector `b` exactly
to the independent unit vector `z`.  R-737 states this caveat and demands
physical provenance rather than using the abstract map.

---

## 2. Exact physical normalization and the terminal contradiction

With `M=N(N-1)/2` and `c_N=2sqrt(M)/N`, evenness of `R` cancels every square
root and gives

```text
(c_N sigma^2)^R M^(-R/2)
 =((4M/N^2)^(R/2)) (sigma^2)^R M^(-R/2)
 =(2 sigma^2/N)^R.                                  (2.1)
```

Thus the discrete hybrid has the literal R-519 `N^(-R)` scale.  Earlier
hybrids retain `M^(-|pi|/2)`; replacing all of them by the terminal
normalization would insert the very dimension loss that the open lemma is
supposed to overcome.

The lower-bound budget is conservative.  From

```text
Re Q_d^orig(pi_0)>=epsilon,
|Q_d(pi_0)-Q_d^orig(pi_0)|<=epsilon/16,
I_d^rem=o(1),                                         (2.2)
```

take a tail with `I_d^rem<=3epsilon/16`.  Telescoping gives

```text
Re Q_d(pi_R)>=epsilon-epsilon/16-3epsilon/16
                  =3epsilon/4.                       (2.3)
```

Only compiled coefficients are telescoped.  No unconstructed original
hybrid at an intermediate partition is used, and the fixed approximation
error in (2.2) is not mislabeled `o_d(1)`.

Partition the terminal edge sum by the number `v` of distinct endpoints.
For `v<2R`, R-478 together with the fixed R-733 payload bounds makes the
aggregate collision contribution tend to zero.  The sole `v=2R` term is the
globally complete-injective selector.  For example, on a further tail where
the collision aggregate has modulus at most `epsilon/8`, (2.3) leaves CI real
part at least `5epsilon/8`.

The compiler hypothesis supplies exactly the uniformity needed here: fixed
finite role/cut catalogue, bounded component count and global coefficient
`ell1` mass, bounded centered two-cell factors, and no growing address mask.
Therefore the CI term lies in one fixed R-733 class.  R-733's uniform version
of R-506/R-516 sends it to zero, contradicting the positive lower bound.
There is no probability-average `N^(-2R)` substitution and no application of
the CI theorem before collisions have been removed.

---

## 3. What noise stability does, and what remains assumed

For a licensed product-address Efron--Stein decomposition, orthogonality
gives exactly

```text
||h-T_rho h||_2^2
 =sum_A (1-rho^|A|)^2 ||P_A h||_2^2.                 (3.1)
```

On degrees at least `K+1`, the multiplier is at least
`1-rho^(K+1)`, so

```text
||(I-P_<=K)h||_2
 <=||h-T_rho h||_2/(1-rho^(K+1)).                    (3.2)
```

First choose `rho` uniformly near one and then choose fixed `K` so the
denominator is bounded below.  This proves uniform degree tightness.  The
influence alternative is the equally exact Markov bound

```text
||(I-P_<=K)h||_2^2<=I(h)/(K+1).                      (3.3)
```

Neither (3.2) nor (3.3) identifies an edge-incidence partition.  A response
may have all its bounded-degree mass on a repeated-edge diagonal, with zero
CI projection.  Nor does bounded degree imply that each role uses the
R-519 two-cell payload: a generic degree-`K` term may use `K` cells per role
or hide a growing address catalogue.  R-737 therefore adds, rather than
derives, one finite canonical-flat pair-local compiler with a global
component `ell1` bound.

Once that compiler exists, approximation of the fixed base payload

```text
y^(J)=sum_(a<=J)c_a tensor_j h_(j,a)                 (3.4)
```

is uniform in depth.  A degree-`K` finite compiler has at most the displayed
`J^(2K)` post-square choices and coefficient mass bounded by `L^(2K)`.
The tensor telescoping inequality

```text
||y^(tensor k)-z^(tensor k)||_2
 <=k A^(k-1)||y-z||_2                               (3.5)
```

survives the finite contraction/polarization catalogue.  This controls local
projective complexity only after provenance has been assumed; density alone
does not construct it.

Finally, `I_d^rem=o(1)` is a physical normalized hybrid hypothesis, not the
Boolean influence in (3.3).  The two quantities live on different ledgers.
No R-425 conditional-square identity is cited as an equality between adjacent
partition hybrids.

---

## 4. Hostile implication stresses

Four exact stresses confirm that the hypotheses cannot be silently weakened.

1. For `P=|v_pi><v_pi|`, after `j` successive block splits the energy is
   `M^(-j)`.  Positivity and norm one therefore do not make normalized
   rematching cost small.
2. The rank-one contraction `|z><b|` maps common to independent with no loss,
   while the canonical coordinatewise projection retains only
   `M^((1-R)/2)z`.  An abstract contraction is not physical interpolation.
3. In the Cartesian common/grid model with `s` roles,

   ```text
   <B_Ny,D_Ny>=N^((1-s)/2)||y||_2^2,
   E(B_Ny|S_N)=N^((1-s)/2)D_Ny.                       (4.1)
   ```

   Here `S_N` is the separately permutation-invariant rolewise empirical
   algebra, not the full labeled-coordinate algebra.  Direct finite Haar
   averaging reproduces (4.1).  A parity character of degree `N` has noise
   eigenvalue `rho^N`, so bounded `L2` and `L-infinity` norms give no uniform
   fixed-degree tail.
4. R-736's product-majority family is almost invariant under the relevant
   finite sets of genuine time shifts while its external Bernoulli
   base-coordinate noise stability degenerates.  Its Walsh degree is not
   automatically the physical hierarchy address-cell degree.  R-737 uses it
   only as an origin-free no-arrow, not as a typed counterexample.

These stresses are compatible with the theorem because its compiler and
rematching assumptions exclude them; none refutes the conditional closure.

---

## 5. Dependency and status audit

The uses of the frozen inputs have the correct scope.

- R-425 supplies conditional-square positivity but duplicates a completed
  remote configuration; it does not split one address block in a fixed
  chronology.
- R-519 supplies the protected pair partition and the physical scale; it does
  not supply a positive unit-normalized aggregate on that partition.
- R-434 supplies the exact common/grid attenuation stress.
- R-478 removes the fixed-complexity collision sectors only after the
  independent-edge hybrid has been reached.
- R-733 supplies uniform moving-payload control because the compiler bounds
  are fixed before depth moves; R-506/R-516 then kill the CI endpoint.
- R-736 is kept external to the licensed hierarchy-noise hypothesis.

The theorem deliberately fixes even `R=2t>=6`; it does not use an odd arity
under square-root cancellation.  The initial partition may be `pi_pair`, the
stronger one-block partition, or another declared positive typed partition,
but no positivity on any of them is inferred from the marked coefficient.

The final status is therefore:

```text
conditional normalized rematching closure:                       PROVED;
noise stability alone -> pair incidence/rematching:               NOT CLAIMED;
marked beta -> the three physical hypotheses:                     OPEN;
counterexample to unrestricted multiple mixing:                   NOT CLAIMED.
```

## Final classification: ACCEPT

R-737 is a correct conditional frontier theorem with exact normalization and
an explicit open origin bridge.  It neither closes unrestricted multiple
mixing nor overstates the implication of noise stability.
