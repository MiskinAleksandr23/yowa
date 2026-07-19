# Independent hostile audit of R-693

## 0. Verdict

**REJECT in its frozen form.**  The one-level even-parity completion, the
aligned trace-duality equality statement, and the rejection of the particular
R-664 scaled-polar tensor are valid.  The report also correctly refuses to
turn a crossed normalized value `1` into a contraction equality and correctly
leaves one-`T` provenance open.

The theorem-level defect is Proposition 3.1.  Its proof gets a constant
one-role Walsh character, but then identifies its exponent with zero by an
unstated faithfulness assumption.  Proper-productness gives independence
between roles; it does not give full support, or Walsh faithfulness, inside
one role.  Positivity does not repair this.  The report's own even-parity
completion is the elementary warning: a nonzero top Walsh character may be
identically one on a positive proper-product law.

There are also two local wording defects:

```text
367/100-1/4000 = 14679/4000, not 1467/400;
```

and a proper marginal of the five-pair even-parity law is the product of the
corresponding (at most four), not five, pair laws.  Neither local defect
breaks the finite conclusions.

The audited frozen inputs were

```text
54eeab5fb0459225978bd01a8f78499bb842121d583344b8344539b7a1e1960d
  cp_rematching_equality_r693.md
6341d578ec33cf9441ae237b5231e538cad09e53119dec36256100c54734422e
  verify_r693_cp_rematching.py
```

Both the R-693 checker and the independent exact R-664 characteristic-
polynomial checker completed successfully.

---

## 1. Proposition 3.1: the legal part

Assume literally, as the proposition requests, that the two families of
face relations coexist as almost-sure identities in one probability space
and that the two face restrictions commute.  Multiplying bounded unit-phase
identities in that common space is legal.  In the first direction the two
faces indexed by the endpoints of `a_0` give, for role `i`, exponent

```text
a_0 tensor a_i.
```

The corresponding multiplication in the other direction gives

```text
a_i tensor a_0.
```

Multiplication of these two identities cancels the target exponent
`a_0 tensor a_0` and leaves

```text
product_(i=1)^(r-1) chi_(b_i)(X_i)=1 a.s.,
b_i=a_0 tensor a_i+a_i tensor a_0.                  (1.1)
```

This calculation is valid only under the proposition's extra common-square
hypothesis.  Separate ordered weak limits or independent Markov resampling
do not provide such a common space.  Section 3.1 of R-693 correctly records
that provenance gap.

Because the `r-1` remote roles have product law and every factor in (1.1)
has modulus one, every `chi_(b_i)(X_i)` is almost surely constant.  For
example, taking expectations in (1.1) gives

```text
1=product_i |E chi_(b_i)(X_i)|,
```

so every factor has expectation of modulus one and is constant.  Thus the
proof through the word **constant** is sound.

## 2. Proposition 3.1: the invalid step

The next inference in R-693 is

```text
chi_(b_i)(X_i) constant a.s.  =>  b_i=0.             (2.1)
```

It is not a consequence of the stated hypotheses.  If a marginal is Haar
on a subgroup `H` of a finite Walsh group, then

```text
chi_b is identically one on H  iff  b belongs to H^perp.  (2.2)
```

The right side can contain nonzero vectors.  Proper-productness constrains
the joint law of different roles, but (2.2) is an internal one-role fact.

Here is an exact stress with the same residual shape.  In `F_2^6`, take

```text
a=(1,1,0,0,0,0),       c=(0,0,1,1,0,0),
b=a tensor c+c tensor a.                              (2.3)
```

Then `b` has weight eight and is nonzero.  On the codimension-one subgroup

```text
H={x in F_2^(6 times 6): <b,x>=0},                   (2.4)
```

the character `chi_b` is nevertheless identically one.  Independent Haar
copies of `H` in the remote roles have product law, and their residual
characters are all constant.  This is exactly the local implication used
after (1.1), and it does not force `b=0`.

The stress does not purport to supply the missing one-`T` hierarchy; it
shows that the proof's stated positivity and remote-product premises do not
license (2.1).  A complete proof of Proposition 3.1 would have to derive an
additional internal marginal fact from its common-square hierarchy.  No
such derivation appears in the report.

A sufficient repair is to add explicitly, for every remote role, either

```text
chi_b(X_i) constant a.s. => b=0
```

on the span of the residual vectors in (1.1), or full product/full support
on the cells in `supp(b_i)`.  Under that added hypothesis, the rest is
correct: for nonzero vectors over a field,

```text
a tensor c=c tensor a
```

forces `a,c` to span the same line, and over `F_2` this gives `a=c`.

## 3. Global injectivity and arity

With the faithfulness repair, the tensor-line conclusion is algebraically
valid for every `r>=3`; it does not require the R-499 numerical estimates.
The checker correctly exhausts pair incidence vectors at `r=3,4,5`, and
the general simple-tensor argument is enough for all arities.

The injectivity conclusion must be read on the **complete-address** edge
sector.  If the `2r` complete occurrence addresses are distinct, the `r`
role edges made from them are pairwise vertex-disjoint, so they cannot all
equal `a_0`.  Injectivity of complete words does not imply that their
projections to one individual address coordinate are distinct.  Therefore
the proposition cannot be applied to a single P- or Q-coordinate edge
projection without a separate identification theorem.  R-693 does not
claim that theorem and correctly lists the same-sequence extraction as
missing.

The displayed mask constants below the registered range are correct:

```text
r=3: A_3=8,   V=36,
      nu_3=(2 sqrt(34)+8)/27<1;
r=4: A_4=120, V=1728,
      nu_4=(sqrt(18096)+5 sqrt(240))/256<1.          (3.1)
```

They are only finite mask facts.  At `r=3`, the all-two Hilbert--Schmidt
base is `sqrt(90)/9>1`.  At `r=4`, the R-494 orthogonality step used that
the union of two pairs occupies at most four cells and `4<r`.  Thus R-693
correctly refuses to extend the physical R-494/R-499 package below `r=5`.

## 4. One-level even-parity cochannel

The positive one-depth completion is correct.  Haar measure on

```text
{z in {+-1}^10: product_x z_x=1}
```

has 512 atoms.  After omitting any one pair in any perfect matching, every
assignment on the remaining eight signs has exactly two extensions.  The
four retained pair blocks therefore have product uniform law.  For the
five pair parities `q_e`,

```text
product_e q_e=1
```

pointwise, hence the target-to-remote conditional expectation sends any
chosen `q_e` to the product of the other four.  The P/Q address pairs in
R-693 are all distinct.  This really disproves a one-level CP
incompatibility claim.

The sentence saying that a proper role marginal is a product of **five**
uniform pair laws is a slip: the full five-role law is precisely the
nonproduct parity law.  The checker tests the correct four-block claim.

## 5. Equality in the aligned nuclear bound

The equality analysis in Section 2 is sound.  If

```text
M=U|M|,       ||K||<=1,
```

then equality in `|Tr(K^*M)|<=||M||_1` forces one common phase and
`K=U` on `supp|M|`.  Each positive singular direction must saturate the
contraction and align with its polar image.  Conversely that restriction
gives equality.

For a conditional expectation (or a compression for which all intervening
contraction inequalities are equalities), `||Kf||_2=||f||_2` means the
bounded input is measurable from the remote variables.  A unit phase then
gives a literal hard relation.  This aligned equality result does not apply
to the crossed functional merely because its normalized numerical value is
one.

## 6. Scaled-polar rejection

The scaled-polar rejection is valid, subject to its declared R-664 Gram
factorization dependency.

The R-693 checker exactly verifies positivity of the rational polynomial
matrix `B_0`, commutation with `G`, and

```text
||I-B_0 G B_0||_infinity<10^(-70).                  (6.1)
```

The R-664 checker independently verifies the exact characteristic
polynomial of the crossed `25 by 25` Gram matrix, in particular
`lambda_min(G)>91^2`, and the radical formula for `tau_x`.  In a common
eigenbasis, positivity and (6.1) give

```text
|B_0-G^(-1/2)|<=residual/91.                         (6.2)
```

Entrywise rounding contributes operator error at most `25/(2*10^8)`.
After multiplication by the mask, Frobenius invariance under tensor
realignment bounds the realigned operator error by

```text
1771(25/(2*10^8)+residual/91)<1/4000.                (6.3)
```

The exact Rayleigh numerators in the checker exceed `(367/100)^2` for
both polar factors on every edge inside `{4,5,6,7,8}`.  Thus the true
one-factor norm is greater than

```text
367/100-1/4000=14679/4000>1467/400.                 (6.4)
```

R-693 prints the last number as an equality; it is only a convenient weaker
bound.  The weaker bound still suffices.

The perfect-matching pigeonhole is correct: after fixing `f={0,2}`, five
remaining vertices lie in the displayed set and only three outside it, so
some other matching edge lies wholly inside the set.  The radical bounds
give `tau_x<5867<6000`, and hence even the weakened estimate gives

```text
(3125/6000)^2 (1467/400)^2>1.                       (6.5)
```

Therefore the particular two-axis scaled polar tensor violates a necessary
simultaneous reorientation contraction.  This rejection needs neither a
positive completion nor a one-`T` origin argument.

One checker-coverage detail should be explicit: the R-693 script itself
uses `lambda_min(G)>91^2` and the radical expression for `tau_x` without
recomputing the characteristic polynomial.  Those facts are certified by
`verify_r664_rematching_lyapunov.py`, which this audit ran separately.

## 7. Soft aggregate and provenance

R-693 correctly identifies, rather than commits, the dangerous
substitution.  The crossed functional has norm

```text
(tau_x/3125)^2>1
```

on the single selected cut ball.  Consequently `L(K)=1` is not equality in
a norm-one contraction inequality.  The scaled polar example itself has
strict norm below one in that cut while its normalized crossed response is
one.  Kadison, Cauchy--Schwarz equality, or multiplicative-domain rigidity
cannot be invoked from that scalar value.

The report also correctly leaves two independent gaps:

1. no bad signed row has been shown to select a fixed persistent finite
   P/Q cycle and payload along one subsequence;
2. no theorem identifies the two ordered face limits with one common
   almost-sure square rather than independent Markov resampling.

Thus the frozen report does not hide a one-`T` provenance claim.  Its
overall no-proof verdict is correct, but its advertised hard face-square
theorem is not established under the stated hypotheses.

## 8. Audit status

```text
one-level even-parity completion:               ACCEPT
aligned trace-duality equality:                 ACCEPT
scaled-polar simultaneous-cut rejection:        ACCEPT
r=3,4 finite mask arithmetic/scope warning:      ACCEPT
soft aggregate and one-T frontier statement:     ACCEPT
Proposition 3.1 as stated:                       REJECT
frozen R-693 as a whole:                         REJECT
```

The minimal theorem repair is an explicit residual-Walsh-faithfulness
hypothesis, followed by a separate proof that the physical common-square
law has that property.  Neither is currently available.
