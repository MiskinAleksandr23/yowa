# Independent hostile audit of R-762 stagewise pair-entry/split attack

## 0. Verdict

**ACCEPT AFTER REVISION, with no remaining material defect.**

The fixed-mark conditional-source construction is a valid exact stress for
the proposed soft release implication.  Its probability law, source
typing, constants, normalizations, diagonal-release ratios, pair-split
ratios, atom-projection firewall, and boundedness all check independently.
It simultaneously has

```text
S_N=aL/sqrt(M) -> a/sqrt(2)>0,
A_0/sqrt(M)=cL/sqrt(M) -> c/sqrt(2)>0,
lambda_k=1,                0<=k<t-1,
kappa_j=1,                 0<=j<t,
||Q_Nu_N||_2^2=Lc/M^t ->0,
CI source sector=0.
```

The revised Section 3.2 now handles the final split correctly.  At
`j=t-1`, the tail `alpha` is empty and all `L` matching edge labels give
nonzero vectors in that one tail.  They are the mutually orthogonal vectors
`rho_m B_l`, so

```text
||sum_(l<=L)rho_m B_l||_2^2=sum_(l<=L)||rho_m B_l||_2^2=Lc.
```

Thus `kappa_(t-1)=1` by orthogonality.  For `j<t-1`, the uniqueness
argument is valid.  The revision changes neither the stress nor any ledger
or conclusion.  The corrected frozen primary and its checker both pass;
no further primary edit is required.

The scope firewall is correct.  The construction is a conditional-source
probability model with a Bernoulli product arm marginal, not a prescribed
off-diagonal same-`T` graph hierarchy.  It disproves only a soft implication
from marked positivity, conditional iid, proper faces, PSD and fixed bounded
payload to Cartesian release.  It is neither a multiple-mixing
counterexample nor a proof of `G_row-release`.

---

## 1. Probability law, proper faces, and boundedness

For each matching block, conditional on `(m,B_j)`, the density is

```text
2^(-2t)[1+rho_m B_j V_j],
V_j=product_(i=1)^t z_(i,2j-1)z_(i,2j).
```

Because `0<rho_-<rho_+<1`, every atom has probability between
`2^(-2t)(1-rho_+)` and `2^(-2t)(1+rho_+)`, and summing over the full parity
gives total mass one.  Every nontrivial Walsh coefficient vanishes except
the full parity coefficient, which equals `rho_m B_j`.  Consequently every
proper coordinate face is uniform even conditional on the whole source.

Averaging over the independent fair sign `B_j` removes the parity term.
Independence of the source blocks then makes the complete one-arm marginal
an iid fair-sign array, independent of `m`.  Arbitrarily many arms may be
taken iid conditional on the same source, so the marked infinite
extendibility/source typing is literal.

The mark satisfies `||m||_infinity=1`.  The fixed payload `xi(x,y)=xy` is
rank-one as a two-variable tensor and has absolute value one.  Neither
depends on `L`.  Hence no moving-mark, growing-projective-budget, or
unbounded-reader effect is hidden in the example.

---

## 2. Conditional expectation classification

Let `Q_N` be conditional expectation onto
`C=sigma(m,B_1,B_2,...)`.  For

```text
v_(e_1,...,e_t)=product_i product_(u in e_i)z_(i,u),
```

the character has exactly `2t` role-coordinate factors.  A conditional
block expectation is nonzero only if every touched block contains its full
`2t`-coordinate parity.  Therefore exactly one block can be touched, and
every role edge must be the same matching edge.  This proves

```text
Q_Nv_(bold e)=rho_m B_l
```

in that case and zero otherwise.  Direct enumeration of the conditional
law agrees with this Walsh classification.

With

```text
c=E rho_m^2=(rho_+^2+rho_-^2)/2,
a=E[m rho_m^2]=(rho_+^2-rho_-^2)/2,
```

we have `c>a>0`,
`||rho_m B_l||_2^2=c`, and
`E[m|rho_m B_l|^2]=a`.  Distinct source directions are orthogonal because
`E[B_lB_r]=0` for `l!=r`.

---

## 3. Address and release normalizations

For `N=2L`,

```text
M=binom(2L,2)=L(2L-1).
```

Only the `L` matching common edges survive.  Conditional iid of the two
protected arms gives exactly

```text
S_N=M^(-1/2)sum_e E[m|Q_Nv_(e,...,e)|^2]
   =aL/sqrt(M),
A_0=sum_e||Q_Nv_(e,...,e)||_2^2=Lc.
```

Since `L/sqrt(L(2L-1))->1/sqrt(2)`, both normalized entrances have the
limits claimed in the primary.

At diagonal release `k`, survival still forces all explicitly released and
remaining common labels to equal one matching edge.  There are exactly `L`
terms of norm square `c`, so every `A_k=Lc` and every `lambda_k=1`.

At pair split `j<t-1`, a nonempty constant matching tail fixes the unique
surviving prefix and split edge, yielding `A_j^split=C_j^split=Lc`.  At
`j=t-1`, the empty-tail correction from Section 0 gives the same equality
by orthogonality.  Hence every `kappa_j=1`.  The factors in

```text
Q_pair/Q_all=product_(k<t-1)lambda_k/sqrt(M),
Q_disc/Q_pair=product_(j<t)kappa_j/sqrt(M)
```

therefore have precisely the losing scale asserted.

For the unit full-Cartesian flat,

```text
Q_Nu_N=M^(-t/2)sum_(l<=L)rho_mB_l,
||Q_Nu_N||_2^2=Lc/M^t.
```

Every surviving tuple repeats the same two uncoloured endpoints in all
roles; for `t>=2` it is removed by internal injectivity.  Thus the CI source
sector is zero in this model.

---

## 4. Atom projection and conditional-source typing

If a finite label field `mathcal L` is contained in the directing source,
the tower property gives

```text
E[X|mathcal L]=E[QX|mathcal L]=P_mathcalL(QX).
```

The weighted atom coordinates
`(sqrt(p_gamma)E[X|B_gamma])_gamma` are an isometric coordinate copy of
this projection.  Linearity proves the primary's sum rule

```text
P_mathcalL z_(alpha,e)
 =sum_(a_1,...,a_j)P_mathcalL h_(a_1,...,a_j,e,alpha),
```

while contractivity gives only an upper bound.  For
`mathcal L=sigma(m)`, independence and centering of `B_l` yield
`P_mathcalL(rho_mB_l)=0` even though the marked quadratic energy is `a>0`.
This exactly separates a quadratic marked diagonal response from a linear
coherent reader.

Likewise, for two arms iid conditional on `C` and `m in L_infinity(C)`,

```text
E[mX(Y^0)conjugate(Y(Y^1))]
 =E[m(QX)conjugate(QY)].
```

This is the required JOINT conditional-source identity.  The primary
correctly makes the transfer from a general R-753 scalar conditional on
establishing that exact typing; it does not silently identify arbitrary
bilinear positivity with the marked source scalar.

---

## 5. Remaining theorem status

The example proves that the following is not a formal consequence of the
registered soft data:

```text
positive marked all-common entrance
 -> cumulative diagonal spread and pair coherence.
```

After an actual legal stagewise entrance has independently been obtained,
the remaining origin-sensitive statement on this route is the same-row
cumulative release lemma `G_row-release`: the product of all normalized
`lambda` and `kappa` factors must stay uniformly positive, or an equivalent
bounded full-Cartesian reader must be produced.  Scalar row selection and
release selection cannot be performed separately unless the release bound
is uniform over every eligible positive row.

No cross-depth prefix compatibility is required for that conditional
rowwise statement.  But the mark, payload, source, graph chronology and
reader must be the actual same-row objects, and the bound must be uniform
along the selected stages.  R-762 correctly leaves this theorem open.
