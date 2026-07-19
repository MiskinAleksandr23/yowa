# Hostile audit of R-816: decorated common readers and covariance

## 0. Verdict

**PASS / COMMON LAW EXISTS, COVARIANCE AND COMPLETION REMAIN OPEN.**  The
frozen R-816 report, checker, and manifest have their advertised hashes.
The fixed-catalogue decorated compactness claim, uniform-integrability
qualification, exact anchor/covariance split, conditional-correlation
typing, graph-limit discontinuity, anchor-enlargement ledger, and Bernoulli
tradeoff are correct.

No primary repair is required.  R-816 proves that the two orientations can
be kept on one actual same-source subsequential probability law after the
finite response data have been frozen.  It does not turn their selected
first-order residual into a physical projection commutator, make the
conditional covariance small, provide a previsible enlarged anchor, or
give a subsequence uniform over later tail choices.  The gate in Section 7
is a sufficient conditional interface whose premises remain open, not a
proof of matching-row decay.

---

## 1. Decorated compactness and its quantifiers

At each literal row, both graph orientations and every selected response
decoration are measurable functions of the same source point.  Once a
finite bounded catalogue is frozen, the pushforward

```text
Lambda_d=(Id,G_d^P,G_d^Q,U_d^P,U_d^Q,Z_d^P,Z_d^Q,
          labels,arms,phases)_*mu                  (1.1)
```

is therefore a canonical common physical law, not an invented relative
product.  The scalar ranges are compact.  The graph/base coordinates have
fixed tight marginals on standard probability models, so finite-product
tightness and a subsequence give a joint limit.  Equivalently, one may
record the finitely many bounded response values themselves as compact
coordinates.

Every fixed polynomial in those scalar coordinates is bounded continuous
and hence passes to the limit.  Finite hard labels can be recorded as
discrete coordinates; the already frozen continuity-set formulation gives
the same conclusion.  Thus the complete finite weighted response, with
both tails and all complex coefficients retained, survives one common
subsequence.

The order is exactly

```text
freeze one finite bounded decorated catalogue
 -> choose a common subsequence
 -> pass its fixed response monomials.               (1.2)
```

It does not give a subsequence chosen before a tail which the target
chronology selects later.

For merely `L2`-bounded moving decorations, weak convergence of the joint
law does not preserve their product.  Bounded second moments separately
give only an `L1` bound on the products, not uniform integrability.  The
standard stress

```text
U_n=Z_n=n on an event of probability 1/n^2, and 0 otherwise
```

has `||U_n||_2=||Z_n||_2=1` and `U_n,Z_n->0` in probability, while
`E(U_nZ_n)=1`.  R-816 explicitly requires fixed truncation followed by an
independently licensed uniform-integrability removal.  It does not hide
that assumption.

---

## 2. Exact orthogonal response ledger

Let `C` be a proposed common anchor on the decorated limit,
`P_C=E(.|C)`, and `Q_C=I-P_C`.  Orthogonality gives, for arbitrary complex
`U,Z in L2`,

```text
<U,Z>=<P_CU,P_CZ>+<Q_CU,Q_CZ>.                    (2.1)
```

The two cross terms vanish.  With the convention
`<U,Z>=E(conjugate(U)Z)`, the second term is exactly

```text
E(conjugate(U)Z)
 -E(conjugate(E(U|C))E(Z|C)),                      (2.2)
```

the integrated conditional covariance.

Applying (2.1) separately to the two orientations and only then summing
with the original complex weights gives

```text
R^mr=R^anchor_C+R^cov_C+E^frame,
E^frame=o(1).                                      (2.3)
```

No phase is replaced by its modulus in this identity, no inverse shift or
tail is identified, and no multiplier is commuted through a reader.

If `C subset A,B`, `Q_CU` belongs to the `A`-residual space, and `Q_CZ`
belongs to the `B`-residual space, then the definition

```text
rho(A,B|C)=||(P_A-P_C)(P_B-P_C)||
```

gives

```text
|<Q_CU,Q_CZ>|
 <=rho(A,B|C)||Q_CU||_2||Q_CZ||_2.                (2.4)
```

This can kill a response term only when the actual decorated variables have
the stated field typing on the same law and the weighted bounds vanish in
the target order.  Proper-face productness and separate fixed-test WOT
limits do not supply that premise.  If an insertion multiplier is pulled
out of `Z`, it commutes with `P_C` only when it is `C`-measurable; otherwise
the R-802 multiplier commutators return.  R-816 avoids an illicit step by
keeping the ordered insertion inside `Z`.

---

## 3. Why finite graph covariance zero does not pass to the limit

On every finite graph law the full source point determines all graph
coordinates and decorations.  Therefore its anchor sigma-field is full:

```text
P_(C,d)=I,             Q_(C,d)=0,
R_d^cov=0.                                      (3.1)
```

The associated reader-order projections collapse, so their commutator is
also zero.  This finite degeneracy does not say that the selected
first-order scalar is zero.

In a standard weak graph limit, a moving coordinate such as `U^n f`
becomes a new remote coordinate which need not be measurable from the
limiting source coordinate.  Hence conditional expectations do not obey

```text
P_(C,d)=I -> P_C=I.                                 (3.2)
```

Once the decorated scalar law converges, (2.1) gives exactly

```text
lim_d <U_d,Z_d>-<P_CU,P_CZ>=<Q_CU,Q_CZ>.           (3.3)
```

The right side is not compactness error; it is the response stored in the
row-scale information lost by the standard anchor factor.  Retaining the
full relation in an ultraproduct would keep `P_C=I`, but would also keep the
reader projections trivial.  These are different limiting objects, and
R-816 does not identify them.

---

## 4. Anchor enlargement trades one gate for another

For `C_U=C join sigma(U)`, the output is measurable and

```text
Q_(C_U)U=0,
<U,Z>=<U,P_(C_U)Z>.                                (4.1)
```

Adjoining every output of a finite catalogue therefore kills every term
in `R^cov`.  But the new field moves with the matching row and is not a
common past fixed before that row.  It may also reveal the reader secret,
making both residual reader spaces and their commutator zero.  Finally,
(4.1) remains one first-order projected coefficient; it supplies neither
`P_AP_B-P_BP_A` nor the missing intermediate sorting vertices.

Thus covariance can be moved into `R^anchor` algebraically without being
cancelled.  Enlarging all the way to the full decorated field makes
`P_A=P_B=P_C=I`: covariance and `rho` are zero, the commutator is zero, and
the selected scalar may still be nonzero.  No previsible physical path has
been manufactured.

---

## 5. Exact Bernoulli tradeoff

In the R-814 Bernoulli model, the selected coefficients satisfy

```text
K_n^P h^P=u_n,            K_n^Q h^Q=-u_n,
R_n=<u_n,K_n^P h^P>-<u_n,K_n^Q h^Q>=2.            (5.1)
```

The joint laws converge to

```text
Lambda=mu(dx)(Id,T)_*mu(dy,dz),          z=Ty,      (5.2)
```

and the two output occurrences become the same centered sign `U`, with
`Z^P=U` and `Z^Q=-U`.

For the natural limiting anchor `C_0=sigma(x)`, mixing makes these signs
independent of `x`, so

```text
R^anchor_(C_0)=0,       R^cov_(C_0)=2.             (5.3)
```

The reader fields `A=sigma(x,y)` and `B=sigma(x,z)` coincide with the full
field because `z=Ty` and `T` is invertible.  Consequently

```text
rho(A,B|C_0)=1,         [P_A,P_B]=0.               (5.4)
```

After adjoining the complete reader secret,
`C_1=C_0 join sigma(y)=A=B`, the exact ledger is

```text
R^anchor_(C_1)=2,       R^cov_(C_1)=0,
rho(A,B|C_1)=0,         [P_A,P_B]=0.               (5.5)
```

Already adjoining the selected sign `U` kills its covariance, although
unused reader information can keep `rho` equal to one; R-816 distinguishes
that intermediate anchor from (5.5).  Thus the advertised tradeoff

```text
(anchor,covariance,rho)=(0,2,1) -> (2,0,0)          (5.6)
```

is exact, and the commutator is zero at both ends.  The scalar has moved
between the two orthogonal summands, not vanished.

This is a literal-power analytic response stress.  It does not realize the
full R-767 incidence, persistent witness, critical matching, and response
chronology.  It refutes the soft anchor inference, not the theorem and not
multiple mixing.

---

## 6. Scope of the sharpened gate

`G_decorated-common-reader-covariance-completion` requires, in the original
order, all of the following: a common decorated law uniform over legal
later tails; a previsible common field; cancellation or a vanishing typed
`rho` bound for the covariance sum; an exact completion of the projected
first-order corners to a physical commutator; and decay of that commutator
and every completion/tail error.

If all these premises hold, equations (2.3)--(2.4) and the triangle
inequality make the matching-row scalar vanish.  That conditional
implication is correct.  R-816 explicitly labels the covariance/rho,
completion, and later-tail premises open.  It does not use the statement of
the gate as its own proof.

---

## 7. Audit ledger

```text
primary report/checker/manifest hashes;                         PASS
fixed bounded decorated common-law compactness;                 PASS
continuity-set and later-tail quantifier order;                  PASS
L2-product uniform-integrability qualification;                 PASS
exact complex anchor/covariance decomposition;                  PASS
conditional-rho field typing;                                  PASS
finite graph anchor degeneracy;                                PASS
conditional-expectation discontinuity at graph limits;         PASS
anchor-enlargement ledger;                                     PASS
Bernoulli (0,2,1) -> (2,0,0), commutator zero;                  PASS
separate marginals do not determine covariance;                PASS
analytic-stress-only R-767 scope;                              PASS

response-specific covariance/rho decay;                        OPEN
previsible common-past alignment;                              OPEN
physical first-order-to-commutator completion;                  OPEN
later-tail uniform decorated convergence;                       OPEN
G_decorated-common-reader-covariance-completion premises;       OPEN
matching-row compiler / multiple mixing;                        OPEN
material flaw requiring primary repair;                        NONE.
```

## Frozen primary bundle

```text
r816_decorated_common_reader_covariance_attack.md
verify_r816_decorated_common_reader_covariance_attack.py
decorated_common_reader_covariance_r816.sha256
```
