# R-906: independent hostile audit of frozen R-904

## 0. Verdict

**PASS / FINITE-VALUED CHANNEL RE-EXPOSURE LEGAL / SAME GRAPH ROW AND
SIGNED CHRONOLOGY PRESERVED / FIXED COMPLEX SCHUR PALETTE AND UNIFORM
ONE-SITE INFORMATION VERIFIED / SIX-TRANSLATE `o(N)` MODULUS IS TRULY
UNIFORM ON MOVING BELOW-GAP TRIPLES / R-891 MOVING-PARTITION DEFECT
GENUINELY AVOIDED / HULL AND REPLICA QUANTIFIERS CORRECT / ONLY THE STRICT
`s=2` TENSORIZATION GATE REMAINS OPEN.**

The frozen R-904 report passes this audit.  Its new positive result is
exactly the following limited statement.  Starting from the strict
order-three channel of audited R-865, one may choose the exposing readers
`phi,psi` to be centered and finite-valued before selecting the scalar
tail.  Consequently, for every late moving Schur triple, both

```text
X_i=xi_i,                  Y_(j,k)=xi_k-theta xi_j        (0.1)
```

use fixed finite alphabets, and one fixed finite partition `P` gives

```text
H((X_i,Y_(j,k))_[0,N)) <= 6 H(P_[0,N)) = o(N)            (0.2)
```

with a rate independent of `i,j,k`.  This is a real uniform estimate, not
the invalid pointwise-to-moving diagonal inference found in R-885 and
re-audited in R-891.

R-904 does not prove the complementary linear block-information lower
bound.  Its gate
`G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)` remains open,
as do the strict `G_2` gate, triple mixing, every higher-arity gate, and the
universal Rokhlin implication.  No scalar graph counterexample is claimed.

---

## 1. Frozen provenance

The primary manifest `scalar_z_interval_entropy_attack_r904.sha256` has
SHA-256

```text
3b1ea3f6c995cf0fcae668a12819a94d24fee25659dadff58c4d1ac3c49ddbfc.
```

It freezes

```text
7ec5ca1d7a931e044221cd61c5004fdaf537b4bf570c2fd2e33ef5ecaa5e1dd8
  r904_scalar_z_interval_entropy_attack.md

471ea2b87818fad5aacaf078914008591e72503566d7a7a328cbfe5121406d8c
  verify_r904_scalar_z_interval_entropy_attack.py.
```

It also pins the combined audited R-865 bundle, repaired R-879 and its
R-891 audit, R-899 and its R-903 audit, and R-900 and its R-902 audit.  The
primary manifest and all its direct entries pass.  The primary checker
compiles and passes.  This audit did not edit either frozen primary file.

The independent R-906 checker uses a complex fourth-root packet model and
an alternate rational replica parameter.  These finite calculations test
the covariance conjugates, fixed alphabets, Pinsker ledger, signed
below-gap selector, six-interval count, hull inequalities, product faces,
and Fourier formula.  As usual, a deterministic checker does not prove the
open chronological tensorization lemma.

---

## 2. Finite-valued exposure is made at the legal choice point

Let

```text
H=L2_0(mu),
K_0:H tensor H -> H,
B_fin={f in H : f has finite essential range}.           (2.1)
```

Subtracting the mean from a finite simple approximation preserves finite
range and gives density of `B_fin` in `H`.  Hence
`B_fin algebraic-tensor B_fin` is dense in the Hilbert tensor product.  If
`K_0(phi tensor psi)` vanished for every pair in `B_fin`, linearity would
make it vanish on the algebraic tensor span and continuity would make
`K_0=0`.  Thus the already nonzero channel has a pair

```text
0!=phi,psi in B_fin,          K_0(phi tensor psi)!=0.     (2.2)
```

This argument selects one pure tensor, not merely a finite sum: if the
image of a finite sum is nonzero, at least one summand has nonzero image.
The normalizing number

```text
d=||phi||_2 ||psi||_2                                         (2.3)
```

is therefore positive.

Crucially, (2.2) is chosen on the already Pinsker-localized mixing
zero-entropy factor and for the already frozen nonproduct cluster.  It is
chosen before the R-865 scalar selector.  There is no later quantization of
a witness and no approximation depending on a graph row.  The graph
pullbacks still use the same signed times:

```text
xi_l=(U^(a_l)phi)(U^(b_l)psi)/d.                         (2.4)
```

Graph convergence gives `xi_l -> eta=K_0(phi tensor psi)/d` weakly, and
twofold mixing gives `||xi_l||_2^2->1`.  The response is nonzero, so

```text
theta=||eta||_2^2>0.                                    (2.5)
```

If `theta=1`, the same conditional-variance equality used in R-865 gives
the fixed bounded centered rank-one decoder for this newly chosen tensor.
The audited R-823/R-865 zero-entropy norm-one exclusion applies to every
such tensor, not just to the older arbitrary bounded witness.  Therefore
this exposure is also in the strict branch `0<theta<1`.

Finally the R-865 recursion may be rerun for (2.4).  At stage `n` it imposes
the finitely many Gram tolerances and also requires both new physical times
to be at least `n` from each other and from all older selected physical
times.  Neither requirement changes (2.2), the cluster, or the graph row.
Thus weak convergence, tail-uniform Gram convergence, and the fully signed
chronology are all preserved.

---

## 3. The Schur covariance and fixed-palette information bound

Let the complex Hilbert convention be

```text
<f,g>=int conjugate(f) g dmu.                            (3.1)
```

Write `m_l=E xi_l` and `C_(r,s)=<xi_r,xi_s>`.  Centeredness
and `|a_l-b_l|->infinity` give `m_l->0`.  For (0.1), the Hermitian
covariance is exactly

```text
Cov_H(X_i,Y_(j,k))
 =E[conjugate(X_i-m_i)(Y_(j,k)-E Y_(j,k))]
 =C_(i,k)-theta C_(i,j)
   -conjugate(m_i)(m_k-theta m_j).                       (3.2)
```

The tail-uniform Gram law and the vanishing means therefore give, uniformly
on ordered late triples,

```text
Cov_H(X_i,Y_(j,k)) -> theta-theta^2
                    =theta(1-theta)>0.                  (3.3)
```

This verifies the signs and conjugates hidden in R-904's `+o(1)` notation.
With the opposite Hilbert convention the displayed factors are conjugated,
but the same real limit results.

Let

```text
A={uv/d : u in range(phi), v in range(psi)}.             (3.4)
```

Then every `X_i` has alphabet contained in the same finite set `A`, and
every `Y_(j,k)` has alphabet contained in the same finite set
`A-theta A`.  The number `theta` may be irrational; it is nevertheless one
fixed real coefficient, so the latter set is still finite.  No regression
coefficient, reader, partition, or quantizer moves with the triple.

For the joint law `p` and the product `q=p_X tensor p_Y`, (3.1) gives

```text
Cov_H(X,Y)=sum_(x,y) conjugate(x)y [p(x,y)-q(x,y)].       (3.5)
```

If `|X|<=M_X` and `|Y|<=M_Y`, then

```text
|Cov_H(X,Y)| <= M_X M_Y ||p-q||_1.                       (3.6)
```

Choose a tail on which (3.3) has modulus at least
`delta=theta(1-theta)/2`.  Pinsker, in nats, yields the explicit uniform
bound

```text
I(X_i;Y_(j,k))
 =D(p||q)
 >=(1/2)||p-q||_1^2
 >=delta^2/(2 M_X^2 M_Y^2)=:gamma>0.                    (3.7)
```

Changing the logarithm base merely changes `gamma`.  No lower bound on
individual atom masses is needed.

Using `theta` rather than the exact finite-triple regression coefficient is
essentially harmless and correctly typed.  It leaves the residual in (3.3)
positive while preventing a moving continuum of output alphabets.

---

## 4. The six-translate entropy bound is genuinely uniform

Put

```text
P_phi=sigma(phi),       P_psi=sigma(psi),
P=P_phi join P_psi.                                      (4.1)
```

This is one fixed finite partition.  At anchor `t`, `X_i(t)` reads
`phi` at `a_i+t` and `psi` at `b_i+t`; `Y_(j,k)(t)` additionally reads the
four analogous cells from rows `j,k`.  Hence the full length-`N` output is
measurable with respect to exactly six translated role intervals:

```text
(P_phi)_[a_i,a_i+N),    (P_psi)_[b_i,b_i+N),
(P_phi)_[a_j,a_j+N),    (P_psi)_[b_j,b_j+N),
(P_phi)_[a_k,a_k+N),    (P_psi)_[b_k,b_k+N).             (4.2)
```

Stationarity and refinement by `P` give, for every signed center `c`,

```text
H((P_phi)_[c,c+N)), H((P_psi)_[c,c+N))
 <=H(P_[c,c+N))=H(P_[0,N)).                             (4.3)
```

Subadditivity now proves

```text
H((X_i,Y_(j,k))_[0,N)) <=6H(P_[0,N)).                   (4.4)
```

The right side contains neither an index nor a physical diameter.  Since
`h_mu(T)=0`,

```text
epsilon_N=6H(P_[0,N))/N ->0,                             (4.5)
```

and (4.4) reads `H<=epsilon_N N` simultaneously for every fixed or moving
triple.  Overlap of some intervals can only decrease the entropy and is not
used in this upper bound.

This is precisely why the R-891 objection does not recur.  R-891 rejected
the implication

```text
for every frozen moving partition Q_r, h(T,Q_r)=0
 ->H((Q_r)_[0,N_r))=o(N_r),                              (4.6)  FALSE
```

because the convergence modulus could depend on `r`.  R-904 instead has
one fixed `P`, a fixed number six of its translates, and the common explicit
modulus (4.5).  It never applies pointwise entropy convergence to a moving
family.

### 4.1 Below-gap diagonal

The selector inherited from R-865 may be labelled so that every two centers
in rows whose selected indices are at least `L` are more than `L` apart.
Thus, after choosing `N`, take `i_N<j_N<k_N` beyond `3N`; their six physical
centers are pairwise more than `3N` apart.  Then freeze the triple and run
the `N` anchors.  The legal order is

```text
N ->distance requirement 3N ->late triple ->N-anchor block.           (4.7)
```

The uniform bound (4.4) applies after this moving choice.  No mixing rate is
required, and no fixed triple is asked to support an unbounded sequence of
below-gap windows.

The six centers in (4.2) are the only centers used by the Schur output.
No extra time-zero reader is hidden in `(X_i,Y_(j,k))`.  A route that also
introduced a root word would have to add its interval to its own entropy
ledger; R-904 makes no such claim here.

---

## 5. Convex hull and growing-replica quantifiers

For a finite row set `J` with `2m` centers, put

```text
C_J={a_j,b_j:j in J},        D_J=max C_J-min C_J.         (5.1)
```

The union of all length-`N` role intervals is contained in the signed
integer hull

```text
[min C_J, max C_J+N),
```

whose length is exactly `N+D_J`.  Therefore

```text
H(R_(J,N)) <=2m H(P_[0,N))
and
H(R_(J,N)) <=H(P_[0,N+D_J)).                            (5.2)
```

Both inequalities are correct but useful in different regimes.  If `J` is
fixed, then `D_J` is fixed and the second bound is `o(N)`; for large `N` the
role intervals overlap, so this regime no longer has below-gap privacy.  If
the `2m` centers are pairwise more than `3N` apart, ordering them gives

```text
D_J>3N(2m-1),                                            (5.3)
```

so R-904's weaker displayed `>=` is valid.  There is no upper bound on
`D_J/N` for a superlacunary selector.  The fact that
`H(P_[0,L))=o(L)` therefore supplies neither `o(N)` nor `o(H_N)` after the
substitution `L=N+D_J`.

Likewise, `2mH(P_[0,N))=o(N)` is valid only for fixed `m`.  When the Fano
decoder chooses `m=m_N->infinity`, the multiplier moves and zero entropy
alone gives no uniform conclusion.  R-904 keeps these two quantifier forks
explicit and does not exchange their limits.

---

## 6. The scalar stationary firewall is correctly scoped

An atomless standard probability space supports at time zero independent
fair signs `A,Y_l` and independent biased signs `B_l` with `E B_l=rho`.
Defining

```text
Z_l=A B_l Y_l,                 H_l=Y_l Z_l=A B_l          (6.1)
```

gives the exact one-site ledger stated in R-904:

```text
P(Y_l=y,Z_l=z|A=a)=1/4(1+rho a y z),
E(H_l|A)=rho A,
<H_l,H_q>=rho^2 for l!=q,
H_l ->rho A weakly.                                      (6.2)
```

All distinct pairs among `A,Y_l,Z_l` are independent fair signs, and the
rows are iid conditional on `A`.  Full support for `0<rho<1` prevents an
exact finite decoder, while the diagonal average converges to `rho A`.

Translating these fixed functions by the given scalar transformation makes
every fixed finite vector process a factor of that same transformation.
It is therefore mixing and zero entropy.  The nontrivial root block entropy
tends to infinity: ordinary mixing lets one choose arbitrarily long finite
sparse catalogues whose root signs are arbitrarily close to independent,
and every such catalogue is contained in a sufficiently long contiguous
interval.  At the same time its entropy rate is zero.  Thus the Fano
schedule in R-904 is legal.

For complex `f,g`, direct Walsh expansion gives

```text
E[A conjugate(f(Y))g(Z)]
 =sum_(S:|S| odd) rho^(|S|) conjugate(f_hat(S))g_hat(S), (6.3)
```

and the diagonal multiplier on every surviving level has modulus at most
`rho`, proving the stated separable bound.  The conjugates are in the right
places.

This construction varies `Y_l,Z_l` with the replica label.  It does not
represent the rows as powers of two fixed readers, is not an off-diagonal
graph joining, and is not a counterexample.  It refutes only an implication
from stationarity, scalar zero entropy, product faces, and relative iid
replicas to positive temporal innovation.

---

## 7. Exact surviving gate and arity scope

For every moving below-gap triple, R-904 has proved both

```text
I(X_i;Y_(j,k))>=gamma>0,
H((X_i,Y_(j,k))_[0,N))=o(N) uniformly.                   (7.1)
```

These assertions are compatible: a zero-entropy process can repeat positive
one-site dependence redundantly.  What remains is a new same-one-`T`
chronology theorem giving either

```text
I((X_i)_[0,N);(Y_(j,k))_[0,N))>=cN                      (7.2)
```

on some moving below-gap diagonal, or the sufficient causal innovation
lower bound of R-904 Section 6.  Either lower bound contradicts (4.4), but
neither is proved by one-site Pinsker, ordinary mixing, zero entropy, the
four-edge identity, or the replica laws.

The complete audited ledger is therefore

```text
finite-valued pure top-channel exposure before scalar selection       PASS
nonzero response, normalization, and strict theta branch              PASS
same signed graph chronology and tail-uniform selector                 PASS

fixed alphabets A and A-theta A                                       PASS
Hermitian covariance ->theta(1-theta)                                 PASS
uniform one-site MI by total variation and Pinsker                     PASS

six translated fixed-P interval ledger                                PASS
one common moving-triple o(N) modulus                                  PASS
below-gap diagonal and signed-center quantifiers                       PASS
R-891 moving-partition defect avoided                                  PASS
hull length N+D_J and diameter lower bound                             PASS
fixed-m versus moving-m_N scope                                        PASS

scalar stationary replica/Fourier firewall                            PASS
literal two-fixed-reader graph origin of the firewall                  FALSE

linear block MI / positive-density conditional innovation             OPEN
strict centered graph gate G_2                                        OPEN
triple mixing from current inputs                                      OPEN
higher gates G_s, s>=3                                                 OPEN
universal multiple mixing                                              OPEN
same-one-T graph counterexample                                        NONE.
```

The final R-906 verdict is **PASS**.  The gain is the fixed-palette uniform
complexity half of the strict triple entropy route, and only that half.
