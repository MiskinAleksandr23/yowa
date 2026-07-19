# R-903: hostile audit of the frozen R-899 off-surface firewall

## 0. Verdict

**PASS / THE COMPLETE-ROW MOMENT LAW IS EXACT AT EVERY ARITY / THE
LEDRAPPIER DUAL-MODULE ARGUMENT REALLY GIVES A MIXING ZERO-`Z^2`-ENTROPY
ACTION / ITS HORIZONTAL CYCLIC SUBACTION HAS POSITIVE ENTROPY / THE
TWO-COPY FROBENIUS PACKETS HAVE THE CLAIMED STRICT GRAM AND FULL
SEPARATION / BERGELSON--ZELADA REFUTES EXACTLY THE LISTED GROUP-GENERAL
PROPAGATION IMPLICATION / THIS IS NOT A `Z` COUNTEREXAMPLE.**

No repair to the frozen R-899 files is required.

The primary report has two logically separate negative results.

1.  A static positive sign law shows that lower product faces, a strict
    common/private packet Gram and ordinary moment positivity do not force
    a nonzero off-row `2s` moment.
2.  A stationary two-copy Ledrappier `Z^2` system shows that even strong
    mixing, zero entropy of the acting group, fixed bounded readers and
    fully separated literal graph packets do not force an ambient bad
    admissible `tilde-Sigma_3`.

Both statements survive reconstruction.  The second statement cannot be
read as a scalar result: its packet relation uses the two independent axes
of `Z^2`, and zero square-normalized entropy coexists with positive entropy
of the `e_1` subaction.  R-899 repeatedly records both distinctions.  Its
phrase “the exact strict `s=2` scalar normal form” denotes the same algebraic
packet/Gram ledger with `G=Z^2`; it does not assert scalar-`Z` graph
provenance.

The only accepted proof-method conclusion is the formal one.  Since the
Ledrappier example satisfies every premise explicitly listed in (4.14) and
the conclusion is false there, no implication using only those premises can
prove (4.14).  This does not classify every imaginable use of
Cauchy--Schwarz, van der Corput, entropy or Ramsey theory after extra
scalar-`Z` input is added.

---

## 1. Frozen boundary and dependency pins

The primary manifest
`off_surface_propagation_attack_r899.sha256` has SHA-256

```text
b4b74d28f6f99e2dfb0357816028a7de79a93712321bf0ccab1968c580b72275.
```

It freezes

```text
91fc261ffc76fbdce093da6157b581caa8b7a3640400f006de54b7508ee1d9e4
  r899_off_surface_propagation_attack.md

80f608d2217e2db6fc598e9ad931fc1e88dacade23387f92885241a36ad7750d
  verify_r899_off_surface_propagation_attack.py
```

and pins the audited scalar normal form, the R-888/R-892
Bergelson--Zelada typing and frozen R-898.  This audit additionally pins the
R-898 and R-901 manifests themselves:

```text
480be623fa579852de1db245be2760281338ed7d1ead91209cfc8166d786c3eb
  packet_surface_ramsey_attack_r898.sha256

fec7b9a8d0c978c79c44f70be2d2a5e24aa130d676c35dbb91f9a776e8fc5e3a
  audit_packet_surface_ramsey_r901.sha256
```

All three manifests validate.  The primary and dependency checkers compile
and pass.  R-901 independently confirms the exact on-surface
noncontainment/off-surface-open boundary inherited by R-899.

---

## 2. Independent reconstruction of the all-arity sign firewall

Fix `s>=2`.  Let `X` be fair, let the `B_j` be independent signs of mean
`rho`, and let all masks `A_(a,j)`, `a<s`, be independent fair signs.  Set

```text
Y_(a,j)=A_(a,j),                                      a<s,
Y_(s,j)=X B_j product_(a<s) A_(a,j).                 (2.1)
```

Consider a square-free moment, meaning that every physical label occurs at
most once.  If the last role of a touched row is absent, every selected mask
from that row occurs once.  If the last role is present, it inserts every
mask from that row, and all mask exponents are even only when all other roles
are also selected.  Independence and fairness therefore force every
nonempty touched row to be complete.

For a union of `q` complete rows, the product is

```text
X^q product_(j in J) B_j.
```

Its expectation is zero for odd `q` and `rho^q` for even `q`.  Thus, among
exactly `2s` distinct variables, the only nonzero supports are unions of two
complete rows, and their moment is `rho^2`.  This proves the claimed support
law for every `s` and every finite number of touched rows, not just the
finite checker shadows.

Every nonempty Fourier moment involving at most `s` physical variables is
zero: an incomplete row is killed, while one complete row is killed by the
fair root `X`.  Hence every marginal of size at most `s` is the fair product
law.  The complete-row packet

```text
H_j=product_a Y_(a,j)=X B_j
```

is centered, has norm one, and satisfies

```text
E H_i H_j=rho^2,              i!=j.                   (2.2)
```

Writing `B_j=rho+(B_j-rho)` gives

```text
H_j=rho X + X(B_j-rho),
```

with pairwise orthogonal private terms of squared norm `1-rho^2`.
Consequently `H_j` converges weakly to `rho X` and realizes the exact strict
common/private Gram.  The law is a genuine positive probability measure, so
the exact implication displayed as (3.7) in R-899 is false.

This static model does not have graph provenance and R-899 does not claim
that it does.  Statements about named proof operations in Section 3 are
valid only in the stated sense: those operations cannot derive a universally
true raw off-row-moment consequence from a ledger for which this positive
law is a countermodel.

---

## 3. The Ledrappier action

### 3.1 Dual module and twofold mixing

For

```text
L={x in F_2^(Z^2):x_g+x_(g+e_1)+x_(g+e_2)=0},          (3.1)
```

the character module is

```text
M=F_2[u^(+-1),v^(+-1)]/(1+u+v)
  =F_2[u^(+-1),(1+u)^(+-1)].                            (3.2)
```

The last ring is a localization of the domain `F_2[u]`, hence is a domain.
For nonzero character labels `P,Q`, the correlation of `chi_P` and a
translate of `chi_Q` is nonzero exactly if

```text
P=u^m(1+u)^n Q.                                         (3.3)
```

If (3.3) held at both `(m,n)` and `(m',n')`, cancellation in the domain
would give

```text
u^(m-m') (1+u)^(n-n')=1.
```

The valuations at the distinct irreducibles `u` and `1+u` give
`m=m'`, `n=n'`.  Thus a fixed character pair has at most one exceptional
translation.  A fixed pair of finite Fourier sums has only finitely many
exceptions, and `L2` density proves strong mixing of the Haar `Z^2` action.
This is exactly twofold mixing; the Frobenius triples below show that it is
not threefold mixing.

### 3.2 Zero acting-group entropy and positive cyclic entropy

The local rule gives

```text
x_(i,j+1)=x_(i,j)+x_(i+1,j).                            (3.4)
```

An `N` by `N` coordinate square is therefore determined by the `2N-1`
bottom symbols needed to take `N-1` successive discrete derivatives.  The
coordinate-generator pattern count is at most `2^(2N-1)`, and division of
its logarithm by `N^2` gives zero.  Since the origin-coordinate partition is
a finite generator for the full `Z^2` action, its Haar entropy is zero.  Two
independent copies still have an `O(N)` square-name bound and hence zero
`Z^2` entropy.

This does not imply zero entropy for a cyclic subaction.  Along the
horizontal line, a finite relation between coordinate characters would be a
nonzero Laurent polynomial in `u` vanishing in (3.2).  The localization is a
domain and the inclusion of `F_2[u^(+-1)]` is injective, so no such relation
exists.  Every finite horizontal coordinate family is therefore fair
product.  Translation by `e_1` has a Bernoulli coordinate factor and entropy
at least `log 2`, in particular positive.  This independently confirms the
area-normalized versus one-dimensional entropy warning in R-899.

---

## 4. Two-copy Frobenius packet calculation

Take independent Ledrappier fields `X,Y` and the diagonal action.  Put

```text
phi_1=chi^X_0,
phi_2=alpha chi^X_0+beta chi^Y_0,
alpha^2+beta^2=1,            0<alpha<1.                 (4.1)
```

The two characters are centered and orthogonal, so both readers are fixed,
bounded, centered and normalized.  For

```text
p_j=2^j e_1,                    q_j=2^j e_2,             (4.2)
```

Frobenius in characteristic two gives

```text
1+u^(2^j)+v^(2^j)=0,
chi^X_0 chi^X_(p_j) chi^X_(q_j)=1.                      (4.3)
```

Hence

```text
xi_j=(U^(p_j)phi_1)(U^(q_j)phi_2)
    =alpha chi^X_0+beta w_j,
w_j=chi^X_(p_j)chi^Y_(q_j).                             (4.4)
```

The labels `(p_j,q_j)` are distinct in the direct sum of the two dual
modules, so the `w_j` are an orthonormal sequence.  Independence of the
`Y` copy also makes every `w_j` orthogonal to `chi^X_0`.  Therefore

```text
xi_j -> alpha chi^X_0 weakly,
||xi_j||_2=1,
<xi_i,xi_j>=alpha^2 for i!=j.                           (4.5)
```

This supplies the exact strict parameter `theta=alpha^2 in (0,1)`.

All physical differences escape.  Same-axis differences have norm
`|2^i-2^j|`; cross-axis and within-row differences have norm at least
`2^min(i,j)` in any standard proper norm.  Thus every pair of physical
times in late distinct or equal packet rows leaves every finite subset of
`Z^2`.  The product action remains strongly mixing and its square-name
entropy remains zero.

There is no homomorphism `Z -> Z^2` whose cyclic image contains both
families in (4.2): every two elements of a cyclic image are collinear, while
`det(p_i,q_j)=2^(i+j)` is nonzero.  Restricting the action to a cyclic
subgroup therefore destroys the two-axis Frobenius packet geometry.  It also
does not repair the entropy hypothesis, since the `e_1` restriction already
has positive entropy.

---

## 5. Exact Bergelson--Zelada logic and its boundary

For `i<k`, rooting `<xi_i,xi_k>` at the first left reader gives one fixed
bounded four-reader correlation on `(Z^2)^3`.  Equation (4.5) puts every
selected pair point into `Bad_epsilon` for any
`0<epsilon<alpha^2/2`.

The bounded-reader extension audited in R-892 applies to every strongly
mixing action of a countable abelian group.  It says that the complementary
good set is `tilde-Sigma^*_3`; by definition it meets every admissible
`tilde-Sigma_3`.  Since good and bad are disjoint, `Bad_epsilon` contains no
admissible `tilde-Sigma_3`.

Thus the exact implication

```text
mixing zero-acting-group-entropy countable-abelian action
 +strict fully separated literal two-packet Gram
 ->ambient off-surface bad admissible tilde-Sigma_3       (5.1)
```

is false.  Zero entropy is not used by Bergelson--Zelada, but the example
has it, so including it among the group-general premises does not rescue
(5.1).

R-898/R-901 separately show that, after legal thinning, the selected packet
surface itself need not contain an admissible Ramsey sum.  R-899 correctly
combines the two boundaries: a Ramsey rescue would need a new theorem that
produces bad points off the selected surface and uses genuinely scalar
chronology, zero entropy of the one generator, or equivalent one-dimensional
rigidity.

The proposed
`G_Ramsey-off-surface-scalar-Z-propagation(s)` is only sufficient.  If true,
its admissible bad set would contradict Bergelson--Zelada and prove `G_s`.
R-899 neither proves it nor claims it is necessary.  It remains open already
for `s=2`.

---

## 6. Status ledger

```text
all-arity complete-row moment-support law;                       PASS

static lower-face/strict-Gram/positivity ->off-row 2s moment;    FALSE

Ledrappier dual-module twofold mixing proof;                     PASS
zero square-normalized Z^2 entropy proof;                        PASS
positive e_1 cyclic-subaction entropy distinction;              PASS

two-copy reader normalization and Frobenius packet identity;    PASS
orthogonality, weak convergence, strict Gram, full separation;  PASS

listed group-general off-surface implication at s=2;            FALSE
scalar-Z off-surface propagation for any s>=2;                  OPEN

R-899 is a scalar-Z counterexample;                              FALSE
R-899 proves G_2, any G_s, or universal multiple mixing;         NOT DERIVED
```

The frozen R-899 conclusion is accepted without repair.

---

## 7. References checked for scope

The algebraic calculations above are self-contained.  Their provenance
matches F. Ledrappier, *Un champ markovien peut etre d'entropie nulle et
melangeant*, C. R. Acad. Sci. Paris Ser. A-B 287 (1978), A561--A563.  The
strictly two-dimensional nature of this firewall matches T. de la Rue,
*2-fold and 3-fold mixing: why 3-dot-type counterexamples are impossible in
one dimension*, Bull. Braz. Math. Soc. 37 (2006), 503--521,
arXiv:math/0603154.  Neither reference supplies the open scalar propagation
lemma, and R-899 does not attribute such a result to them.
