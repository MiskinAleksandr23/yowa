# R-814: matching-row frame orthogonalization and common-spatialization attack

## 0. Verdict

The frozen hard-mark normalization obstruction in the matching-row
`00/P,11/Q` pair can be removed along every already fixed common graph
subsequence.  This is a genuine improvement over R-802, but it does not
produce the required physical commutator.

Let the retained grouped atoms have frozen masses `p_gamma^g>=delta>0`,
let their current masses on matching row `d` be `q_(gamma,d)`, and put

```text
eta_d=max_gamma |q_(gamma,d)-p_gamma^g|.             (0.1)
```

For continuity-set atoms, finite-row graph convergence gives `eta_d->0`.
With

```text
e_(gamma,d)=chi_(gamma,d)/sqrt(q_(gamma,d)),
h_(gamma,d)=chi_(gamma,d)/sqrt(p_gamma^g),           (0.2)
```

the vectors `e_(gamma,d)` are orthonormal and

```text
h_(gamma,d)=sqrt(q_(gamma,d)/p_gamma^g)e_(gamma,d).
```

Consequently the frozen frame and the current atom projection satisfy

```text
S_d=sum_gamma |h_(gamma,d)><h_(gamma,d)|,
E_d=sum_gamma |e_(gamma,d)><e_(gamma,d)|,

||S_d-E_d||_op
 =max_gamma |q_(gamma,d)/p_gamma^g-1|
 <=eta_d/delta=o(1).                                (0.3)
```

Replacing an individual frozen atom multiplier by its current normalized
version also costs `O_delta(eta_d)`.  A fixed finite weighted response
catalogue therefore survives orthogonalization with an explicitly bounded
`o(1)` error.  All response weights, complex phases, inverse shifts and
normalized tails can be left in their original positions; the replacement
is made on the literal finite row before either reader WOT limit.

There are two exact qualifications.

1. Graph convergence proves (0.1) only for the fixed continuity-set
   catalogue on the chosen row sequence.  It gives neither a whole-table
   supremum over moving `(a,b)` nor uniformity over a catalogue or future
   tail selected after that row.  R-764's half-graph stress already has an
   exact projection at every parameter pair and still has the order
   property.
2. An orthogonal atom projection is not the missing pair of reader-order
   conditional projections.  It repairs normalization, not chronology,
   common spatialization, completion of the selected path, or conditional
   correlation.

For a completely frozen bounded response catalogue, the two orientations
do have a canonical simultaneous finite-row law: push the one physical
source forward by both decorated graph maps before splitting their limits.
A common subsequential joining then retains every fixed mixed moment.  But
separate `P/Q` WOT marginals do not determine this coupling, and the reader
projection sandwiches do not in general retain a moving matching-row
output/tail coefficient on it.

An exact literal Bernoulli firewall makes both failures visible.  Two
individual graph readers can converge to product while their joint graph
law retains a fixed-offset common secret.  At every finite graph row the
anchor determines all remote coordinates, so the anchor projections
collapse and commute; nevertheless a selected first-order mirror response
with one common inserted color and two opposite normalized tails is exactly
`2`.  In the joint limit the relevant conditional maximal correlation is
`1`, even though it was `0` relative to the full finite graph anchor.

Thus the matching-row status becomes

```text
fixed-catalogue frozen-frame normalization:             CLOSED with o(1);
whole moving table / later-tail uniform normalization:   OPEN;
fixed bounded catalogue simultaneous probability law:   AVAILABLE;
response-preserving paired reader-projection typing:     OPEN;
selected mirror residual = actual projection commutator: FALSE as a
                                                       soft inference;
response-specific rho_d->0:                             FALSE as a
                                                       soft inference / OPEN
                                                       for the actual table.
                                                               (0.4)
```

No universal multiple-mixing theorem and no graph-origin counterexample
are claimed.

---

## 1. Quantifiers and the current-mass lemma

Freeze one actual finite response datum before the matching row moves:
hard mark, finite surrogate, quantizer, grid, polynomial, equality
partition, atom names, occurrence colors, arms, phases, conjugations,
response coefficients, inverse shifts and the two normalized tails.  Let
`kappa_d` be the corresponding literal graph law and `kappa_d->kappa^g`
along the selected cofinal row sequence.

Choose the finitely many atom representatives as continuity sets of
`kappa^g`.  For

```text
A_gamma={L=gamma},
p_gamma^g=kappa^g(A_gamma)>0,
q_(gamma,d)=kappa_d(A_gamma),                       (1.1)
```

Portmanteau gives

```text
q_(gamma,d)->p_gamma^g                              (1.2)
```

for every retained `gamma`.  Finiteness turns pointwise convergence into
the maximum convergence (0.1).  With

```text
delta=min_gamma p_gamma^g>0,                        (1.3)
```

all sufficiently late current masses are at least `delta/2`.

Zero limiting-mass labels are not divided by zero.  Either remove them
before freezing the positive catalogue, as in R-749, or put their union
into one complement atom.  Its current mass tends to zero.  If a full
conditional-expectation partition is desired, add that complement and
support the selected response vectors on the retained union; the added
atom then contributes nothing.  For bounded response monomials, replacing
the support selector by one costs at most its vanishing mass to the
appropriate Holder power.

The order in (1.1)--(1.3) is essential:

```text
freeze finite atom catalogue and both response decorations
 -> choose one common literal graph subsequence
 -> let the matching row move
 -> orthogonalize on each finite row
 -> only then take reader limits.                    (1.4)
```

There is no inference

```text
for every fixed catalogue eta_d->0
 -> sup over a catalogue/future tail chosen after d tends to zero. (1.5)
```

The R-764 rank-two half-graph uses genuine conditional-expectation
projections at every `(a,b)` and still has opposite iterated limits.  Thus
even the stronger pointwise identity `q=p` is not a whole-table
separation or WAP theorem.

---

## 2. Exact orthogonalization and response error

The atom indicators at one row are disjoint.  On every positive current
atom define (0.2).  Then

```text
<e_(gamma,d),e_(gamma',d)>=1_(gamma=gamma'),
h_(gamma,d)=sqrt(r_(gamma,d))e_(gamma,d),
r_(gamma,d)=q_(gamma,d)/p_gamma^g.                 (2.1)
```

Let `E_d` be the projection onto their span.  Diagonalizing in the
orthonormal basis `e_(gamma,d)` gives exactly

```text
S_d=sum_gamma r_(gamma,d)|e_(gamma,d)><e_(gamma,d)|,

||S_d-E_d||_op=max_gamma|r_(gamma,d)-1|
                <=eta_d/delta.                     (2.2)
```

Thus for arbitrary bounded operators in their original order,

```text
R_d^S=sum_(a in F) omega_a
       <u_(a,d),A_(a,d)S_d B_(a,d)t_(a,d)>,

R_d^E=sum_(a in F) omega_a
       <u_(a,d),A_(a,d)E_d B_(a,d)t_(a,d)>,         (2.3)
```

one has

```text
|R_d^S-R_d^E|
 <=(eta_d/delta) sum_(a in F)|omega_a|
       ||A_(a,d)^*u_(a,d)||_2 ||B_(a,d)t_(a,d)||_2. (2.4)
```

Every complex phase remains inside `omega_a`; taking its modulus only in
the final estimate does not discard it from the scalar.  Koopman inverse
shifts are unitary and cause no loss.  The two reader orientations and
their two tails are not identified in (2.3).

For an individual atom multiplier put

```text
M^p_(gamma,d)=M_[chi_(gamma,d)/sqrt(p_gamma^g)],
M^q_(gamma,d)=M_[chi_(gamma,d)/sqrt(q_(gamma,d))].  (2.5)
```

For late rows, the mean-value theorem on `[delta/2,1]` gives

```text
||M^p_(gamma,d)-M^q_(gamma,d)||_op
 <=sqrt(2) delta^(-3/2) eta_d.                     (2.6)
```

If a fixed response monomial has at most `k` hard-mark occurrences,
telescoping its ordered product and using (2.6) bounds the total change by
`k` times (2.6) times the product of the unchanged operator bounds.  A
fixed finite weighted catalogue is therefore `o(1)` after summing absolute
weights.  This is the promised full response estimate; it does not commute
any mark past a reader or change a tail.

### 2.1 Naimark option

There is also an exact dilation.  Put

```text
c_d=max(1,||S_d||_op),       A_d=S_d/c_d,           (2.7)
```

so `0<=A_d<=E_d` and `1<=c_d<=1+eta_d/delta`.  On two copies of the atom
span define

```text
Pi_d=[ A_d                    sqrt(A_d(E_d-A_d)) ]
     [ sqrt(A_d(E_d-A_d))     E_d-A_d             ]. (2.8)
```

The diagonal operators commute, and direct multiplication gives

```text
Pi_d^2=Pi_d=Pi_d^*,       J^*Pi_dJ=A_d,
S_d=c_d J^*Pi_dJ.                                  (2.9)
```

In the atom basis (2.8) is the conditional expectation which forgets a
two-point ancillary fibre having atom-dependent probabilities.  Hence the
frame admits a Markov/Naimark dilation, not merely an abstract Hilbert
projection, after the harmless scalar `c_d=1+o(1)` is retained.

This ancillary extension is not a literal unweighted graph row of the
original transformation.  Nor is `Pi_d` one of the two reader-order
projections.  Separate Naimark dilations can therefore repair each frame,
but they do not manufacture the common physical path required by R-751.

---

## 3. What simultaneous joining is actually available

At a literal finite row both orientations are functions of one source
point.  Write all bounded data needed by the two responses into decorated
maps

```text
G_d^P:X->Z_P,             G_d^Q:X->Z_Q,             (3.1)
```

including their graph coordinates, hard labels, inserted colors, output
tests, inverse-shifted normalized tails, arm and phase labels.  The law

```text
Lambda_d=(Id,G_d^P,G_d^Q)_*mu                     (3.2)
```

is a canonical response-preserving common **finite-row probability law**.
It keeps every actual same-source mixed moment and makes no relative-
product replacement.

For one fixed finite bounded catalogue, take compact ranges (or fixed
finite truncations).  Probability compactness gives a common subsequential
limit `Lambda`.  Its `P` and `Q` marginals are simultaneous reader
clusters, and every fixed continuous response monomial passes to the
limit.  Continuity-set approximation handles the already frozen hard
atoms.  Thus the bare claim that no common probability law can ever be
formed is too strong.

What is not automatic is the stronger R-802 object:

```text
one common law + two actual reader-order conditional projections
+ the selected moving output/tail coefficient
 = one response-preserving projection path.         (3.3)
```

There are three losses.

1. Separate WOT marginal limits do not select the coupling `Lambda`.
   Replacing it by the relative product over an anchor changes full-top
   mixed moments.
2. A matching-row output vector can move with the same row as the reader.
   WOT spatialization controls fixed input and output tests, not such a
   synchronized weak--weak coefficient.
3. If a normalized tail or catalogue is selected after the matching-row
   limit in the target chronology, the common subsequence in (3.2) may
   depend on that later choice.  Fixed-catalogue compactness does not give
   the required cofinal uniformity.

The exact probability identity behind the first loss is

```text
E[m X conjugate(Y)]
 =E[m E(X|C)conjugate(E(Y|C))]
  +E[m Cov_C(X,Y)].                                  (3.4)
```

Only the first term is produced by a relative-product/projection-square
compiler.  R-756 shows that the covariance term can carry the entire
marked response.  Orthogonalizing the hard label changes neither term's
typing and does not make the covariance vanish.

---

## 4. The finite-graph projection degeneracy

For one literal reader row

```text
kappa_d=(Id,G_d)_*mu,                               (4.1)
```

the remote tuple `G_d(x)` is a deterministic function of the anchor.  On
`L2(kappa_d)` the anchor sigma-field is therefore the full sigma-field
modulo `kappa_d`, and its conditional expectation is

```text
P_(X,d)=I.                                         (4.2)
```

The one-reader identity `J_XQ_d=P_(X,d)J_R` remains true, but (4.2) shows
why it cannot be used as a small noncommuting path at the literal row.
For the joint graph law (3.2), any two reader projections obtained only by
conditioning onto invertible graph anchors collapse to the same identity:

```text
[P_(A,d),P_(B,d)]=0.                               (4.3)
```

If the full anchor is put into the common past, then also

```text
rho(A_d,B_d|R_d)=0.                                (4.4)
```

Equations (4.3)--(4.4) control only the complete deterministic graph path.
They do not make a selected first-order marked corner zero.  The selected
corner is obtained after decomposing the exact finite sorting zero-loop
and assigning different intermediate vertices to different reader/tail
sectors.  It is not the commutator in (4.3).

After weak graph convergence, the anchor need no longer determine the
remote tuple and the limiting conditional projection can be nontrivial.
Conditional expectations and their operator-norm maximal correlations are
not continuous under weak convergence of graph laws.  Thus one cannot take
the zero finite-row commutator through the limit while retaining the
selected synchronized response.

---

## 5. A literal one-`T` matching-row firewall

Let `T` be the two-sided Bernoulli shift with two independent fair sign
tracks `d,f`, and write `U^ng=g o T^n`.  The four-valued hard label

```text
L=(d,f)                                             (5.1)
```

has frozen and current masses exactly `1/4` on every translated row.  Its
normalized atom frame is therefore the genuine conditional expectation
onto `sigma(d,f)`; the frame defect (0.3) is identically zero.

For `n->infinity`, take the two literal readers `U^n` and `U^(n+1)`.  Put

```text
D_n=U^n d,                 u_n=U^n f,
h^P=df,                    h^Q=-U^(-1)(df),          (5.2)

K_n^P=P_0 M_(D_n) U^n P_top,
K_n^Q=P_0 M_(D_n) U^(n+1) P_top.                   (5.3)
```

Here `df` is the centered full top of the two sign tracks, `P_top` fixes
both displayed tails, and `P_0` fixes the centered output `u_n`.  The
inverse shift in `h^Q` is fixed before `n` moves.  Since `d^2=1`,

```text
K_n^P h^P=u_n,             K_n^Q h^Q=-u_n.          (5.4)
```

With real unit response weights and phases, the selected mirror scalar is

```text
R_n=<u_n,K_n^P h^P>-<u_n,K_n^Q h^Q>=2              (5.5)
```

at every row.  The common insertion, both normalized tails, the inverse
shift, centering, full-top selector, weights and phases are all visible.
The hard-label projection fixes every `d,f,df` feature used in (5.2)--(5.5).

On each finite graph law the anchor determines both translated readers, so
the canonical anchor projections commute exactly.  Their commutator is
zero while (5.5) is two.  This is the precise first-order-versus-completed-
path firewall left by R-802.

The limiting coupling displays the second failure.  Set

```text
Lambda_n=(Id,T^n,T^(n+1))_*mu.                     (5.6)
```

Mixing gives

```text
Lambda_n -> Lambda=mu(dx)(Id,T)_*mu(dy,dz),
                     z=Ty.                         (5.7)
```

Indeed, for fixed bounded cylinders `F,G,H`,

```text
int F(x)G(T^n x)H(T^(n+1)x)dmu
 =int F . U^n(G . U H)dmu
 ->int Fdmu int G(y)H(Ty)dmu(y).                   (5.8)
```

Both reader marginals `(x,y)` and `(x,z)` are product, but the common
coupling retains the fixed-offset secret `z=Ty`.  With

```text
R=sigma(x),       A=sigma(x,y),       B=sigma(x,z), (5.9)
```

invertibility of `T` gives `A=B` equal to the full sigma-field of `Lambda`.
Hence

```text
rho(A,B|R)=||I-P_R||=1,        [P_A,P_B]=0.         (5.10)
```

At every finite `Lambda_n`, `sigma(x)` is already full, so the analogous
conditional residual projections are zero and `rho_n=0`.  Thus

```text
rho_n=0 for every literal graph row,
rho_limit=1.                                         (5.11)
```

Weak graph convergence and product one-reader marginals do not imply the
needed response-specific conditional-correlation decay.  Conditional
maximal correlation is not lower semicontinuous in the direction that
would pass finite-row smallness to this limit.

The construction uses literal powers and fixed bounded colors of one
all-orders-mixing transformation.  It is an exact analytic matching-row
typing stress, not a realization of the entire R-767 polynomial,
incidence, critical-matching and persistence compiler.  Therefore it is
not a counterexample to multiple mixing.

---

## 6. Why Naimark and direct sums do not finish the path

The Naimark projection (2.8) can be formed separately for the two
orientations, and a finite component label can retain every complex weight
in a Hilbert direct sum.  These operations prove only

```text
frozen frame response
 = compressed orthogonal-frame response + o(1).     (6.1)
```

They do not prove

```text
selected P/Q mirror response
 =<Xi,[P_A,P_B]Psi>+o(1)                            (6.2)
```

for the actual reader-order conditional expectations.  An artificial
choice of ancillary coupling could change the commutator in (6.2) without
changing either compressed one-reader marginal.  Such a choice is not a
physical path and gives no licensed `rho` estimate.

The algebraic mismatch is unavoidable without a completion lemma.  A
commutator contains the two complete compositions

```text
P_AP_B-P_BP_A,                                      (6.3)
```

whereas the selected R-779 mirror residual contains two first-order
coefficients with generally different output vectors, weights and tails.
Equality of the two complete finite sorting paths says that their full
loop is zero; it does not identify the selected corners.  Example (5.5)
has exact frames and a canonical common law and still separates (6.2) from
the zero commutator by the order-one completion defect `2`.

---

## 7. Exact remaining matching-row gate

A sufficient next statement can now omit the frame normalization as an
independent mystery.

### `G_matching-row-decorated-R751`

After freezing one finite matching-row response catalogue in the target
order, choose one common decorated literal graph subsequence for both
orientations.  On one response-preserving physical joining require actual
sigma-fields

```text
R_d subset A_d,B_d                                  (7.1)
```

and bounded vectors `Xi_d,Psi_d` such that

```text
R_d^mr=<Xi_d,[P_(A,d),P_(B,d)]Psi_d>
       +E_d^frame+E_d^cov+E_d^comp+E_d^tail.        (7.2)
```

Here:

1. `E_d^frame` is exactly the finite-row replacement error from Section 2,
   with all frozen weights and phases retained;
2. `E_d^cov` is the actual-coupling covariance in (3.4), not silently
   replaced by a relative product;
3. `E_d^comp` contains every intermediate sorting vertex needed to turn
   the two selected first-order corners into (6.3);
4. `E_d^tail` contains any failure of simultaneous decorated convergence
   in the original later-tail chronology.

The already proved estimate is

```text
E_d^frame=o(1)                                      (7.3)
```

for a fixed continuity-set catalogue.  To close matching-row one still
needs, in the original nested order,

```text
E_d^cov+E_d^comp+E_d^tail=o(1),
rho(A_d,B_d|R_d)||Xi_d||_2||Psi_d||_2=o(1).         (7.4)
```

Then R-751 and (7.2) give `R_d^mr->0`.  Neither line of (7.4) follows from
the frozen inputs or from the frame repair.

---

## 8. Final ledger

```text
fixed continuity-set atoms on one matching-row graph sequence
 -> max_gamma|q_gamma-p_gamma^g|->0;                        PROVED

current normalization e_gamma=chi_gamma/sqrt(q_gamma)
 -> orthonormal atom family;                                PROVED

frozen frame S_d
 -> current atom projection E_d with operator error
    <=eta_d/p_min;                                          PROVED

fixed finite fully weighted response catalogue
 -> current-normalized response with o(1) error,
    tails/phases/order unchanged;                           PROVED

frozen frame
 -> exact scaled Markov/Naimark compression c_d J^*Pi_dJ,
    c_d=1+o(1);                                             PROVED

pointwise q_gamma(a,b)->p_gamma^g
 -> whole moving-table uniformity / a|b separation;         FALSE
                                                   R-764 half-graph

two decorated orientations on one literal finite row
 -> canonical common probability law;                       PROVED

separate P/Q WOT reader marginals
 -> unique response-preserving common projection joining;   FALSE

canonical finite graph anchor projections
 -> selected mirror residual commutator;                    FALSE
                                                   Bernoulli (5.5)

product one-reader marginal limits
 -> conditional rho->0 on the common joint limit;           FALSE
                                                   Bernoulli (5.6)--(5.11)

G_matching-row-decorated-R751 plus (7.4)
 -> matching-row residual tends to zero;                     PROVED

covariance/completion/tail errors and rho premise in (7.4); OPEN

matching-row sector closed;                                 NO
universal multiple-mixing theorem;                          OPEN
graph-origin counterexample;                                NONE CLAIMED.
```

The R-802 frame obstacle has therefore been reduced to a quantified
`o(1)` bookkeeping term.  The narrow point is now the response-preserving
completion/common-projection identity and its same-order conditional-
correlation estimate, not atom normalization.

---

## 9. Frozen provenance

```text
8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7  r802_actual_physical_path_commutator_attack.md
55d90f6ab352341a9bce3e6928d6e9e66e79756171ad4103c50c5abb71c0e4db  audit_r802_actual_physical_path_commutator_hostile.md
21f7d62c7792256e9d0c390f79b9141dcfb103b3ddff9a88f778d3437004dff0  r764_first_swap_hs_pairing_attack.md
54520fa52d671c6ed2b4df73fa5810cb21937c991d2fae72078b87baa62f0322  audit_r764_first_swap_hs_pairing_attack.md
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133  r756_psd_identification.md
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2  r796_fixed_reader_compiler_exhaustiveness_audit.md
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
```
