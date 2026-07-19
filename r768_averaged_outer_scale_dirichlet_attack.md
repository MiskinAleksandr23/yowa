# R-768C: averaged outer-scale Dirichlet and Blum--Hanson attack

## 0. Verdict

The special root leaf

```text
d_(L,R)=U^[L]f-U^[R]f                              (0.1)
```

does have a useful averaged structure which is invisible in the bare
weak--weak normal form.  For one fixed root-cycle tail, write

```text
B_n(t)=<U^[-t]x_n,K_f calR^[-t]h_n>,
K_f=P_0M_fV_kappa P_top.                           (0.2)
```

Intertwining and invariance collapse the apparently synchronized diagonal
to one ordinary orbit coefficient:

```text
B_n(t)=int U^[t]f conjugate(x_n)V_kappa h_n dmu
      =<U^[t]conjugate(f),z_n>,
z_n=conjugate(x_n)V_kappa h_n.                     (0.3)
```

The harmless conjugations in (0.3) depend on the Hilbert-space convention.
The important point is that the test `z_n` does not contain `t` for one
fixed tail.  The frozen polynomial catalogue makes `z_n` uniformly bounded
in `L2` (in fact in `Linf`).

Consequently there is a genuine conditional gain.  If the **same** finite
response catalogue and the same tails `z_(alpha,n)` can be used for `M`
legal, widely separated surrounding pairs `(L_j,R_j)`, then a
Blum--Hanson Gram bound gives

```text
sum_(j<=M)|D_(j,n)|^2<=C_catalogue,                 (0.4)
```

uniformly in the moving root-cycle index `n`.  Hence **for each `n`** one
candidate has `|D_(j,n)|<=C_catalogue^(1/2)M^(-1/2)`.  The minimizing branch
may depend on `n`.  A fixed asymptotically small branch follows only after
one common thinning on which all finitely many candidate defects converge;
retaining the response additionally requires a fixed positive-density
subfamily whose response survives that same thinning.  Under those explicit
quantifiers this is a real route to a small synchronized coefficient and
uses neither compactness nor a WAP diagonal exchange.

The registered construction does not currently supply its premise.
Changing `L,R` changes the completed flat, the evaluated response marks and
the telescoped remote tail.  R-767B/C permits one common adaptive quantizer
for a prescribed finite family of laws; it does not identify the resulting
physical payloads `z_(alpha,n;L,R)` as one common vector, or give a Bessel
bound for their branchwise diagonal pairings.

This is an exact rather than cosmetic loss.  In the positive parity joining
of the Bernoulli shift, for arbitrarily many pairwise separated candidates
one may take

```text
z_(j,n)=chi_{L_j},
B_(j,n)(L_j)=1,                 B_(j,n)(R_j)=0,     (0.5)
```

with the special leaf (0.1), weakly-null `x_n,h_(j,n)`, uniform bounds and
product proper marginals.  Thus every branch has synchronized coefficient
one although the translates `U^[L_j]f` are exactly orthogonal.  Averaging
the leaf and the test separately loses exactly a factor `1/M`; signed
polarization retains the value only by replacing one two-point coboundary
with a `2M`-term signed leaf, which is not one literal hierarchy row.

The parity joining is not a separated graph cluster of its Bernoulli
marginal, so this is not a counterexample to the origin-sensitive theorem.
It proves that the missing input is precisely an outer-history retention
or branchwise Bessel statement, not another application of qualitative
mixing.

The scope-exact ledger is

```text
one fixed synchronized-root tail
 -> ordinary orbit coefficient (0.3);                         PROVED

common tails across M BH-separated legal surrounding pairs
 -> square-sum bound (0.4) and one O(M^(-1/2)) defect;         PROVED

positive-density response retention on one fixed subfamily
+ common finite thinning of every candidate scalar
 -> one fixed response-retaining small-limit branch;           PROVED
                                                        conditionally

pointwise square-sum bound alone
 -> one fixed branch small on the whole tail;                   FALSE
                                                   rotating-spike stress

R-767 adaptive common grid across finitely many laws
 -> common physical tails z_(alpha,n) across those laws;       NO ARROW

boundedness + proper marginals + special coboundary
 -> branchwise Bessel bound when the tails adapt to L_j;       FALSE
                                                   parity packet stress

averaging leaf and payload separately
 -> retain the average physical branch response;               FALSE
                                                   exact loss factor 1/M

relative-square or random-sign polarization
 -> one legal two-point side leaf;                              FALSE

literal one-T graph origin
 -> required outer-history Bessel/retention packet;             OPEN.
```

No graph-origin counterexample and no multiple-mixing theorem is claimed.

---

## 1. Collapse to an ordinary orbit coefficient

Let

```text
calR=U_0^[tensor(r-1)]
```

on the remote top space.  Diagonal invariance of `kappa` gives

```text
V_kappa calR^[-t]=U^[-t]V_kappa.                  (1.1)
```

Because `U^[-t]x_n` is centered, `P_0` may be removed inside its pairing.
Put `y_n=V_kappa P_top h_n`.  With the convention
`<a,b>=int conjugate(a)b dmu`, (0.2) becomes

```text
B_n(t)
 =int conjugate(U^[-t]x_n) f U^[-t]y_n dmu
 =int f U^[-t](conjugate(x_n)y_n)dmu
 =int U^[t]f conjugate(x_n)y_n dmu.                (1.2)
```

This proves (0.3).  If an inherited response arm conjugates `f`, replace
`f` by its conjugate.  All norm and Gram estimates are unchanged.

Only the centered part `f^0=f-int f dmu` matters in a difference:

```text
B_n(L)-B_n(R)
 =int (U^[L]f^0-U^[R]f^0)z_n dmu.                 (1.3)
```

At one frozen polynomial depth every occurrence color is bounded.  The
leaf `x_n` has a uniform `Linf` bound.  Each centered remote quadratic
payload does too, so `h_n` is uniformly bounded in the remote product
space.  Conditional expectation is an `Linf` contraction.  Hence

```text
sup_n||z_n||_2<=sup_n||x_n||_infinity
                    sup_n||V_kappa h_n||_infinity=:C<infinity. (1.4)
```

This fixed-catalogue bound is sufficient below; no compactness of `K_f` is
used.

---

## 2. The conditional outer-packet lemma

### Lemma 2.1 (Blum--Hanson analysis bound)

Let `f^0 in L2_0(mu)`, let `M>=2`, and choose distinct exponents
`t_1,...,t_M` so that

```text
|<U^[t_i]f^0,U^[t_j]f^0>|<=eta/M       (i!=j).     (2.1)
```

Then for every `z in L2(mu)`,

```text
sum_(j<=M)|<U^[t_j]conjugate(f^0),z>|^2
 <=(||f^0||_2^2+eta)||z||_2^2.                    (2.2)
```

#### Proof

The Gram matrix of the `M` orbit vectors has diagonal `||f^0||_2^2` and
the sum of the absolute off-diagonal entries in each row is at most `eta`.
Its operator norm is therefore at most `||f^0||_2^2+eta`.  The norm of the
associated analysis operator is the square root of that Gram norm, which
is exactly (2.2).  QED.

Mixing lets one choose arbitrarily large finite sets satisfying (2.1).
For a finite family of nonconstant polynomial exponent maps, choose the raw
surrounding parameters recursively so that (2.1) holds simultaneously for
every relevant color.  This is a finite condition and is compatible with
making all R-730 gaps larger.

### Proposition 2.2 (common-tail outer selection)

Fix a finite response catalogue `alpha in A`.  Suppose that for `M` legal
surrounding pairs `(L_j,R_j)` its defect has the form

```text
D_(j,n)=sum_(alpha in A)c_alpha
 [<U^[ell_(alpha,L_j)]conjugate(f_alpha^0),z_(alpha,n)>
  -<U^[ell_(alpha,R_j)]conjugate(f_alpha^0),z_(alpha,n)>], (2.3)
```

where the coefficients and the vectors `z_(alpha,n)` do not depend on
`j`, and `sup_n||z_(alpha,n)||_2<=C_alpha`.  Choose the two exponent
families to satisfy (2.1), separately for each `alpha`, with one fixed
`eta`.

Then there is a constant `C_*`, depending only on the frozen catalogue,
such that

```text
sum_(j<=M)|D_(j,n)|^2<=C_*                         (2.4)
```

for every `n` and every `M`.  In particular, some `j` satisfies

```text
|D_(j,n)|<=sqrt(C_*/M).                            (2.5)
```

If at least `rho M` candidates, `rho>0`, retain the required positive
response at that same `n` and (2.4) holds on that subfamily, one of those
candidates obeys

```text
|D_(j,n)|<=sqrt(C_*/(rho M)).                      (2.6)
```

#### Proof

Cauchy--Schwarz in the finite `alpha` index bounds `|D_(j,n)|^2` by a
catalogue constant times the sum of the squares of its left and right
orbit coefficients.  Sum in `j` and apply Lemma 2.1 to each left and right
family.  This proves (2.4).  The minimum over `M`, or over `rho M`, terms
gives (2.5)--(2.6).  QED.

The estimate is uniform in the moving root-cycle test.  For fixed `M`, if
the minimizing pair depends on `n`, finite pigeonhole gives one pair on an
infinite subsequence, but says nothing about its complementary tail.  Since
there are only finitely many bounded candidate defects, one can first thin
`n` so that all of them converge.  Passing (2.4) to the limit then gives one
fixed branch with limiting defect at most `sqrt(C_*/M)`.

That scalar thinning is harmless only if it is licensed before the branch
is installed in the hierarchy.  It also does not by itself retain the
response.  A response conclusion requires a fixed set `J_good`,
`|J_good|>=rho M`, such that the grouped response of every `j in J_good`
survives the same thinning.  Applying (2.4) on `J_good` then selects one
fixed response-retaining branch with limiting defect bounded by (2.6).

### Rotating-spike quantifier firewall

For fixed `M`, the bounded array

```text
D_j(n)=1_(j=n mod M)                                (2.7)
```

satisfies `sum_j|D_j(n)|^2=1` for every `n`, and its pointwise minimum is
zero when `M>=2`.  Nevertheless every fixed `j` has `limsup_n|D_j(n)|=1`.
Thus (2.4) alone gives neither a fixed full-tail branch nor convergence.
On a subsequence of one residue class all `D_j` do converge, illustrating
exactly why the common thinning above repairs the defect estimate.  If a
putative retained response is carried only by the rotating active branch,
that thinning does not also produce a fixed response-retaining small
branch.  Fixed-subfamily retention is a separate premise.

In a stagewise hierarchy one may instead let `M->infinity` and choose one
finite legal pair at each stage, but this is only a pointwise construction
until the chosen stages are embedded in one licensed nested subsequence.

Call the missing construction input

### `G_outer-common-tail-retention`

At arbitrarily large finite packet sizes, the actual response has a
fixed positive-density family of legal surrounding histories with a common
finite representation of the form (2.3), and one licensed common thinning
on which their defect and response scalars converge and the retained grouped
lower frame holds on that same family.

Proposition 2.2 would turn this input into a small physical corner defect.
The statement is origin-sensitive but is not registered.

---

## 3. Why a common adaptive label is not a common tail

R-767B/C closes a different finite-family problem.  After finitely many
unmarked ordered laws are extracted, one grid can be chosen whose cells are
continuity sets for all those laws.  The same bounded continuous surrogate
and then the same polynomial approximation can therefore be used in all
listed orders.

Evaluation of that polynomial still occurs on the flat belonging to the
chosen outer history.  Changing a surrounding parameter changes the word
times.  In the exact marked expansion it changes transported occurrence
colors and, after the one-insertion telescoping, the remote matching
payloads.  Thus the common formula supplies in general

```text
z_(alpha,n;j),                                      (3.1)
```

not the `z_(alpha,n)` of (2.3).

Uniform boundedness alone gives only

```text
|<U^[t_j]f,z_(alpha,n;j)>|<=||f||_2 C_alpha,        (3.2)
```

whose square sum grows like `M`.  The analysis inequality (2.2) cannot be
applied with a different test in each summand.  A finite common grid fixes
atom names and approximation coefficients; it does not make the evaluated
physical histories one vector.

One could replace common tails in Proposition 2.2 by the formally weaker
branchwise estimate

```text
sum_(j<=M)|D_(j,n)|^2<=C_*                         (3.3)
```

on a positive-density response-retaining family.  But (3.3) is already the
precise outer-history Bessel/retention gate.  The next section shows it is
not a consequence of the soft R-767A operator data.

---

## 4. Exact adaptive-tail parity stress

Let `T` be the fair Bernoulli shift and let `kappa_par` be the `r`-fold
coordinatewise parity joining.  For a finite set `A subset Z`, write

```text
chi_A(x)=product_(k in A)x_k.                      (4.1)
```

Every proper marginal of `kappa_par` is product, and

```text
V_(kappa_par)(tensor_(a=1)^(r-1)chi_A)=chi_A.      (4.2)
```

Fix any `M`.  Choose `2M` pairwise distinct and arbitrarily separated
integers

```text
L_1,...,L_M,R_1,...,R_M.                           (4.3)
```

Let `q_n` escape all of them and put, for each branch `j`,

```text
f=chi_{ {0} },
x_n=chi_{ {q_n} },
h_(j,n)=tensor_(a=1)^(r-1)chi_{ {L_j,q_n} },
z_(j,n)=conjugate(x_n)V h_(j,n)=chi_{ {L_j} }.     (4.4)
```

The leaf and every remote factor are centered.  As `n->infinity`, `x_n`
and every fixed-`j` remote tensor are weakly null.  All bounds are one.
Yet

```text
B_(j,n)(L_j)=<chi_{ {L_j} },chi_{ {L_j} }>=1,
B_(j,n)(R_j)=<chi_{ {R_j} },chi_{ {L_j} }>=0,
D_(j,n)=1.                                         (4.5)
```

The orbit vectors `U^[L_j]f` and `U^[R_j]f` are exactly orthonormal, the
strongest possible Blum--Hanson input.  Nevertheless

```text
sum_(j<=M)|D_(j,n)|^2=M.                           (4.6)
```

The failure is exactly that the test tracks the chosen outer translate:
`z_(j,n)=U^[L_j]f`.  This is the synchronized phenomenon in finite-packet
form.

The stress is positive, diagonally invariant and proper-product, but it is
not a separated graph cluster of the Bernoulli marginal, which mixes of all
orders.  Hence (4.6) does not refute an origin-sensitive estimate such as
`G_outer-common-tail-retention`.  It does refute deriving that estimate
from the special coboundary, bounded colors, weak nullness and proper
marginals alone.

---

## 5. Exact averaging and polarization losses

In the orthonormal notation of Section 4 set

```text
phi_j=chi_{ {L_j} }-chi_{ {R_j} },
z_j=chi_{ {L_j} }.                                 (5.1)
```

The average of the physical branch pairings is

```text
M^(-1)sum_j<phi_j,z_j>=1.                          (5.2)
```

If leaf and payload are averaged separately, then

```text
barphi=M^(-1)sum_j phi_j,       barz=M^(-1)sum_j z_j,
||barphi||_2^2=2/M,             ||barz||_2^2=1/M,
<barphi,barz>=1/M.                                 (5.3)
```

Thus the van der Corput gain in the averaged leaf is real, but it loses
exactly the diagonal factor which carried the response.  Replacing the
average of pairings (5.2) by the pairing of averages (5.3) introduces all
cross branches and divides the desired diagonal mass by `M`.

Random signs recover the diagonal algebraically.  For any
`epsilon_j in {-1,1}` put

```text
Phi_epsilon=M^(-1/2)sum_j epsilon_j phi_j,
Z_epsilon=M^(-1/2)sum_j epsilon_j z_j.             (5.4)
```

Then, in this stress,

```text
<Phi_epsilon,Z_epsilon>=1,
||Phi_epsilon||_2^2=2,          ||Z_epsilon||_2^2=1. (5.5)
```

So polarization retains the response by giving up the small averaged norm.
Moreover `Phi_epsilon` is a signed sum of `2M` translates, not one physical
leaf `U^[L]f-U^[R]f`.  It is not supplied by one unweighted literal graph
row.

Finally, squaring branchwise does not help:

```text
M^(-1)sum_j|<phi_j,z_j>|^2=1.                     (5.6)
```

The relative square contains the adaptive tensors
`z_j tensor conjugate(z_j)`.  It is not the square of one common test to
which Lemma 2.1 applies.  Expanding it in the original occurrence language
also restores the full doubled occurrence budget.  Relative-square
polarization therefore gives either the conditional common-tail estimate
of Section 2 or the exact adaptive obstruction (5.6), not an unconditional
order descent.

---

## 6. Final scope

The new positive fact is the orbit-coefficient collapse (1.2) followed by
the uniform finite Gram estimate.  It identifies a potentially useful
construction target which is weaker than compactness of the cluster
operator: only a large finite packet of common physical tails is required.

What remains unproved is that the one-T hierarchy provides such a packet
while preserving the same R-749 response.  The current chronology provides
one completed outer history at a time.  Literal graph tracking follows a
moving test after that history is selected; it does not compare the tests
belonging to many alternative histories.  Even after a square-sum comparison
is proved, a fixed branch requires a common finite scalar thinning, and a
response conclusion requires that a fixed response-retaining subfamily
survive it.  Proving these compatible quantifiers, or proving the branchwise
Bessel bound (3.3) directly from one-T graph origin, is the exact next
origin-sensitive problem.

Accordingly R-768C neither proves nor disproves
`G_PG-synchronized-root`.  It proves a sharp conditional averaging lemma
and an exact mass-loss stress explaining why naive outer averaging,
Dirichlet energy, van der Corput and relative-square polarization stop at
the same retention boundary.
