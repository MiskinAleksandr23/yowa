# Independent hostile audit of R-692

## 1. Verdict

I reconstructed the calculations in
`reflection_positive_moments_r692.md` without using its checker as a proof.
The main verdict is:

* the Walsh, toggle, conditional-reflection, Toeplitz/Hankel, Bessel,
  replica, Markov, quasigroup, Sidon, and torus calculations are correct;
* Theorem 6.1 really gives **jointly iid** rows, not merely correct row
  marginals or conditionally independent transition coins;
* its stationary chain is genuinely primitive and hence its two-sided
  stationary shift is mixing of all finite orders;
* the construction is one-shape/one-finite-window only and cannot be reused
  as one fixed process along an infinite bad row;
* consequently R-692 does not prove, and correctly says that it does not
  prove, the universal implication from twofold mixing to mixing of all
  finite orders.

The only defect found in the first audit was a local summary-level
quantifier overstatement.  It has now been repaired.  Current lines 71--81
first fix a common-translate window of diameter below `L`, then require the
tested shape to have minimum gap at least `L`, and explicitly say "window
first, sufficiently separated shape second."  This now agrees exactly with
the hypothesis of Theorem 6.1 at lines 569--573:

```text
minimum gap of the normalized shape >= L.                 (A.1)
```

The body of Section 6.2 gives the same order at current lines 679--680:
freeze a finite translate window, choose `L` large enough for it, and only
then choose a sufficiently separated member of the growing row.  There is
therefore no outstanding quantifier defect in the repaired source.  The
phrase "Fix one shape" at line 671 is correctly scoped by this subsequent
choice and must not be read as fixing a tight numerical shape before
allowing an arbitrarily wide translate window.

At the hard endpoints, the phrase "every Schur complement" should also be
read as every defined ordinary Schur complement, or the corresponding
generalized Schur complement.  Some pivot blocks of a singular hard-parity
moment matrix need not have an ordinary inverse.  This does not affect any
positivity conclusion.

## 2. Full signed pairwise-separation audit

The branch starts conditionally on the balanced homogeneous sign reduction
at a least failed order `r>=3`.  Within that stated scope, no positivity
claim silently replaces the target quantifier by positive, ordered, or
arithmetic-progression times.

For every nonempty proper role set `A`, the inherited subtuple remains
pairwise separated:

```text
min_(i!=j in A)|n_i(m)-n_j(m)| >= g_m -> infinity.       (A.2)
```

Mixing of order `|A|<r` therefore kills its Walsh moment for arbitrary
signed and interlaced `n_i(m)`.  A common translation and sorting are legal
only after the finite shape is frozen; neither changes a stationary scalar
moment.  The Bessel lemma uses absolute differences, the replica lemma
chooses its shifts after freezing the row partition, and the compiler
normalizes an arbitrary signed shape by a common translation and a role
permutation.  For the binary parity law that permutation is harmless.  In
the quasigroup version, changing the distinguished output role requires the
corresponding parastrophe; the hypothesis that the operation is a
quasigroup in every argument supplies it.

The compiler does not give a uniform mixing rate as the shape moves.  Its
memory is the diameter `b=b_m`, so applying twofold mixing in the compiled
chain and then sending the tested shape diameter to infinity would be an
illegal exchange between different systems.  R-692 explicitly avoids that
exchange.

## 3. Walsh and positive-matrix ledgers

For `R=[r]`, Fourier inversion gives

```text
nu_rho(x)=2^(-r)(1+rho chi_R(x)),
E_(nu_rho) chi_A = 1       if A=empty,
                     rho   if A=R,
                     0     otherwise.                   (A.3)
```

This is nonnegative exactly for `|rho|<=1`.  Since
`chi_A chi_B=chi_(A triangle B)`, the full Boolean moment matrix has a
nonzero off-diagonal entry only when `B=R\A`.  Pairing `A` with its
complement produces exactly `2^(r-1)` blocks

```text
[[1,rho],[rho,1]],                                     (A.4)
```

and hence eigenvalues `1+rho,1-rho`, each with multiplicity `2^(r-1)`.
The SOS identity in the source is just the quadratic form of these blocks;
it is exact also at `rho=+-1`.

For `A_i=x_i` and `B_i=chi_R x_i`, direct symmetric-difference counting
gives

```text
E A_i A_j=delta_ij,
E B_i B_j=delta_ij,
E A_i B_j=rho delta_ij                            (r>=3). (A.5)
```

Thus the toggle Gram is `[[I,rho I],[rho I,I]]`, with the claimed spectrum
and Schur complement.  The restriction `r>=3` is necessary: at `r=2`, an
off-diagonal `A_iB_j` can become the constant.

Because (A.3) is an actual probability law throughout the whole interval,
no finite polynomial square, principal minor, compound matrix, exterior
power, or finite tensor construction on this one-row law can impose a
strictly smaller interval.  This is a realization argument, not merely a
failure to find a convenient inequality.

## 4. Reflection square, Hankel failure, and tensor replicas

Conditioned on the anchor `s=x_0`, a remaining arm `y` has density

```text
2^(-(r-1))(1+rho s chi_full(y)).                        (A.6)
```

Multiplying two conditionally independent arm densities and averaging the
fair anchor deletes both linear terms and retains

```text
2^(-2(r-1))(1+rho^2 chi_full(y)chi_full(z)).            (A.7)
```

Consequently the arm-to-arm conditional-square operator has eigenvalues
`1` on constants, `rho^2` on the full arm parity, and `0` on all nonempty
proper Walsh characters.  Iteration squares the surviving top parameter;
it does not descend to a proper role witness.

The proposed raw Hankel positivity fails independently of this licensed
conditional square.  In a fair Bernoulli shift, for
`F=X_0+lambda X_1`,

```text
c(0)=1+lambda^2,  c(1)=lambda,  c(2)=0,
det [[c(0),c(1)],[c(1),c(2)]]=-lambda^2<0.              (A.8)
```

Time reversibility of the Bernoulli law does not turn this raw sum-index
matrix into an Osterwalder--Schrader Gram form.  By contrast, iid pairs
`(A_n,B_n)` with covariance `rho` realize the block-Toeplitz matrix
`I_K tensor [[1,rho],[rho,1]]` exactly.

For `K` independent parity rows, a Walsh word factors replica by replica.
It is nonzero precisely when every touched replica completes all `r` roles,
and its value is the appropriate power of `rho`.  The tensor moment matrix
is therefore exactly `M_rho^(tensor K)`.  Majority hardening acts on the
full parity variables and never manufactures a proper-role term.

## 5. Fixed-core Bessel theorem and the exact `r=3` constants

Let `G_m` be the Gram matrix of the extension signs and let
`a_m(j)=<C_m,X_(d_j(m))>`.  Pairwise separation and twofold mixing give
`G_m->I_K`, with no condition on the moving sign `C_m`.  Orthogonal
projection onto the span of the extension signs gives exactly

```text
a_m^T G_m^(-1)a_m <= ||C_m||_2^2=1,                    (A.9)
```

whenever `G_m` is invertible, which it is eventually.  This proves the
limsup bound.  No convergence of the individual `a_m(j)` and no fixed core
are needed.  For a common sign core, cancellation of the squared core makes
the off-diagonal row products precisely the two-point extension
correlations.

For a sorted triple `P={a<b<c}`, the reflected neighbor is

```text
Q={a,b,a+b-c},
Y_P Y_Q=X_c X_(a+b-c),
|c-(a+b-c)|=(c-a)+(c-b)>=2g.                            (A.10)
```

Thus the limiting Gram of `1,Y_P,Y_Q` yields
`rho^2+tau^2<=1`, exactly as claimed.  There is a useful specialization not
spelled out in R-692.  If `P` is an arithmetic progression, then

```text
c-b=b-a  ==>  Q=P+(a-b).                               (A.11)
```

Stationarity therefore gives `tau=rho`, and (A.10) sharpens to

```text
2 rho^2<=1,  or  |rho|<=1/sqrt(2).                      (A.12)
```

This constant does not settle triple mixing for arbitrary separated
triples.  For a normalized non-AP shape `D={0<d<b}`, the one-shape compiler
has

```text
E X_0 X_(b-d) X_b
 =rho E X_d X_(b-d)=0                 when 2d!=b,       (A.13)
```

because the initial `b`-block is uniform.  Hence the source's assertion
that a compiler can have `rho!=0,tau=0` is correct; the AP case is the
explicit exception.  In the AP compiler the two unmatched endpoints have
correlation `rho^2`, rather than zero, because the compiler memory grows
with the AP gap.  This is exactly why it does not contradict (A.12), whose
zero endpoint correlation comes from one fixed mixing transformation as
the gap tends to infinity.

## 6. Row-first replica extraction

The order of quantifiers in Lemma 5.1 is legal.  After a row index `m` and
its finite name partition `P` are fixed, suppose `q_1,...,q_(k-1)` have
already been chosen.  Every atom `A` of their joint partition is then one
fixed measurable set.  For each atom `B` of `P`, twofold mixing gives

```text
mu(A intersect T^(-q)B) -> mu(A)mu(B)       as q->+infinity. (A.14)
```

There are only finitely many pairs `(A,B)`, so one `q_k` satisfies all atom
errors as well as every finite spacing and forbidden-difference condition.
Summing atom errors and distributing the desired total error over the
finite induction proves the TV statement for arbitrary `K`.

This does not assert uniform replica shifts before the moving row is
frozen.  Nor does it make the uncentered row parities orthogonal: translating
fixed bad observables makes their cross moments tend to `rho^2`, yielding
the valid completion

```text
C=(1-rho^2)I+rho^2J,
C-rho^2J=(1-rho^2)I.                                  (A.15)
```

The independent checker includes an exact primitive Markov example with
four row-first shifts and rational TV error, but the general proof is the
finite-atom argument above.

## 7. Primitive homogeneous Markov compiler

This was the most important hostile check.  Normalize the shape as
`D={0=d_0<...<d_(r-1)=b}` and define

```text
K(s,z)=1/2(1+rho z product_(i<r-1)s_(d_i)),  |rho|<1,  (A.16)
```

for a `b`-symbol state `s`.

### 7.1 Uniform-block stationarity

Fix a proposed successor state `y=(y_0,...,y_(b-1))`.  Its two predecessors
are `(s,y_0,...,y_(b-2))`, `s=+-1`, and the appended output is `y_(b-1)`.
Since `d_0=0`, the oldest symbol `s` occurs exactly once in the predictor
parity.  Therefore

```text
sum_(s=+-1) K((s,y_0,...,y_(b-2)),y_(b-1))=1.          (A.17)
```

Multiplication by predecessor mass `2^(-b)` proves that the uniform
`b`-block law is exactly stationary.

### 7.2 Primitivity

Every de Bruijn edge has weight at least `(1-|rho|)/2>0`.  From any state,
append the `b` symbols of any target state.  After exactly `b` steps the
current state is that target and the path has positive weight.  Thus every
entry of the `b`th state-transition power is positive.  This proves
primitivity, not just irreducibility or aperiodicity.

### 7.3 Exact joint iid law

Assume `min_(i!=j)|d_i-d_j|>=L`.  The predictor strips

```text
d_i+[0,L-1],  i<r-1,                                  (A.18)
```

are mutually disjoint and lie inside the initial uniform block
`[0,b-1]`; the outputs occupy `[b,b+L-1]`.  Write
`u_(i,q)=X_(d_i+q)` and `z_q=X_(b+q)`.  After summing the unused coordinates
of the initial block, the full selected joint mass is

```text
product_(q=0)^(L-1)
  2^(-r)[1+rho z_q product_(i<r-1)u_(i,q)].             (A.19)
```

Equation (A.19) is literally `nu_rho^(tensor L)`.  It proves independence
of the complete row vectors; an appeal merely to "independent transition
coins" would not by itself have been enough.  The calculation also shows
why earlier outputs cannot mediate dependence: under (A.18), kernel
`K` at output time `b+q` reads only the initial predictor variables for that
same `q` and ignores every previous output.

A primitive stationary finite-state Markov chain is exponentially mixing
on cylinders.  For any finite collection of cylinders at arbitrary signed
pairwise-separated times, sort their finite supports; the intervening gaps
tend to infinity and the corresponding transition powers tend to the
stationary rank-one kernel.  Approximation by cylinders extends the result
to arbitrary measurable sets.  Hence the compiled shift is mixing of every
finite order under the same full pairwise-separation quantifier.

## 8. Quasigroup compiler and the exact scope of Section 6.2

For a `q`-symbol quasigroup, summing the soft transition kernel over the
oldest predictor gives

```text
q(1-epsilon)/q + epsilon =1,                            (A.20)
```

because exactly one oldest symbol solves the output equation.  This proves
uniform `b`-block stationarity.  When `epsilon<1`, every de Bruijn edge is
positive, so the same append-the-target-word proof gives primitivity.  The
strip factorization (A.19) remains valid with each factor replaced by

```text
q^(-(r-1))[(1-epsilon)/q
 +epsilon 1_{z=F(a_0,...,a_(r-2))}].                   (A.21)
```

If a proper marginal deletes the output, the predictors are already
uniform product.  If it retains the output and deletes a predictor, summing
that predictor uses the quasigroup property and makes the output uniform;
further deletion preserves uniform product.  Thus all proper role
marginals in (A.21) are exactly uniform product.

The precise Section 6.2 quantifiers are:

```text
freeze a finite set Q of common translates;
translate Q so min Q=0 and put L=max Q+1;
choose a row shape D with minimum gap at least L;
compile all consecutive rows 0,...,L-1 and restrict to Q. (A.22)
```

For a pairwise-separated moving row, the third line is available for every
fixed `Q` at all sufficiently large row indices.  It is not available for a
pre-fixed tight shape and arbitrarily wide `Q`.  For example,
`D={0,2,5}` and `Q={0,2}` share the physical coordinate `2`; two full-support
row vectors containing that same sign cannot be iid.  The independent
checker exhibits an atom which has positive `nu_rho tensor nu_rho` mass but
zero mass in the scalar process because the shared sign would have to equal
both `-1` and `+1`.

Thus Section 6.2 blocks certificates based on one sufficiently separated
shape and one frozen finite table.  It does not block a certificate using a
finite catalogue of mutually constrained different shapes, a window chosen
after a numerical shape is fixed, or one fixed reader across infinitely
many growing shapes.  The source explicitly preserves the important
cross-shape exception.

## 9. Sidon geometry and reader-radius stress

For `P_B={0,B,...,B^(r-1)}`, equality of two positive differences is settled
by the `B`-adic valuation: it first fixes the lower exponent and then the
upper exponent.  The recursive growth assumption separates the entire
difference ranges of distinct rows.  If two distinct translated rows met in
two sites, subtracting the two alignment equations would give a common
nonzero oriented difference, contradicting those facts.  Hence their
intersection has size at most one and their symmetric difference has at
least `2r-2>=r` sites.

The powers set also has distinct unordered pair sums.  For `B>=3`, its
base-`B` expansion has either one digit `1`, one digit `2`, or two digits
`1`; these patterns are unique, including sums involving `0`.  Therefore a
reflection `s-P_B` can overlap `P_B` in at most the two members of one
unordered pair.  The resulting `2r-4` symmetric difference drops below `r`
only for `r=3`, consistently with the reflected-neighbor calculation.

For fixed nonempty Walsh supports inside `[-R,R]`, role gaps greater than
`2R` make all translated supports disjoint.  Their symmetric difference is
then nonempty, so a fair Bernoulli expectation is zero.  This proves the
stated radius/index-growth stress.  It is not a construction of a bad row
in a mixing system, and R-692 correctly labels it only as adversarial
geometry.

## 10. Cross-row completion and torus stress

Independent signs `Y_m` of mean `rho` have Gram matrix

```text
C=(1-rho^2)I+rho^2J.                                  (A.23)
```

After adjoining the constant, the Schur complement is
`(1-rho^2)I`.  Equivalently, `r-1` fair signs and an independent biased sign
`B_m` generate one row of law `nu_rho` by setting the final role equal to
`B_m` times the product of the first roles.  Independent row labels give an
exact completion for every finite cross-row Gram test.  Placing fresh
copies at each ordinary time produces a genuine Bernoulli `Z`-action, but
the role readers depend on the row label; it is not a homogeneous physical
sampling of one scalar observable.

For the torus threshold model, the only Fourier coefficients of `h` are
`hat h(+-1)=hat h(+-2)=1/4`.  At distinct times, integrating in `b` and `a`
imposes

```text
sum_j k_j=0,       sum_j n_j k_j=0.                    (A.24)
```

For two distinct times these equations have no solution in
`{+-1,+-2}^2`, so the displayed signs are pairwise independent.  At
`(0,N,2N)`, `N!=0`, the only solutions are `(1,-2,1)` and its negative,
giving exactly `1/32`.

The failure of twofold mixing is visible using a fixed scalar block
observable, not merely from the ambient invariant coordinate.  Let
`F=X_0X_1`.  Pair independence gives `E F=0`, whereas direct enumeration of
(A.24) at `(0,1,q,q+1)` gives, for every `q>=4`, only

```text
(k,-k,-k,k),  k in {+-1,+-2},
E F(F o S^q)=4(1/4)^4=1/64.                            (A.25)
```

Thus the scalar sign factor itself fails twofold mixing.  This closes the
possible loophole that the invariant torus coordinate might disappear from
the generated sign process.  The checker also forms a four-AP augmented
Gram matrix; for AP steps `3,5,11,23` every off-diagonal full-parity product
is `1/128`, and every principal minor is nonnegative.  The model is a valid
stationary positive-moment stress, not a counterexample to the target.

## 11. Consequence for the universal objective

Every proved statement in R-692 is compatible with a nonzero top moment at
one row or in one finite row-dependent system.  The only vanishing engine is
the implication

```text
arbitrarily many extensions of one common moving proper core,
all retaining a fixed nonzero mean and with separated new sites
  ==> contradiction by Bessel.                          (A.26)
```

Neither stationarity nor row-first translation produces the antecedent:
stationarity generally changes the shape, while free translations retain
the constant component and give (A.23).  The compiler proves that any
bounded one-shape window can be fitted by a different all-orders-mixing
chain whose memory depends on that window.  Sidon rows defeat bounded
collision alignment.  Accordingly the missing fixed-reader localization
or comparable cross-row compatibility theorem is genuine theorem-strength
work.  Nothing audited here supplies a complete affirmative proof of the
unrestricted twofold-to-all-orders implication.

## 12. Reproducibility and frozen inputs

The repaired audited inputs were not edited by this audit.  Their SHA-256
values at the final post-repair run were:

```text
reflection_positive_moments_r692.md
  b81572a4159263abfaad61a04ff38d9a442a228d2c6193600184e7bf2089e1d9
verify_r692_reflection_positive_moments.py
  44ebb4ee4d86d1694664b434d98de7e46db4ab59042990684f82eab0743b24ed
```

The independent checker is
`audit_verify_r692_reflection_positive_moments.py`, frozen before this
Markdown report with SHA-256

```text
e1dbddd79e4a6c6c73d74938ee341c6a4854286d07d80c1564c6cdde2e480f74
```

Run:

```bash
python3 -m py_compile verify_r692_reflection_positive_moments.py
python3 -m py_compile audit_verify_r692_reflection_positive_moments.py
python3 verify_r692_reflection_positive_moments.py
python3 audit_verify_r692_reflection_positive_moments.py
```

The independent checker uses exact rational arithmetic.  It covers Walsh
and toggle blocks for `r=3,...,7` including hard endpoints, the complete
conditional-square spectrum, Hankel negativity, exhaustive cube Bessel
tests, row-first extraction in a primitive chain, incoming stationarity,
`P^b>0`, exact joint iid binary and quasigroup rows, arbitrary signed finite
translate normalization, the Section 6.2 overlap guard, AP and non-AP
`r=3` constants, all aligning Sidon translations and reflections in finite
samples for `r=3,...,6`, canonical cross-row principal minors, signed torus
pairs/APs, the fixed-block `1/64` obstruction, and a cross-AP Gram matrix.
Its deterministic final ledger is

```text
LEDGER_SHA256 42716d43cbb2b6e6a0359adfb974664c0cec1fa657f452fd1a162d9797df5ae3
```

The final Markdown hash is reported externally after freeze to avoid a
self-referential hash.
