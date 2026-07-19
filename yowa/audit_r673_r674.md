# Independent audit of R673 and R674

Date: 2026-07-16

Files audited (source reports were not edited):

* `independent_mechanism_r673.md`, SHA-256
  `e8ceb1e6e04be6b600cdd054b41bcd6b3b90e2f263211f64cb6025a430470190`;
* `matrix_homogenization_r674.md`, SHA-256
  `71446202d1135eecbf3fbacb6a895fe19f4a77d8f78226a3a745feb30e400d13`;
* `verify_r673_independent_mechanism.py`, SHA-256
  `fbd9aca47d54381f6638e27b189ad614e9c32797445cab2ffb2c96f1af9a6d24`;
* `verify_r674_matrix_homogenization.py`, SHA-256
  `b3df3b6c8c03d703930997ad39d2ad9c15c8254d3331d1833fa0383604e1f60f`.

Both checkers run to completion and print `PASS`; both also pass
`python3 -m py_compile`.  The checker output is only a finite sanity check;
the conclusions below come from direct proofs of the displayed formulas.

## Executive verdict

**R673: pass as a narrow, prior-work-dependent no-go branch, subject to two
mandatory scope repairs and one advisable wording repair.**  The signed
superlacunary extraction, the truncated de Finetti identities, the literal
graph-cocycle identity, and the parity transport formula are correct.  Formula
(6.5), however, is an application of the already audited R108 relative-replica
theorem, not a consequence of the short compactness paragraph in R673 Section
2 by itself.  More importantly, the failure of the time-iid parity kernel
under a *fixed-kernel* coordinatewise transport does not exclude that kernel
from occurring as a weak off-diagonal/directing-kernel limit.  R673 itself
states the moving-singular-carrier obstruction in lines 272--283, but lines
269--270 and 302--306 admit a stronger and false reading and must be narrowed.
The branch proves no order descent.

**R674: pass as the explicitly narrow no-go claimed in the report.**  The
unitarity and ordered-path coefficient, the collision formulas, the Clifford
determinant coefficient, and the deterministic-clock nonmixing obstruction
are all correct.  The Clifford word `coefficient` should be understood as the
oriented top-grade coefficient in the abstract Clifford algebra (or the
corresponding Hilbert--Schmidt projection in the displayed faithful/reducible
matrix model).  The calculations rule out only the two encodings actually
tested and the direct deterministic scalar clock.  They do not prove an
impossibility theorem for arbitrary finite-dimensional encodings, and the
report correctly says so.

## I. R673 line-by-line mathematical audit

### 1. Least-order normalization

The normalization `n_(0,m)=0` is valid for an invertible transformation:
translate the whole row by `-n_(0,m)` and use invariance of the integral.
Absolute pairwise separation is preserved, including for negative and
interlaced times.  A failure of the order-`r` limit can be restricted to a
subsequence on which one centered summand has a nonzero ordinary cluster
limit.  At a least failed order `r=d+1`, every selected correlation involving
at most `d` pairwise-separated fixed centered readers tends to zero.  No
positive-time ordering is used.

### 2. Signed superlacunary extraction

Both (2.1) and the stronger (6.4) are correct.  A clean proof of (6.4) is as
follows.  For `0<=a<b<=d` put

    g_(a,b)(m)=n_(a,m)-n_(b,m).

Every `|g_(a,b)(m)|` tends to infinity.  Having chosen retained indices
`k_1<...<k_(s-1)`, choose `k_s` so far out that

    min_(a<b) |g_(a,b)(k_s)|
      > max_(t<s,c<e) |g_(c,e)(k_t)| + s.

Then, for `t<s` and every `a<b`,

    |g_(a,b)(k_s)-g_(a,b)(k_t)| > s >= t.

This is stronger than (6.4).  It uses only divergence in absolute value, so
all signs are allowed.  Fixed finite name offsets can be absorbed by making
the safety radius at stage `s` tend to infinity.

For `a_i=n_(i,k_s)-n_(i,k_t)`, the tuple `(0,a_1,...,a_d)` is pairwise
separated because

    |a_i| = |g_(0,i)(k_s)-g_(0,i)(k_t)|,
    |a_i-a_j| = |g_(i,j)(k_s)-g_(i,j)(k_t)|.

Thus the consequence stated after (6.4) is correct for each individual
difference label.  It should not be strengthened to say that an arbitrary
finite collection of such labels has every affine cross-difference
separated: three-row cancellations are not ruled out by (6.4).  Formula
(6.5) obtains separation from the underlying selected physical rows, not
from such an unstated affine-word assertion.

### 3. Spreading limit and de Finetti quantifiers

There is a necessary distinction between an actual subsequence and its
spreading limit.  Merely naming the random variables at one fixed subsequence
does not make their law spreadable.  One must take triangular far-out
subarrays and stabilize all finite joint laws, while retaining a countable
dense algebra of anchor tests.  This construction is precisely R108,
Theorem 4.1 (or its preliminary spreadability part).  With that
interpretation, the distinguished anchor is fixed by every branch
permutation, so `sigma(A)` lies in the permutation-invariant sigma-field;
conditional de Finetti therefore gives iid branches with a random directing
measure `Theta`.

The exact range of (3.1) is correct and important:

* `S_1,...,S_q` are nonempty fixed role sets;
* the branches used in the product are distinct;
* `sum_b |S_b|<=d`;
* the displayed `g_S` are the fixed time-zero monomials (or, after the R108
  countable-cylinder diagonalization, fixed cylinder tests of the analogous
  total arity).

Conditional iid gives

    E product_b Theta(g_(S_b))
      = E product_b g_(S_b)(Y_b).

The right side is the ordinary limit of a correlation of exactly
`sum_b |S_b|` centered fixed readers at pairwise-separated signed physical
times, and hence is zero by the least-order hypothesis.  Taking `q=2` and
`S_1=S_2=S` gives `E[Theta(g_S)^2]=0` for the real readers in the report, so
(3.2) follows exactly when `2|S|<=d`.  There is no corresponding almost-sure
conclusion for the full top monomial.  Taking one branch and retaining the
anchor gives (3.3).

The parity law in (4.1) saturates these quantifiers.  In its binary linear
description each branch contributes the relation

    A product_(i=1)^d Y_(j,i)=1.

The nonzero dual words generated by these relations have minimum support
`d+1`; hence every at-most-`d` individual coordinates are jointly fair.
Conditionally on `A`, every proper branch monomial has mean zero while the
top monomial has mean `A`.  Consequently (3.1)--(3.3) do not force the top
defect to vanish.

### 4. Comparison with R036 and R108

R673 correctly records that the de Finetti frontier is not new.  R036
already supplies finite symmetrization, the without-replacement/iid error,
the empirical directing measure, the a.s. constraints on role sets with
`2|J|<=d`, the anchored covariance, and parity/Shamir stresses.  R108 is
strictly stronger at the process level: after a hereditary
Banach--Saks/Ramsey thinning it gives, as an **ordinary deterministic
replica limit**, a fixed-anchor family with law

    integral delta_x tensor eta_x^(tensor q) dmu(x)

for every fixed `q`, simultaneously on countable dense anchor and cylinder
algebras, and then on the full standard probability algebra by uniform
symmetric-difference approximation.

Accordingly, R673 (6.5) is valid, but its proof is:

1. apply R108 to obtain selected rows whose joint law has the relative-iid
   ordinary limit;
2. use the pointwise identity
   `A_(v_l-v_m) R_m=R_l` in every factor.

The short Ramsey sentence in R673 Section 2 alone does not establish the
full fixed-anchor kernel identification or its ordinary deterministic
quantifiers.  The novelty ledger at lines 292--297 should therefore say
that (6.5) is **imported from R108 and rewritten using (6.3)**, not that its
standard Ramsey extraction was proved in R673 Section 2.

### 5. Graph-cocycle identity and its exact scope

After choosing representatives on one invariant conull set, countability of
the catalogue permits all integer-power identities to hold simultaneously.
For every pair of retained rows,

    A_(v_l-v_m)R_m(x)
      =(T^(n_(1,l))x,...,T^(n_(d,l))x)=R_l(x),

and composition of coordinatewise powers gives the zero-holonomy identity
in (6.3).  Substitution into the R108 limit proves (6.5).  All readers are
fixed cylinders, all signs are allowed, and the limit is ordinary.

There are four limitations which must remain explicit:

1. the labels `v_(m_b(ell))-v_(m_1(ell))` move with `ell`;
2. the equality acts on the singular graph carrier
   `(id,R_(m_1(ell)))_*mu`, not on the limiting kernel alone;
3. weak convergence is not uniform under this moving family of maps;
4. (6.5) neither states nor implies
   `(A_a)_*eta_x=eta_x`, nor does it identify coordinatewise transports of
   one `eta_x` sample with new conditionally iid samples.

Thus it is forbidden to replace the left side by (7.4).  Such a replacement
would be the missing theorem-strength compatibility, not a consequence of
compactness, de Finetti, or zero holonomy.

### 6. Parity transport

Formula (7.3) is exact.  Given `A`, the random choices at distinct times are
independent.  Partition the roles according to their requested times
`a_i`.  If all `a_i=t`, their product is `A_t`.  Otherwise every time class
is a proper subset of the `d` roles in one parity cell, and its conditional
mean is zero; independence between cells then makes the whole moment zero.
Every label certified by (6.4) has distinct coordinates when augmented by
zero, so it lies in the second case.

This proves only that the canonical parity kernel is not invariant under,
and cannot itself provide iid refresh by, the **fixed-kernel** coordinatewise
transport suggested by (7.4).  It does **not** prove that this kernel cannot
occur as the weak directing kernel of moving one-`Z` graph carriers.  The
latter conclusion would require exactly the unjustified interchange just
excluded.  Therefore the following wording repairs are mandatory:

* lines 269--270: replace `not realizable by the literal coordinatewise
  power maps` by `does not itself satisfy the fixed-kernel coordinatewise
  transport identity (7.4)`;
* lines 302--306: replace `cannot itself be the missing one-Z realization`
  by `cannot serve as a stationary fixed-kernel model of the transported
  replica identity; it is not thereby excluded as an off-diagonal weak
  limit`.

An advisable additional repair concerns lines 138--140.  The finite Walsh
checker realizes the requested finite correlation/proper-lane ledger with
spike `K^(-r)` in a Bernoulli system.  It does not reproduce the entire
anchored exchangeable parity law of a finite branch catalogue.  `Every
finite prefix of the exchangeable/parity obstruction` should be narrowed to
`every finite list of the displayed full-correlation and proper-lane
constraints tested by the checker`.

### 7. R673 disposition

After the mandatory scope repairs, R673 is internally consistent.  Its
strongest independent additions are the elementary signed gap-difference
extraction, the literal scalar-potential/zero-holonomy rewriting, and the
parity transport diagnostic.  The relative-iid content belongs to R108.
The unresolved moving-carrier-to-fixed-kernel transfer is target-strength;
R673 supplies no order descent and must remain registered as a no-go branch.

## II. R674 line-by-line mathematical audit

### 1. Unitary clock and ordered coefficient

For real `|f_j(x)|<=1`, each two-by-two block

    [[f_j,s_j],[s_j,-f_j]],   s_j=sqrt(1-f_j^2),

is self-adjoint and has square `I`.  The operator `U(x)` is a cyclic
permutation of the orthogonal clock sectors with a unitary block on every
edge, hence is unitary.  Starting from `e_0 tensor Omega`, the clock path is
uniquely

    0 -> 1 -> ... -> r-1 -> 0.

At step `j`, only qubit `j` is acted on, and its zero-to-zero matrix
coefficient is `f_j(x_j)`.  The qubits are distinct, so contraction against
`Omega` gives exactly the product in (1.2).  There are no competing paths.

For sign readers, `D(x)` and `V(x)=SD(x)` are orthogonal.  Direct induction
on `ell` proves (1.3); setting `ell=r` proves the small-clock version of
(1.2).

### 2. Collision formulas

Applying (1.3) twice at the same point gives

    V(z)^2 e_j=f_j(z)f_(j+1)(z)e_(j+2).

After a full circuit every edge has been used once, independently of the
starting clock state, so

    V(z)^r=(product_j f_j(z))I.

Thus `V(z)^2` is not generally the identity.  More generally, when two
physical occurrences coincide but occupy roles `p` and `q`, the isolated
scalar word contains `f_p(z)f_q(z)`, not a common-reader square.  This is a
literal failure of this clock encoding's proposed role cancellation.

The sentence about adjoints should be read pathwise.  The matrix identity
`V(z)^*V(z)=I` is unconditional; in an encoded word it helps only when an
adjacent factor has the opposite orientation needed to form exactly that
product.  The original all-forward ordered word does not provide such
adjoints, and noncommutative reordering is unavailable.  This observation
does not rule out another encoding that deliberately includes orientations.

### 3. Clifford involution and determinant

With self-adjoint Clifford generators satisfying

    Gamma_i Gamma_j+Gamma_j Gamma_i=2 delta_(i,j)I,

and sign readers, cross terms cancel and

    W(x)^2=r^(-1)sum_j f_j(x)^2 I=I.

In the product `W(x_(r-1))...W(x_0)`, a top-grade term must choose every
generator exactly once.  Such choices are indexed by permutations.  Moving
their generator words to one fixed orientation contributes the permutation
sign, plus one global sign caused by the reversed factor order.  Therefore
the oriented top-grade coefficient is

    (+/-) r^(-r/2) det[f_j(x_k)]_(k,j<r),

where the global sign is absorbed by the report's orientation convention.
This proves (3.2).  If two readers coincide, two columns coincide and the
coefficient vanishes, although the desired diagonal sign monomial remains
nonzero.

For complete precision, `top-Clifford coefficient` must mean the coefficient
of the oriented blade in the abstract Clifford algebra, or the normalized
Hilbert--Schmidt projection onto that blade in a matrix representation in
which the top blade is orthogonal to lower grades.  In an arbitrary odd
irreducible complex representation the top blade may be represented by a
scalar phase, so an undefined use of the word `coefficient` can be
ambiguous.  The Jordan--Wigner representation used by the checker and its
trace projection do give the claimed determinant for `3<=r<=6`; the
abstract exterior-grade calculation proves it for every `r`.

### 4. Deterministic finite clock is not mixing

For the direct scalar extension

    R(x,k)=(Tx,k+1 mod r)

with uniform clock measure, `h(k)=omega^k`, `omega=exp(2 pi i/r)`, is a
nonconstant eigenfunction.  Depending on the Koopman convention its
eigenvalue is `omega` or its conjugate, but in either case

    |<h,h o R^n>|=||h||_2^2=1

for every `n`.  Hence the extension is not weakly mixing and therefore not
mixing.

An independent two-sided irreducible aperiodic finite-state Markov shift is
mixing, but its states decorrelate at separated observation times and do not
follow the deterministic role itinerary used in the proof of (1.2).  This
only defeats the direct replacement of the deterministic clock by such a
Markov clock.  It is not a theorem about all hidden-state scalarizations,
matrix dilations, or system-dependent constructions.

### 5. R674 disposition and impossibility scope

R674's conclusions are exactly as narrow as they must be:

* the cyclic unitary clock isolates the typed word but its repeated-site
  product is role-dependent;
* the Clifford construction has pointwise involutive cancellation but its
  top-grade readout alternates over all role assignments;
* the direct deterministic scalar clock creates a finite eigenfactor;
* none of these calculations excludes a different finite-dimensional
  encoding, a nonlinear dilation, a coupled mixing extension, or a
  system-dependent observable.

The report states this limitation in Sections 3 and 5.  Subject only to the
definition clarification for the Clifford coefficient, R674 is sound and
can be frozen as a mechanism-specific no-go.  It supplies no order descent
and makes no claim to one.

