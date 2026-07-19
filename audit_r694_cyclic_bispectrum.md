# Independent hostile audit of R-694

## Verdict

**ACCEPT.**  I found no theorem-level defect in the frozen R-694 report.
Its main conclusion is a finite deterministic no-go, not an affirmative
order descent and not a counterexample to multiple mixing.  The report keeps
that scope correctly throughout.

Frozen inputs audited:

```text
2104ce2ccfaa4236b397b85bddd65872eabaecf93d8fa3448adcdc2faa20744b  cyclic_bispectrum_flatness_r694.md
2d56df67ab2083a5e9488b9605a2d9e171916d7a4f63134f7d75100d7d24343c  verify_r694_cyclic_bispectrum_flatness.py
```

The primary manifest verifies both hashes, and the primary checker passes.
I did not edit either frozen input.

## 1. Fourier and centering ledger reconstructed from scratch

With

```text
hat f(k)=N^(-1) sum_x f(x)e_N(-kx),
R(h)=N^(-1) sum_x f(x)overline(f(x+h)),
```

direct substitution gives

```text
R(h)=sum_k |hat f(k)|^2 e_N(-kh),
|hat f(k)|^2=N^(-1)sum_h R(h)e_N(kh).
```

Thus the signs and all factors of `N` in (2.2)--(2.6) are correct.  In
particular, centering gives `sum_h R(h)=0`.  Hence

```text
max_(h!=0)|R(h)| >= R(0)/(N-1).
```

Equality forces every off-zero value to equal the same negative real number,
so the report's simplex-optimality assertion is also exact.  The independent
checker tests the transform pair on a nonsymmetric complex vector; this makes
either sign error visible rather than hiding it behind a real even
autocorrelation.

For the trace word `X_n=psi(alpha^n)`, the character identity is

```text
E_n product_(j in A) X_(n+t_j)
 = 1       if sum_(j in A) alpha^(t_j)=0,
   -1/N    otherwise.
```

The mean is `-1/N`.  Writing `c=1/N`, the unit-ball centering is

```text
f=(X+c)/(1+c).
```

For an off-zero lag the unscaled centered pair moment is `-c-c^2`,
while the diagonal moment is `1-c^2`.  Division by `(1+c)^2` therefore
gives exactly

```text
R_f(0)=(N-1)/(N+1),
R_f(h)=-1/(N+1), h!=0.
```

When `d` is even, `omega=alpha^(N/3)` satisfies
`1+omega+omega^2=0`; the raw triple product at shifts
`0,N/3,2N/3` is pointwise one.  Expanding the centered product gives

```text
1-3/N^2-2/N^3,
```

and scaling gives `(N-2)/(N+1)`.  Applying the already checked Fourier
pair yields `|hat f(k)|^2=1/(N+1)` for every nonzero `k`.  All statements
in (0.1)--(0.4) and (3.8)--(3.14) follow with no missing normalization.

## 2. All-order circuit lemma

I separately audited the only delicate combinatorial proof.  Fix
`v_1=1`, choose `v_2,...,v_(r-1)` linearly independent over `F_2`, and put
`v_r=sum_(j<r)v_j`.  Independence proves both that the full sum vanishes
and that every nonempty proper subsum is nonzero.  Therefore every proper
raw moment is `-1/N`, while the full raw moment is one.

For `g=X+c`, expansion over subsets gives

```text
E product_j g_(n+t_j)
 = 1+c^r-c((1+c)^r-1-c^r),
```

so (4.3)--(4.4) are exact for odd as well as even `r`.

The number of ordered independent extensions is

```text
T_q=product_(j=1)^(r-2)(q-2^j).
```

For each fixed short ratio `h` and each pair among
`v_1,...,v_(r-1)`, one vector equation leaves at most `r-3` free field
elements.  For a pair involving `v_r`, the equation

```text
sum_(j<r)v_j=h v_i
```

again lets one solve for another variable when `r>=4`.  At `r=3`, each
fixed `h` gives at most one solution (and `h=1` can give none), exactly as
the report states.  Since the circular short-ratio set is inverse-closed,
one orientation covers an unordered pair.  Consequently

```text
#bad <= binom(r,2)(2K+1)q^(r-3)
```

is a valid union bound.  With `K=floor(c_r N)` and
`2c_r binom(r,2)<1`, it is eventually strictly below `T_q`.

There is no hidden mismatch between circular and ordinary separation.  If
representatives lie in `[0,N)`, circular gap `>c_rN` implies the ordinary
absolute gap is also `>c_rN`.  A common integer translation can make the
same row signed without changing any pair gap or the periodic coefficient.
Thus the construction really does test full pairwise separation; it is not
limited to consecutive positive gaps.

## 3. Hostile quantifier and provenance audit

The trace words do **not** define one fixed mixing process.  Their period,
observable, and selected circuit change with `N`.  The frozen report says
this explicitly in the verdict, Sections 10 and 12, and the final status.
It never promotes the family to a counterexample to the universal dynamical
implication.

The primitive Markov compiler also stays within its legal scope.  For fixed
`N` it is a primitive finite-state chain and hence mixing of all orders.  If
`eta N` is small, the trace block survives only before the relevant mixing
threshold; at lag `N`, formula (10.3) retains a large diagonal correlation.
Letting `N` escape changes the system and its mixing time.  Thus this stress
shows finite compatibility, not persistence in one fixed system.

The orbit-name calculation is also correct.  Splitting a wrapped length-`L`
sum gives

```text
E A_(L,h)=(1-h/L)R(h)+(h/L)R(h-L).
```

The second term is genuinely `R(h-L)`, not `R(L-h)`.  My checker verifies
this by exhaustive path enumeration in a nonreversible complex three-state
chain, where the two quantities differ.  Twofold mixing therefore makes
all coordinate expectations small uniformly for `K<=h<=L-K`, but it does
not control the maximum over a growing family on one source point.

The report does not smuggle in that missing implication.  It labels SOFR as
an additional unproved maximal empirical assertion, records that retention
alone follows from the mean ergodic theorem for each frozen row, and explains
why the variance invokes a moving four-point family.  This is the correct
frontier.  The random-character example is used only to refute an abstract
first-moment inference and is explicitly not presented as a fixed mixing
process.

For arbitrary signed/interlaced dynamical rows, common translation followed
by a fixed-permutation subsequence is legitimate, preserves the coefficient,
and reduces a frozen row to `0=t_1<=...<=t_r=D`.  Requiring `L` to dominate
both `D` and the collision window controls wrap and boundary errors.  The
report correctly keeps Birkhoff/mean-ergodic averaging inside each frozen
row rather than exchanging it with the ordinary bad-row limit.

## 4. Checker coverage

The primary checker independently confirms its finite-field tables, every
pair lag in the tested fields, exact centered moments, DFT magnitudes,
circuits through order seven, and the auxiliary finite stresses.  It passes
at the frozen hash.

Its finite circuit search is necessarily not a proof of Lemma 4.1, and its
wrapped Markov example is reversible, so those two points could have hidden
respectively a counting or a sign error.  The written proof resolves the
first.  The independent checker

```text
audit_verify_r694_cyclic_bispectrum.py
```

adds:

1. a generic complex Wiener--Khinchin sign audit;
2. an exact independent `GF(16)` trace/triple reconstruction;
3. exhaustive enumeration of all `840` ordered `r=4` extensions in
   `GF(32)`, including the short-ratio union bound and a full circuit moment;
4. a signed translate of the separated cyclic row; and
5. a nonreversible complex wrapped-expectation test.

It passes without importing any code from the primary checker.

## 5. Nonblocking qualifications

The phrases "standard `L^p` flatness statistics" and the regenerative,
rank-one, and Gaussian paragraphs are mechanism-level summaries rather than
formal classifications of every conceivable statistic or compiler.  The
precise claims actually needed for the verdict are the displayed uniform
spectral weights, the complete two-point profile, the circuit moments, and
the fixed-system caveat.  Those claims are proved.  The auxiliary remarks
are not used to infer the no-go and do not create a theorem-level defect.

## Final classification

R-694 proves the exact finite obstruction

```text
optimal cyclic two-point flatness
  does not imply
small separated r-point cyclic correlation,
```

for every fixed `r>=3`.  It also isolates, but does not prove, the separate
one-name empirical assertion SOFR.  It supplies neither a complete proof nor
a fixed-system counterexample to the Rokhlin problem.  That is exactly the
strength claimed in the frozen report, so the audit verdict is **ACCEPT**.
