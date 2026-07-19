# R-915: exact stationary gluing of the literal sign firewall is impossible, but moving-cycle gluing remains open

## 0. Verdict

**THE CONSTANT-WORD R-909 LAWS ARE NOT KOLMOGOROV-CONSISTENT WITH ANY
NONTRIVIAL STATIONARY ROLE PROCESS / EVEN AFTER REPLACING THE CONSTANT
WORDS BY ARBITRARY STATIONARY WORDS, AN EXACT LITERAL SIGN-EDGE,
SHARED-ROOT, CONDITIONAL-IID GLUING ON ONE WEAKLY MIXING `Z` SYSTEM IS
IMPOSSIBLE / RECTANGLE CYCLES FORCE THE RATIO OF TWO REPLICAS TO BE A
FINITE-PERIOD FACTOR, SO THE CONDITIONAL NOISE COLLAPSES AND `theta=1` /
PERIODIC STATIONARIZATION AND TOEPLITZ GLUING RETAIN A NONMIXING PHASE
FACTOR / MIXING RANK-ONE CUTTING-AND-STACKING IS ALREADY EXCLUDED BY
KALIKOW'S THREEFOLD-MIXING THEOREM / SPARSE ZERO-ENTROPY CODING DOES NOT
SUPPLY THE MISSING MOVING-CYCLE UNIFORMITY / APPROXIMATE SCALE-DEPENDENT
GLUING, GENERAL DISTINCT READERS, `G_2`, AND TRIPLE MIXING REMAIN OPEN.**

R-909 constructed, for every separately frozen horizon, an exact finite
sign law on disjoint endpoint intervals.  Its packet rows have a strict
shared-root Gram defect and only `O(1)` block mutual information.  The law
is a valid firewall against finite entropy inequalities, but its dependence
on the horizon was left explicit.

This report tests whether those finite laws can be glued over all horizons
into one shift-invariant mixing zero-entropy process.  There are two exact
negative results.

1. The literal R-909 constant role words already fail projective
   consistency with a nontrivial stationary process.  The length-two law
   says `L(0)=L(1)` almost surely.  Shift invariance then makes the fair sign
   `L(0)` invariant, contradicting ergodicity.

2. This is not merely an artefact of constant words.  Suppose the packet
   words are replaced by arbitrary stationary processes, while retaining
   the exact global R-909 structure

   ```text
   H_j(t)=V_(a_j+t)V_(b_j+t)=S_t B_j(t),                (0.1)
   ```

   and, conditional on the complete root process `S`, the noise processes
   `(B_j)_j` are iid.  Every literal sign field obeys all scalar rectangle
   cycles.  Conditional independence then forces each noise increment
   `B_i(t)B_i(t+d_j)`, `d_j=b_j-a_j`, to be determined by `S`.  Therefore
   the ratio of two replicas

   ```text
   R_t=B_q(t)B_r(t)                                    (0.2)
   ```

   has every `d_j` as a period.  It is consequently periodic with period
   `g=gcd_j |d_j|`.  Since `R` is a factor of the common weakly mixing
   system, it must be deterministic.  Conditional iid then forces every
   one-site noise law to be a point mass.  All rows coincide conditionally,
   and their off-diagonal Gram is `theta=1`, not strict.

Thus the exact shared-root sign firewall has no stationary weakly mixing
literal extension.  This is a genuine global compatibility obstruction.
It does **not** close `G_2`: the actual strict packet tail need not have
same-reader sign syntax, its actual rows are not known to be conditional
iid, and ordinary subsequence compactness controls fixed time coordinates
only.  The cycles needed below contain moving coordinates such as
`t+d_j` and `t+a_i-a_j`.  Passing to a projective limit loses precisely
those coordinates.  Proving uniform control there would itself solve the
remaining graph-origin gate.

The weak-mixing step below applies because all of `S,B_1,B_2,...` are
assumed to coexist as readers on the **original** weakly mixing system.
It cannot be applied to the abstract relative-iid extension used in
R-883: that extension is not an off-diagonal factor of the original
system and is not known to be weakly mixing.  Likewise, for the active
distinct readers `phi,psi`, a four-edge rectangle leaves mixed/squared
cross-readers rather than the single-field cancellation (2.8).  Neither
case is covered by Theorem 2.1.

No counterexample and no triple-mixing theorem is claimed.

---

## 1. Direct projective inconsistency of the frozen R-909 words

For one horizon `N`, R-909 uses fair signs `R_j` and assigns

```text
L_j(t)=R_j,                 0<=t<N,                    (1.1)
Z_j(t)=S B_j R_j,           0<=t<N.                    (1.2)
```

Assume that the length-`N` laws, for all `N`, are the restrictions of one
stationary process `(L_j(t),Z_j(t))_(t in Z)` with a fixed row label `j`.
The `N=2` marginal gives

```text
P[L_j(0)=L_j(1)]=1.                                  (1.3)
```

Stationarity shifts (1.3) to every adjacent pair, hence

```text
L_j(t)=L_j(0)                 for all t, a.s.           (1.4)
```

The time-zero sign is invariant under the shift.  If the extension is
ergodic, it is constant, contradicting the fair marginal.  The same
argument applies to every `Z_j` word.  Therefore the literal family of
constant-word laws is not a projective family of nontrivial stationary
ergodic role laws.

This observation is stronger than saying that the limiting process is not
mixing: there is no nontrivial ergodic extension at all.  It also explains
why randomizing the origin of one long constant block does not repair the
problem.  A periodic random phase is a finite rotation factor, while a
limit in which the boundary density tends to zero converges locally to a
mixture of constant sequences.

One could try to repair (1.1)--(1.2) by replacing constant words by genuine
stationary zero-entropy words.  The next theorem shows that exact global
conditional replicas still cannot coexist with literal sign cycles and
weak mixing.

---

## 2. Exact no-go theorem for stationary conditional-iid sign gluing

Let `(Omega,mu,T)` be an invertible weakly mixing probability-preserving
system.  Write `F_t=F o T^t` for every sign-valued reader `F`.

Choose integer endpoint pairs `(a_j,b_j)`, with nonzero gaps

```text
d_j=b_j-a_j.                                           (2.1)
```

Let `V`, `S`, and `H_j` be sign-valued readers satisfying the literal
packet equations

```text
H_j(t)=V_(a_j+t)V_(b_j+t).                             (2.2)
```

Define the noise processes

```text
B_j(t)=S_t H_j(t).                                     (2.3)
```

Let

```text
mathcal S=sigma(S_t:t in Z).                           (2.4)
```

Assume that, conditional on `mathcal S`, the complete processes
`B_1,B_2,...` are independent and identically distributed.  This is the
natural projective version of the R-909 conditional-replica kernel.

### Theorem 2.1 (literal-cycle collapse)

Under (2.1)--(2.4), the conditional one-site law of `B_j(0)` is a point
mass almost surely.  In particular, if

```text
m=E[B_j(0)|mathcal S],                                 (2.5)
```

then `|m|=1` almost surely and, for distinct rows,

```text
E[H_i(0)H_j(0)]=E[m^2]=1.                              (2.6)
```

Hence no strict R-909 parameter `0<theta<1` is possible.

### Proof

For an arbitrary sign field define

```text
P_d(s)=V_s V_(s+d).                                    (2.7)
```

Pointwise cancellation on the four vertices of a rectangle gives

```text
P_p(s)P_p(s+q)P_q(s)P_q(s+p)=1.                       (2.8)
```

Take `p=d_i`, `q=d_j`, and set `s=a_i+u`.  Since
`H_l(t)=P_(d_l)(a_l+t)`, (2.8) becomes

```text
H_i(u) H_i(u+d_j)
H_j(u+a_i-a_j) H_j(u+a_i-a_j+d_i)=1.                  (2.9)
```

After substituting `H_l(t)=S_t B_l(t)`, equation (2.9) has the form

```text
A_i C_j=D_(i,j,u)(S),                                  (2.10)
```

where

```text
A_i=B_i(u)B_i(u+d_j),                                  (2.11)
C_j=B_j(u+a_i-a_j)B_j(u+a_i-a_j+d_i),                 (2.12)
```

and `D_(i,j,u)(S)` is a sign measurable with respect to `mathcal S`.

Conditional on `mathcal S`, `A_i` and `C_j` are independent signs.  From
their product being the deterministic sign in (2.10),

```text
1=|E[D A_i C_j |mathcal S]|
 =|E[A_i|mathcal S]| |E[C_j|mathcal S]|.               (2.13)
```

Both factors in (2.13) are at most one, so both equal one.  Thus `A_i`
and `C_j` are individually `mathcal S`-measurable.

Conditional identical distribution now matters.  For every row `q`, every
`u`, and every gap `d_j`, the sign

```text
B_q(u)B_q(u+d_j)                                      (2.14)
```

has the same conditional law as (2.11).  That law is a point mass; denote
its value by `kappa_(j,u)(S)`.  Two different replicas `q,r` therefore
satisfy, for `R_u=B_q(u)B_r(u)`,

```text
R_u R_(u+d_j)=kappa_(j,u)(S)^2=1.                      (2.15)
```

Since `R` is sign-valued, this is equivalently

```text
R_(u+d_j)=R_u.                                         (2.16)
```

So every `d_j` is a pathwise period of `R`.  Let

```text
g=gcd{|d_j|:j>=1}.                                    (2.17)
```

The descending sequence of finite gcds stabilizes at the positive integer
`g`; Bezout's identity and (2.15) give

```text
R_(u+g)=R_u                 for all u, a.s.             (2.18)
```

But weak mixing implies that every nonzero power `T^g` is ergodic.  If
`A={R_0=1}`, then (2.18) makes `A` invariant under `T^g`.  Hence
`mu(A)` is zero or one; `R_0` is deterministic.  Stationarity makes the
deterministic value the same at every time.

Finally, conditional iid gives, with
`p=P[B_q(0)=1|mathcal S]`,

```text
P[B_q(0)!=B_r(0)|mathcal S]=2p(1-p).                  (2.19)
```

An iid pair cannot have deterministic product `-1`, and deterministic
product `+1` forces `2p(1-p)=0`.  Thus `p` is zero or one almost surely,
which proves `|m|=1`.  Since `H_j=S B_j`, conditional independence yields

```text
E[H_i(0)H_j(0)|mathcal S]=m^2=1,                      (2.20)
```

and proves (2.6).  `square`

### Scope of the theorem

Weak mixing, not zero entropy, does the final work.  Zero entropy cannot
rescue the exact gluing.  The anchors `a_j` can be arbitrary, the gaps can
have either sign, and no ordering or lacunarity is used.  The gcd may be
larger than one; weak mixing rules out every nontrivial finite-period
factor.

For the exact R-909 kernel, `B_j` is an iid biased sign with
`E B_j=rho in (0,1)`.  Then (2.19) is strictly positive, so Theorem 2.1
contradicts the proposed extension directly.

There is a quantitative finite shadow of the same argument.  Let the
conditional law `Q` of two signs `(A,C)` be supported on `AC=D`, where
`D` is root-measurable, and suppose that `Q` is within conditional total
variation `delta<=1/2` of the product of its two conditional marginals.
Under that product law,

```text
P[AC!=D]<=delta,
D E[A|mathcal S]E[C|mathcal S]>=1-2delta.              (2.21)
```

Thus each conditional mean has magnitude at least `1-2delta`.  If
`A,A'` are two conditional iid copies of the same increment, then

```text
P[A!=A'|mathcal S]
 =(1-E[A|mathcal S]^2)/2 <=2delta.                     (2.22)
```

So approximate conditional replicas on a cycle-completed diagram make
the two-replica ratio approximately periodic, with an explicit error.
The open issue is not stability of the two-sign calculation; it is gaining
`delta->0` on the moving diagram from the actual packet tail.

---

## 3. Kolmogorov consistency: exactly which finite diagram is missing

Suppose one specifies, for every finite set of times and every finite set
of row labels, laws of

```text
(V_t,S_t,B_j(t))                                       (3.1)
```

which are projectively consistent, shift covariant, satisfy the literal
edge equations (2.2), and have the R-909 conditional-iid kernel.  The
Kolmogorov extension theorem produces a shift-invariant law on the full
countable array.  If its marginal shift is weakly mixing, Theorem 2.1
applies and forces `theta=1`.  Therefore at least one item in this finite
diagram must fail before a strict exact projective family exists.

R-909 does not contradict this.  At a frozen horizon it controls only the
six selected endpoint intervals.  The rectangle completing two selected
rows also asks for packet values at translated anchors such as

```text
u+d_j,                    u+a_i-a_j,                    (3.2)
u+a_i-a_j+d_i.                                             
```

Those values lie outside the selected intervals and were deliberately
left uncontrolled.  Assigning arbitrary vertex signs makes every cycle
identity true, but it does not make the off-window packet values fresh
conditional replicas.  Requiring the same R-909 law on the cycle-completed
set produces the periodic-ratio obstruction of Section 2.

There is also a sharp quantifier issue.  Standard compactness of stationary
finite-dimensional laws controls each fixed finite list of time offsets.
For a late row `j`, the offsets in (3.2) move with `d_j` and `a_j`.  They
are not members of any fixed cylinder before the limit is taken.  Thus an
exchangeable or de Finetti subsequence limit of the row variables does not
automatically preserve the literal cycles which could collapse its noise.

The missing positive statement can be isolated as follows.

### `G_R915-moving-cycle-conditional-replica-closure`

> From a strict fully separated packet tail of one mixing scalar
> transformation, extract a shared-root conditional-replica approximation
> which remains valid on the cycle-completing moving coordinates (3.2),
> with error tending to zero before qualitative mixing is invoked.

If this gate held in the sign model, the conditional-product argument in
(2.10)--(2.15), in its elementary approximate form, would make the ratio
of two fixed replicas asymptotically invariant under escaping gaps.
Mixing would then force the ratio and hence the strict noise to collapse.
No such moving-coordinate closure is proved.  Fixed-window de Finetti,
ordinary mixing of two fixed cylinders, and zero interval entropy do not
supply its uniformity.

There is a second nested-quantifier requirement hidden in the words
"two fixed replicas."  Subsequence compactness commonly approximates an
exchangeable law only when **all** selected row labels move to infinity.
Then the ratio reader also changes with the mixing gap, and qualitative
mixing has no uniform rate for that moving reader family.  What the above
collapse needs is either two rows fixed before a still later gap escapes,
or a uniform mixing substitute for the moving ratios.  Neither follows
from the strict Gram tail.

---

## 4. Why the standard gluing mechanisms do not finish the job

### 4.1 Random-phase stationarization

Place a finite firewall on a word of length `M` and average over the `M`
choices of origin.  If `G_M` is the set of phases at which the complete
firewall is visible, then the stationarized probability of seeing it at
the origin is exactly

```text
|G_M|/M.                                                (4.1)
```

Consequently a zero-density placement disappears from every local weak
limit.  To retain a strict correlation, the good phases must have positive
lower density.  Periodic positive-density placement retains the random
phase as a finite rotation factor and is not weakly mixing.  Randomizing
the markers may remove that factor, but neither zero entropy nor the
literal cycles follow automatically; proving all three simultaneously is
the original gluing problem.

### 4.2 Toeplitz and hierarchical periodic skeletons

A nonperiodic Toeplitz subshift is an almost one-to-one extension of a
nontrivial odometer, its maximal equicontinuous factor.  Every invariant
measure pushes to Haar measure on that odometer.  Hence a literal Toeplitz
realization has a nontrivial eigenvalue factor and cannot be
measure-theoretically weakly mixing.  Irregularity or zero entropy does not
remove the continuous factor map.

This excludes the direct Toeplitz plan, not every hierarchical symbolic
construction.  A hierarchy whose phase is destroyed rather than retained
is no longer covered by the Toeplitz theorem, and its mixing and packet
laws would need a separate proof.

Useful references are Cortez--Petite,
[*G-odometers and their almost 1-1 extensions*](https://arxiv.org/abs/math/0604492),
and Downarowicz--Kasjan,
[*Odometers and Toeplitz systems revisited*](https://arxiv.org/abs/1502.02307).

### 4.3 Cutting and stacking

The most direct one-tower cutting-and-stacking implementation is rank one.
Kalikow proved that a twofold-mixing rank-one transformation is threefold
mixing.  Therefore a mixing rank-one gluing cannot realize the strict
`G_2` tail at all.  See S. A. Kalikow,
[*Twofold mixing implies threefold mixing for rank one transformations*](https://doi.org/10.1017/S014338570000242X).

This is a class theorem, not a new proof here.  More general multi-tower or
infinite-rank cutting-and-stacking is not excluded.  Indeed current surveys
still list the unrestricted Rokhlin problem as open; see Ryzhikov,
[*Unsolved problems on joinings, multiple mixing, spectrum, and rank*](https://arxiv.org/abs/2405.03641).

### 4.4 Sparse coding and sequence entropy

Zero Kolmogorov--Sinai entropy controls dense interval-name complexity.  It
does not forbid arbitrary behavior on a prescribed zero-density set.  At
the topological level, Pavlov constructs minimal zero-entropy subshifts
which realize arbitrary data on every prescribed zero-Banach-density set:
[*Minimal zero entropy subshifts can be unrestricted along any sparse set*](https://arxiv.org/abs/2308.08013).

That result is not a measure-mixing graph construction, but it is an exact
warning against a sparse-consistency obstruction based only on zero
entropy.  Combining (4.1) with sparse freedom gives a dichotomy for the
naive plan:

```text
sparse insertion       -> disappears after stationarization;
positive-density phase -> must separately defeat periodic/odometer
                          factors and the literal cycle obstruction.   (4.2)
```

No known sequence-entropy estimate bridges this dichotomy for the moving
fully separated packet surface.

### 4.5 Exact deterministic PIJ versus noisy gluing

De la Rue's one-dimensional `3-dot` theorem rules out an exact
coordinatewise deterministic pairwise-independent joining except for the
periodic/positive-entropy alternatives.  R-905 audited why a strict noisy
response does not robustify that equality argument.  Theorem 2.1 above is
a different exact obstruction: it uses the full conditional-iid process
and all literal sign rectangles.  It does not convert a strict noisy
finite-window cluster into a deterministic PIJ decoder.

---

## 5. Exact residual and ledger

The attack settles the literal exact-gluing question as follows.

```text
R-909 constant-word laws projectively stationary and ergodic             NO
exact stationary conditional-iid literal sign gluing on weak mixing T    NO
rectangle -> root-measurable noise increments                             PROVED
two-replica ratio has gcd(d_j) period                                     PROVED
weak mixing collapses the ratio and forces theta=1                        PROVED
sparse random-phase insertion retains strict local mass                   NO
literal nonperiodic Toeplitz gluing is weakly mixing                       NO
mixing rank-one cutting/stacking can fail triple mixing                   NO (Kalikow)

approximate moving-cycle conditional-replica closure                      OPEN
general distinct centered fixed readers                                   OPEN
strict graph gate G_2                                                      OPEN
triple and higher-order mixing                                             OPEN
same-one-T graph counterexample                                            NONE.
```

The narrow surviving question is not whether the individually frozen
R-909 laws are consistent: they are not.  It is whether a sequence of
different, increasingly remote finite approximations can avoid every exact
periodic factor while retaining a fixed strict packet response.  To rule
that out one must transport conditional-replica structure to the moving
cycle-completing offsets (3.2).  To construct it one must build a genuinely
mixing zero-entropy non-rank-one system satisfying all those compatible
off-diagonal laws.  Either achievement is theorem-strength.

R-915 therefore supplies a strict global no-go for the exact sign firewall
and a precise approximate residual.  It proves neither `G_2` nor a
counterexample.
