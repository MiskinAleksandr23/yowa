# Independent audit of R-758 response-triangular fusion

## 0. Verdict

**ACCEPT, with the fixed-branch scope of the gap count made explicit.**

The abstract fusion theorem is correct.  Uniform tightness of every natural
prefix marginal and the one-sided old-response loss

```text
ell_j=sup_(n>=j)[a_(j,j)-a_(n,j)]_+ -> 0
```

produce a compatible countably additive branch law which retains a positive
old endpoint response at infinitely many selected depths.  Summable
response-only increments are a valid sufficient condition and are strictly
weaker than summable total-variation projectivity.

The two compactness firewalls, the orthogonal/averaging firewall and the
base-`B` one-`T` moving-spike calculation also check out.  In the latter,
the multiplicity statement is a count **within each fixed binary branch**;
it is not a simultaneous count over all branches.  This is the R-730 use
made in the primary note.

The result is conditional at the only important interface.  Nothing in the
abstract theorem proves tightness or response-triangularity for the actual
completed R-425/R-749 endpoint laws.  The Bernoulli spike is not that
endpoint and is not a counterexample to multiple mixing.  Thus R-758 proves
a sharper sufficient direct-DER gate and sharp no-go examples for several
soft attempts, but no unconditional DER branch or Rokhlin theorem.

Frozen inputs audited here:

```text
3fc94e55d2be0dfacf32aff94bd2bc95f638997e4cdbf2eba55a1acf2959460e  r758_direct_der.md
a96344ba6633607178557cce391dd70837deb37bf230eb47395e4bc505be8df0  verify_r758_direct_der.py
```

---

## 1. Fusion quantifiers

Fix a prefix length `k`.  Uniform tightness on the countable discrete space
`L_k` implies relative compactness in total variation: after choosing a
finite set carrying all but `eta` of every marginal, coordinatewise
convergence on that set prevents escape of mass.  Nested subsequences for
`k=1,2,...` and a diagonal extraction therefore give TV limits `nu_k` at
every fixed prefix.  Pushforward contracts TV, so the exact prefix
identities pass to the limits and the `nu_k` are compatible.

For a selected old depth `d_j`, the diagonal subsequence is eventually
indexed by `n>=j`.  Boundedness of `K_j` licenses passage of its expectation
to the TV limit.  Every such later expectation is at least
`a_(j,j)-ell_j`, hence

```text
int Re K_j dnu_(d_j) >= c-ell_j.
```

For large `j` this is at least `c/2`.  If `X<=B` and `E X>=c/2`, then

```text
P{X>=c/4} >= c/(4B-c).
```

Every tail union of these events has that same positive lower bound, so
continuity from above gives a positive limsup event without any independence
assumption.  Kolmogorov extension on the compatible prefix system then
supplies a legal branch with infinitely many positive responses.

The conclusion becomes a direct DER branch only after `K_j` has been typed
as the actual physical endpoint scalar on one legal all-depth row.  R-758
does not establish that typing or its two hypotheses.

---

## 2. Incremental criterion and strictness

For fixed `j`, telescoping gives

```text
|a_(N,j)-a_(j,j)|
 <= sum_(n=j)^(N-1) epsilon_n.
```

Taking the one-sided loss and then the supremum proves
`ell_j<=sum_(n>=j)epsilon_n`.  Only the finitely many already retained
responses are tested at stage `n`; no law-level TV comparison is hidden.

The compact binary example with first bit fixed and every later bit
alternating has zero response defect for all old readers, while adjacent
prefix point masses have TV distance one.  Hence response-triangular fusion
is genuinely weaker than TV projectivity.

The two missing hypotheses are independent.  The natural-number example
retains every old response but loses tightness at its first coordinate.  The
first-one binary cylinders are compact, but form an antichain and have
`ell_j=1`.  Their indicators sum to at most one pointwise, giving the sharp
reciprocal obstruction to finite simultaneous response.

---

## 3. Averaging and Ramsey firewall

For an orthonormal family `(e_m)` and probability weights `(p_m)`,

```text
sum_m p_m <e_m,e_m> = 1,
<sum_m p_m e_m, sum_m p_m e_m> = sum_m p_m^2.
```

Diffuse averaging therefore preserves the moving diagonal scalar but loses
the paired barycentric scalar.  This directly blocks Banach--Saks, Komlos
and independently randomized prefixes as proposed diagonal-transfer
arguments.  The kernel `1_(m=n)` likewise has positive diagonal and zero
off diagonal on every infinite subset, so Ramsey thinning supplies no
positive lower frame.

These are method no-go examples, not no-go theorems for every
origin-sensitive fusion mechanism.

---

## 4. Additive spike and majority kernel

For a fixed binary branch, the word times use one exponent from each pair
`{2j,2j+1}` and base-`B` digits in `{0,...,r-1}`.  With
`B-1>2(r-1)`, uniqueness of balanced base-`B` expansions gives both:

1. `q_d` equals a main word time only at the target branch
   `0^(d-1)1` and word `1^d`;
2. a fixed signed digit-difference vector has multiplicity
   `product_j(r-|delta_j|)<=r^d`, and distinct vectors give distinct gaps.

The independent checker exhausts all branches and words for several bases
and depths, and separately verifies that counting across branches would be
a different assertion.  Thus there is no hidden off-spike auxiliary/main
collision in the claimed scope.

For odd `N>=3`, direct enumeration of the fair-sign majority block gives

```text
gamma_N=(E|S_N|)^2/N-(E|S_N|)^2/N^2
       =c_N^2(1-1/N)>0.
```

At unequal Bernoulli times the relevant blocks are exactly independent, so
the conditional-square response is precisely a positive multiple of the
moving first-one spike.

The auxiliary time, label and payload still move with depth.  The model has
not been realized as the completed collision-deleted endpoint on one frozen
R-730 hierarchy.  It therefore establishes only the advertised implication
firewall.

---

## 5. Audited handoff

```text
prefix tightness + ell_j=o(1) -> compatible response branch;  PROVED
summable response-only increments -> ell_j=o(1);               PROVED
TV projectivity is necessary;                                 FALSE
soft averaging/Ramsey alone -> moving response;                FALSE

actual one-T endpoint provenance -> tightness + ell_j=o(1);    OPEN
actual one-T endpoint provenance -> direct DER;                OPEN.
```

No proof or counterexample for the universal multiple-mixing implication is
claimed.
