# R-570: reversible Boolean decoders and the self-dual occurrence obstruction

## 0. Verdict

The pure-top binary row law does give exponentially accurate finite
decoders.  It does **not** give a universal reversible-circuit identity
which turns finitely many accurate copies of one nonlinear decoder into a
single remote orbit bit.

There are two independent exact obstructions.

1.  The Bayes/majority exponent is a nonlinear **self-dual** Boolean
    function.  An even xor of its input-gauge translates is invariant under
    global complementation.  An odd xor has the same nonzero highest ANF
    part as the original decoder.  Consequently no xor of gauge translates
    is a one-coordinate affine function.
2.  This remains true after literal one-dimensional orbit placement.  The
    homogeneous Boolean monomials of a fixed degree split into free
    `F_2[u,u^(-1)]` modules indexed by translation shapes.  Hence arbitrary
    overlaps among shifted copies of one finite decoder template cannot
    kill its top ANF part with odd total occurrence parity.  A final global
    complement then excludes a single orbit bit.

Clean reversible ancillas and uncomputation do not change the exponent of
an occurrence output.  Multiplying selected output signs is still xor of
the corresponding exponent functions.  A nonlinear reversible gate across
decoder outputs can compute an arbitrary Boolean aggregator, but then the
only general fact is the semantic replacement bound

```text
||Phi(D_1,...,D_L)-H||_2^2
   <= sum_j ||D_j-H||_2^2                                  (0.1)
```

when `Phi(h,...,h)=h`.  If raw or dirty-ancilla wires are also used, the
output is no longer built only from decoders of the fixed anchor.

The minimal natural counterexample is three-bit majority.  In bit ANF,

```text
f_3=x_1x_2+x_1x_3+x_2x_3,
Delta_1 f_3=x_2+x_3.                                      (0.2)
```

The full span of its eight gauge translates contains only constants and
even linear parities in its affine sector; it contains no `x_i+c`.  This
must not be confused with its real sign-Walsh expansion

```text
Maj_3(c)=1/2(c_1+c_2+c_3-c_1c_2c_3).                       (0.3)
```

The narrower algebraic class with an affine Boolean derivative survives:
for example `f=x_1x_2` has `Delta_2 f=x_1`.  It is non-self-dual.  In the
binary pure-top channel its two gauge variants cannot both be accurate
decoders with summable total error.  The genuinely useful surviving class
is therefore the degree-one, orbit-character-compatible class already
covered by R-562/R-564, with its separate coefficient-weighted error
condition.

Thus reversible gates do not bridge the typed/nonlinear certificate wall.
The exact remaining alternatives would have to use heterogeneous decoder
templates with a new common-top cancellation theorem, or an almost-sure
orbit relation specific to the one transformation.  Neither follows from
the pure-top law, Boolean reversibility, or qualitative hardening alone.
No order descent is claimed.

---

## 1. The exact binary replica channel

Let `H` be a fair sign and let `N_1,N_2,...` be iid signs, independent of
`H`, with

```text
E N_j=rho,                 0<rho<1.
```

Put

```text
C_j=H N_j.                                                     (1.1)
```

Conditionally on `H`, the `C_j` are iid and

```text
E(C_j|H)=rho H.                                                (1.2)
```

This is the scalar noisy-parity channel supplied by a pure-top binary row:
`C_j` is the product of all remote role signs in replica row `j`, and `H`
is the anchor sign.  For odd `K`, write

```text
D_K=Maj_K(C_1,...,C_K).
```

Hoeffding's inequality gives

```text
e_K=P(D_K!=H)<=exp(-K rho^2/2),
||D_K-H||_2=2 sqrt(e_K).                                      (1.3)
```

Gauge flips do not remove hardening.  For a mask `a in F_2^K` of weight
`q`, let

```text
D_(K,a)=Maj_K((-1)^(a_1)C_1,...,(-1)^(a_K)C_K).
```

The conditional vote in the direction of `H` has mean `rho(K-2q)`, so for
`q<K/2`,

```text
P(D_(K,a)!=H)
 <=exp(-rho^2(K-2q)^2/(2K)).                                  (1.4)
```

In particular every mask of weight at most `(1/2-delta)K` gives an
exponentially accurate decoder.  The obstruction below is therefore not
the superficial fact that every input flip ruins the estimate.

## 2. Sign-Walsh expansion is not Boolean ANF

Write `C_j=(-1)^(x_j)` and

```text
Maj_K(C)=(-1)^(f_K(x)),
f_K(x)=1_{|x| >= t},            t=(K+1)/2.                    (2.1)
```

There are two different expansions.

* The real Walsh expansion is an addition of sign characters:

  ```text
  Maj_K(C)=sum_(S subset [K]) hat M_K(S) product_(j in S) C_j.
  ```

  Every even coefficient vanishes and every odd coefficient is nonzero;
  hence there are `2^(K-1)` nonzero Walsh directions.
* The algebraic normal form is an xor in the Boolean exponent:

  ```text
  f_K(x)=xor_(S subset [K]) a_|S| product_(j in S)x_j,
  a_d=0                         (d<t),
  a_d=binom(d-1,t-1) mod 2      (d>=t).                       (2.2)
  ```

For completeness, if `K=2m+1` and `|S|=2j+1`, direct conditioning on the
coordinates in `S` gives the exact nonzero value

```text
hat M_K(S)=(-1)^j
  [binom(m,j)/binom(2m,2j)] [binom(2m,m)/2^(2m)].             (2.2a)
```

The ANF coefficient follows by Boolean Möbius inversion:
`a_d=sum_(q=t)^d binom(d,q) mod 2`, which equals
`binom(d-1,t-1) mod 2` by Pascal's identity.  Thus neither support claim
uses a numerical experiment.

Sign multiplication corresponds to xor of the ANF exponents.  It does not
select or cancel real Walsh summands coefficient by coefficient.  In
particular `f_K` has algebraic degree at least `t>=2` for `K>=3`, even
though the real Walsh expansion contains degree-one characters.

The threshold is self-dual:

```text
f_K(x+1)=f_K(x)+1.                                             (2.3)
```

Here and below all Boolean equalities are over `F_2`.

## 3. Exact gauge-translate obstruction

For a Boolean function `f:F_2^K->F_2`, let `deg(f)` denote its ANF degree
and let `f_d` be its highest nonzero homogeneous ANF part.

### Theorem 3.1 (self-dual gauge span)

Suppose

```text
f(x+1)=f(x)+1,             deg(f)=d>=2.                       (3.1)
```

For arbitrary masks `a_1,...,a_L in F_2^K`, put

```text
g(x)=sum_(ell=1)^L f(x+a_ell).                                (3.2)
```

Then `g` is never `x_i+c`.  More generally, no affine `g` in this gauge
span has an odd number of nonzero linear coefficients.

#### Proof

Let `nu=L mod 2`.  Translation by a constant does not change the highest
homogeneous ANF part, so

```text
g_d=nu f_d.                                                    (3.3)
```

Self-duality gives

```text
g(x+1)=g(x)+nu.                                                (3.4)
```

If `g` is affine and its linear coefficient vector has odd weight, (3.4)
forces `nu=1`.  Equation (3.3) then says that `g` has the nonzero degree-`d`
part `f_d`, a contradiction.  QED.

For a Boolean direction `a`, define

```text
Delta_a f(x)=f(x)+f(x+a).                                     (3.5)
```

Every nonzero iterated Boolean derivative of positive order is an even
sum of gauge translates and therefore satisfies

```text
Delta_a f(x+1)=Delta_a f(x).                                  (3.6)
```

It can be an even affine parity, but it cannot be a single coordinate.
Multiplying a base decoder by any number of such derivative signs restores
odd semantic parity, but also restores the uncancelled top component
`f_d`.

### Corollary 3.2 (odd majority)

For every odd `K>=3`, no finite product of input-gauge variants of
`Maj_K` is, up to a constant sign, one input sign `C_i`.

This is a truth-table theorem.  It uses neither asymptotics nor a claim
that pairwise independence implies joint independence.

## 4. Literal one-dimensional translated occurrences

The preceding argument used one fixed input block.  We now allow arbitrary
integer translations and arbitrary overlaps of occurrence blocks, while
keeping one literal time axis.

Let

```text
A=F_2[z_n:n in Z]/(z_n^2-z_n)
```

be the algebra of finite Boolean polynomials, and let `tau z_n=z_(n+1)`.
For `d>=1`, the degree-`d` homogeneous space has basis

```text
z_E=product_(n in E)z_n,             |E|=d.                   (4.1)
```

Translation acts freely on nonempty finite subsets of `Z`.  Choosing one
representative in every translation class gives the exact module
decomposition

```text
A_d = direct_sum_[E] F_2[u,u^(-1)] z_E.                       (4.2)
```

In particular `A_d` is torsion-free over the Laurent domain.

Fix `K` complete row forms

```text
ell_j=sum_(a=1)^s z_(p_(j,a)),                                (4.3)
```

whose finite supports are pairwise disjoint.  This is exactly the formal
placement obtained after freezing finitely many replica rows sufficiently
late in a pairwise-separated physical array.  Negative and interlaced
times are allowed.  Put

```text
F_b(z)=f(ell_1+b_1,...,ell_K+b_K),      b in F_2^K.            (4.4)
```

### Theorem 4.1 (one-`T` fixed-template obstruction)

Assume `deg(f)=d>=2`.  If `s` is odd, assume also that `f` is self-dual.
For arbitrary masks `b_1,...,b_L` and arbitrary signed integers
`h_1,...,h_L`, define

```text
G(z)=sum_(ell=1)^L tau^(h_ell) F_(b_ell)(z).                  (4.5)
```

Then there are no `N in Z` and `c in F_2` with

```text
G(z)=z_N+c                                                     (4.6)
```

as a Boolean-polynomial identity.

#### Proof

Because the row supports in (4.3) are disjoint, substitution of the
homogeneous linear forms is injective: set one raw variable in each row
equal to `x_j` and all its other raw variables to zero to obtain a left
inverse.  Hence the highest part

```text
F_d=f_d(ell_1,...,ell_K)                                      (4.7)
```

is nonzero.  It is independent of the gauge mask `b`.  If

```text
q(u)=sum_(ell=1)^L u^(h_ell),                                 (4.8)
```

the degree-`d` part of (4.5) is exactly `q(u)F_d`.  Equality (4.6) would
make this zero.  The free-module decomposition (4.2) and the fact
`F_d!=0` force `q=0`.  Thus every integer shift occurs an even number of
times and, in particular, `L` is even.

Apply the global complement automorphism `z_n -> z_n+1`.  Each row form
changes by `s mod 2`.  If `s` is even, every occurrence in (4.5) is
unchanged.  If `s` is odd, self-duality makes every occurrence change by
one, and their even total number again makes `G` unchanged.  The right
side of (4.6) changes by one.  This is a contradiction.  QED.

This is a literal one-time-axis statement: all cells are translates of
the same formal lane `z`, not independently typed variables.  Occurrence
blocks may overlap in any way after translation; (4.2) already accounts
for every such collision.  It proves that no **formal circuit identity**
based on one fixed nonlinear template can perform the desired descent.
It does not assert algebraic independence of the actual random variables
`U^nG` in an arbitrary system.  An equality holding only modulo a
system-specific almost-sure orbit ideal would be additional dynamical
input and must be proved separately.

For a pure-top row there are `s=r-1` cells in (4.3).  Thus Theorem 4.1
covers both parities of `s`; majority supplies self-duality when it is
needed.

## 5. Minimal truth-table counterexample

For `K=3`, in the order `x_1x_2x_3`, the majority exponent and its first
gauge derivative are

```text
x       f_3(x)   f_3(x+e_1)   Delta_1 f_3
000       0           0              0
001       0           1              1
010       0           1              1
011       1           1              0
100       0           0              0
101       1           0              1
110       1           0              1
111       1           1              0.
```

Thus

```text
Delta_1 f_3=x_2+x_3,
Delta_2 f_3=x_1+x_3,
Delta_3 f_3=x_1+x_2,                                         (5.1)
Delta_i Delta_j f_3=1               (i!=j).                  (5.2)
```

The eight gauge translates span a four-dimensional space.  Its affine
part consists precisely of a constant plus an even linear parity.  No
single coordinate occurs.  Since one-bit majority is affine, three-bit
majority is the first odd-block nonlinear example and is minimal within
the natural majority family.

Equation (0.3) is not a contradiction.  Its four real Walsh directions
are added with real coefficients.  Equation (0.2), which controls sign
products, is an xor of Boolean monomials.  Replacing one calculus by the
other is exactly the invalid cancellation step.

## 6. What reversible circuits do and do not add

### Proposition 6.1 (clean occurrence calls)

Suppose a reversible circuit computes and uncomputes its work bits so that

```text
C_f:(x,y,0_work) -> (x,y+f(x),0_work).                        (6.1)
```

Use finitely many translated/gauged calls and multiply a selected set of
their target signs.  The exponent of the result is exactly the xor of the
corresponding translated/gauged functions `f`; clean ancillas introduce no
additional term.

#### Proof

Starting a target at zero leaves it equal to `f(x)`.  Returning every work
bit to zero erases, rather than relates, the intermediate garbage.  A
product of target signs `(-1)^(f_ell)` has exponent `sum f_ell`.  QED.

Consequently Theorems 3.1 and 4.1 apply unchanged to compute-copy-
uncompute realizations, including Toffoli/CNOT decompositions.

A reversible network may instead combine decoder target bits nonlinearly.
Reversibility is computationally universal, so there is no special
polynomial identity to infer from that fact alone.  The exact general
statement is semantic.

### Proposition 6.2 (diagonal-preserving circuit bound)

Let `D_1,...,D_L,H` be signs on an arbitrary probability space, and let
`Phi:{-1,1}^L->{-1,1}` satisfy

```text
Phi(h,...,h)=h                 for h in {-1,1}.                (6.2)
```

Then

```text
||Phi(D_1,...,D_L)-H||_2^2
 <=sum_(j=1)^L ||D_j-H||_2^2.                                 (6.3)
```

#### Proof

If every `D_j=H`, (6.2) makes the output equal to `H`.  Hence the output
error event is contained in the union of the input error events.  Since
the squared `L2` distance of signs is four times disagreement probability,
the union bound gives (6.3).  QED.

The analogous statement holds for a constant diagonal output.  If a
circuit fails both diagonal conditions, it already fails to reproduce the
anchor when all input decoders are perfect.  If it reads an additional raw
or dirty-garbage wire, that wire is an extra input not known to decode the
same fixed anchor, so the regenerative hypothesis no longer applies.

## 7. Exact error-load lower bounds

The error budget itself gives a useful adversarial test.

### Proposition 7.1 (product load)

Let `A_1,...,A_L,H,Z` be signs and suppose

```text
product_(j=1)^L A_j=Z.                                        (7.1)
```

Then

```text
sum_j ||A_j-H||_2 >= ||Z-H^L||_2.                             (7.2)
```

#### Proof

Telescope the product around `H^L`; multiplication by signs is an `L2`
isometry.  QED.

In the binary channel (1.1), if `Z=C_i`, this says

```text
sum_j ||A_j-H||_2 >= sqrt(2(1-rho))       (L odd),            (7.3)
sum_j ||A_j-H||_2 >= sqrt(2)              (L even).           (7.4)
```

Indeed `E(HC_i)=rho`, while `C_i` is fair.  Thus an exact truth-table
identity leaving one noisy observation cannot simultaneously have
coefficient-weighted total decoder error tending to zero.

If `Z=U^(N_m)H` in a mixing system and `|N_m|->infinity`, the right side of
(7.2) tends to `sqrt(2)` for either parity.  Such an identity would be the
desired contradiction; it cannot be obtained merely as an identity valid
in every abstract binary replica channel.

For a diagonal-preserving nonlinear circuit, (6.3) similarly gives

```text
(sum_j ||D_j-H||_2^2)^(1/2) >= ||Z-H||_2                    (7.5)
```

whenever its output is exactly `Z`.  Reversibility does not pay an
exponential occurrence load for free.

## 8. The exact surviving classes

The obstruction is sharp as Boolean algebra.

1. **Affine/orbit characters.**  If `deg(f)=1`, there is no nonlinear top
   component.  The physical exponent belongs to one Laurent character
   module.  R-564's binomial certificate then gives a complete conditional
   descent, provided its coefficient-weighted decoder error tends to zero.
2. **Non-self-dual affine derivatives.**  For

   ```text
   f(x_1,x_2)=x_1x_2,
   f(x)+f(x+e_2)=x_1.                                        (8.1)
   ```

   Two reversible AND/Toffoli occurrence calls really do extract a
   coordinate.  But if both sign outputs were accurate decoders of the
   same balanced anchor, Proposition 7.1 would force their total error to
   stay bounded away from zero in the noisy pure-top channel.
3. **Heterogeneous templates or an orbit ideal.**  Distinct decoder
   functions can have different highest ANF parts, and an actual system
   could in principle impose an additional almost-sure relation among its
   orbit signs.  Theorems 3.1 and 4.1 do not rule those out.  A proof using
   them must exhibit the exact cancellation, retain one-`T` provenance,
   and verify the weighted error bound.  Merely renaming work bits,
   uncomputing ancillas, or invoking universal reversibility supplies none
   of these data.

The second item is the materially narrower positive gate class; the first
is the only presently proved class here compatible with the already proved
analytic regeneration theorem.  The third item is a precise frontier, not a
reduction being asserted as progress toward unrestricted multiple mixing.

## 9. Finite verification

`verify_r570_boolean_reversible_decoder.py` performs the following exact
checks.

* It computes majority ANFs and integer Walsh numerators for odd
  `K<=9`, confirming (2.2), self-duality, all odd Walsh directions, and no
  even directions.
* It computes the full gauge-translation span and verifies that no
  coordinate belongs to it.
* It exhausts all `2^8` products of the eight three-bit majority gauge
  variants, classifies every affine output, and verifies (5.1)--(5.2).
* It substitutes three-bit majority into complete one-axis rows with
  `s=1,2,3`, permits overlapping shifts and all gauges in a finite stress
  window, and verifies that neither sign of any one-site bit lies in the
  occurrence span.
* It checks reversible compute/uncompute truth tables, the sharp AND
  derivative (8.1), the pointwise diagonal-circuit implication, and the
  binary-channel error formulas.

The checker passes.  No computational test is used in place of Theorems
3.1 or 4.1.
