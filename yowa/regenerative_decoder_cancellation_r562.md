# R-562: regenerative decoder refresh and the typed certificate wall

## 0. Verdict

Let `r=s+1>=3` be the least failed mixing order.  The conditional-iid
replica tail of R-522 recovers the nonconstant directing kernel

```text
K(x)=kappa_x,             kappa_(Tx)=(T^s)_*kappa_x.           (0.1)
```

Choose a balanced sign `f=phi(K)`.  The proposed regenerative step is
analytically valid, and it is strictly stronger than the single-collision
observation in R-130.  If `A_0,A_j,B_j` are sign decoders of this same
fixed `f`, then for arbitrary integers `h_j`, chosen after inspecting all
physical supports,

```text
R=A_0 product_(j=1)^L U^(h_j)(A_jB_j)                          (0.2)
```

satisfies the exact estimate

```text
||R-f||_2
 <=||A_0-f||_2
   +sum_(j=1)^L(||A_j-f||_2+||B_j-f||_2).                      (0.3)
```

Thus `L=L_m->infinity` is permitted whenever the total decoder error tends
to zero.  Every intermediate product still converges strongly to the same
fixed factor sign.  No mixing, separation, or conditional independence is
used after the shifts.  Alignment may destroy replica independence without
invalidating (0.3).

This closes the **analytic** refresh problem.  It does not close the
physical order-descent problem.  Formula (0.2) always preserves an exact
Boolean circuit made from the finite decoders, but it preserves an
`F_2` Laurent support certificate only under the additional hypothesis that
every decoder is a sitewise character in one homogeneous sign lane.  A
general replica decoder is a nonlinear sign function of many complete
typed rows.  Partial overlap of two such functions does not cancel the
overlapping input cells.

In the character-compatible case the exact physical recurrence is

```text
a_out=a_0+sum_j u^(h_j)(a_j+b_j)       in F_2[u,u^(-1)],       (0.4)
```

or its typed-module analogue.  If the right affine coset contains a
one-site support and the coefficient-weighted decoder errors tend to zero,
then (0.3) gives a forbidden escaping two-point correlation.  This is a
complete conditional descent theorem below.

The one-dimensional algebra is not the obstruction.  Every binary Laurent
polynomial with nonzero endpoint coefficients divides a binomial
`1+u^N`.  The missing assertions are instead:

```text
general tail decoder
   -> homogeneous sitewise character decoder,
and
certificate weight times decoder error ->0.                   (0.5)
```

Strong convergence alone gives neither.  Improving a finite decoder
changes its physical support and hence changes the binomial certificate.
Walsh expansion does not commute with the near-unit estimate: noisy-XOR
majority hardening has `2^(K-1)` nonzero character directions, while no
single direction hardens.

The Frobenius multiset code is the sharp typed stress.  Before evaluation
on one time axis its decoder affine coset has exact minimum remote weight
`s=r-1`, even with zero-error fresh decoders.  After one-dimensional
evaluation a binomial certificate exists, but its depth can escape without
bound.  Every prescribed bounded-depth cyclic diagram can be made
collision-free.  Turning those moving certificates into one fixed mixing
`T` is new origin-strength information.

Accordingly the R-562 verdict is:

* indefinitely iterable strong-decoder regeneration: **proved**;
* automatic Laurent/cyclic order descent from replica hardening: **not
  proved and false for the abstract typed package at every bounded depth**;
* exact remaining input: a typed character-compatible affine-certificate
  theorem with a coefficient-weighted error bound.

No unrestricted multiple-mixing conclusion is claimed.

---

## 1. Directing tail and balanced factor sign

Normalize a bad row at its marked coordinate.  Along a subsequence its
graph joinings converge to

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),          y in X^s.             (1.1)
```

Every proper marginal of `kappa_x` is the corresponding product marginal,
and least-order failure makes `K(x)=kappa_x` nonconstant.  Diagonal
invariance gives (0.1), so

```text
B=sigma(K)                                                       (1.2)
```

is a nontrivial mixing factor of `T`.  A nontrivial mixing probability
system is nonatomic: an atom in an ergodic system has a finite orbit, and a
nontrivial finite permutation is not mixing.  Choose

```text
f in L-infinity(B),      f in {-1,1},      E f=0.               (1.3)
```

On the infinite conditional-replica space put

```text
rho_infinity(dx,dY)
 =mu(dx) product_(a>=1)kappa_x(dy^a).                           (1.4)
```

R-522 proves two origin facts used here.

1. The exchangeable tail of the rows `y^a` is exactly `B`: empirical row
   measures recover `K(x)`.
2. Every prescribed finite number of conditional-iid rows is the limit of
   an ordinary one-orbit triangular array whose physical cells are all
   cross-separated.  Negative and interlaced times are allowed.

Partition the replica labels into countably many infinite reservoirs
`I_0,I_1,I'_1,I_2,I'_2,...`.  The empirical law on every reservoir again
recovers `K`.  Hence each reservoir carries an exact tail sign

```text
G_0=G_1=G'_1=G_2=G'_2=...=f(x)       rho_infinity-a.s.         (1.5)
```

Finite sign-cylinder functions from the respective reservoirs approximate
these signs strongly and can be realized by the ordinary triangular array.

## 2. Exact posterior and multiplicative-domain identities

Let `R_m=sigma(y^1,...,y^m)` and define

```text
J_m g=E(g(K)|R_m),             g in L2(B).                      (2.1)
```

Martingale convergence and tail recovery give

```text
J_m g ->g(K)                         strongly in L2.            (2.2)
```

At every finite stage, orthogonal projection gives the exact identities

```text
<g,J_mg>=||J_mg||_2^2,
||g-J_mg||_2^2=||g||_2^2-||J_mg||_2^2.                        (2.3)
```

For bounded `g,h`, the entire multiplicative defect is

```text
J_m(gh)-J_m(g)J_m(h)
 =E((g-J_mg)(h-J_mh)|R_m),                                   (2.4)
```

so

```text
||J_m(gh)-J_m(g)J_m(h)||_1
 <=||g-J_mg||_2 ||h-J_mh||_2.                                (2.5)
```

Conditional variance says

```text
J_m(|g|^2)-|J_mg|^2
 =E(|g-J_mg|^2|R_m).                                         (2.6)
```

Thus

```text
g in MD(J_m)  <=>  g(K) is R_m-measurable.                    (2.7)
```

At infinity the whole directing algebra is in the multiplicative domain:

```text
J_infinity(gh)=J_infinity(g)J_infinity(h),
J_infinity(|g|^2)=|J_infinity g|^2,
||J_infinity g||_2=||g||_2.                                  (2.8)
```

Equivalently, let `Q_infinity` be the tail-to-source Markov map.  For every
tail decoder `G_j` in (1.5) and every bounded tail function `H`,

```text
Q_infinity G_j=f,
Q_infinity(G_jH)=f Q_infinity H,
Q_infinity(|G_j|^2)=|f|^2=1.                                 (2.9)
```

In particular `G_j in MD(Q_infinity)` and

```text
G_jG'_j=1                         rho_infinity-a.s.             (2.10)
```

These are the exact norm and multiplication identities motivating
regeneration.

For the finite posterior `f_m=E(f|R_m)`, the Bayes sign
`D_m=sgn(f_m)` satisfies

```text
P(D_m!=f)=E[(1-|f_m|)/2],
||D_m-f||_2^2=4P(D_m!=f).                                    (2.11)
```

Thus finite sign decoders converge strongly to `f`, although in a
full-support channel no fixed finite decoder lies in the nontrivial
multiplicative domain.

## 3. The regenerative near-unit theorem

### Theorem 3.1 (arbitrary self-dependent shifts)

Let `f` be any fixed sign.  Let `A_0,A_j,B_j` be signs on the same
probability space, and let `h_j in Z` be arbitrary.  Define `R` by (0.2).
Then (0.3) holds.

#### Proof

For signs,

```text
||A_jB_j-1||_2=||A_j-B_j||_2
 <=||A_j-f||_2+||B_j-f||_2.                                  (3.1)
```

Every factor in (0.2) has modulus one.  Telescope the product around
`f product_j U^(h_j)1=f`; multiplication by the other sign factors is an
`L2` isometry, and

```text
||U^(h_j)(A_jB_j)-1||_2=||A_jB_j-1||_2.                       (3.2)
```

Summing (3.1)--(3.2) proves (0.3).  The proof is uniform in all shifts.
QED.

The sequential form is useful.  Put

```text
R_0=A_0,
R_j=R_(j-1) U^(h_j)(A_jB_j).                                  (3.3)
```

Then

```text
||R_j-f||_2
 <=||R_(j-1)-f||_2+||A_j-f||_2+||B_j-f||_2.                  (3.4)
```

Thus every intermediate node re-enters as a function converging strongly
to the **same fixed factor sign**.  This answers the analytic question left
open in R-130.  The earlier product `f U^(h)f` is weakly null with norm one,
but regeneration never uses it alone: it shifts the near-unit pair `AB`,
not a product of two separated copies of `f`.

For any prescribed finite `L`, choose the disjoint reservoirs first, make
the right side of (0.3) as small as desired, realize all blocks on one
ordinary orbit, inspect their physical supports, and only then choose the
signed shifts.  For `L=L_m->infinity`, choose the finitely many stage-`m`
decoder errors with total `o(1)`.  The ordinary triangular diagonal can
absorb those named finite tests.

Alignment changes the joint conditional law of the shifted blocks and
usually destroys their conditional independence.  Nothing in (3.1)--(3.4)
uses that independence.  It was used only before physical realization to
obtain accurate finite decoders.

### 3.1 What recurrence (3.3) preserves

It always preserves the exact pointwise Boolean circuit

```text
A_0 times shifted copies of the block functions A_j and B_j.  (3.5)
```

It does **not** automatically preserve a linear parity boundary.  If
`A_j` is a majority, likelihood ratio, or arbitrary sign of a finite row
block, then a partial overlap between `A_j` and `B_j` does not cancel the
shared input variables.  Only the entire identical sign factor cancels
against itself.

The distinction between circuit support and Laurent support is the central
physical issue in R-562.

## 4. Typed full-row privacy survives every refresh

Write `y^a=(y_1^a,...,y_s^a)`.  Let an observation pattern select proper
role sets `I_a proper [s]` in finitely many rows.  Conditional independence
and proper-face privacy give

```text
Law((y_i^a)_(i in I_a,a)|K)=product_a mu^(I_a),                (4.1)
```

independent of `K`.  Therefore, for centered `g in L2(B)`,

```text
E[g(K)|sigma(y_i^a:i in I_a,a)]=0
       if every I_a is proper.                                (4.2)
```

Every useful finite decoder consequently depends on all `s` typed roles of
at least one complete replica row.  In a rectangular or Hoeffding
expansion, every term paired nontrivially with `g(K)` contains a complete
row.  Equation (4.2) is the expansion-free statement.

Freshness does not lower this boundary.  Each new accurate block again
contains complete rows.  After multiplying two nonlinear block decoders,
their exact dependency support is normally the union of their shifted
supports.  A common power of `T` moves the whole union; rolewise shifts
would be different transformations.

## 5. Exact physical recurrence in the character-compatible branch

Suppose now, as an additional hypothesis, that every decoder is a product
character in one homogeneous sign process `Z`:

```text
A_j=chi_(a_j)(Z),       B_j=chi_(b_j)(Z),
a_j,b_j in F_2[u,u^(-1)],                                    (5.1)
chi_a(Z)=product_(t in supp a)U^t Z.                           (5.2)
```

Then repeated site factors cancel pointwise, and (0.2) has the exact
support (0.4).  In a typed alphabet the same formula holds in a free module,
and cancellation requires equality of both time and type.

More generally group repeated uses of a decoder pair by Laurent
multipliers `q_j`.  The exact support and error ledgers are

```text
a_out=a_0+sum_j q_j(a_j+b_j),                                 (5.3)

||chi_(a_out)-f||_2
 <=epsilon_0+sum_j wt(q_j)(epsilon_(A,j)+epsilon_(B,j)),       (5.4)
```

where `epsilon_0=||A_0-f||_2` and similarly for the pair decoders.  Formula
(5.4) is just Theorem 3.1 with one occurrence for every monomial of `q_j`.
It permits negative exponents and coefficients chosen after all supports.

### Theorem 5.1 (conditional complete descent)

Assume that the homogeneous sign process in (5.1) is the factor sign itself,
`Z=f`, and that for a sequence of ordinary one-`T` physical stages there
are character decoders and multipliers as above such that

```text
a_out,m=u^(N_m),                |N_m|->infinity,                (5.5)

epsilon_(0,m)+sum_j wt(q_(m,j))
 (epsilon_(A,m,j)+epsilon_(B,m,j)) ->0.                        (5.6)
```

Then no mixing `T` can carry the construction.

#### Proof

Equations (5.3)--(5.6) give

```text
U^(N_m)f=chi_(a_out,m)(f) ->f        strongly in L2.           (5.7)
```

```text
<f,U^(N_m)f> ->||f||_2^2=1,                                  (5.8)
```

contradicting twofold mixing and `Ef=0`.  A version with a different fixed
centered lane `Z` needs, as an explicit extra hypothesis, one fixed nonzero
comparison between `Z` and `f`; it is not implied by decoder hardening.
QED.

For a boundary with at most `r-2` pairwise separated remote characters,
the same argument uses mixing through order at most `r-1` after adjoining
the fixed anchor `f`.  Thus the exact missing geometric statement is a
typed affine-coset distance bound together with (5.6).

### 5.1 Strong convergence is not the weighted statement

The coefficient weights in (5.6) are essential.  Strong decoder existence
only says that for every `eta>0` some finite block decoder has error below
`eta`.  Replacing that decoder by a more accurate one changes its Boolean
function and physical support, hence changes `a_j,b_j`, the ideal in
(5.3), and the certificate multipliers `q_j`.

One cannot in general:

```text
choose a support;
compute an enormous certificate for that support;
then improve the decoder error while keeping the support fixed.           (5.9)
```

The infinite tail has zero error but infinite physical support.  Finite
full-support channels have strictly positive error at every fixed support.
Thus the summable-error freedom of Theorem 3.1 applies to a predetermined
finite list of decoder functions; it does not make a subsequently computed
certificate uniform under replacement of those functions.

## 6. Every scalar binary support has a binomial multiple

The following theorem fully audits the one-dimensional reopening.

### Theorem 6.1 (finite-field binomial multiple)

Let `P in F_2[u,u^(-1)]` be nonzero.  After multiplying by a Laurent
monomial, suppose its polynomial representative has nonzero constant term,
equivalently constant term one.  Then there exists `N>=1` such that

```text
P divides 1+u^N.                                               (6.1)
```

#### Proof

Factor the polynomial representative as

```text
P=product_i F_i^(e_i),                                        (6.2)
```

where the irreducibles `F_i` have nonzero roots in finite extension fields
of `F_2`.  Every such root has finite multiplicative order.  If `M` is a
common multiple of those orders, the square-free radical of `P` divides
`1+u^M`.  Choose `2^k>=max_i e_i`.  Frobenius gives

```text
(1+u^M)^(2^k)=1+u^(M2^k),                                    (6.3)
```

which is divisible by every `F_i^(e_i)`.  QED.

This includes arbitrary signed supports after Laurent rebasing.  If the
diameter of `supp P` tends to infinity, every such `N` is at least that
diameter and hence escapes.

Suppose, favorably, that one has a homogeneous character decoder

```text
D_m=chi_(p_m)(f),          ||D_m-f||_2=epsilon_m,               (6.4)
```

with `P_m=1+p_m!=0`.  Choose `Q_m,N_m` with

```text
P_mQ_m=1+u^(N_m),             C_m=wt(Q_m).                     (6.5)
```

Then the exact character word

```text
R_m=f product_(j in supp Q_m)U^j(D_m f)=U^(N_m)f              (6.6)
```

satisfies

```text
||R_m-f||_2<=C_m epsilon_m.                                   (6.7)
```

Therefore `C_m epsilon_m->0` would contradict mixing.  This is the complete
positive Laurent argument.

But (6.7) also exposes both missing hypotheses.  Replica hardening does not
make `D_m` a character of translates of `f`, and it supplies no bound
`C_m epsilon_m->0`.  R-433 constructs separated trinomials whose minimum
binomial quotient has `3^k-1` terms.  A qualitative error tending to zero
can lose to this cost arbitrarily badly.

## 7. Why Walsh expansion does not supply (6.4)

Let a finite decoder `D` be a sign function of finitely many binary cells.
Relative to a product reference law it has a Walsh expansion

```text
D=sum_S hat D(S) chi_S.                                       (7.1)
```

The equality `D^2=1` and the estimate `D≈f` concern the full sum.  Replacing
`D` by one `chi_S` is not a contractive operation for the actual
conditional-replica law and need not preserve any correlation with `f`.
Likewise,

```text
A B≈1                                                         (7.2)
```

does not say that one product of a Walsh term of `A` and a Walsh term of
`B` is near one.  Multiplication of the sums creates all cross terms.

The noisy-XOR decoder gives an exact quantitative stress.  Let `f` be a
fair sign and let `C_1,...,C_K` be conditionally iid signs with

```text
E(C_j|f)=rho f,                     0<|rho|<1.                 (7.3)
```

Realize each `C_j` as the parity of one complete `s`-role row.  For odd
`K`, the Bayes decoder is

```text
D_K=sgn(rho) Maj_K(C_1,...,C_K),                               (7.4)
```

with

```text
P(D_K!=f)<=exp(-K rho^2/2),
||D_K-f||_2<=2exp(-K rho^2/4).                                (7.5)
```

For the output-to-source channel `Q_K`, if the exact error is `e_K`,

```text
Q_KD_K=(1-2e_K)f,
Q_K(D_K^2)-|Q_KD_K|^2=4e_K(1-e_K)>0.                          (7.6)
```

Full support makes `MD(Q_K)=C1` for every finite `K`.  Two disjoint
majority blocks nevertheless obey

```text
||D_KD'_K-1||_2^2=8e_K(1-e_K),                                (7.7)
```

which directly realizes Theorem 3.1.

The hardening is nonlinear.  The majority function has one nonzero Walsh
coefficient for every odd subset and zero coefficients for every even
subset, hence exactly

```text
2^(K-1)                                                       (7.8)
```

nonzero character directions.  Its singleton coefficient is

```text
binom(K-1,(K-1)/2)/2^(K-1)=Theta(K^(-1/2)),                   (7.9)
```

not near one.  R-452 proves that its flattening across one role versus the
other roles has exact Schmidt rank `2^(K-1)`.  Thus no bounded role-local
or single-character extraction can carry the hardened response.

Physically, `D_K` depends on `Ks` cells.  The product of two fresh majority
decoders depends on `2Ks` cells before alignment.  If the blocks share only
some cells after a shift, their product generally still depends on those
shared cells; the identity `x^2=1` cannot be applied through the majority
gate.  The near-unit semantic return is real, but it is not a small Laurent
boundary.

## 8. Frobenius multiset stress and the one-axis reopening

Let

```text
P=1+y_1+...+y_s                    in F_2[y_1,...,y_s].         (8.1)
```

In the hard multiset code, a remote character `d` decodes the center exactly
when

```text
d has zero constant term,             1+d in (P).              (8.2)
```

Homogenizing (8.2) and applying R-139 Theorem 1.1 gives

```text
wt(1+d)>=r,                     wt(d)>=r-1=s.                  (8.3)
```

Equality is attained precisely by the Frobenius decoders

```text
d_k=sum_(i=1)^s y_i^(2^k),
1+d_k=P^(2^k).                                                (8.4)
```

If `d,e` decode the same center, then `d+e in (P)`.  Multiplication by a
common translation monomial preserves `(P)`.  Consequently every
character-compatible regenerative update remains in the affine coset

```text
{d:1+d in (P)},                                                (8.5)
```

and every remote member of that coset still has weight at least `s`.
This remains true with exact zero-error tail decoders.  It is the sharp
typed/multivariate no-go.

Now evaluate on one time axis,

```text
y_i ->u^(p_i(m)).                                              (8.6)
```

After Laurent rebasing, the image `P_m(u)` has constant term one, so
Theorem 6.1 gives a binomial multiple.  Thus (8.3) cannot be asserted after
an arbitrary unbounded one-dimensional evaluation: enough collisions can
reduce the image to two endpoints.

This does not invalidate the stress.  R-139 proves that superlacunary or
finite-field cyclic choices make every prescribed bounded-depth multiset
diagram collision-free, including arbitrary signed/Sidon rows after
rebasing.  The required binomial quotient depth and weight may therefore
escape with `m`.  An exact fixed one-dimensional hard recurrence would
generate a finite periodic sign factor, which cannot occur in a nontrivial
mixing system.  Finite cyclic stages can realize each bounded diagram, but
they do not provide one fixed mixing `T` across the unbounded depth/scale
diagonal.

At the soft endpoint, the decoder errors and the binomial quotient weights
must satisfy (5.6).  Neither R-522 nor the abstract Frobenius laws supplies
that uniform synchronization.

## 9. Physical support and chronology ledger

The exact lawful chronology is:

```text
choose finitely many disjoint replica reservoirs;
choose finite sign decoders at named accuracies;
realize all blocks by ordinary powers of the same T;
inspect their complete typed supports;
choose arbitrary signed collision shifts;
apply the pointwise recurrence (3.3).                          (9.1)
```

At no stage is a second transformation introduced.  `U^h(AB)` adds the
same integer `h` to every physical time in both blocks.  Conditional
independence after alignment is unnecessary.

For signs bounded by one, the total semantic error is the sum in (0.3).
In the noisy-XOR model, `K` complete rows per decoder give the bound (7.5).
For `L` pairs and target error `delta`, it suffices to take

```text
K >=(4/rho^2)log((4L+2)/delta).                                (9.2)
```

The resulting pre-cancellation support has order

```text
s(2L+1)K=Omega(s L rho^(-2)log(L/delta)).                      (9.3)
```

So semantic error can be paid after fixing `L`, but payment thickens the
physical circuit.  A new theorem is needed to make the aligned Boolean
dependencies cancel.

For homogeneous characters, strongly Sidon typed supports ensure a single
common shift aligns at most one same-type cell pair.  For general block
decoders even that alignment need not remove the cell from the Boolean
dependency set.  Negative times cause no change: all collision equations
use differences, and Laurent monomial normalization preserves weight.

## 10. Exact frontier

The regenerative route would close the least-order argument under either
of the following genuinely new inputs.

1. **Weighted character-compatible certificate.**  Produce (5.3), (5.5),
   and (5.6) from the actual one-`T` decoder family.
2. **Typed Boolean support descent.**  Prove directly that the exact circuit
   in (3.5) becomes measurable from at most `r-2` separated physical cells,
   without replacing a nonlinear decoder by a Walsh monomial.

The tail multiplicative domain proves neither.  It identifies fixed factor
functions exactly only at infinite observation depth.  Finite replica
hardening supplies nonlinear complete-row decoders, and exact proper-face
privacy forces that typed boundary.  One-dimensional binomial divisibility
solves the scalar algebra only after character compatibility and a
certificate-times-error estimate have been established.

The sharp conclusion is therefore positive on the new analytic step and
negative on the proposed automatic descent: fresh paired decoders make
arbitrarily long self-dependent regeneration lawful, but current inputs do
not turn its Boolean circuit into a low-arity physical boundary.
