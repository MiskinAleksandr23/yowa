# R-498: Boolean face lattices, quadratic shells, and the first illegal axis swap

## 0. Scope and verdict

Fix the physical ordered complete-grid hierarchy at

```text
r=s+1>=5,                     alpha=r^(-1).
```

For a bounded real centered `h`, write

```text
sigma^2=||h||_2^2,
kappa=||h||_4^4-3sigma^4,
A=2sigma^4.
```

This note tests whether the one-chain quadratic regression of R-468 can be
promoted to all finite coordinate faces and then closed by exchangeability
or a Boolean Hoeffding argument.  The exact conclusions are these.

1. There is no obstruction to putting the quadratic variables on one
   **ordered** face law.  In the zero-face direct limit, for every finite
   set `S` of address axes one has a literal face statistic

   ```text
   Q_S=r^(-|S|/2)sum_(u in [r]^S)J_uh,
   q_S=Q_S^2-sigma^2.                                (0.1)
   ```

   Any finite family `(q_S)` lives in one sufficiently deep physical law.
   Its exact covariance is

   ```text
   <q_S,q_T>
    =A alpha^(|S triangle T|)+kappa alpha^(|S union T|). (0.2)
   ```

   Thus the scalar Gram matrix is invariant under finite permutations of
   the axis names.

2. The physical theorem currently proves

   ```text
   E(q_(S union {a}) | F_S)=alpha q_S                (0.3)
   ```

   when `a` is adjoined in the licensed newest-outer chronological
   position.  R-151 gives the matching forward and adjoint cochannel
   identities in that same orientation.  Relabeling an interior axis to
   the newest position changes an ordered iterated limit.  Finite-stage
   commutativity does not justify (0.3), the two cochannel identities, or
   commuting conditional expectations for every Boolean edge.

3. A precise **conditional Boolean theorem** does hold.  Suppose one is
   given a genuine common Boolean filtration whose face expectations
   commute, (0.3) holds on every edge, and both cochannel identities hold
   on every face.  Then the fresh coefficient

   ```text
   L_(S,a)=<C w_(S,a),z_(S,a)>,
   w_(S,a)=q_(S union {a})-alpha q_S,
   z_(S,a)=q_(S union {a})^(tensor s)
             -alpha^s q_S^(tensor s)                (0.4)
   ```

   tends to zero exponentially up to the decaying fourth-cumulant
   correction.  More explicitly, with

   ```text
   b=1-alpha^2,
   c=1-alpha^(2s),
   theta=alpha^r+sqrt(bc)<1,                         (0.5)
   ```

   one has, for `d=|S|`,

   ```text
   |L_(S,a)|
    <=A^(r/2)sqrt(bc) theta^d+O_(r,h)(alpha^(d/2)).  (0.6)
   ```

   The same argument gives

   ```text
   |<Cq_S,q_S^(tensor s)>|
    <=A^(r/2)theta^|S|+O_(r,h)(alpha^(|S|/2)).       (0.7)
   ```

4. De Finetti alone is not the proof.  An iid sequence of hard-parity
   `r`-tuples is exchangeable, is a martingale-difference family in every
   role, and has trivial Hewitt--Savage tail, while its same-index
   `r`-fold correlation is one.  De Finetti kills correlations at
   **distinct** fresh axes; the coefficient in (0.4) is diagonal in one
   fresh axis.  The decay in (0.6) comes instead from the full Boolean
   support grading and the two-sided cochannel intertwining.

5. The first illegal physical construction is not the common placement of
   the `q_S`.  It is the asserted measure-preserving axis permutation (or,
   equivalently, the commuting square of two nonnested face expectations)
   on the ordered limit law.  At three axes an interior-axis regression
   already asks to interchange two filtered limits against an arbitrary
   face test.  This is exactly the R-495 `HA` obstruction.  Consequently
   (0.6) is a formal closing theorem under a presently unproved physical
   hypothesis, not an order-descent theorem.

No counterexample to one-generator multiple mixing and no unrestricted
axis interchange is claimed.

---

## 1. All finite quadratic faces in one ordered law

Number the address axes in their physical chronological order.  In a
level `D` law, and for `S subset [D]`, let

```text
W_S={u in [r]^D:u_j=0 for j notin S}.                (1.1)
```

The coordinate face on `W_S` has the lower ordered law obtained by
deleting the other axes.  If `D` is enlarged, literal outer-zero padding
identifies the old face with the same face in the larger law.  Hence, for
every finite `S`, (0.1) defines an element of the zero-face Hilbert direct
limit.  Given finitely many sets `S_1,...,S_m`, choose one `D` containing
their union; all the variables are then functions on the single law
`eta_D`.  Thus there is no illegal coupling in this definition.

At finite row scales the normalized average has the unfolded form

```text
Q_S(m)=product_(a in S)
 [r^(-1/2)sum_(i<r)U_T^(p_i(m_a))]h.                 (1.2)
```

The factors commute because they are Laurent polynomials in one Koopman
operator.  This proves covariance of the *finite statistic* under a
simultaneous permutation of axes and scale variables.  It does not yet
make the limiting probability law invariant under that permutation.

### Proposition 1.1 (complete Boolean Gram matrix)

For all finite axis sets `S,T`, (0.2) holds.  In particular,

```text
||q_S||_2^2=A+kappa alpha^|S|.                       (1.3)
```

#### Proof

R-468's cell-Hoeffding formula on the face `S` is

```text
q_S
 =r^(-|S|)sum_(u in W_S)J_u(h^2-sigma^2)
  +2r^(-|S|)sum_({u,v} subset W_S)J_uh J_vh.        (1.4)
```

The one-cell spaces and the distinct unordered pair spaces are mutually
orthogonal: every scalar product involved uses fewer than `r` persistent
cells, whose law is product.  The two faces have

```text
|W_S intersection W_T|=r^|S intersection T|        (1.5)
```

common cells, and exactly the corresponding binomial number of common
pairs.  If `i=|S intersection T|`, `d=|S|`, and `e=|T|`, (1.4) gives

```text
<q_S,q_T>
 =[r^i||h^2-sigma^2||_2^2
    +4 binom(r^i,2)sigma^4]/r^(d+e)
 =A r^(2i-d-e)+kappa r^(i-d-e).                     (1.6)
```

Since `d+e-2i=|S triangle T|` and
`d+e-i=|S union T|`, this is (0.2).  QED.

For `S subset T`, (0.2) reduces to the R-468 chain formula

```text
<q_S,q_T>=alpha^(|T minus S|)||q_S||_2^2.            (1.7)
```

The new information is that the entire quadratic **Gram** field is
permutation invariant.  No joint-law exchangeability follows from a Gram
identity.

## 2. What the physical chronology licenses

Let `F_S` denote the sigma-field of the coordinate face `W_S` inside a
common sufficiently deep ordered law.  If a new axis `a` is outside, and
newer than, all axes of `S`, the induced face `S union {a}` is precisely
one R-468 newest-outer extension of the face `S`.  Theorem 3.4 there gives

```text
E(q_(S union {a})|F_S)=alpha q_S.                    (2.1)
```

If `C_S` is the cochannel in the fixed transverse, oldest-innermost role
direction, R-151 gives, for the same outer-face embedding `J_(S,a)`,

```text
C_(S union {a})J_(S,a)
 =J_(S,a)^(tensor s)C_S,

C_(S union {a})^*J_(S,a)^(tensor s)
 =J_(S,a)C_S^*.                                     (2.2)
```

These are exact and contain no scalar error.

### 2.1 The first unsupported Boolean edge

Suppose three scale axes have the ordered finite realization

```text
lim_(m_3)lim_(m_2)lim_(m_1).                         (2.3)
```

To prove the regression after deleting the middle axis by making that
axis newest, one would replace (2.3), in a pairing against an arbitrary
test from the remaining two-axis face, by an order with `m_2` outside
`m_3`.  At finite scales the full normalized averages commute, but the
conditioning test is a filtered moving function of `(m_1,m_3)`.  The
required equality is a comparison of

```text
lim_(m_3)lim_(m_2) A(m_2,m_3)
and
lim_(m_2)lim_(m_3) A(m_2,m_3),                      (2.4)
```

after the innermost limit and the face conditioning have been formed.
Qualitative lower-order mixing supplies no uniformity for this moving
test.  R-495's arrays `1_(m<n)` and `1_(n<m)` show exactly why finite
covariance under simultaneous relabeling does not imply (2.4).

Equivalently, the coordinate permutation sends the ordered chamber law
`eta_(I,prec)` to the different chamber law `eta_(I,pi prec)`.  Nothing
currently proves these laws equal.  Therefore there is no certified
unitary `U_pi` on the physical direct limit satisfying simultaneously

```text
U_pi F_S=F_(pi S),        U_pi q_S=q_(pi S),
U_pi C=CU_pi.                                      (2.5)
```

R-438 proves axis symmetry for special unfiltered complete-grid moments.
Conditional expectation tests and cochannel matrix coefficients are not
in that symmetric subclass.  Thus (1.2) cannot be used to promote (2.1)
or (2.2) to every Boolean edge.

There is a second, logically stronger, missing assertion.  Even if all
edge regressions were established on the scalar vectors, an orthogonal
Boolean decomposition of whole face spaces requires

```text
E_S E_T=E_(S intersection T).                        (2.6)
```

This is adjacent-face conditional independence, not face projectivity.
It is not a consequence of the scalar identities (2.1).

## 3. The formal Boolean hypotheses

The remaining sections prove the positive conditional theorem.  Let `I`
be a finite axis set.  Assume there are sub-sigma-fields `(F_S)_(S subset
I)` in one probability space, with conditional projections `E_S`, such
that

```text
F_S subset F_T                    if S subset T,
E_SE_T=E_TE_S=E_(S intersection T).                 (3.1)
```

Assume that `q_S in L2_0(F_S)` have the physical norms (1.3) and the full
edge regression.  Iteration then gives

```text
E_Tq_S=alpha^(|S minus T|)q_T,       T subset S.     (3.2)
```

Finally assume contractions

```text
C_S:L2_0(F_S)->L2_0(F_S)^(tensor s)                 (3.3)
```

obey both face identities for every inclusion.  In one ambient level,
these identities are equivalent to

```text
C E_S=E_S^(tensor s)C.                              (3.4)
```

Indeed the forward identity kills leakage from the face, while the
adjoint identity, after taking adjoints, kills leakage into the remote
face.  Both directions are needed for (3.4).

These are formal hypotheses in this section.  Section 2 explains why the
physical ordered hierarchy does not presently supply them for all `S`.

## 4. Exact Boolean Hoeffding components of the quadratic field

For every finite `U`, define

```text
u_U=sum_(B subset U)(-1)^(|U minus B|)
             alpha^(|U minus B|)q_B.                (4.1)
```

By (3.1)--(3.2), this is the pure Boolean component of `q_U`:

```text
E_Tu_U=0       if U notsubset T,
E_Tu_U=u_U     if U subset T.                       (4.2)
```

The components are mutually orthogonal, and Möbius inversion gives

```text
q_S=sum_(U subset S)alpha^(|S minus U|)u_U.          (4.3)
```

### Lemma 4.1 (exact component norms)

If `|U|=k`, then

```text
||u_U||_2^2
 =gamma_k
 =A(1-alpha^2)^k+kappa[alpha(1-alpha)]^k.            (4.4)
```

#### Proof

Orthogonality and (4.3) give, for `d=|S|`,

```text
A+kappa alpha^d
 =sum_(k=0)^d binom(d,k)alpha^(2(d-k))gamma_k.       (4.5)
```

Binomial inversion yields

```text
gamma_k
 =sum_(j=0)^k binom(k,j)(-alpha^2)^(k-j)
                  (A+kappa alpha^j),                (4.6)
```

which is (4.4).  The same formula follows directly by inserting (0.2)
in (4.1).  Nonnegativity is automatic because `gamma_k` is a squared
norm.  QED.

Put

```text
b=1-alpha^2,             e=alpha(1-alpha).           (4.7)
```

The dominant pair part of `gamma_k` is the product weight `A b^k`.  The
fourth-cumulant correction has total energy

```text
sum_(U subset S)alpha^(2(|S|-|U|))
 |kappa|e^|U|
 =|kappa|(alpha^2+e)^|S|
 =|kappa|alpha^|S|.                                  (4.8)
```

Thus it is an exponentially small perturbation of the product support
law, even when `kappa<0`.

## 5. The cochannel preserves exact union support

For a remote elementary component

```text
u_(U_1) tensor ... tensor u_(U_s),                   (5.1)
```

call `U_1 union ... union U_s` its union support.  Components with
different union supports are orthogonal.  From (3.4) and (4.2),

```text
C u_U belongs to the remote union-support-U block.   (5.2)
```

Indeed `E_T^(tensor s)` fixes a tensor component exactly when every
`U_j subset T`, equivalently when its union is contained in `T`.
Equation (3.4) gives the same zero/fixed signature for `Cu_U` as for
`u_U`.  Möbius projection in the commuting family
`(E_T^(tensor s))` isolates the exact union block.  Also

```text
||Cu_U||_2<=||u_U||_2.                               (5.3)
```

This is the step absent from a scalar de Finetti argument.  It uses both
the whole-face commuting squares and the cochannel intertwining.

## 6. Hellinger attenuation of the fresh shell

Fix `S` with `|S|=d` and `a notin S`.  Equations (4.3) give the exact
old/fresh splitting

```text
w_(S,a)
 =sum_(U subset S)alpha^(d-|U|)u_(U union {a}).      (6.1)
```

In the remote tensor expansion, the terms in which no leg uses `a` are
exactly `alpha^s q_S^(tensor s)`.  Hence `z_(S,a)` in (0.4) is the
orthogonal sum of the tensor blocks whose union support contains `a`.
Let `z_(U union {a})` be its exact union-support block.  By (5.2),

```text
|L_(S,a)|
 <=sum_(U subset S)
   alpha^(d-|U|)||u_(U union {a})||_2
                    ||z_(U union {a})||_2.           (6.2)
```

First set `kappa=0`.  A single source leg then has, on each axis, Boolean
support-inclusion probability

```text
b=1-alpha^2.                                        (6.3)
```

The union of the `s` remote supports has inclusion probability

```text
c=1-(1-b)^s=1-alpha^(2s).                            (6.4)
```

For `|U|=k`, the two squared weights in (6.2) are

```text
mu_d^0(U)=A b alpha^(2(d-k))b^k,

nu_d^0(U)=A^s c alpha^(2s(d-k))c^k.                 (6.5)
```

Therefore the right side of (6.2) is at most

```text
sum_U sqrt(mu_d^0(U)nu_d^0(U))
 =A^(r/2)sqrt(bc)
    [alpha^(s+1)+sqrt(bc)]^d.                       (6.6)
```

Since `s+1=r`, the bracket is `theta` from (0.5).  It is the Hellinger
affinity of Bernoulli laws with parameters `b` and `c`:

```text
theta=sqrt((1-b)(1-c))+sqrt(bc).                    (6.7)
```

Here `b!=c` because `s>1`, so strict Cauchy--Schwarz gives `theta<1`.

For general `kappa`, the source fresh-shell squared weights differ from
`mu_d^0` in total variation by at most

```text
|kappa|e alpha^d.                                   (6.8)
```

For one complete source leg, (4.8) gives an `O_(h)(alpha^(d+1))`
variation.  Tensoring `s` times and pushing forward by union changes this
to at most `O_(r,h)(alpha^d)` by a finite telescoping estimate.  The
elementary inequality

```text
(sqrt(x)-sqrt(y))^2<=|x-y|                          (6.9)
```

and Cauchy--Schwarz show that the Hellinger sum changes by at most
`O_(r,h)(alpha^(d/2))`.  Combining this with (6.2)--(6.6) proves (0.6).

### Theorem 6.1 (Boolean quadratic attenuation)

Under the formal hypotheses of Section 3, both (0.6) and (0.7) hold.  In
particular,

```text
L_(S,a)->0,
<Cq_S,q_S^(tensor s)>->0                            (6.10)
```

uniformly over axis sets of the displayed cardinality.

#### Proof of (0.7)

Use (4.3), group `q_S^(tensor s)` by union support, and apply (5.2)--(5.3)
exactly as in (6.2).  At `kappa=0` the Hellinger sum is

```text
A^(r/2)theta^|S|.                                   (6.11)
```

Equation (4.8), tensor telescoping, and (6.9) give the same
`O_(r,h)(alpha^(|S|/2))` correction.  QED.

The theorem needs no infinite-axis de Finetti representation.  Finite
Boolean orthogonality and the two-sided union-support intertwining already
give the quantitative conclusion.

## 7. Why Hewitt--Savage alone does not kill the coefficient

There is a useful positive statement.  If a genuine infinite
axis-exchangeable common law existed, then for fixed `S` the variables

```text
w_(S,a)=q_(S union {a})-alpha q_S,       a notin S,  (7.1)
```

would be exchangeable under permutations fixing `S`.  Formula (0.2)
gives, for `a!=b`,

```text
<w_(S,a),w_(S,b)>=0.                                (7.2)
```

De Finetti would then make their conditional directing mean zero.  Hence
products using distinct fresh axes vanish.

The desired top coefficient is not such a product.  It couples the target
and all `s` remote roles at the **same** fresh axis.  The following exact
model separates the two statements.  For every axis `a`, take iid fair
remote signs

```text
xi_a^1,...,xi_a^s,
```

put

```text
xi_a^0=product_(j=1)^s xi_a^j,                       (7.3)
```

and make different axes independent.  Every proper family of roles is
product.  In each role `(xi_a^j)_a` is iid, centered, and a martingale-
difference sequence.  The sequence of complete role vectors is iid, so
its Hewitt--Savage tail is trivial.  Nevertheless

```text
E product_(j=0)^s xi_a^j=1                           (7.4)
```

for every `a`.  This is a countermodel to the inference

```text
exchangeable martingale differences + trivial tail
       => same-index top correlation zero.           (7.5)
```

It is not a countermodel to Theorem 6.1: it has no physical quadratic
Boolean covariance field and no support-mismatch ledger (6.3)--(6.4).

## 8. Comparison with R-468, R-492, and R-495

### R-468

R-468 follows one chronological chain.  Its innovations

```text
q_d-alpha q_(d-1)                                   (8.1)
```

can retain a fixed fraction of the energy in one new track, and the hard
parity stress maps that track coherently to the same remote track.  A
Boolean lattice would instead decompose a depth-`d` shell among all subset
supports.  The mismatch between one source support and the union of `s`
remote supports is exactly the strict factor `theta` in (0.5).  Thus
Theorem 6.1 is genuinely stronger than the R-468 chain data, and the
R-468 stress does not satisfy its all-face hypotheses.

### R-492

R-492 has the scalar newest-face regression and a persistent bounded
quadratic endpoint.  Its depth-dependent detector `psi_d` has positive
conditional variance over the old face, so both R-151 cochannel identities
fail.  It is rejected before (3.4), precisely the identity which makes
the Boolean support argument work.  It therefore remains an exact warning
that scalar regressions, even with uniform integrability, are insufficient.

### R-495

R-495 identifies the physical obstruction to applying Theorem 6.1.  A
finite axis permutation moves a scale together with its filtered sector;
it does not move the same sector through an already taken limit.  The
strict-order counterarray retains `HA` while its axis-swapped partner is
killed.  Promoting (2.1)--(2.2) to every Boolean edge, or asserting the
commuting square (2.6), would supply exactly the filtered adjacent-limit
commutation which R-495 leaves open.

### R-499 and R-494: positive exceptional density is not yet a product of losses

R-499 proves that every surviving pair history must have at least
`epsilon_r d` nonconstant, non-all-fiber-two letters.  R-494 proves that
an `H` letter following an inner all-two matching can survive only when it
splits every edge of that matching, so the resulting pair vectors are in
the transverse shell of every complete face.  It is tempting to assign
the factor `theta<1` from (0.5) to each such exceptional axis and conclude
`theta^(epsilon_r d)` decay.

That multiplication is valid under one additional, precise common-state
hypothesis.  The selected exceptional axes must act through commuting
face projections on one fixed pair Hilbert space; every letter mask must
commute with those projections; and the cochannel must send exact source
support to exact remote union support without changing that grading.  If
these assertions hold on `k` selected axes, the proof of Section 6
tensorizes on those axes and gives a factor at most `theta^k`.  Combined
with R-499's `k>=epsilon_r d`, this would be exponential decay.

The physical history ledger does not currently have this common state.
An all-two letter is a matching of the `2r` occurrences.  A surviving
`H` letter is transverse relative to that particular matching, but after
the letter is applied the next letter is tested against a new rematched
pair configuration.  Deleting or swapping the first exceptional axis can
therefore change the matching relative to which the second one is
transverse.  The class mask

```text
1_[theta splits every edge of A]                     (8.2)
```

depends jointly on the current letter `theta` and current matching `A`;
it is not known to commute with a face projection or with the chronological
cochannel.  R-494's abstract transverse model makes the issue literal:
one transverse state `t_j` is mapped isometrically to a tensor of different
states `(t_i)_(i!=j)` while all forward and adjoint face identities hold.
Thus successive exceptional letters can rotate the pair state without
paying a flat-vector norm loss.

Accordingly, positive exceptional density plus one-letter transversality
does not by itself activate (0.6).  What would activate it is a new
filtered theorem showing that a positive-density subfamily of the `H`
letters preserves a common Boolean pair grading.  This is another form of
the R-495 synchronized-limit requirement, not a consequence of R-499's
count or R-494's one-step projection.

## 9. Registry verdict

1. All `q_S` can legally be placed in one ordered physical face law, and
   their full Boolean Gram matrix is (0.2).
2. Gram permutation invariance is not joint-law exchangeability.  The
   first illegal step is a measure-preserving permutation of nested-limit
   axes, equivalently the first nonnested face commuting square.
3. The exact arbitrary-edge regressions and two-sided cochannel identities
   remain certified only on chronological outer extensions.  Finite-stage
   Koopman commutativity does not promote them against arbitrary filtered
   face tests.
4. If the full Boolean commuting package were proved physically, the
   orthogonal support/Hellinger theorem would force both the fresh shell
   and the diagonal quadratic top coefficient to vanish, with the explicit
   factor `theta<1`.
5. Hewitt--Savage/de Finetti alone does not kill a same-index top
   correlation; the iid hard-parity vector sequence is an exact
   countermodel to that inference.
6. R-499's positive exceptional-letter density would yield exponential
   Boolean attenuation only after proving that those letters preserve one
   common pair-support grading.  R-494 gives one-step transversality but
   also shows that the current face identities allow the transverse state
   to rotate, so no per-letter loss is presently licensed.

Status: completed/registered as a conditional theorem and a precise
chronology audit.  The physical Boolean commuting-square hypothesis is
not claimed.
