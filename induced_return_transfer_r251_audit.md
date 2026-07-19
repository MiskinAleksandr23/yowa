# Adversarial audit of R-251 (induced-return transfer)

## 0. Verdict

The four requested tower/cocycle formulae, (1.6), (2.6), (2.7), and
(2.13), are correct with the conventions in the note.  The cyclic-marker
theorem and the regenerative-induction theorem are also correct.  There is
no signed-time error in those parts.

There are, however, four corrections needed before the note can be called
fully audited.

1. The proof sentence at the top level of the cyclic marker should be
   replaced by an explicit first-return calculation.  The theorem is true,
   but the phrase "the next visit to `B`" is potentially ambiguous.
2. The displayed finite Markov chain has the stated mass
   `pq/(pq+1)`, but it is **not** a finite-state realization of the
   near-full conclusion for a fixed prescribed `q`: its supremal mass at
   fixed `q` is `q/(q+1)`.  A one-parameter modification below fixes this.
3. The final density sentence in Theorem 4.1 is too compressed.  `L^2`
   density alone, without preserving boundedness, is not the stated
   symmetric-difference argument.  A finite-union-of-rectangles
   approximation gives the required proof for arbitrary measurable sets.
4. Section 5 has a real quantifier/interpretation gap.  The nonzero defect
   localizes to a fixed **level label** after a subsequence, but the product
   baseline is not canonically decomposed over the return-index bridge
   cells.  Hence the displayed formulae do not by themselves produce a
   nonzero bridge-cell defect relative to the product of the section
   marginals.  The exact valid localization is written in (A.1)--(A.6)
   below.  In addition, the disjoint-or-nested discussion does not exhaust
   all possible multiscale castles, so its last sentence must be scoped to
   those two architectures.

None of these corrections turns the branch into an order-descent proof.

---

## 1. Signed cocycle formulae

### 1.1 Equations (1.2)--(1.6): pass

For `k<0`,

```text
b(k,x)=-sum_(h=k)^(-1) tau(S^h x)
```

is the correct physical displacement from `x` to `S^k x`.  With this
definition,

```text
b(k+l,x)=b(k,x)+b(l,S^k x)
```

holds for all signed `k,l`; the cases in which the interval crosses zero
cancel exactly.

For `B_i subset A`, the left side of (1.6) is

```text
a^(-1) mu({x in A:T^(b(k_i,x))x in B_i for every i}).
```

The countable events `{b(k_i,x)=s_i for every i}` partition `A` modulo a
null set.  Therefore the exact formula is indeed

```text
mu_A(intersection_i S^(-k_i)B_i)
 =a^(-1) sum_(s in Z^r)
   mu(C(k,s) intersection intersection_i T^(-s_i)B_i).
```

The signs agree with the convention
`T^(-s)B={x:T^s x in B}`.

Equations (1.7) and (1.8) are also correct.  In (1.7), the endpoint
condition is needed: the count alone could equal `k` even if the `k`-th
visit occurred before `s`.  The same observation applies backwards in
(1.8).

### 1.2 Common-time normalization: pass

For each row, invariance permits a row-dependent common translation.  No
set label changes.  Passing to a fixed ordering permutation is legitimate
because there are finitely many permutations; alternatively all later
formulae already handle signed times.  There is no hidden loss of negative
configurations here.

---

## 2. Tower formulae

### 2.1 Normalization and (2.6): pass

Because `dmu_A=a^(-1)dmu|A`, the tower measure

```text
nu_A(F)=a int_A sum_(0<=j<tau(x)) 1_F(x,j) dmu_A(x)
```

equals the usual `int_A sum_j 1_F dmu`.  Kac gives total mass one.  Since
`T` is ergodic and `A` has positive measure, forward and backward
recurrence make `Phi(x,j)=T^j x` an isomorphism modulo null sets.

The function `k -> b(k,x)` is strictly increasing and tends to both
infinities.  Thus `Q,L` in (2.3) are unique for every signed integer `z`.
For a tower point `(x,j)`,

```text
T^(n_i+j)x=T^(L_i) S^(Q_i)x,
```

which yields (2.6) after integration against `nu_A`.  No sign correction is
needed.

### 2.2 Equation (2.7): pass, with the following fully explicit version

If `n_v>n_u`, put `d=n_v-n_u` and `y=T^(j+n_u)x`.  Then

```text
Q(j+n_v;x)-Q(j+n_u;x)
 =sum_(t=1)^d 1_A(T^t y).                                  (2.7')
```

This counts precisely the base crossings in the half-open physical
interval `(j+n_u,j+n_v]`.  Under `nu_A`, `T^(j+n_u)x` has law `mu`, so
the right side has the law of `N_A(d,.)`.  If the two physical times are
in the opposite order, take absolute values and reverse their roles.
Consequently

```text
nu_A{min_(i<j)|Q_i-Q_j|<K}
 <=sum_(i<j) mu{N_A(|n_i-n_j|)<K}.
```

Ergodicity gives each summand tending to zero along the original row.
This is convergence in probability, not an almost-sure uniform statement;
the note uses it only in the former sense.

### 2.3 Truncation and equation (2.13): pass

The number of levels `j>H` in a column of height `tau` is
`(tau-H-1)_+`, so (2.10) is exact.  Invariance of tower measure gives the
union bound (2.11) uniformly over all signed tuples.

After `n_0=0`, `Q_0=0` and `L_0=j`.  On a cell with `j=l_0`, `Q_i=q_i`,
and `L_i=l_i`, one has

```text
j+n_i=b(q_i,x)+l_i,
```

or equivalently

```text
b(q_i,x)=n_i+l_0-l_i.                                     (2.13')
```

Conversely, (2.13') together with
`tau(S^(q_i)x)>l_i` implies the defining inequalities for `Q_i,L_i`.
Thus the bridge selector in (2.13), including its signs, is exact.

For a fixed row and fixed `l`, only finitely many `q` can occur.  Indeed,
since every roof value is at least one,

```text
|q_i| <= |n_i+l_0-l_i|
```

on a nonempty bridge cell (with the evident equality `q_i=0` when the
target is zero).  The countable sum notation is harmless and convenient
across all rows.

Equation (2.15) and its tail estimate also pass:

```text
0 <= mu(E_i)-a sum_(l=0)^H mu_A(E_i[l]) <= theta_H.
```

---

## 3. The cyclic marker theorem

### 3.1 The theorem is true; replace the top-level return sentence

Let

```text
R_B(b)=min{n>=1:T^n b in B}.
```

The disjointness of `B,TB,...,T^(q-1)B` implies `R_B(b)>=q` almost
everywhere.  If `y=T^(q-1)b`, then

```text
n_0=R_B(b)-(q-1)>=1
```

satisfies `T^(n_0)y=T^(R_B(b))b in B`.  If for some `0<n<n_0` one had
`T^n y in T^iB`, `0<=i<=q-1`, then

```text
T^(n+q-1-i)b in B,
0<n+q-1-i<R_B(b),
```

contradicting the definition of `R_B(b)`.  Hence the first `A`-return
from the top level lands in `B`.  This proves the phase cycle and the
eigenfunction claim without ambiguity.

The equal phase masses and the eigenvalue convention are correct:
if `f=zeta^i` on `T^iB`, then `f o T_A=zeta f`.

### 3.2 Finite Markov example: mass correct, advertised scope needs correction

For the chain printed in the note, stationarity gives

```text
pi(a_0)=...=pi(a_(q-1))=p pi(c),
pi(c)=1/(1+pq),
mu(A)=pq/(1+pq).
```

The matrix is irreducible and aperiodic (`c` has a self-loop), so its
two-sided stationary shift is invertible and mixing.  Successive visits to
`A` do cycle through the `a_i`.  All these claims pass.

But, for fixed `q`, letting `p` vary gives at most `q/(q+1)`.  Therefore
this particular chain should be described as an explicit finite-state
cyclic-factor example, not as a finite-state realization of Theorem 3.1's
arbitrarily-near-full conclusion for fixed `q`.

If the stronger finite-state illustration is desired, use two parameters
`0<delta,p<1` and the transitions

```text
a_i -> a_(i+1)                         (i<q-1),
a_(q-1) -> a_0 with probability 1-delta,
a_(q-1) -> c   with probability delta,
c -> a_0       with probability p,
c -> c         with probability 1-p.
```

This chain is irreducible and aperiodic, and visits to `A={a_0,...,
a_(q-1)}` still advance the phase modulo `q`.  If `t=pi(a_i)`, then

```text
pi(c)=delta t/p,
mu(A)=q/(q+delta/p),                                    (3.3')
```

which tends to one as `delta ->0` with `q,p` fixed.  Formula (3.3') is the
exact replacement if "fully explicit finite-state version" is meant to
retain all the quantifiers of Theorem 3.1.

### 3.3 Constant-height reverse example: pass

The map (3.4) is invertible and preserves product measure.  The first
return to phase zero is exactly `(y,0) -> (Sy,0)` after `q` steps, while
the phase character is an eigenfunction of `T`.  This correctly shows
that mixing does not transfer in the reverse direction either.

---

## 4. Regenerative induction

### 4.1 Palm coding and all signed cocycles: pass

Conditioned on a marker at zero, past and future inter-marker gaps are
independent iid geometric variables.  With
`(sigma L)_j=L_(j+1)`, the formula

```text
S^k(x,L)=(T^(Z_k(L))x,sigma^kL)
```

holds also for negative `k`; in particular `Z_(-1)=-L_(-1)`.

### 4.2 Theorem 4.1: core proof passes

For fixed bounded `f_i`, sequential order-`r` mixing is equivalent to the
following uniform formulation:

```text
for every eta>0 there is K such that min_(i<j)|s_i-s_j|>=K
implies
|int product_i f_i(T^(s_i)x)dmu-product_i int f_i dmu|<eta.
                                                               (4.5')
```

If (4.5') failed, choosing a violating tuple with minimum gap at least
`m` would contradict the sequential definition.  Since all gaps `L_j`
are positive,

```text
|Z_(k_i)-Z_(k_j)|>=|k_i-k_j|
```

pointwise for every signed pair.  Hence (4.5') applies uniformly in the
entire gap path.  Multiplication by bounded `h_i` and integration causes
no exchange-of-limits problem.  For cylinder `h_i`, their shifted
coordinate windows are eventually disjoint, so their iid correlation is
then exactly the product.  This proves the theorem for finite sums of
bounded tensor-cylinder functions.

### 4.3 Exact replacement for the measurable-set extension

Replace the last density sentence of the proof by the following.

Let `D_i` be a finite union of rectangles `B x C`, where `B` is measurable
in `X` and `C` is a finite-coordinate cylinder in `N^Z`, chosen so that

```text
(mu x gamma_p^Z)(E_i triangle D_i)<eta.
```

Such finite unions form an algebra generating the product sigma-algebra,
so they approximate every measurable set in measure.  Their indicators
are finite linear combinations of bounded tensor-cylinder functions.
For every signed tuple `k`, invariance and the union bound give

```text
|P(intersection_i S^(-k_i)E_i)
 -P(intersection_i S^(-k_i)D_i)|
 <=sum_i P(E_i triangle D_i),                              (4.7a)
```

and

```text
|product_i P(E_i)-product_i P(D_i)|
 <=sum_i P(E_i triangle D_i).                              (4.7b)
```

First take the row limit for the `D_i`, then let `eta` tend to zero.  This
is the fully uniform extension to arbitrary measurable sets.  It avoids
any unspoken boundedness issue in a bare appeal to `L^2` density.

### 4.4 Lemma 4.2: pass, with a minor statement hygiene suggestion

For clarity, require `2<=N_1<N_2<...` in the statement.  Then a central
interval `[k/(2p),2k/p]`, whose endpoint ratio is four, contains at most
one `N_j` for all sufficiently large `k`.  Chernoff bounds for a sum of
fixed-parameter geometric variables control the two tails, and the local
maximum of the negative-binomial law is `O_p(k^(-1/2))`.  Thus (4.8) is
correct.  The note also correctly labels this only as a scalar stress
test.

---

## 5. Exact audit of the least-failed-order localization

This is the part that needs the most important correction.

Let

```text
c_m=mu(intersection_i T^(-n_i^(m))E_i),
P=product_i mu(E_i),
e_i(H)=a sum_(l=0)^H mu_A(E_i[l]),
P_H=product_i e_i(H).
```

Then (2.14), (2.15), and telescoping products give exactly

```text
|c_m-C_H(n^(m);E)| <= r theta_H,
|P-P_H|             <= r theta_H.                           (A.1)
```

Hence, if `|c_m-P|>=delta` and `2r theta_H<delta/4`,

```text
|C_H(n^(m);E)-P_H| > 3delta/4.                              (A.2)
```

For a level label `l=(l_0,...,l_(r-1))`, define

```text
H_(m,l,q)(x)
 =product_(i=1)^(r-1)
   1_{b(q_i,x)=n_i^(m)+l_0-l_i},

F_(l,q)(x)
 =product_i 1_(E_i[l_i])(S^(q_i)x),

D_(m,l)
 =a sum_(q:q_0=0) int H_(m,l,q)F_(l,q) dmu_A
  -a^r product_i mu_A(E_i[l_i]).                            (A.3)
```

Then the exact identity is

```text
C_H(n^(m);E)-P_H
 =sum_(l in {0,...,H}^r) D_(m,l).                           (A.4)
```

It follows from (A.2) that, after a subsequence, there is one fixed level
label `l*` such that

```text
limsup_m |D_(m,l*)|
 >= 3delta/(4(H+1)^r).                                     (A.5)
```

This is the rigorous finite localization.

For every fixed `K`, the total **actual-correlation mass** in bridge cells
with a nonseparated `q`-tuple satisfies

```text
a sum_l sum_(q:min_(i<j)|q_i-q_j|<K)
 int H_(m,l,q)F_(l,q)dmu_A

 <=nu_A{min_(i<j)|Q_i^(m)-Q_j^(m)|<K}
 ->0.                                                       (A.6)
```

Thus the first term in (A.3) may be restricted to separated `q` at an
`o(1)` aggregate cost.

What does **not** follow is a bridge-cell version of (A.5) relative to

```text
product_i mu_A(E_i[l_i]).
```

The reason is exact: the second term of (A.3) is one levelwise product
baseline and has no canonical weights indexed by `q`.  Natural bridge
weights

```text
w_(m,l,q)=a int H_(m,l,q)dmu_A
```

do not sum to one for fixed `l`; their sum is the probability of that
specific moving level pattern.  Replacing the baseline in (A.3) by
`sum_q w_(m,l,q)` times a product therefore changes the quantity being
estimated.  An arbitrary artificial allocation of the baseline among
cells cannot be used to infer a mixing failure.

There is a different, valid statement: the complete `(Q,L)` cells form a
countable partition of tower space, so the global scalar `P` can be
distributed using their cell probabilities.  A defect in `c_m-P` then
forces some conditional expectation of the full endpoint product to
differ from the **global scalar** `P`.  But that is not a defect relative
to the product of the cell's section marginals, and the conditioning cell
still varies with `m` and may have vanishing mass.  It supplies no fixed
sets witnessing a failure of mixing for `S`.

Accordingly, replace the sentence beginning "retain a nonzero aggregate
defect among finitely many level labels and countably many return index
tuples" by (A.1)--(A.6), and do not claim a canonically normalized
individual bridge-cell defect.

### 5.1 What minimality actually supplies

If `r` is the least failed order, then for every proper subset
`I subsetneq {0,...,r-1}` one has exactly

```text
mu(intersection_(i in I) T^(-n_i^(m))E_i)
 ->product_(i in I)mu(E_i).                                 (A.7)
```

This follows because the restricted physical row remains pairwise
separated.  Minimality supplies **nothing** about:

```text
int_A H_(m,l,q)(x)
      product_(i in I)1_(E_i[l_i])(S^(q_i)x)dmu_A(x),        (A.8)
```

because the bridge event in (A.8) is moving and depends on the entire roof
block.  It also supplies no mixing property of `S=T_A`; Theorem 3.1
explicitly shows why.  The prose in Section 5 is safe only if "proper
aggregate endpoint marginal in the original physical row" is read as the
literal statement (A.7), not as a claim about (A.8).

### 5.2 Cell-count sentence

After normalizing physical diameter to `D_m` and fixing `H`, every active
return index obeys `|q_i|<=D_m+H`.  Hence there are at most

```text
(2(D_m+H)+1)^(r-1)
```

possible `q` labels for each `l`.  This justifies an `O(D_m^(r-1))` upper
bound.  But a pigeonhole bound on an artificially decomposed product
baseline is not a bridge-cell mixing defect.  The discussion of reciprocal
cell mass should therefore be presented only as a triangular-array warning,
not as a proved localization relative to the section-product baseline.

---

## 6. Kac, adaptive bases, and multiscale castles

Kac plus Markov gives the exact bound

```text
mu_A{tau>D} <= (int_A tau dmu_A)/D =1/(aD),                 (5.4')
```

so the forward block beginning at a fixed base point remains in one
excursion for `D` steps on a set whose `mu_A`-mass tends to zero.  This
claim passes.  For a two-sided block one must separately require the
corresponding backward excursion condition; the note only uses the forward
version.

If a Rokhlin base has levels `B_m,...,T^(D_m)B_m` disjoint, then

```text
mu(B_m)<=1/(D_m+1),
```

so the adaptive-single-row observation also passes.  The induced maps vary
with `m`, and fixed-system mixing gives no uniform threshold over that
family.

The last paragraph of Section 5.1 overstates what these estimates prove.
The alternatives

```text
(i) disjoint columns at the different scales,
(ii) nested return blocks of one fixed base
```

are not an exhaustive classification of measurable multiscale castles;
columns can overlap and be rearranged in more complicated ways.  Thus the
sentence "This is the exact measure-budget obstruction" should be replaced
by:

> These estimates rule out the two stated constructions--disjoint
> positive-mass scale columns and arbitrarily long excursions over one
> fixed positive-measure base.  They do not constitute a general no-go
> theorem for every possible overlapping multiscale coding.

This scoping correction is important because a general impossibility claim
would require a separate theorem not proved in the note.

---

## 7. Final quantifier checklist

1. **Signed times:** passed in (1.2), (2.3), (2.7'), (2.13'), and (4.3).
2. **Arbitrary separated tuples:** passed in Theorem 4.1; no arithmetic-
   progression restriction is used.
3. **Ordinary versus averaged convergence:** (2.9) is ordinary convergence
   in probability along the given row; Theorem 4.1 is ordinary mixing.
4. **Measurable sets:** passed after inserting (4.7a)--(4.7b).
5. **Fixed inducing system:** Sections 2 and 5 fix `A`; the adaptive
   `A_m,p_m` maneuvers are correctly rejected.
6. **Minimal failure:** only (A.7) follows; no conclusion about the moving
   conditional quantities (A.8) follows.
7. **Circularity:** bridge removal is not proved.  With the localization
   correction above, the note does not silently assume it.

