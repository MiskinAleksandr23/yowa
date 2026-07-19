# R-071 — spreading rows versus squarefree Laurent boundaries

## 0. Verdict and scope

Let

```text
R=F_2[u,u^(-1)],
p_m=sum_(s in S_m)u^s,
V_m=chi_(p_m)=product_(s in S_m)U^sG,
```

where `G` is a sign, every `S_m` has the same cardinality `r`, and

```text
sep(S_m)=min{|s-t|:s,t in S_m, s!=t}->infinity.        (0.1)
```

The proposed bridge has one true half and one false half.

1. Every sequence of sign rows has a subsequence whose laws on **all**
   distinct fixed-arity tail selections converge uniformly to one
   spreadable law.  The thinning can meet any prescribed accuracy schedule
   depending on the arity and the first retained index.  The limit is
   exchangeable and hence conditionally iid.
2. For every `r>=3`, there are separated `r`-term Laurent rows for which no
   finite sum of distinct translated rows is a nonzero binomial.  More
   strongly, for every fixed repetition cap `K`, there is such a family even
   when each row index may be used at most `K` times.  All translations may
   be arbitrary negative integers.

There is also a separate quantifier obstruction.  Ramsey thinning controls a
preassigned sequence of row random variables.  A Laurent certificate normally
chooses a different translation for each row *after* the thinning.  Ordinary
stationarity does not identify that translated tuple law with the unshifted
one, and block Ramsey thinning need not retain a whole certificate.  Thus even
a positive bare existence theorem for finite boundaries would need a
hereditary compatibility statement before the de Finetti moment bound could
be applied.

The counterfamilies below are algebraic tests.  They are not asserted to arise
as a persistent bad correlation in a mixing system.  Consequently they refute
the universal combinatorial bridge, not the multiple-mixing conjecture.

## 1. Exact spreading-subsequence theorem

Use total variation

```text
d_TV(lambda,lambda')=sup_A |lambda(A)-lambda'(A)|.
```

For signs this is a metric on the compact simplex of laws on
`{-1,+1}^k`.

### Theorem 1.1 (uniform-tail spreading extraction)

Let `(Y_m)` be arbitrary sign-valued random variables, possibly on one
common probability space and with arbitrary dependence.  Prescribe positive
numbers

```text
eta_(k,N)>0,       1<=k<=N,                            (1.1)
```

such that `eta_(k,N)->0` as `N->infinity` for every fixed `k`.  There are a
subsequence `(Y_(n_j))` and probability laws `lambda_k` on
`{-1,+1}^k` such that, for every `N>=k`,

```text
sup_(N<=j_1<...<j_k)
 d_TV(Law(Y_(n_(j_1)),...,Y_(n_(j_k))),lambda_k)
 < eta_(k,N).                                          (1.2)
```

The family `(lambda_k)` is consistent under every increasing coordinate
injection.  It is therefore the finite-dimensional law of a spreadable sign
sequence `(X_i)_(i>=1)`.  By the Ryll--Nardzewski theorem, this sequence is
exchangeable.  Hence there is a random variable `Theta in [-1,1]` such that,
conditionally on `Theta`, the `X_i` are iid and

```text
P(X_i=1|Theta)=(1+Theta)/2,
E product_(i=1)^k X_i=E Theta^k.                       (1.3)
```

The same conclusion holds uniformly for arbitrary ordered tuples of
distinct tail indices: sort the tuple, use (1.2), and then use exchangeability
of `lambda_k`.

#### Proof

At stage `N`, start from the infinite set left by stage `N-1`.  For each
`k=1,...,N`, cover the compact law simplex on `k` signs by finitely many
balls of radius less than `eta_(k,N)/3`.  Color each increasing `k`-subset
of the current infinite set by a ball containing its joint law.  Apply the
Ramsey theorem for a finite coloring of `k`-subsets, successively for
`k=1,...,N`.  This gives an infinite set `H_N` on which every one of these
colors is constant.  Choose `n_N in H_N` beyond the preceding choices and
continue inside the tail of `H_N` beyond `n_N`.

The Ramsey theorem just used is the usual infinite homogeneous-set
consequence of the finite Ramsey theorem; compactness gives the former from
the latter.  Thus only finite colorings and a diagonal construction enter.

For fixed `N` and `k<=N`, every `k`-subset of
`{n_N,n_(N+1),...}` lies in `H_N`, so all of its laws lie in one ball of
radius `eta_(k,N)/3`.  For fixed `k`, the diameter of the collection of
tail laws tends to zero.  Let `lambda_k` be their unique limit.  It belongs
to the closure of every relevant homogeneous ball, and hence every law in
that tail is at distance less than `2eta_(k,N)/3` from `lambda_k`.  This
proves (1.2), with room to spare.

If `phi:{1,...,ell}->{1,...,k}` is increasing, take a far-out `k`-tuple and
project its law to the coordinates in the image of `phi`.  The full law
converges to `lambda_k`, while the projected tuple law converges uniformly
to `lambda_ell`.  Therefore

```text
(projection_phi)_*lambda_k=lambda_ell.                 (1.4)
```

Kolmogorov extension gives the spreadable sequence.  Ryll--Nardzewski turns
spreadability into exchangeability for standard-Borel-valued sequences, and
the binary de Finetti theorem gives (1.3).  This proves all assertions.

### Corollary 1.2 (persistent row mean)

Suppose `E V_m->rho!=0`.  The extraction may be made inside any prescribed
subsequence, and its directing mean satisfies

```text
E Theta=rho,
E Theta^(2d)>=rho^(2d)       for every d>=1.            (1.5)
```

The second inequality is Jensen's inequality for the convex function
`x |-> x^(2d)`.  If only `limsup |E V_m|>=rho_0>0` is known, first retain a
subsequence on which the means converge to one sign and have absolute limit
at least `rho_0`.

The accuracy really is arity-dependent.  For example, one may prescribe

```text
eta_(k,N)<min(2^(-N), |rho|^k/8).                      (1.6)
```

No rate of mixing is involved.

### What the theorem does not say

The theorem applies verbatim to a sequence chosen in advance, for example

```text
W_j=U^(b_j)V_(m_j)                                     (1.7)
```

with the `m_j,b_j` fixed before thinning.  It does **not** give a subsequence
of the indices `m` for which (1.2) is uniform over all later choices of
individual translations `b_j`.  Stationarity removes one common translation,
not the relative translations.

This distinction is visible even in a Bernoulli shift: translating two
finite-coordinate products so that a coordinate overlaps gives a different
joint law from translating them so that their supports are disjoint.  Taking
the supremum over the relative translations therefore cannot be inserted
into the Ramsey proof.

## 2. The exact conditional two-point implication

It is useful to state precisely what a compatible boundary theorem would
have yielded.

### Lemma 2.1 (boundary inside the retained rows gives a contradiction)

Assume `G` is a centered sign and `T` is twofold mixing.  Let `(W_j)` be a
preassigned sequence of sign rows, each with mean tending to `rho!=0`, and
extract it as in Theorem 1.1 using (1.6).  Suppose there are arbitrarily
late finite sets of **distinct retained variables** of one fixed even arity
`J` (more generally, the arity of each certificate is at most its least
retained position)

```text
W_(j_l)=chi_(u^(a_l)p_(m_l)),       l=1,...,J,          (2.1)
```

such that

```text
sum_(l=1)^J u^(a_l)p_(m_l)=u^A+u^B,
|A-B|->infinity.                                       (2.2)
```

Then these certificates are impossible.

#### Proof

The sign-character rule `chi_p chi_q=chi_(p+q)` gives pointwise

```text
product_(l=1)^J W_(j_l)=(U^A G)(U^B G).                (2.3)
```

The total-variation estimate and (1.3)--(1.6) give

```text
E product_l W_(j_l)
 >= E Theta^J-2 eta_(J,N)
 >= |rho|^J/2>0                                       (2.4)
```

once the least retained index is `N` and is sufficiently large.  In the
parenthetical variable-arity version, `J<=N` is exactly what permits the
triangular estimate (1.2) to be used.  On the other hand, twofold mixing and
centering give

```text
E (U^A G)(U^B G)->(E G)^2=0.                           (2.5)
```

This contradicts (2.3).

For odd `r`, a binomial certificate automatically has an even number of
rows: evaluating it at `u=1` gives `Jr=0` in `F_2`.  For even `r`, parity is
not automatic.  Algebraically, if every infinite tail supplied a
distinct-index certificate, choose three disjoint tail certificates.  Two
have the same row-count parity.  Orient their endpoint intervals and
translate the second so that its left endpoint equals the first one's right
endpoint.  Adding the two identities cancels that middle endpoint, leaves a
binomial whose gap is the sum of the two gaps, uses disjoint indices, and
has even total row count.  This evenization is valid algebraically, but it
does not repair the probabilistic preassignment problem.

### Lemma 2.2 (what escaping whole rows actually supplies)

Assume `T` is mixing of every order below `r`.  Fix `k<r` and fix Laurent
polynomials `f_1,...,f_k`.  If

```text
min_(i!=j)|t_i(n)-t_j(n)|->infinity,                  (2.6)
```

then, with `F_i=chi_(f_i)`,

```text
E product_(i=1)^k U^(t_i(n))F_i -> product_i E F_i.  (2.7)
```

This is just the definition of mixing of order `k`, applied to the fixed
bounded observables `F_i`.  The conclusion is not uniform when
`f_i=f_(i,n)` moves with `n`.  In particular, geometric separation of the
actual supports of `u^(t_i(n))f_(i,n)` does not replace the fixed-template
quantifier.  Nor do the proper laws inside each weight-`r` row help: a
product of `k` whole rows contains up to `kr` site occurrences and is not a
proper subrow law.

Thus the slogan "`k<r` escaping rows have moment `rho^k`" is legitimate only
in a fixed-template limiting order, or when the translated rows themselves
were preassigned and controlled by Theorem 1.1.  A certificate which chooses
both its tail shapes and its relative translations after thinning satisfies
neither condition automatically.

### Two independent failures of the proposed application

1. The algebraic theorem needed in (2.2) is false; Sections 3 and 4 give
   counterexamples.
2. Even if a finite identity is found after a Ramsey thinning, its variables
   are normally `U^(a_l)V_(m_l)`, whereas the thinning controlled the
   unshifted `V_(m_l)` or some other preassigned shifts.  Extracting
   exchangeable **blocks** of certificates does not help: de Finetti then
   makes the blocks conditionally iid but says nothing about the product of
   the coordinates inside one block.

There is a further arity diagonal to respect.  Theorem 1.1 is uniform for
each fixed arity and gives its displayed triangular control when `k<=N`.
If a hereditary algebraic theorem returns a certificate whose arity always
outgrows the tail threshold at which it was requested, one cannot
retroactively apply the `k`-ary Ramsey estimate.  A bounded-arity theorem,
or an independent cost-versus-tail bound, would also be needed.

The second point is not cosmetic.  Iid blocks can have every coordinate
mean equal to a fixed `rho!=0` while their within-block parity is unbiased.
For a two-coordinate illustration with `0<rho<=1/2`, take

```text
P(++ )=1/4+rho/2,  P(+-)=P(-+)=1/4,
P(-- )=1/4-rho/2.                                      (2.8)
```

Both coordinate means are `rho`, but the product mean is zero.  Independent
copies of this block are perfectly exchangeable at block level.

## 3. A squarefree counterfamily: the incidence hyperforest

This section uses every index at most once.  It gives the requested
line-by-line incidence obstruction.

Choose positive integers `(z_q)` with

```text
z_1=10,
z_(q+1)>3 sum_(t<=q)z_t.                               (3.1)
```

Enumerate the pairs `(m,i)`, `m>=1`, `2<=i<=r`, in lexicographic order and
write `z_(m,i)` for the corresponding term.  Put

```text
S_m={0,z_(m,2),...,z_(m,r)}.                           (3.2)
```

All within-row gaps tend to infinity, so (0.1) holds.  The sequence is
signed-dissociated:

```text
sum_q c_q z_q=0,  c_q in {-1,0,1}, finitely supported
   => every c_q=0.                                     (3.3)
```

Indeed, the largest participating `z_q` is larger than the sum of the
absolute values of all earlier terms.

### Theorem 3.1 (no squarefree binomial boundary)

For `r>=3`, the family (3.2) has no identity

```text
sum_(e=1)^J u^(a_e)p_(m_e)=u^A+u^B,                   (3.4)
```

with distinct `m_e` and `A!=B`.  The shifts `a_e,A,B` may be arbitrary
integers, positive or negative.

#### Incidence proof

For every row occurrence make the hyperedge

```text
E_e=a_e+S_(m_e) subset Z.                              (3.5)
```

Let `H` be the hypergraph with these edges and with vertex set their union.

1. The coefficient of `u^x` in the left side of (3.4) is
   `deg_H(x) mod 2`.
2. Therefore (3.4) says that exactly `A` and `B` have odd degree.
3. Two distinct edges cannot meet in two vertices.  Otherwise, subtracting
   the two intersection equalities gives a nonzero relation

   ```text
   (s-s')-(t-t')=0                                    (3.6)
   ```

   using coefficients in `{-1,0,1}` among coordinates belonging to two
   distinct templates.  This contradicts (3.3).
4. There is no Berge cycle.  In a cycle
   `E_1,x_1,E_2,x_2,...,E_l,x_l,E_1`, traverse each edge between its two
   distinct incident cycle vertices.  Summing the resulting differences
   around the cycle gives

   ```text
   sum_(e=1)^l (s_e^+-s_e^-)=0.                        (3.7)
   ```

   Each template index occurs once, so every coordinate coefficient lies
   in `{-1,0,1}`.  At least one coefficient is nonzero because the two
   cycle vertices in an edge use distinct coordinates.  This again
   contradicts (3.3).
5. The bipartite incidence graph of every nonempty connected component is
   consequently a tree.  Let such a component have `e` hyperedge nodes and
   `v` integer-vertex nodes.  Every hyperedge node has degree `r`, so the
   number of incidence edges is `re`.  The tree identity gives

   ```text
   re=e+v-1,       hence v=e(r-1)+1.                   (3.8)
   ```
6. Let `L` be the number of integer-vertex nodes of degree one.  Since

   ```text
   sum_x(deg(x)-1)=re-v=e-1,                           (3.9)
   ```

   at most `e-1` integer vertices can have degree at least two.  Hence

   ```text
   L>=v-(e-1)=e(r-2)+2>=r>=3.                          (3.10)
   ```
7. Every one of these leaves has odd degree.  Thus every nonempty component
   contributes at least three boundary vertices.  The whole boundary cannot
   consist of the two vertices `{A,B}`.

This contradiction proves the theorem.  Notice that no lower bound on
`|A-B|` was used: the family admits no nonzero binomial boundary at all.
A negative translation merely moves an edge in `Z`; all difference and
incidence arguments are unchanged.

## 4. Every fixed repetition cap can also be obstructed

With repeated types the incidence graph can contain cycles whose formal
coordinate changes balance inside one type.  The correct strengthening is
to lift the entire incidence graph to independent formal coordinates.

### 4.1 Bounded dissociation

Fix `K>=1`.  Choose the `z_q` so that

```text
z_(q+1)>(K+1)sum_(t<=q)z_t.                            (4.1)
```

Then

```text
sum_q c_qz_q=0,  |c_q|<=K
   => every c_q=0.                                     (4.2)
```

The proof again takes the largest participating coordinate.  Use (3.2) to
make the templates.

There is one universal tail version.  If instead

```text
z_(q+1)=(q+2)(1+sum_(t<=q)z_t),                        (4.3)
```

then for every fixed `K` a sufficiently late tail satisfies (4.2).  After
discarding and relabeling that tail, it gives the construction for the
chosen cap `K`.

### 4.2 The formal no-binomial lemma

For each type `m`, let `x_(m,2),...,x_(m,r)` be independent Laurent
variables and put

```text
P_m=1+x_(m,2)+...+x_(m,r).                             (4.4)
```

In the Laurent ring over any finite collection of these variables (and any
additional independent component-translation variables), the ideal

```text
I=(P_m:m used)                                         (4.5)
```

contains no monomial and no nonzero binomial.  The monomial assertion follows
already because the quotient is a nonzero Laurent domain, so every monomial
maps to a unit.  Adjoining independent component-origin Laurent variables is
a Laurent extension and changes neither assertion.

To prove this, eliminate `x_(m,r)` using

```text
x_(m,r)=1+x_(m,2)+...+x_(m,r-1).                       (4.6)
```

The quotient by `I` is the Laurent polynomial domain in the remaining
variables, additionally localized at each linear polynomial on the right
of (4.6).  Thus `I` is prime.  More is true: distinct Laurent monomials stay
distinct in the quotient.  Indeed, an equality of two monomials would give

```text
product_m [product_(i<r)x_(m,i)^(c_(m,i))]
           [1+sum_(2<=i<r)x_(m,i)]^(c_(m,r))=1.        (4.7)
```

in the rational function field.  Coordinate valuations and the valuations
of the pairwise nonassociate linear polynomials force every exponent `c` to
be zero.  This argument requires `r>=3`; for `r=2`, `P_m=1+x_(m,2)` is
itself a binomial.

### Theorem 4.1 (no binomial with a fixed per-index cap)

For every `r>=3` and every `K>=1`, there is an infinite separated family
`(S_m)` such that

```text
sum_m q_m(u)p_m(u)=u^A+u^B,       A!=B,                (4.8)
```

has no solution with finite support and

```text
wt(q_m)<=K       for every m.                          (4.9)
```

Equivalently, even arbitrary translated repetitions do not help if each
template index occurs at most `K` times.

#### Incidence-lift proof

Assume (4.8).  Cancel duplicate monomials in each `q_m`; an occurrence of
`u^a` in `q_m` is a check node carrying the translated template `a+S_m`.
There are at most `K` check nodes of each type.  Join a check node to every
integer vertex in its translated support, labeling that incidence by the
coordinate `i` of `S_m`.

Consider a simple cycle in this bipartite incidence graph.  Traversing a
check of type `m` from coordinate `i^-` to coordinate `i^+` contributes

```text
s_(m,i^+)-s_(m,i^-).                                   (4.10)
```

The sum around the cycle is zero.  For a fixed type and coordinate, its
coefficient is at most the number of check nodes of that type, hence at most
`K` in absolute value.  Relation (4.2) says that the corresponding formal
sum

```text
sum (e_(m,i^+)-e_(m,i^-))                              (4.11)
```

also vanishes in the free abelian group generated by
`e_(m,2),...,e_(m,r)` (take `e_(m,1)=0`).

Every closed walk is a sum of simple cycles.  Therefore each connected
incidence component lifts consistently: choose a fresh formal component
origin, label one integer vertex by it, and propagate labels through every
check using the formal templates

```text
{0,e_(m,2),...,e_(m,r)}.                               (4.12)
```

Cycle consistency is exactly (4.11).  The lift is injective on the integer
vertices of a component.  If two formal labels agreed, applying the
specialization `e_(m,i)|->s_(m,i)` would make their integer labels agree.
Fresh component-origin generators keep different components disjoint.

Now sum the lifted formal row polynomials in the group algebra over
`F_2`.  At every lifted vertex the coefficient is its original incidence
degree modulo two.  Equation (4.8) therefore lifts to

```text
sum_m Q_m P_m=M_A+M_B,                                 (4.13)
```

where `M_A` and `M_B` are two distinct Laurent monomials.  This places a
nonzero binomial in the ideal (4.5), contradicting the formal no-binomial
lemma.  The theorem follows.

The proof used only exponent differences.  It includes negative
translations, disconnected networks, cycles, and an arbitrary number of
different templates.

### Quantifier consequence

There is no universal cap `K=K(r)` for a boundary theorem.  More strongly,
the universal sequence (4.3) has, for every fixed `K`, a tail on which cap
`K` fails.  This does not contradict the fact that a *family-dependent and
unbounded* number of repetitions always suffices, as explained next.

## 5. What repetitions and root normalization really give

### Lemma 5.1 (one Laurent row divides a binomial)

Let `0!=p in F_2[u,u^(-1)]`.  After a monomial normalization write
`p=u^c f`, where `f in F_2[u]` and `f(0)=1`.  In the finite ring

```text
A=F_2[u]/(f),                                          (5.1)
```

the class of `u` is a unit.  Its finite multiplicative group has finite
order, so `u^L=1` in `A` for some `L>0`.  Hence

```text
f | (1+u^L).                                           (5.2)
```

Thus some finite sum of translates of one row polynomial is a binomial.
Taking multiples of `L` makes the endpoint gap arbitrarily large.

The number `wt((1+u^L)/f)` is not bounded in terms of `wt(f)` alone and is
not controlled on a moving family.  Theorem 4.1 says precisely that for a
fixed cap it can be forced beyond the cap, even after allowing cooperation
between different tail rows.

### Separation audit for repetitions

Cancellation and geometric separation pull in opposite directions.  If the
actual translated supports `a_e+S_(m_e)` are pairwise disjoint, then their
symmetric difference has size `rJ`, not two.  Therefore a binomial
certificate with `r>=3` necessarily has overlaps.  Anchor differences
`|a_e-a_f|->infinity` do not count as separation when the template diameters
also grow; what matters for mixing is separation of the actual orbit sites.

For one fixed template, genuinely separating its translates eventually
makes the supports disjoint and destroys the root certificate.  Conversely,
the quotient in (5.2) arranges the exact chain of overlaps needed for
cancellation.  A spreading theorem for distinct row indices gives no
conditional independence for those repeated, overlapping translates of one
row.

## 6. Repair attempts

### 6.1 Frobenius dilation

In characteristic two, an existing identity may be dilated:

```text
(sum_j u^(a_j)p_(m_j)(u))^(2^t)
 =sum_j u^(2^t a_j)p_(m_j)(u^(2^t)).                   (6.1)
```

Its endpoint gap is multiplied by `2^t`, and its Hamming weight is
unchanged.  But `p_m(u^(2^t))` is a dilated template, not a translate of
`p_m(u)`.  It is unavailable unless the input family contains the relevant
Frobenius orbit.  Pointwise squaring of the sign row does not create it:
`V_m^2=1`.

For the special family `p_m(u)=p_0(u^(2^m))`, a fixed certificate for `p_0`
dilates to a bounded-repetition certificate at every scale.  Those
certificates use deliberately overlapping translates and do not provide
uniform multirow mixing.  Frobenius is therefore a genuine special geometry,
not a repair for arbitrary separated families.

### 6.2 Random sparse certificates

Fix `J` templates and choose their translations independently from an
interval of length `M`.  For every pair of row occurrences, an equality of
their integer sites has probability at most `1/M`.  A union bound gives

```text
P(some cross-row collision)<=J^2r^2/M.                 (6.2)
```

Without a collision the boundary has `rJ` sites.  Thus a random sparse
choice has vanishing probability of even beginning the cancellation needed
for a binomial, and probability zero for the counterfamilies of Sections 3
and 4.  Taking `J` to grow removes the estimate but also leaves the
fixed-arity regime of the spreading limit.  Approximate cancellation leaves
extra moving orbit sites and does not yield a two-point coefficient.

### 6.3 Residues and roots

Reducing exponents modulo a root order or modulo `u^L-1` can make a row look
like a short boundary in the quotient.  Lifting back multiplies by a quotient
polynomial whose support records all the identified sites.  Lemma 5.1 proves
finite liftability for one row, not bounded Hamming cost or compactness of
the lifted character.

In particular, an identity of the form

```text
p_a+p_b=(1+u^L)Q                                      (6.3)
```

gives

```text
chi_(p_a)chi_(p_b)=chi_Q U^L chi_Q.                    (6.4)
```

This is a two-point correlation of the **moving** observable `chi_Q`, not of
the fixed sign `G`.  Qualitative twofold mixing has no estimate uniform in
`Q`.  A direct boundary with `Q=1` would avoid that problem, but Theorems 3.1
and 4.1 show that bounded squarefree elimination cannot force it.

### 6.4 Multiplying a boundary to make its row count even

If `P=u^A+u^B` and `D=B-A`, then

```text
(1+u^D)P=u^A+u^(A+2D).                                (6.5)
```

This doubles every input occurrence and keeps a two-point boundary with a
larger gap.  It is useful pure algebra, but it repeats every index and makes
the overlap ledger more rigid.  It cannot be fed into a de Finetti law that
was proved only for distinct row indices.

### 6.5 Affine substitutions: common maps do not help, rowwise maps change the problem

The cap-`K` counterfamily is stable under every **common** injective affine
change of exponent.  More precisely, for `d!=0`, an identity

```text
sum_m q_m(u)p_m(u^d)=u^A+u^B,       wt(q_m)<=K,       (6.6)
```

would partition by exponent residue modulo `|d|`.  For `d>0`, write uniquely

```text
q_m(u)=sum_(c=0)^(d-1) u^c q_(m,c)(u^d).             (6.7)
```

If `A,B` have the same residue, their residue component scales down to a
forbidden cap-`K` binomial in the original `p_m`.  If they have different
residues, two components scale down to a monomial; the strengthened formal
lemma in Section 4.2 forbids that as well.  The case `d<0` follows after
inverting the Laurent variable.  A common additive term is only a monomial
translation, already allowed.  No bound on `d` is used.

Allowing a different dilation for each row is completely different.  For
trinomials

```text
p_m=1+u^(a_m)+u^(b_m),     p_n=1+u^(a_n)+u^(b_n),
```

there is the exact two-row identity

```text
p_m(u^(a_n))+p_n(u^(a_m))
   =u^(a_n b_m)+u^(a_m b_n),                          (6.8)
```

provided the two displayed endpoints differ.  The superincreasing
construction may be chosen with the ratios `b_m/a_m` distinct, so this even
defeats squarefree trinomial families.  Repeating one trinomial gives the
unconditional special case

```text
p(u^b)+p(u^a)=u^(b^2)+u^(a^2).                       (6.9)
```

This is an algebraic escape but not a certificate for the homogeneous bad
rows.  Their known bias is the bias of `chi_(p_m)` and its translates.  It
gives no bias law for

```text
chi_(p_m(u^d))=product_(s in S_m)U^(ds)G.             (6.10)
```

Even `d=-1` reflects a generally nonreversible higher correlation.  At the
least failed order, a new separated `r`-tuple is precisely where the moment
is uncontrolled.  Thus row-dependent affine substitutions buy the desired
algebra only by discarding the probabilistic input.

### 6.6 Formal derivatives, finite differences, and tensor squares

The formal derivative

```text
p'(u)=sum_s (s mod 2)u^(s-1)                          (6.11)
```

selects the odd-exponent sites.  If this is a nonempty proper subrow, its
moment tends to zero by least-order minimality; if it keeps the whole row it
has not lowered the arity.  It is also not invariant under row translation,
since `(u^a p)'=(a mod 2)u^(a-1)p+u^a p'`.  Hasse
derivatives have the same subrow-law problem.

The finite difference `(1+u^h)p` is legitimate algebraically: it is two
translated copies of the whole row.  For each fixed `m`, one can choose
`h_m` so large that twofold mixing makes

```text
E[chi_(p_m) U^(h_m)chi_(p_m)] approximately (E chi_(p_m))^2. (6.12)
```

After this diagonal choice the new rows have positive limiting bias
`rho^2`, but every one uses its original index twice.  A fixed number of
finite-difference iterations has a fixed repetition cap and is therefore
excluded on a tail by Theorem 4.1.  After `t` squarings the naive surviving
scale is `|rho|^(2^t)` while the cap is `2^t`; unbounded iteration loses both
bounded presentation cost and, for `|rho|<1`, a uniform signal.

Taking two independent copies of the whole dynamical system is lossless but
does not alter the scalar incidence problem.  With
`G_tilde=G tensor G`, the bad row is still indexed by `p_m` and has bias
`rho^2`.  In a typed tensor construction, any exact endpoint character
projects to an endpoint certificate in each tensor factor.  Hence the
squarefree/cap obstruction persists.  Multiplying a Laurent polynomial by
its reciprocal is instead a sum of translated rows with cap at least `r`;
it is not a subcritical squarefree operation.

### 6.7 Anchored sunflowers do not create escaping petals

The counterfamily is already anchored: every `S_m` contains `0`.  Writing

```text
V_m=G P_m,       P_m=product_(s in S_m\{0})U^sG,      (6.13)
```

gives `E V_m->rho` and `E P_m->0`, but the products `P_mP_n` involve
`2r-2` moving sites and are not controlled by least-order mixing.  For an
even family the common anchor cancels, leaving the symmetric difference of
the petals; the hyperforest proof says that it still has at least three
boundary leaves.  Moving the anchors apart makes them fixed-block
independent only in a legitimate iterated/preassigned construction, after
which the retained rows need not contain a boundary.  Thus an anchored
sunflower merely relocates the same template-fixedness obstruction.

### 6.8 Convex, approximate, and noisy certificates

There is a sharp system-independent Fourier test.  On the Bernoulli Haar
space `{-1,+1}^Z`, the Laurent characters are an orthonormal basis.  Let
`F=chi_(u^A+u^B)` and let

```text
Z=sum_alpha lambda_alpha chi_(f_alpha),
sum_alpha |lambda_alpha|<=1,                          (6.14)
```

where no `f_alpha` equals the endpoint polynomial (combine repetitions
first).  Then

```text
<F,Z>=0,
||F-Z||_2^2=1+sum_alpha lambda_alpha^2>=1,
||F-Z||_1>=|<F,F-Z>|=1.                               (6.15)
```

For a convex combination, `|Z|<=1` and in fact
`||F-Z||_1=E(1-FZ)=1`.  Consequently neither convexification nor an
`l^1`-bounded signed combination gives a uniform approximate endpoint when
the exact endpoint character is absent.  A nonlinear decoder of exact row
parities also cannot help algebraically: on each syndrome fiber the endpoint
is determined exactly only when its character lies in the span of the row
characters, in which case the decoder on the syndrome image is itself that
group character.

For a measure-specific noisy identity the exact survival threshold is easy
to audit.  Suppose an even `k`-row product `W` has a preassigned spreading
law within `delta` in total variation of the de Finetti limit and

```text
P(W!=(U^AG)(U^BG))<=epsilon.                          (6.16)
```

Then

```text
E W >= |rho|^k-2delta,
|E W-E(U^AG)(U^BG)|<=2epsilon.                        (6.17)
```

Thus the displayed information guarantees a remote-endpoint contradiction
whenever, eventually,

```text
2delta+2epsilon<|rho|^k.                              (6.18)
```

For fixed `k` the bias is genuinely nonzero.  If the cap must grow and
`0<|rho|<1`, the guaranteed scale `|rho|^k` decays exponentially; the sharp
conditionally-iid example `Theta=rho` attains that decay.  More generally
`E Theta^(2d)->P(|Theta|=1)`, so a uniform signal at growing even arity
requires extra endpoint mass of the directing law, not merely `ETheta=rho`.

Finally, a small Hamming residual is not a small probabilistic error.  If
the proposed polynomial sum is `u^A+u^B+e` with `e!=0`, then the row product
differs from the endpoint by `chi_e`.  Under Bernoulli Haar measure it
disagrees with probability `1/2`, even when `wt(e)=1`; in the actual system
one would need the new moving assertion `E chi_e->1`.  Proper-row mixing, when
it applies to `e`, gives `E chi_e->0` instead.  Approximate cancellation
therefore does not preserve the top bias without an additional theorem of
the same uniformity strength as the original gap.

## 7. Full probabilistic separation and quantifier audit

The following points are all necessary in any attempted repair.

1. **Original within-row separation.**  The families (3.2) and (4.1) satisfy
   (0.1).  This property survives passing to tails.
2. **Arbitrary Laurent shifts.**  Every obstruction proof allows
   `a_e in Z`; no nonnegativity normalization is used.  A common monomial
   shift may set one endpoint to zero, but relative negative shifts remain.
3. **Translated-support separation.**  Internal separation of each `S_m`
   says nothing about overlaps among `a_e+S_(m_e)`.  Exact cancellation
   requires such overlaps, so one cannot invoke lower-order mixing on the
   left side merely from (0.1).
4. **Endpoint separation.**  If a compatible identity existed, the only
   mixing use in Lemma 2.1 would be the fixed-observable limit
   `|A-B|->infinity`.  The counterfamilies are stronger: they prohibit every
   nonzero endpoint gap.
5. **Fixed versus moving observables.**  Equation (6.4) cannot be tested by
   ordinary mixing because `chi_Q` moves.  Equation (2.3) would use the fixed
   `G`, which is why a genuine binomial boundary would be valuable.
6. **Fixed versus growing arity.**  Theorem 1.1 permits errors as small as
   desired for every arity, even smaller than `|rho|^k`.  This does not
   preserve a growing algebraic pattern under the thinning.  Finite Ramsey
   gives homogeneous subsets, not boundary-preserving subsets.
7. **Distinct rows versus repeated translates.**  Root normalization uses
   one row many times.  The conditional-iid law extracted from distinct tail
   row indices does not apply to those occurrences.
8. **Block versus vertex exchangeability.**  Keeping complete certificates
   while thinning produces exchangeable certificate blocks.  It does not
   produce exchangeability of their constituent rows, as (2.8) demonstrates.
9. **Fixed versus moving row templates.**  Lemma 2.2 factors fewer than `r`
   whole blocks only after their Laurent templates are fixed.  Tail-selected
   shapes remain moving observables even when their actual supports are
   pairwise far apart.

## 8. Cross-check with R-045, R-059, R-061, and R-067

This section was made only after the independent arguments above.

### R-045

R-045 obtains conditional-iid replicated rows around an anchor and an exact
common syndrome only on a possibly infinite pro-row.  Its audit already
separates finite statistical error from the growing Laurent/circuit
presentation cost.  Theorem 1.1 is compatible with that conclusion: it gives
an exact scalar-row spreading law but supplies neither a finite standardized
decoder nor post-thinning translation uniformity.  The squarefree boundary
counterfamily is another concrete form of the missing finite-standardization
step.

### R-059

R-059 constructs, after homogeneous attenuation, a product-endpoint coupling
for every finite translated network while preserving all canonical **one-row**
laws.  This is consistent with Lemma 2.1 because its network rows need not be
conditionally iid in the geometry-selected order.  Ramsey can select a
conditionally-iid subsequence, but the selected indices need not retain a
boundary network.  Thus R-059 is a probabilistic adversary to any attempt to
use only persistent row means or individual row laws, while Theorems 3.1 and
4.1 are the complementary algebraic obstruction.

### R-061

R-061 proves exactly (6.3) on profinitely coherent tails, with `L->infinity`
but with a geometric-path quotient `Q` of unbounded support.  It therefore
lands on the moving-observable side of the audit.  The present direct-binomial
proposal was strictly stronger: it asked bounded squarefree translated rows
to make `Q=1`.  The counterfamily shows that no such strengthening follows
from separation and Laurent algebra alone.  Negative exponents are harmless
in both arguments.

### R-067

R-067 independently isolates Lemma 2.2 as the legitimate multirow
consequence of least-order minimality: fewer than `r` translates factor only
when the finite whole-row blocks are fixed before their anchors escape.  Its
Koszul and product-grid couplings leave the first unavailable top
row-family coefficient free.  The present result supplies the complementary
algebraic audit: directed-Sidon, Ramsey, and profinite thinning do not force
a fixed-observable subcritical endpoint certificate to which that lemma
could be applied.  Row-dependent affine substitutions such as (6.8) move
the templates and therefore fall on the explicitly excluded side of
R-067's quantifiers.

## 9. Strongest surviving statement and exact gap

The strongest positive statement is Theorem 1.1 together with Lemma 2.1:
one can demand arbitrarily fine, arity-sensitive conditional-iid
approximation, and a compatible fixed-arity even boundary made from the
actual retained rows would contradict twofold mixing.  The same holds for
variable arity under the explicit triangular condition in Lemma 2.1.

The strongest negative statement is Theorem 4.1: for every fixed per-index
cap there is a separated tail on which no translated Laurent binomial exists
at all.  Unbounded repetitions restore pure algebraic existence through
Lemma 5.1, but at unbounded presentation cost and with overlapping copies of
one row.

Accordingly, the first unresolved assertion in this direction is not a
Ramsey lemma.  It would have to be an origin-sensitive statement such as:

```text
Every persistent bad homogeneous row sequence contains a preassigned
spreading subsequence which is hereditarily rich in even translated
binomial certificates, with the certificate variables themselves among
the retained variables (or with a uniform multirow mixing law controlling
their postselected translations).                                  (9.1)
```

Separation, finite Ramsey theory, Laurent PID/root algebra, Frobenius,
common affine substitutions, finite derivatives/tensor squares, profinite
residues, convexification, and individual canonical row laws do not imply
(9.1).
Proving it would use essentially more of the single mixing automorphism's
off-diagonal origin; without such an input the R-071 bridge is blocked.
