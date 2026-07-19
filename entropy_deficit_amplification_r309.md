# R-309 — Entropy-deficit transport across separated blocks

## 0. Outcome

This note tests whether the measurable Latin endpoint of R-298 admits an
entropy amplification which turns its unbounded sublinear block total
correlation into positive information density.  There is an exact
multi-role inequality and an exact sparse amplification theorem, but no
positive-density conclusion.

Let `r>=3` stationary role processes have product law on every proper
complete-role family.  For two disjoint finite time sets `A,B`, write

```text
Delta(F)=sum_i H(X_i^F)-H(X_[r]^F),
m_i(A,B)=I(X_i^A;X_i^B).                              (0.1)
```

Then

```text
Delta(A union B)-Delta(A)-Delta(B)
 =I(X_[r]^A;X_[r]^B)-sum_i m_i(A,B)
 >=-min_i m_i(A,B).                                   (0.2)
```

The constant and sign are sharp even after adding stationarity, mixing,
proper complete-process independence, and exact pointwise division of every
role by all the others.  A sliding-window presentation of the coordinatewise
finite-field Latin Bernoulli process attains equality with an arbitrarily
large correction.

For each fixed finite block, mixing makes the correction in (0.2) tend to
zero when the second block is translated to infinity.  Recursively choosing
translations therefore gives

```text
Delta(union_(j=1)^k(F+t_j))
 >=k Delta(F)-sum_(j=2)^k epsilon_j.                  (0.3)
```

This is genuine quasi-superadditivity, stronger than the one-block
monotonicity used in R-298.  It has exactly the wrong geometry for an entropy
rate.  If every role has zero entropy and `Delta(F)>0`, any translations
satisfying (0.3) with `sum_(j<=k)epsilon_j=o(k)` must have

```text
diam(union_(j<=k)(F+t_j))/k ->infinity.               (0.4)
```

Thus the amplification itself forces zero packing density.  Qualitative
mixing gives no estimate on this diameter.  At any fixed positive-density
sampling, zero entropy supplies enough temporal redundancy to make the
conditional information per new block tend to zero.

Exact full divisions do not improve (0.2); they are present in the sharp
mixing stress.  The R-292 internal factor circuit and R-300 soft replicas do
not satisfy the hypotheses under one common law: divisions hold for the
internal law `kappa`, while proper role products hold for the external law
`eta`.  Many matched replicas decode a response, but independent role
scrambling loses their incidence and the physical decoder width and span
grow without control.  Consequently no fixed-`k` estimate is promoted to
the forbidden diagonal `k=n`.

The strongest surviving result is therefore sparse defect amplification,
not positive information density.  A successful reopening would need an
origin-sensitive estimate forcing the mixing threshold for the relevant
block partitions to be `o(block length)`, or a conditional-information
increment on a positive-density packing.  Neither follows from Shannon
submodularity, simultaneous measurable divisions, zero entropy, or the
currently proved replica identities.

All entropies are finite because only finite partitions and finite time sets
are used.  Logarithm base is immaterial.

---

## 1. Finite role variables and pure top total correlation

Let `(Omega,P)` carry finite random variables `U_i,V_i`, `0<=i<r`.  Assume
that the complete pairs `(U_i,V_i)` have product law on every proper role
family:

```text
Law((U_i,V_i)_(i in J))
 =tensor_(i in J)Law(U_i,V_i)       for J proper [r]. (1.1)
```

Define

```text
delta(U)=sum_i H(U_i)-H(U_[r]),
delta(V)=sum_i H(V_i)-H(V_[r]),
delta(U,V)=sum_i H(U_i,V_i)-H(U_[r],V_[r]).           (1.2)
```

Every one of these is pure top-order information.  For example, for every
role `k`,

```text
delta(U)=I(U_k;U_(-k)),                               (1.3)
```

because the variables in the proper coalition `U_(-k)` are mutually
independent.  Local refinement of any one role variable can only increase
`delta`: this follows either from (1.3), choosing the refined role as one
side of the mutual information, or from data processing for total
correlation as relative entropy.

### Theorem 1.1 (two-block defect cocycle)

Put

```text
m_i=I(U_i;V_i),
M=I(U_[r];V_[r]).                                     (1.4)
```

Then

```text
delta(U,V)-delta(U)-delta(V)=M-sum_i m_i,             (1.5)
M>=sum_(i!=k)m_i                    for every k,      (1.6)
delta(U,V)>=delta(U)+delta(V)-min_i m_i.              (1.7)
```

#### Proof

For every role,

```text
H(U_i,V_i)=H(U_i)+H(V_i)-I(U_i;V_i),                 (1.8)
```

and the same identity for the full role vectors has mutual information
`M`.  Substitution in (1.2) proves (1.5).

Projection from the full vectors to the proper coalition deleting `k` and
data processing give

```text
M>=I(U_(-k);V_(-k)).                                  (1.9)
```

By (1.1), the role-pair processes in that coalition are independent, so

```text
I(U_(-k);V_(-k))=sum_(i!=k)I(U_i;V_i).               (1.10)
```

Taking the largest right side in (1.10) gives

```text
M>=sum_i m_i-min_i m_i.                              (1.11)
```

Combine this with (1.5).  QED.

No division hypothesis was used.  The next section shows that adding all
divisions does not improve the universal bound.

---

## 2. Sharp stationary stresses with full Latin division

### 2.1 A mixing stress with an arbitrary boundary correction

Fix `L>=2`.  Let

```text
xi_i=(xi_i(t))_(t in Z),       0<=i<r-1,             (2.1)
```

be independent iid fair `F_2` processes, and put

```text
xi_(r-1)(t)=sum_(i=0)^(r-2)xi_i(t)       in F_2.     (2.2)
```

Give role `i` the redundant sliding-window name

```text
X_i(t)=(xi_i(t-L+1),...,xi_i(t)) in F_2^L.           (2.3)
```

Each role process is a mixing Bernoulli process of entropy one bit per unit
time.  Any `r-1` complete role paths are independent: deleting any one role
from (2.2) leaves an invertible linear transformation of the `r-1`
independent Haar input paths.  Moreover every role is recovered pointwise:

```text
X_i(t)=sum_(j!=i)X_j(t).                              (2.4)
```

Thus the process has exact coordinatewise Latin divisions in every
orientation, not merely whole-process measurable divisions.

Take adjacent intervals

```text
A=[0,n),       B=[n,n+m),       n,m>=L.              (2.5)
```

The `A`-name of one role is equivalent to the underlying bit block on
`[-L+1,n)`, while the `B`-name is equivalent to the block on
`[n-L+1,n+m)`.  Their overlap has `L-1` independent bits.  Hence

```text
m_i(A,B)=L-1                         for every i.     (2.6)
```

The full role vector is an invertible image of `r-1` independent input
streams, so

```text
I(X_[r]^A;X_[r]^B)=(r-1)(L-1).                       (2.7)
```

Also

```text
Delta(A)=n+L-1,
Delta(B)=m+L-1,
Delta(A union B)=n+m+L-1.                            (2.8)
```

Therefore

```text
Delta(A union B)-Delta(A)-Delta(B)=-(L-1),           (2.9)
```

which is equality in (1.7).  Since `L` is arbitrary, no additive constant
independent of the chosen finite presentation can replace the temporal
mutual-information term.  In particular, simultaneous exact divisions and
mixing do not imply true superadditivity of `Delta`.

This stress has positive entropy, as the exact finite Latin theorem says it
must.  Its role is to refute a universal Shannon or division-based
inequality.  It is not a candidate for the zero-entropy endpoint.

### 2.2 A zero-entropy equality stress without mixing

Let the `xi_i(t)` in (2.1) be time-constant independent fair bits and retain
(2.2).  Every nonempty time block in one role contains exactly one bit.  For
two disjoint nonempty time sets,

```text
m_i=1,
M=r-1,
Delta(A)=Delta(B)=Delta(A union B)=1.                 (2.10)
```

Again equality holds in (1.7).  This system has zero entropy and all exact
divisions, but it is nonmixing.  Together, Sections 2.1 and 2.2 show that
neither mixing without zero entropy nor zero entropy without mixing
improves the cocycle inequality.  Exploiting their conjunction is precisely
the unresolved measurable-Latin rigidity problem, not a submodular
formality.

---

## 3. Stationary time sets and far-block quasi-superadditivity

Return to stationary finite-alphabet role processes `X_i` whose proper
complete-role families are product.  For a finite time set `F`, let `X_i^F`
be its role name and define `Delta(F)` by (0.1).

### Corollary 3.1 (two separated intervals)

Let

```text
A=[0,n),
B=[n+g,2n+g).                                        (3.1)
```

Then

```text
Delta([0,2n+g))
 >=2Delta([0,n))
   -min_i I(X_i^[0,n);X_i^[n+g,2n+g)).               (3.2)
```

For each fixed `n`, if every role is mixing, the mutual-information term
tends to zero as `g->infinity`.

#### Proof

Apply Theorem 1.1 to the two block vectors.  The name on the containing
interval locally refines the name on `A union B`, so monotonicity of total
correlation gives the first inequality.  Mixing makes the joint atom table
of two fixed finite partitions converge to the product table.  Mutual
information is continuous on the finite probability simplex, proving the
last assertion.  QED.

The order of quantifiers in Corollary 3.1 is essential:

```text
for each fixed n and epsilon,
there exists g=g(n,epsilon).                         (3.3)
```

No estimate gives `g=o(n)` or even bounds `g` by a prescribed function of
`n`.

### Theorem 3.2 (sparse defect amplification)

Fix a finite time set `F` and positive numbers `epsilon_j`.  If every role
is mixing, there are increasing translations `t_j` such that, with

```text
E_k=union_(j=1)^k(F+t_j),                             (3.4)
```

one has

```text
Delta(E_k)>=kDelta(F)-sum_(j=2)^k epsilon_j.          (3.5)
```

The translations may additionally be required to exceed any finite bounds
specified at the preceding stages.

#### Proof

Set `t_1=0`.  Suppose `t_1,...,t_(j-1)` have been chosen.  For each role,
`X_i^(E_(j-1))` is one fixed finite partition.  Mixing gives

```text
I(X_i^(F+t);X_i^(E_(j-1)))->0                        (3.6)
```

as `t->infinity`.  Since there are finitely many roles, choose `t_j` so
large that every quantity in (3.6) is below `epsilon_j`.  Apply (1.7) to
the old union and the new translated block:

```text
Delta(E_j)>=Delta(E_(j-1))+Delta(F)-epsilon_j.        (3.7)
```

Stationarity identifies the new-block defect with `Delta(F)`.  Iteration
proves (3.5).  QED.

Theorem 3.2 uses ordinary twofold mixing only.  At every step the old union
and the new block are fixed finite partitions before the translation tends
to infinity.  It neither assumes nor proves multiple mixing of the sampled
blocks.

---

## 4. Zero entropy forces the amplified packing to have zero density

Let `L_k` be the length of the smallest integer interval containing `E_k`.
The containing interval name locally refines the `E_k` name, hence

```text
Delta([interval of length L_k])>=Delta(E_k).          (4.1)
```

If every role has entropy zero, then for any fixed finite generators

```text
Delta([0,N))<=min_i H(X_i^[0,N))=o(N).               (4.2)
```

### Corollary 4.1 (density obstruction)

Suppose `Delta(F)=delta>0` and

```text
sum_(j=2)^k epsilon_j=o(k).                           (4.3)
```

For every translation sequence furnished by Theorem 3.2 in a zero-entropy
candidate,

```text
L_k/k->infinity.                                      (4.4)
```

#### Proof

Equations (3.5) and (4.1) give

```text
Delta([0,L_k))>=k delta-o(k).                         (4.5)
```

If a subsequence had `L_k<=Ck`, (4.2) would make the left side `o(k)`, a
contradiction.  QED.

Thus quasi-superadditivity does amplify every fixed defect without bound,
but the zero-entropy hypothesis forces the successful translations to be
superlinear in span.  This is not merely a defect of the recursive proof.
For any fixed sampling step `q`, the sampled transformation `T^q` still has
zero entropy.  Hence a fixed finite partition has zero entropy per sample
along that positive-density arithmetic progression, even if its pairwise
correlations are small for large `q`.  Later sampled blocks become
informationally redundant with the entire earlier sampled past.

This also explains why replacing qualitative mixing by pairwise estimates
at one large fixed gap is invalid.  Mixing controls a new fixed block
against one fixed finite past; it gives no uniform strong-mixing coefficient
against the growing sampled past sigma-algebra.

---

## 5. Consequences for the R-298 block defect

Use one-sided generator blocks for notational convenience:

```text
Delta_N=sum_i H(P_i^[0,N))-H(join_i P_i^[0,N)).       (5.1)
```

This differs from the symmetric convention of R-298 only by translation
and the choice of length.  In a nontrivial measurable-Latin candidate,
R-298 proves

```text
Delta_N increasing to infinity,
Delta_N/N->0.                                         (5.2)
```

Theorem 3.2 adds the following precise statement: for every `N` and every
`k`, `k` widely separated copies of the fixed `N`-block defect can be
placed so that their union has defect arbitrarily close to `kDelta_N`.
Corollary 4.1 then says that the containing span divided by `k` must diverge.

This does not strengthen (5.2) to positive density.  At adjacent blocks the
correction in (1.7) is a one-role temporal mutual information.  In a
zero-entropy process it is typically of the same order as the block entropy:

```text
I(P_i^[0,N);P_i^[N,2N))
 =2H(P_i^[0,N))-H(P_i^[0,2N)),                       (5.3)
```

which need not be small and may be much larger than `Delta_N`.  Exact
division gives no upper bound on (5.3); the mixing Latin stress of Section
2.1 shows that it cannot be removed by a universal simultaneous-decoder or
submodular inequality.

One can phrase the missing positive-density theorem exactly.  It would be
enough to find blocks `F_j` in a span `O(k)` and an ordering such that

```text
I(X_[r]^(F_j);X_[r]^(earlier blocks))
 -sum_i I(X_i^(F_j);X_i^(earlier blocks))
 >=-Delta(F_j)+c                                      (5.4)
```

for a fixed `c>0` on a positive fraction of indices.  Summing the cocycle
would give linear defect.  Neither exact recovery of each role from the
other complete processes nor a fixed-target finite-window approximation
controls (5.4).  Establishing it is a new common-scale theorem, not a
consequence of the entropy chain rule.

---

## 6. Simultaneous decoder substitution does not improve the scale

For the exact divisions of R-298, put

```text
c_i(k,n)=H(P_i^[-k,k]|P_(-i)^[-n,n]).                 (6.1)
```

The licensed convergence is

```text
for every fixed k,       c_i(k,n)->0 as n->infinity. (6.2)
```

A common refinement makes the finitely many role decoders simultaneous for
that fixed `k`, but substituting one decoder into another enlarges the input
window and changes its error.  Nothing in (1.7) bounds the resulting radius
or turns (6.2) into

```text
c_i(n,n)=o(H(P_i^[-n,n])).                            (6.3)
```

Theorem 3.2 cannot repair this.  To make translated finite decoder clouds
nearly independent, one fixes their complete finite partitions and sends
the next translation past a mixing threshold depending on their entire
previous union.  Corollary 4.1 proves that, in a zero-entropy candidate,
the resulting decoder centers must have zero density.  Conversely, a
positive-density packing supplies no conditional-independence increment.

The exact stress in Section 2.1 already has all simultaneous divisions and
saturates the loss term in (1.7).  Its positive entropy prevents it from
being an R-298 candidate, but it proves that any improvement must use a
quantitative consequence peculiar to the conjunction of mixing and zero
entropy.  The present hypotheses supply no such consequence: mixing zero-
entropy transformations can have arbitrarily long temporal redundancy and
no uniform mixing rate for moving block partitions.

---

## 7. R-292 internal circuits and R-300 soft replicas

The entropy cocycle requires proper complete-role independence and any
division or decoder statement under one common probability law.

R-292 has two different laws:

```text
kappa=(pi_0,...,pi_(r-1))_*mu,        internal law,
eta=(pi_0,...,pi_(r-1))_*lambda,      external law.   (7.1)
```

Under `kappa`, the response factors satisfy the exact same-point circuit

```text
B_i subset join_(j!=i)B_j.                            (7.2)
```

Under `eta`, every proper role marginal is product.  Unless the proper
marginals of `kappa` are also product, Theorem 1.1 cannot be applied to the
internal divisions.  Applying it under `eta` gives the cocycle but no
one-sample division.  Entropies computed under the two laws cannot be
combined in (1.5).

The ordered fixed-source hierarchy supplies many conditionally iid
external replicas.  A matched empirical statistic decodes a soft response,
but the number of arms depends on the desired error.  R-300 and R-304 show
that independently role-scrambling those arms reduces the experiment to
separate role histograms and destroys the consistent decoder; the matched
and scrambled laws remain a fixed positive distance apart.  Thus the
replica decoder does not become a rolewise invariant finite division to
which Section 5 could be applied.

Sliding the matched finite decoder at every time, as in R-245, produces a
zero-entropy response process.  Its translated secrets have sublinear name
entropy and can reuse the same temporal information across all anchors.
Sparse translations can make finitely many decoder clouds nearly
independent, but Theorem 3.2 and Corollary 4.1 place them on a zero-density
set.  The physical cloud diameter and mixing threshold have no bound in
terms of the decoder error.

If one separately proved that `kappa` has product proper marginals, then
R-292 would enter the exact R-298 measurable-Latin endpoint.  The cocycle
would still yield only sparse amplification; it would not prove that the
endpoint is trivial.

---

## 8. Quantifier and adversarial audit

1. Every entropy is taken for a fixed finite partition and a fixed finite
   time set.  Entropy continuity is never used uniformly over growing
   alphabets.
2. In Theorem 3.2 the previous union is fixed before mixing is applied to
   the next translated block.  The translations can be superlacunary and no
   density is inferred.
3. Disjoint time sets are not called independent.  Their dependence is the
   explicit correction `m_i(A,B)`.
4. Exact full divisions do not justify deleting that correction.  The
   mixing Bernoulli Latin stress attains equality in (1.7).
5. Zero entropy is used only after the sparse amplification, through the
   ordinary interval estimate `Delta_N=o(N)`.  It gives a density
   obstruction, not a contradiction.
6. No estimate valid for fixed target radius `k` is evaluated on a moving
   diagonal `k=n`.
7. Proper products under `eta` are never combined with divisions under
   `kappa`.
8. A matched `N`-replica statistic is not replaced by an invariant
   separate-role histogram statistic; R-300/R-304 explicitly separate
   their laws.
9. The Bernoulli and time-constant Latin systems are hypothesis-specific
   inequality stresses, not counterexamples to measurable-Latin rigidity or
   to multiple mixing.

---

## 9. Classification

The new rigorous mechanism is the defect cocycle (1.5), its optimal lower
bound (1.7), and sparse amplification (3.5).  Its strongest consequence in
the zero-entropy endpoint is the forced zero-density statement (4.4).

The unresolved step is an estimate converting far-block quasi-
superadditivity into a positive-density conditional increment.  Such an
estimate would have to control mixing thresholds for moving generator
blocks or compactify all simultaneous decoder widths.  This is strictly
stronger than the entropy identities proved here and is false without using
both zero entropy and mixing in an origin-sensitive way.  In the exact
measurable-Latin endpoint it has theorem strength comparable to the missing
positive-information-density alternative of R-298.  In the soft replica
setting an additional internal/external law-identification and incidence
bridge would still be required first.

