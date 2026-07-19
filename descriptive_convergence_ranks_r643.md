# R-643 — Descriptive convergence ranks and the finite-tail wall

**Status.**  Completed independent descriptive-set-theoretic audit.  For
every fixed order \(r\ge2\), ordinary order-\(r\) mixing has an explicit
\(\Pi^0_3\) definition in the weak Polish space
\(\operatorname {Aut}(X,\mu)\), using one countable dense Boolean algebra of
events.  Its failure has the dual \(\Sigma^0_3\) definition and is equivalent
to an ill-founded branch through a completely explicit tree of separated
signed tuples.

The natural tree rank does not provide a hidden transfinite upgrade.  For one
fixed event/tolerance witness, well-foundedness is exactly satisfaction of
that finite-tail condition, and the tree rank is the least numerical
separation threshold.
After all witnesses are attached below one root, the rank of every
order-\(r\) mixing transformation is at most \(\omega\).  Arbitrarily large
finite thresholds collapse to the single value \(\omega\); an ill-founded
tree records genuine failure.  Thus coanalytic boundedness is valid but
vacuous for the desired implication.

Least-threshold selectors are already Borel and lower semicontinuous.  For
every nontrivial repeated-event witness satisfying (5.1), the corresponding
selector is nevertheless nowhere locally bounded on the all-orders mixing
class in the ambient weak topology: tower-periodic approximants followed by
dense conjugacy of one fixed mixing automorphism give, in every weak
neighborhood, mixing conjugates with an arbitrarily late fixed-event
correlation spike.  Primitive two-state
Markov shifts give the same finite-versus-limit ledger algebraically, and a
countable product of such shifts gives a single mixing system with an event
whose correlations beat any prescribed decay rate along a subsequence.

Boundedness, analytic separation, and Baire uniformization therefore do not
turn twofold mixing into higher-order mixing.  Separation first requires the
unknown disjointness of twofold-mixing systems from the order-\(r\) bad set;
uniformization first requires the unknown nonemptiness of all higher-order
threshold sections.  Even equality of the two classes would give only a
Borel higher-order threshold selector depending on the whole transformation,
not a comparison with the twofold ranks.  A calibrated rank transformation
or domination inequality would itself prove the desired multiple-mixing
statement and is the exact surviving theorem-strength input.

---

## 0. Verdict

Let \((X,\mathcal B,\mu)\) be a standard atomless probability space and put

\[
 \mathcal G=\operatorname {Aut}(X,\mu).             \tag{0.1}
\]

Fix once and for all a countable Boolean algebra
\(\mathfrak A=(A_p)_{p\in\mathbb N}\) dense in the measure algebra for
\(d_\mu(A,B)=\mu(A\triangle B)\).  For fixed \(r\ge2\), an event word
\(\mathbf p=(p_0,\ldots,p_{r-1})\), and a signed time tuple
\(\mathbf n=(n_0,\ldots,n_{r-1})\in\mathbb Z^r\), define

\[
 \begin{aligned}
  \operatorname {sep}(\mathbf n)
    &:=\min_{i<j}|n_i-n_j|,\\
  \Delta^r_{\mathbf p}(T,\mathbf n)
    &:=\left|
       \mu\!\left(\bigcap_{j<r}T^{n_j}A_{p_j}\right)
       -\prod_{j<r}\mu(A_{p_j})
       \right|.                                     \tag{0.2}
 \end{aligned}
\]

The sign convention for powers is immaterial.  Applying a common power of
\(T\) to the intersection shows invariance under
\(\mathbf n\mapsto\mathbf n+c\mathbf1\); simultaneous permutation of the
roles also preserves (0.2).  Negative powers are included, and every
arbitrary signed pairwise-separated row is covered.

Write \(\mathsf M_r\subseteq\mathcal G\) for the transformations mixing of
order \(r\).  The audit proves the following.

1. **Dense events and uniform tails are exact.**  It is enough to test
   (0.2) on \(\mathfrak A\).  Moreover \(T\in\mathsf M_r\) iff

   \[
    \forall\mathbf p\ \forall k\ \exists N\
    \ \forall\mathbf n\in\mathbb Z^r:\quad
    \operatorname {sep}(\mathbf n)\ge N
       \Longrightarrow
    \Delta^r_{\mathbf p}(T,\mathbf n)\le2^{-k}.      \tag{0.3}
   \]

   Failure of the uniform tail chooses one tuple at every separation scale
   and hence an arbitrary bad signed row.  Conversely a bad row violates one
   dyadic tail.

2. **The pointclass is Borel at level three.**  Every fixed correlation in
   (0.2) is continuous in \(T\).  Consequently

   \[
     \mathsf M_r\in\Pi^0_3,
     \qquad
     \mathcal G\setminus\mathsf M_r\in\Sigma^0_3.  \tag{0.4}
   \]

   The formula is an exact normal form and an upper pointclass computation;
   no unproved \(\Pi^0_3\)-completeness claim is made.  The putative
   counterexample class
   \(\mathsf M_2\cap(\mathcal G\setminus\mathsf M_r)\) is Borel, indeed a
   difference of two \(\Sigma^0_3\) sets.  Its emptiness is still precisely
   the dynamical problem.

3. **The explicit local tree has only a finite exit rank.**  For
   \(w=(\mathbf p,k)\), its level \(s\) asks for one tuple of separation at
   least \(s\) and defect greater than \(2^{-k}\).  It is ill-founded iff
   that fixed tolerance is exceeded at arbitrarily large separation; full
   failure occurs iff this holds for some witness.  If it is well-founded, its root
   rank is exactly

   \[
    \theta^r_w(T):=\min\{N:\forall\mathbf n\in\mathbb Z^r,
       \ \operatorname {sep}(\mathbf n)\ge N\Rightarrow
       \Delta^r_{\mathbf p}(T,\mathbf n)\le2^{-k}\}.              \tag{0.5}
   \]

4. **The global coanalytic rank is at most \(\omega\).**  Attach all local
   trees under one root.  The result is well-founded exactly on
   \(\mathsf M_r\), and there

   \[
     \operatorname {rk}\mathcal T_r(T)
       =\sup_w(\theta^r_w(T)+1)\le\omega.            \tag{0.6}
   \]

   This is a genuine pullback of the ordinary well-founded-tree rank, but it
   distinguishes only a uniform finite bound from unbounded finite
   thresholds.  It does not encode a common rate.

5. **Borel selection is already available and insufficient.**  The least
   threshold (0.5), with value \(\infty\) off its finite-exit domain, has
   closed sublevel sets and is lower semicontinuous.  The whole rate profile
   \(T\mapsto(\theta^r_w(T))_w\) is Borel on \(\mathsf M_r\).  Selecting it
   uses the order-\(r\) correlations themselves and says nothing about how
   twofold data control them.

6. **No weak local rate exists, even for one pair of events.**  Fix
   \(A\in\mathfrak A\) with \(0<\mu(A)<1\) and a dyadic
   \(2^{-k}<\mu(A)(1-\mu(A))\).  For every nonempty weak open
   \(O\subseteq\mathcal G\) and every \(L_0\), there are
   \(S\in O\cap\mathsf M_2\) and \(L\ge L_0\) such that

   \[
    |\mu(S^LA\cap A)-\mu(A)^2|>2^{-k}.              \tag{0.7}
   \]

   Hence the corresponding twofold threshold is unbounded in every weak
   neighborhood, even within one fixed conjugacy class of mixing systems.

7. **The exact frontier is a calibrated comparison lemma.**  A Borel or
   ordinal rank on the twofold class helps only if one proves a dynamical
   inequality forcing every number in (0.5) from specified twofold data.
   Neither equality of domains, coanalytic boundedness, analytic separation,
   nor abstract Baire uniformization supplies such an inequality.

---

## 1. The Polish coding and the dense event algebra

### 1.1 The weak Polish group

One compatible two-sided weak metric on \(\mathcal G\) is

\[
 d_{\mathrm w}(S,T)
  =\sum_{p\ge0}2^{-p-1}
    \bigl(\mu(SA_p\triangle TA_p)
          +\mu(S^{-1}A_p\triangle T^{-1}A_p)\bigr),               \tag{1.1}
\]

after harmless rescaling if necessary.  With the usual completion this is
the standard Polish group topology.  In particular multiplication and
inversion are continuous, so for every fixed \(n\in\mathbb Z\),

\[
 T\longmapsto T^n                                  \tag{1.2}
\]

is continuous.  For fixed measurable \(A,B\), the map
\(S\mapsto\mu(SA\cap B)\) is continuous: its change is bounded by
\(\mu(SA\triangle S'A)\).  Finite intersections and (1.2) therefore show
that

\[
 T\longmapsto\Delta^r_{\mathbf p}(T,\mathbf n)      \tag{1.3}
\]

is continuous for every fixed \(\mathbf p,\mathbf n\).

### 1.2 Replacement by dense events

**Lemma 1.1 (two telescoping bounds).**  For events
\(B_j,C_j\), \(j<r\), put
\(\eta_j=\mu(B_j\triangle C_j)\).  Then

\[
 \left|\mu\!\left(\bigcap_jB_j\right)
          -\mu\!\left(\bigcap_jC_j\right)\right|
 \le\sum_j\eta_j,                                  \tag{1.4}
\]

and

\[
 \left|\prod_j\mu(B_j)-\prod_j\mu(C_j)\right|
 \le\sum_j\eta_j.                                  \tag{1.5}
\]

Consequently the two corresponding correlation defects differ by at most
\(2\sum_j\eta_j\).

**Proof.**  The symmetric difference of the two intersections is contained
in \(\bigcup_j(B_j\triangle C_j)\), giving (1.4).  Replace the factors in
the two products one at a time; every remaining factor has modulus at most
one, giving (1.5). \(\square\)

Because \(T\) preserves \(d_\mu\), the same approximation error applies to
\(T^{n_j}B_j,T^{n_j}C_j\), uniformly in every signed time.  Choosing
\(C_j\in\mathfrak A\) sufficiently close and applying Lemma 1.1 proves:

**Corollary 1.2.**  Order-\(r\) mixing on \(\mathfrak A\) is equivalent to
order-\(r\) mixing on the full measure algebra.  The choice of dense algebra
changes numerical threshold profiles but not the class \(\mathsf M_r\).

### 1.3 Sequences versus the uniform separation tail

**Lemma 1.3 (quantifier equivalence).**  For fixed \(T,r,\mathbf p\), the
following are equivalent.

1. \(\Delta^r_{\mathbf p}(T,\mathbf n_s)\to0\) for every sequence with
   \(\operatorname {sep}(\mathbf n_s)\to\infty\).
2. For every \(k\) there is \(N\) such that the implication in (0.3) holds
   for all \(\mathbf n\in\mathbb Z^r\).

**Proof.**  The second assertion immediately gives the first.  If the second
fails for some \(k\), choose for each \(s\) a tuple \(\mathbf n_s\) with
\(\operatorname {sep}(\mathbf n_s)\ge s\) and defect greater than
\(2^{-k}\).  This is a bad signed row. \(\square\)

Subtracting \(n_{0,s}\) from every coordinate normalizes one role to zero
without changing the defect or separation.  No positivity, ordering, fixed
gap ratio, or one-sided restriction has entered the argument.

---

## 2. Exact Borel normal forms

Fix \(r\ge2\).  Let

\[
 W_r:=\mathbb N^r\times\mathbb N,
 \qquad w=(\mathbf p,k),
 \qquad \varepsilon_w:=2^{-k},                         \tag{2.1}
\]

be the countable set of event/tolerance witnesses.  For \(w\in W_r\) and
\(N\in\mathbb N\), set

\[
 C^r_{w,N}:=
 \bigcap_{\substack{\mathbf n\in\mathbb Z^r\\
                    \operatorname {sep}(\mathbf n)\ge N}}
 \{T\in\mathcal G:
       \Delta^r_{\mathbf p}(T,\mathbf n)\le\varepsilon_w\}.      \tag{2.2}
\]

Each set in the intersection is closed by (1.3), so \(C^r_{w,N}\) is
closed.  The family is increasing in \(N\).  Formula (0.3) is therefore the
literal normal form

\[
 \boxed{
 \mathsf M_r=
   \bigcap_{w\in W_r}\ \bigcup_{N\in\mathbb N}C^r_{w,N}}
 \in\Pi^0_3.                                           \tag{2.3}
\]

Taking the logical negation, including the switch from the non-strict to the
strict inequality, gives

\[
 \boxed{
 \mathsf {Bad}_r:=\mathcal G\setminus\mathsf M_r
 =\bigcup_{w\in W_r}\ \bigcap_{N\in\mathbb N}
   \ \bigcup_{\substack{\mathbf n\in\mathbb Z^r\\
                         \operatorname {sep}(\mathbf n)\ge N}}
 \{T:\Delta^r_{\mathbf p}(T,\mathbf n)>\varepsilon_w\}}
 \in\Sigma^0_3.}                                      \tag{2.4}
\]

The inner union in (2.4) is open.  There is no missing closure operation and
no passage from sequences to nets.  Equations (2.3)--(2.4) are exact as
sets; the displayed pointclasses are upper bounds, not claims of Borel-level
completeness.

For \(r>2\), the candidate counterexample set is

\[
 \mathsf M_2\cap\mathsf {Bad}_r
   =\mathsf {Bad}_r\setminus\mathsf {Bad}_2.            \tag{2.5}
\]

It is consequently Borel (for example, it has the routine
\(\Delta^0_4\) upper bound obtained by combining the two level-three
descriptions).  Descriptive complexity does not decide whether (2.5) is
empty.

---

## 3. Witness trees and their exact ranks

Identify the countable alphabet \(\mathbb Z^r\) with \(\mathbb N\) by any
fixed bijection.  Thus the following are ordinary trees on a countable
alphabet and can, if desired, be recoded as trees on \(\mathbb N\).

### 3.1 The local tree

For \(T\in\mathcal G\) and \(w=(\mathbf p,k)\in W_r\), define

\[
 \begin{split}
 \mathcal T^r_w(T):=\{(\mathbf n_0,\ldots,\mathbf n_{\ell-1}):
  &\ \forall s<\ell,\\[-2mm]
  &\operatorname {sep}(\mathbf n_s)\ge s
   \ \text{and}\
   \Delta^r_{\mathbf p}(T,\mathbf n_s)>2^{-k}\}.
                                                               \tag{3.1}
 \end{split}
\]

The empty sequence is included.  Definition (3.1) is prefix closed.  For a
fixed finite node \(u\), the membership set

\[
 \{T:u\in\mathcal T^r_w(T)\}                           \tag{3.2}
\]

is open: the separation clauses are fixed arithmetic facts and every strict
defect clause is open by (1.3).  Hence
\(T\mapsto\mathcal T^r_w(T)\) is a Borel map into the standard space of
trees.

Define the extended least exit threshold

\[
 \theta^r_w(T):=\min\{N:T\in C^r_{w,N}\}
     \in\mathbb N\cup\{\infty\},                     \tag{3.3}
\]

where the minimum of the empty set is \(\infty\).

**Lemma 3.1 (branch equivalence, with all quantifiers).**  For fixed
\(T,w\), the following are equivalent.

1. \(\theta^r_w(T)=\infty\).
2. \(\forall s\in\mathbb N\ \exists\mathbf n\in\mathbb Z^r\),
   \(\operatorname {sep}(\mathbf n)\ge s\) and
   \(\Delta^r_{\mathbf p}(T,\mathbf n)>2^{-k}\).
3. \(\mathcal T^r_w(T)\) has an infinite branch.

**Proof.**  Negating membership in every \(C^r_{w,s}\) gives assertion 2.
If assertion 2 holds, choose one such tuple \(\mathbf n_s\) independently
for each \(s\); every initial segment of the resulting sequence satisfies
(3.1), so it is a branch.  Conversely, the \(s\)-th coordinate of a branch
is the tuple required at scale \(s\). \(\square\)

The independence of the levels is important: no compactness or hidden
coherence theorem is being used.

We use the standard well-founded rank convention

\[
 \operatorname {rk}_{\mathcal T}(u)
   =\sup\{\operatorname {rk}_{\mathcal T}(u^\frown a)+1:
           u^\frown a\in\mathcal T\},                \tag{3.4}
\]

with supremum of the empty set equal to zero.

**Lemma 3.2 (exact finite-rank induction).**  If
\(q:=\theta^r_w(T)<\infty\), then

\[
 \operatorname {rk}_{\mathcal T^r_w(T)}(u)=q-|u|
 \quad\text{for every }u\in\mathcal T^r_w(T),         \tag{3.5}
\]

and in particular the root rank is exactly \(q\).

**Proof.**  Minimality of \(q\) says

\[
 \begin{cases}
  \exists\mathbf n\,[\operatorname {sep}(\mathbf n)\ge s
       \land\Delta^r_{\mathbf p}(T,\mathbf n)>2^{-k}],&s<q,\\
  \neg\exists\mathbf n\,[\operatorname {sep}(\mathbf n)\ge s
       \land\Delta^r_{\mathbf p}(T,\mathbf n)>2^{-k}],&s\ge q.
 \end{cases}                                           \tag{3.6}
\]

The second line for every \(s\ge q\) follows already from the line at
\(q\), because the separation-tail sets decrease with \(s\).  Thus every
node of length \(q\) is terminal.  Suppose downward inductively that all
nodes of length \(s+1\le q\) have rank \(q-s-1\).  By the first line of
(3.6), every node of length \(s<q\) has at least one successor, and every
successor has the asserted common rank.  Equation (3.4) gives rank
\(q-s\).  Starting at \(s=q\) and ending at \(s=0\) proves (3.5).
\(\square\)

Thus a local well-founded rank is not a mysterious ordinal invariant: it is
exactly the first numerical tail at which that one witness exits.

### 3.2 One global forest

Fix an injection \(w\mapsto\ulcorner w\urcorner\) from \(W_r\) into
\(\mathbb N\), and put

\[
 \mathcal T_r(T):=\{\varnothing\}\cup
  \{\langle\ulcorner w\urcorner\rangle^\frown u:
       w\in W_r,\ u\in\mathcal T^r_w(T)\}.            \tag{3.7}
\]

This is again a Borel tree assignment.  Lemma 3.1 and countability of
\(W_r\) give the exact domain identity

\[
 \mathcal T_r(T)\in\mathsf {WF}
 \quad\Longleftrightarrow\quad
 \forall w\ \theta^r_w(T)<\infty
 \quad\Longleftrightarrow\quad T\in\mathsf M_r.       \tag{3.8}
\]

On this domain, Lemma 3.2 gives

\[
 \operatorname {rk}\mathcal T_r(T)
   =\sup_{w\in W_r}(\theta^r_w(T)+1)\le\omega.         \tag{3.9}
\]

It is a genuine pullback of the usual coanalytic rank on well-founded
trees.  But (3.9) completely computes it: bounded local thresholds give a
finite global rank, while arbitrarily large finite local thresholds give
the single ordinal \(\omega\).  No value strictly between the finite ordinals
and \(\omega\), and no larger countable ordinal, can occur on
\(\mathsf M_r\).

More formally, take the standard analytic and coanalytic comparison
relations witnessing that the well-founded-tree rank is a
\(\Pi^1_1\)-rank, and pull both relations back along the Borel assignment
\(T\mapsto\mathcal T_r(T)\).  Their restrictions to (3.8) compare exactly
the ordinals in (3.9).  Thus “genuine” here means a rank in the descriptive
set-theoretic sense, not merely an ad hoc numerical label; its unexpectedly
small range is an exact computation, not a failure of the rank axioms.

The branch relation can also be written explicitly as

\[
 \mathsf {Branch}_r=
 \{(T,w,b)\in\mathcal G\times W_r\times(\mathbb Z^r)^{\mathbb N}:
   \forall s\,[\operatorname {sep}(b(s))\ge s\land
     \Delta^r_{\mathbf p}(T,b(s))>2^{-k}]\}.           \tag{3.10}
\]

It is \(G_\delta\): each single-stage condition is open in the product.
Projection therefore gives the generic analytic upper bound for failure.
The independent-level form of (3.10) is much more special and simplifies
that projection to the exact \(\Sigma^0_3\) formula (2.4).  Calling
\(\mathsf M_r\) merely coanalytic discards useful information.

### 3.3 Threshold profiles are Borel, not uniform rates

From (2.2)--(3.3), for every \(N\),

\[
 \{T:\theta^r_w(T)\le N\}=C^r_{w,N}.                 \tag{3.11}
\]

Hence \(\theta^r_w:\mathcal G\to\mathbb N\cup\{\infty\}\) is lower
semicontinuous and Borel.  On \(\mathsf M_r\), the coordinate map

\[
 \Theta_r(T):=(\theta^r_w(T))_{w\in W_r}\in\mathbb N^{W_r}       \tag{3.12}
\]

is Borel.  For an enumeration \((w_i)\), every finite envelope
\(\max_{i<m}\theta^r_{w_i}(T)\) is Borel as well.  These are pointwise
selectors extracted from order-\(r\) correlations.  Neither (3.11) nor
(3.12) supplies a bound uniform in \(T\), in \(w\), or in terms of
twofold data.

---

## 4. Why the abstract descriptive-set-theoretic routes stop

### 4.1 Coanalytic boundedness is true and vacuous here

The boundedness theorem for coanalytic ranks says that an analytic subset of
a coanalytic-rank domain has rank bounded below \(\omega_1\).  Applied to
(3.7), even to the whole Borel set \(\mathsf M_r\), it yields only a
countable ordinal bound.  The direct computation (3.9) already gives the
stronger bound \(\omega\).  It does **not** give

\[
 \exists N\ \forall T\in\mathsf M_r\ \forall w\in W_r:
       \theta^r_w(T)\le N,                            \tag{4.1}
\]

nor any comparison with the twofold thresholds.  The distinction between
\(\omega\) and a finite integer is exactly the rate issue.

There is also a purely formal obstruction to inferring rank comparison from
domain equality.  If \(Y\) is any standard Borel space and
\(f:Y\to\mathbb N\) is any Borel function, attach to \(y\) the single finite
chain of length \(f(y)\).  This is a Borel tree assignment, its
well-foundedness domain is all of \(Y\), and its root rank is \(f(y)\).
Two assignments can therefore have identical well-foundedness domains and
arbitrarily unrelated ranks.  In particular, even the hypothetical equality

\[
 \mathsf M_2=\mathsf M_r                              \tag{4.2}
\]

would not by itself imply any local-rank domination formula.

### 4.2 Separation assumes the desired disjointness

The two sets to be separated would be

\[
 A=\mathsf M_2,
 \qquad B=\mathsf {Bad}_r.                            \tag{4.3}
\]

They are already Borel.  The hypothesis required by analytic separation is
\(A\cap B=\varnothing\), which is exactly
\(\mathsf M_2\subseteq\mathsf M_r\).  If that hypothesis were known, either
\(A\) itself or \(\mathsf M_r\) would already be a Borel separator.  The
separation theorem produces neither disjointness nor a mixing rate.

### 4.3 Uniformization assumes nonempty sections

For a fixed higher-order witness \(w\), consider the Borel relation

\[
 R^r_w:=\{(T,N)\in\mathcal G\times\mathbb N:
           T\in\mathsf M_2\ \land\ T\in C^r_{w,N}\}.              \tag{4.4}
\]

Its section at \(T\in\mathsf M_2\) is nonempty exactly when that one
\(2^{-k}\)-tail condition is eventually satisfied.  Its projection is

\[
 \operatorname {proj}_{\mathcal G}R^r_w
   =\mathsf M_2\cap\bigcup_N C^r_{w,N}.               \tag{4.5}
\]

On (4.5), no abstract uniformization theorem is even needed: the least
selector

\[
 s^r_w(T):=\min\{N:T\in C^r_{w,N}\}                  \tag{4.6}
\]

is Borel, since, relative to its domain,

\[
 \{T:s^r_w(T)=N\}
  =\mathsf M_2\cap(C^r_{w,N}\setminus C^r_{w,N-1})   \tag{4.7}
\]

with \(C^r_{w,-1}=\varnothing\).  To obtain a selector on all of
\(\mathsf M_2\), however, one must first prove that every section in (4.4)
is nonempty.  Requiring this for every \(w\) is precisely
\(\mathsf M_2\subseteq\mathsf M_r\).

### 4.4 The Baire-category trap

Even after assuming a countable increasing closed cover

\[
 \mathsf M_2=\bigcup_N(\mathsf M_2\cap C^r_{w,N}),    \tag{4.8}
\]

a Baire argument can at most put one bound on one nonempty open patch in a
topology where the domain is Baire and the pieces are closed.  It cannot
make that bound global.  In the inherited weak topology the problem is
sharper: Proposition 5.1 below applies at arbitrary fixed order \(r\) to a
repeated-event witness satisfying (5.1), and shows that every piece in
(4.8) has empty relative interior.  For \(r=2\) the cover is unconditional;
for higher \(r\), this conclusion applies whenever the hypothesized cover
does.  Since the pieces are relatively closed, the relevant mixing domain
is meager in itself under that inherited topology and is not a Baire space.
A finer Polish topology with the same Borel sets may restore abstract Baire
arguments, but its open patches need not be weak neighborhoods and carry no
ambient dynamical rate.

---

## 5. Rate-free stress tests in the weak topology

### 5.1 Tower-periodic approximation plus dense conjugacy

We use two classical weak-topology facts.

* **Periodic approximation.**  Periodic automorphisms are weakly dense.
  Hence, for every nonempty weak open \(O\subseteq\mathcal G\) and every
  \(L_0\), there are a periodic \(P\in O\) and \(L\ge L_0\) with
  \(P^L=I\): after choosing \(P\), take a sufficiently large multiple of
  its period.  Density is the usual Rokhlin-tower approximation, with the
  tower levels closed cyclically after matching the finitely many sets
  defining a smaller neighborhood inside \(O\).
* **Halmos conjugacy lemma.**  The weak conjugacy class of every aperiodic
  automorphism is dense in \(\mathcal G\).

Both statements are qualitative; neither contains a correlation rate.

**Proposition 5.1 (fixed-event thresholds are locally unbounded).**  Fix
an integer \(r\ge2\), an event \(A=A_p\in\mathfrak A\) with
\(0<\alpha:=\mu(A)<1\), and \(k\) such that

\[
 2^{-k}<\alpha-\alpha^r.                              \tag{5.1}
\]

Let \(w=((p,\ldots,p),k)\in W_r\).  Then

\[
 \begin{gathered}
 \forall O\subseteq\mathcal G\text{ nonempty weak open}\quad
 \forall L_0\in\mathbb N\quad
 \exists S\in O\cap\bigcap_{q\ge2}\mathsf M_q\quad
 \exists L\ge L_0:\\
 \Delta^r_{(p,\ldots,p)}
   (S,(0,L,2L,\ldots,(r-1)L))>2^{-k}.
 \end{gathered}                                         \tag{5.2}
\]

Consequently \(\theta^r_w(S)>L\).

**Proof.**  Choose once and for all an aperiodic Bernoulli automorphism
\(R\).  It is mixing of every finite order: the assertion is immediate for
cylinder events once their shifted coordinate supports are disjoint, and
Lemma 1.1 extends it to all events.

Given \(O,L_0\), periodic approximation supplies \(L\ge L_0\) and
\(P\in O\) with \(P^L=I\).  For

\[
 \mathbf m_L=(0,L,2L,\ldots,(r-1)L),                  \tag{5.3}
\]

all \(P^{jL}A\) equal \(A\), whence

\[
 \Delta^r_{(p,\ldots,p)}(P,\mathbf m_L)
    =\alpha-\alpha^r>2^{-k}.                          \tag{5.4}
\]

The fixed-power correlation map is continuous, so there is a weak open
neighborhood \(V\) of \(P\), with \(V\subseteq O\), on which the strict
inequality in (5.4) persists.  By the Halmos conjugacy lemma, choose
\(H\in\mathcal G\) with \(S=HRH^{-1}\in V\).  Conjugacy preserves every
order of mixing, so \(S\in\bigcap_{q\ge2}\mathsf M_q\), and (5.2) holds.
Since \(\operatorname {sep}(\mathbf m_L)=L\), membership in
\(C^r_{w,L}\) fails, hence \(\theta^r_w(S)>L\). \(\square\)

Three consequences should be kept separate.

1. For every \(N\), \(C^r_{w,N}\cap\mathsf M_r\) is relatively closed and
   has empty relative interior in \(\mathsf M_r\).  Because
   \(\mathsf M_r=\bigcup_N(C^r_{w,N}\cap\mathsf M_r)\), the inherited weak
   topology on \(\mathsf M_r\) is not Baire.  This supplies the promised
   audit of (4.8).
2. The same fixed Bernoulli conjugacy class meets every weak open set with
   arbitrarily large values of \(\theta^r_w\).  Local unboundedness is not
   caused by changing isomorphism type.
3. Threshold profiles tied to \(\mathfrak A\) are not conjugacy invariants.
   If \(S=HTH^{-1}\), then, role by role,

   \[
    \Delta^r_{(p_0,\ldots,p_{r-1})}(S,\mathbf n)
     =\left|\mu\!\left(\bigcap_{j<r}T^{n_j}H^{-1}A_{p_j}\right)
             -\prod_{j<r}\mu(H^{-1}A_{p_j})\right|.   \tag{5.5}
   \]

   Conjugacy preserves the mixing classes but moves the fixed event
   coordinates.

### 5.2 A single system with any prescribed slow correlation subsequence

The preceding proposition varies the transformation locally.  The next
construction independently shows that even one fixed mixing transformation
need have no prescribed rate.

**Proposition 5.2 (arbitrarily slow fixed-event mixing).**  Let
\(\gamma:\mathbb N\to(0,\infty)\) satisfy \(\gamma(n)\to0\), and let
\(A\) be any event with \(0<\alpha:=\mu(A)<1\).  There are a transformation
\(T\) mixing of every finite order and a strictly increasing sequence
\(n_j\to\infty\) such that

\[
 |\mu(T^{n_j}A\cap A)-\alpha^2|>\gamma(n_j)
 \quad\text{for every }j\ge1.                         \tag{5.6}
\]

**Proof.**  Put

\[
 a_j=2^{-(j+1)}\quad(j\ge1),
 \qquad A_0=\sum_{j\ge1}a_j=\tfrac12,
 \qquad c=\frac{\min(\alpha,1-\alpha)}{2A_0}>0.       \tag{5.7}
\]

Inductively choose \(1\le n_1<n_2<\cdots\) so large that

\[
 \gamma(n_j)<\frac{c^2a_j^2}{2},                     \tag{5.8}
\]

and set

\[
 \lambda_j=1-\frac1{2n_j}\in(0,1).                  \tag{5.9}
\]

For each \(j\), let \((X_t^{(j)})_{t\in\mathbb Z}\) be the stationary
symmetric \(\{-1,1\}\)-valued Markov chain with transition matrix

\[
 P_{\lambda_j}=\frac12
 \begin{pmatrix}1+\lambda_j&1-\lambda_j\\
                 1-\lambda_j&1+\lambda_j\end{pmatrix}.           \tag{5.10}
\]

Take these chains independently and let the diagonal shift act on their
countable product.  Add an independent iid coordinate
\((V_t)_{t\in\mathbb Z}\), uniform on \([0,1]\).  To spell out the
multiple-mixing step, every primitive finite transition matrix satisfies
\(P^g\to\mathbf1\pi\).  For a fixed finite collection of shifted cylinder
events whose time supports become pairwise separated, iterating the Markov
property across the intervening gaps therefore makes their joint
probability tend to the product.  A finite-coordinate cylinder uses only
finitely many such chains, so independence between coordinates gives the
same conclusion for their finite product.  Lemma 1.1 then extends it first
to arbitrary events in the countable product and then through the iid
coordinate.  The resulting transformation mixes of every finite order.

The uniformly convergent series

\[
 f_t=\sum_{j\ge1}a_jX_t^{(j)},\qquad |f_t|\le A_0,     \tag{5.11}
\]

satisfies

\[
 \mathbb E(f_0f_n)=\sum_{j\ge1}a_j^2\lambda_j^n.      \tag{5.12}
\]

Define the event

\[
 C=\{V_0\le\alpha+cf_0\}.                            \tag{5.13}
\]

The right side of the inequality lies in \([0,1]\) by (5.7), and
\(\mu(C)=\alpha\).  For \(n>0\), conditional independence of \(V_0,V_n\)
gives the exact identity

\[
 \mu(T^nC\cap C)-\alpha^2
   =c^2\mathbb E(f_0f_n)
   =c^2\sum_{i\ge1}a_i^2\lambda_i^n.                 \tag{5.14}
\]

Bernoulli's inequality yields

\[
 \lambda_j^{n_j}
 =\left(1-\frac1{2n_j}\right)^{n_j}\ge\frac12.       \tag{5.15}
\]

Combining (5.8), (5.14), and the \(j\)-th nonnegative term of (5.12)
shows that the defect for \(C\) at \(n_j\) is greater than
\(\gamma(n_j)\).  Finally, identify the product probability space with
\((X,\mathcal B,\mu)\).  Homogeneity of the atomless standard measure
algebra gives \(H\in\mathcal G\) with \(H(C)=A\).  Conjugate the product
shift by \(H\).
The mixing properties and all inequalities are preserved, now with the
prescribed event \(A\). \(\square\)

Thus slow mixing is compatible with every finite order of mixing, not a
signal of an ill-founded witness tree.  In the tree ledger, all local ranks
remain finite while selected ranks can be made as large as an arbitrary
external rate demands.

---

## 6. Primitive Markov ledgers and branch stress

The construction in Proposition 5.2 used only a two-state computation.  We
record it exactly because it separates three notions that a rank argument
can otherwise blur: a large finite exit, an unbounded family of finite
exits, and a genuinely ill-founded branch.

For \(0\le\lambda\le1\), let

\[
 P_\lambda=\frac12
 \begin{pmatrix}1+\lambda&1-\lambda\\
                 1-\lambda&1+\lambda\end{pmatrix},    \tag{6.1}
\]

and let \(T_\lambda\) be the stationary two-sided Markov shift with equal
stationary weights.  For \(\lambda<1\), the matrix is positive and hence
primitive.  Let \(A=\{X_0=+1\}\), so \(\mu(A)=1/2\).
At \(\lambda=1\) the raw Markov path law is supported on the two constant
paths.  When an atomless realization is required, tensor it with an
independent Bernoulli shift and let \(A\) depend only on the first factor;
all formulas below are unchanged and this endpoint is a genuine member of
\(\mathcal G\), though of course not a mixing one.

**Lemma 6.1 (exact signed-tuple formula).**  Given an arbitrary signed
tuple \(\mathbf n\in\mathbb Z^r\), sort its entries as

\[
 t_0\le t_1\le\cdots\le t_{r-1},
 \qquad g_i=t_i-t_{i-1}\quad(1\le i<r).               \tag{6.2}
\]

Then

\[
 \mu\!\left(\bigcap_{j<r}T_\lambda^{n_j}A\right)
   =2^{-r}\prod_{i=1}^{r-1}(1+\lambda^{g_i}),         \tag{6.3}
\]

and

\[
 \Delta^r_{(A,\ldots,A)}(T_\lambda,\mathbf n)
   =2^{-r}\left(\prod_{i=1}^{r-1}(1+\lambda^{g_i})-1\right).     \tag{6.4}
\]

Here \(\lambda^0=1\), including at \(\lambda=0\).

**Proof.**  Stationarity removes the common time \(t_0\).  Conditional on a
plus at time \(t_{i-1}\), the Markov chain is plus at time \(t_i\) with
probability \((1+\lambda^{g_i})/2\); this follows either by diagonalizing
(6.1), whose nontrivial eigenvalue is \(\lambda\), or by induction on the
gap.  Multiply these \(r-1\) conditional probabilities by the initial
probability \(1/2\), then subtract \(2^{-r}\).  Sorting proves the formula
for negative, unordered, and repeated times alike. \(\square\)

For \(N\in\mathbb N\), pairwise separation at least \(N\) implies every
adjacent sorted gap is at least \(N\).  Conversely the tuple
\((0,N,2N,\ldots,(r-1)N)\) realizes equality.  Since
\(g\mapsto\lambda^g\) is decreasing, Lemma 6.1 gives the exact tail
supremum

\[
 D_{r,\lambda}(N):=
 \sup_{\operatorname {sep}(\mathbf n)\ge N}
 \Delta^r_{(A,\ldots,A)}(T_\lambda,\mathbf n)
 =2^{-r}\bigl((1+\lambda^N)^{r-1}-1\bigr).            \tag{6.5}
\]

Thus, for tolerance \(\varepsilon\), the local tree rank is literally

\[
 \theta_{r,\lambda}(\varepsilon)
  =\min\{N:D_{r,\lambda}(N)\le\varepsilon\}.           \tag{6.6}
\]

For every \(\lambda<1\), (6.6) is finite.  On the other hand, let

\[
 d_r:=\frac12-2^{-r}.                                  \tag{6.7}
\]

If \(0<\varepsilon<d_r\), then

\[
 \forall B\in\mathbb N\ \exists\lambda_B<1:
     \theta_{r,\lambda_B}(\varepsilon)>B,             \tag{6.8}
\]

because \(D_{r,\lambda}(B)\to d_r\) as
\(\lambda\uparrow1\).  At the nonprimitive endpoint \(\lambda=1\),
\(D_{r,1}(N)=d_r\) for every \(N\), so the local tree is ill-founded.
Primitive parameters give arbitrarily large **finite** ranks; only the
nonmixing endpoint gives an actual infinite branch.

This also gives a finite-observation warning.  For every depth \(D\ge1\), choose
\(\lambda<1\) sufficiently close to one that
\(D_{r,\lambda}(D-1)>\varepsilon\).  The primitive local tree then has a
node at every level below \(D\), just as the endpoint tree does, although
the former eventually exits and the latter has a branch.  No finite-depth
inspection decides well-foundedness.

### 6.1 Why fast Bernoulli mixing can still have global rank \(\omega\)

Take the fair iid Bernoulli shift and its Boolean algebra of finite cylinder
events.  For \(m\ge2\), let \(B_m\) be the event that a block of \(m\)
consecutive coordinates is all zero.  Thus \(\mu(B_m)=2^{-m}\).  Fix
\(r\ge2\), repeat \(B_m\) in all roles, and use the tolerance

\[
 \varepsilon_m=2^{-(mr+1)}.                           \tag{6.9}
\]

If the starting times have pairwise separation at least \(m\), their
coordinate blocks are disjoint, so the defect is zero.  At the signed tuple

\[
 (0,m-1,2m-1,3m-1,\ldots,(r-1)m-1),                  \tag{6.10}
\]

whose minimum separation is \(m-1\), exactly the first two blocks overlap
in one coordinate and all remaining blocks are disjoint.  Hence

\[
 \mu\!\left(\bigcap_{j<r}T^{n_j}B_m\right)
       -\mu(B_m)^r
 =2^{-mr}>\varepsilon_m.                              \tag{6.11}
\]

The least threshold for this witness is therefore exactly \(m\).  All
correlations become exactly independent once the finite supports separate,
yet the witnesses \(m=2,3,\ldots\) force

\[
 \operatorname {rk}\mathcal T_r(T)=\omega.            \tag{6.12}
\]

Thus the value \(\omega\) is already attained by the most elementary
finite-support Bernoulli mechanism.  It cannot be interpreted as slow
mixing, much less as failure of multiple mixing.

---

## 7. The exact surviving frontier: calibrated comparison

Enumerate the twofold witnesses as \((v_i)_{i\in\mathbb N}\).  The following
lemma illustrates the kind of extra input that would actually cross the
finite-tail wall.

**Lemma 7.1 (calibrated threshold domination).**  Fix \(r>2\).  Suppose
that for every \(w\in W_r\) there are indices
\(i_0(w),\ldots,i_{m(w)-1}(w)\) and a function

\[
 \Phi_w:\mathbb N^{m(w)}\longrightarrow\mathbb N       \tag{7.1}
\]

such that, for every \(T\in\mathsf M_2\),

\[
 \theta^r_w(T)\le
 \Phi_w\bigl(\theta^2_{v_{i_0(w)}}(T),\ldots,
              \theta^2_{v_{i_{m(w)-1}(w)}}(T)\bigr).   \tag{7.2}
\]

Then \(\mathsf M_2\subseteq\mathsf M_r\).

**Proof.**  For \(T\in\mathsf M_2\), every twofold threshold on the
right side of (7.2) is a finite integer.  Thus \(\theta^r_w(T)<\infty\) for
every \(w\in W_r\).  Equation (3.8) gives
\(T\in\mathsf M_r\). \(\square\)

Allowing \(\Phi_w\) to read the whole profile \(\Theta_2(T)\), or replacing
(7.2) by a branch-preserving map from each higher-order bad tree to a
twofold bad tree, gives analogous sufficient statements.  Their existence
is dynamical theorem-strength information: it is not supplied by
boundedness, separation, or uniformization.

In particular, under the hypothetical equality
\(\mathsf M_2=\mathsf M_r\), the function

\[
 T\longmapsto\theta^r_w(T)                            \tag{7.3}
\]

would be a finite-valued Borel function on \(\mathsf M_2\).  That statement
does not make (7.3) uniformly bounded, does not show that it factors through
\(\Theta_2\), and does not imply (7.2).  Proposition 5.1 in fact shows that
(7.3), for the repeated-event witnesses there, is unbounded on every weak
open patch even on the all-orders mixing subclass.  Equality of classes is
a statement about which trees are well-founded, never a license to identify
or uniformly compare their ranks.

The audit of the proposed abstract mechanisms is therefore:

| mechanism | prerequisite | actual output | missing dynamical input |
|---|---|---|---|
| coanalytic boundedness | analytic subset of a rank domain | a countable ordinal bound; here already \(\le\omega\) | a finite/calibrated threshold bound |
| analytic separation | disjointness of \(\mathsf M_2\) and \(\mathsf {Bad}_r\) | a Borel separator | the disjointness is the target implication |
| Borel uniformization | nonempty threshold sections | a selector, already the least threshold | nonemptiness for every twofold-mixing \(T\) |
| Baire category | a Baire domain and a closed cover | one bound on one topological patch | a global weak-topology rate or propagation law |

All four tools are valid.  None manufactures the prerequisite in the last
column.

---

## 8. Executable checker and scope

The companion checker is
[`verify_r643_descriptive_convergence.py`](verify_r643_descriptive_convergence.py).
Run it from the repository root with

```bash
python3 math/rokhlin/verify_r643_descriptive_convergence.py
python3 -m py_compile math/rokhlin/verify_r643_descriptive_convergence.py
```

It verifies, with exact integer or rational arithmetic:

1. translation and permutation invariance for sample arbitrary signed
   tuples;
2. exhaustive two-role and deterministic three-role finite-universe checks
   of both telescoping bounds in Lemma 1.1;
3. the induction ledger “local rank = first empty level” and increasing
   ranks of finite truncations of an ill-founded tree;
4. stochasticity and primitivity of the matrices (6.1), the exact twofold
   formula \(\lambda^{|n|}/4\), the order-\(r\) formula (6.5), increasing
   finite thresholds as \(\lambda\uparrow1\), and the ill-founded endpoint;
5. the exact Bernoulli-inequality lower-bound ledger used in Proposition
   5.2; and
6. the exact finite-support Bernoulli block defect (6.11), and collapse of
   unbounded finite local ranks to the global supremum \(\omega\) through
   growing finite prefixes.

The checker deliberately does **not** claim that a finite computation can
decide convergence of every measurable correlation, well-foundedness of an
infinite tree, or the multiple-mixing implication.  Those are proved or
isolated in the quantified arguments above.  It tests the finite identities
on which those arguments depend and labels truncated ill-founded behavior
as a truncation, never as a proof of a branch.

---

## 9. Background cross-checks

All task-specific codings, rank computations, and no-go deductions are
proved in the report.  Proposition 5.1 invokes the two named classical
weak-topology inputs stated there.  Public-source checking was limited to
background, not to searching for this audit or its conclusion.

* Bashtanov's modern dense-conjugacy theorem for mixing
  \(\mathbb Z^d\)-actions explicitly situates the result as a Halmos
  conjugacy-lemma phenomenon: A. I. Bashtanov,
  [*Conjugacy Classes are Dense in the Space of Mixing
  \(\mathbb Z^d\)-Actions*](https://www.mathnet.ru/eng/mzm11087),
  *Mathematical Notes* 99 (2016), 9--23.
* Weiss's survey states the Rokhlin lemma and its periodic-approximation
  consequence used above: B. Weiss,
  [*On the work of V. A. Rokhlin in ergodic
  theory*](https://doi.org/10.1017/S0143385700005253),
  *Ergodic Theory and Dynamical Systems* 9 (1989), 619--627.
* Ryzhikov proves a generic slow-correlation statement for mixing
  automorphisms, consistent with but not needed for the explicit product
  proof in Proposition 5.2: V. V. Ryzhikov,
  [*Slow decay of correlations for generic mixing
  automorphisms*](https://arxiv.org/abs/2403.14585) (2024).

These references support only the named context.  Equations (2.3), (3.1),
(3.9), (5.14), and (6.5), together with all no-go conclusions, are derived
in the report itself.
