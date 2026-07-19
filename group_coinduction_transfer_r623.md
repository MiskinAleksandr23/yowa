# R-623: exact countable coinduction and why Lie-group automatic mixing does not reflect

## 1. Outcome

The countable-group transfer can be made completely exact, but it does not
create an easier version of the multiple-mixing problem.

> **Countable coinduction theorem.** Let \(H\leq\Gamma\) be countable
> discrete groups and let \(A\) be a probability-preserving \(H\)-action on
> a standard probability space. For every finite \(r\geq2\),
>
> \[
> A\text{ is mixing through order }r
> \quad\Longleftrightarrow\quad
> \operatorname{CoInd}_{H}^{\Gamma}(A)
> \text{ is mixing through order }r.
> \]

The proof is a literal finite-cylinder calculation. Every collision of two
coinduced coordinates lies in one \(H\)-transporter, and the coinduction
cocycle is a proper bijection from that transporter to \(H\). Conversely,
the coordinate indexed by \(H\in\Gamma/H\) is an exact factor of the
restricted \(H\)-action. There is no loss from negative times, infinite
index, or a choice of coset section.

Consequently, if

\[
\mathsf{AMM}(G):\quad
\text{every mixing p.m.p. }G\text{-action is mixing of all finite orders},
\]

then

\[
H\leq\Gamma\text{ and }\mathsf{AMM}(\Gamma)
\quad\Longrightarrow\quad \mathsf{AMM}(H).
\]

In particular, an automatic-all-orders theorem for any countable discrete
overgroup of \(H=\mathbb Z\), if it applies to arbitrary p.m.p. actions,
already implies the desired theorem for \(\mathbb Z\). Simplicity, high
transitivity, and free-product geometry do not bypass this inheritance.
Discrete Howe--Moore groups cannot contain an infinite cyclic subgroup at
all. Mozes's theorem for connected Lie groups is genuinely topological;
lattice induction has a null distinguished fiber and therefore does not
reflect the original lattice action.

This report proves these assertions from the conventions upward and records
explicit stresses. It does **not** prove that a mixing \(\mathbb Z\)-action
is mixing of all orders.

## 2. Conventions: escape and order

For a countable discrete group \(G\), write \(g_n\to\infty\) if, for every
finite \(K\subset G\), eventually \(g_n\notin K\). Let
\(R=(R^g)_{g\in G}\) be a left p.m.p. action, with \(R^{gh}=R^gR^h\).

The action is **mixing through order \(r\)** if, for every
\(2\leq k\leq r\), all bounded \(f_1,\ldots,f_k\), and all arrays
\(g_1(n),\ldots,g_k(n)\in G\) such that

\[
g_i(n)g_j(n)^{-1}\longrightarrow\infty
\qquad(i\ne j),                                      \tag{2.1}
\]

one has

\[
\int \prod_{i=1}^k f_i\circ R^{g_i(n)}\,d\mu
\longrightarrow \prod_{i=1}^k\int f_i\,d\mu .       \tag{2.2}
\]

The right-difference convention in (2.1) matches composition on the right:
invariance of \(\mu\) permits the common replacement \(g_i\mapsto g_iq\).
For \(H=\mathbb Z\), (2.1) is exactly
\(n_i(n)-n_j(n)\to\pm\infty\); no positivity or ordering of the times is
being assumed.

Using “through order” avoids a harmless convention issue about whether
“order \(r\)” includes lower orders. For \(\mathbb Z\), the usual
\(r\)-fold definition implies the lower cases by inserting constants and
extra separated times.

## 3. The standard countable coinduced action

Let

\[
C=\Gamma/H
\]

be the set of left cosets \(gH\), on which \(\Gamma\) acts on the left. Choose a
section

\[
s:C\longrightarrow\Gamma,\qquad s(c)H=c,\qquad s(H)=e.
\]

Define the cocycle

\[
\alpha(g,c)=s(c)^{-1}g\,s(g^{-1}c)\in H.             \tag{3.1}
\]

It satisfies the exact identity

\[
\alpha(gh,c)=\alpha(g,c)\alpha(h,g^{-1}c).           \tag{3.2}
\]

Indeed, the two section terms at \(g^{-1}c\) cancel. If \(A\) is an
\(H\)-action on \((X,\mu)\), put

\[
(Y,\nu)=(X^C,\mu^C)
\]

and define

\[
(S^g x)_c=A^{\alpha(g,c)}x_{g^{-1}c}.                \tag{3.3}
\]

Equation (3.2) gives \(S^{gh}=S^gS^h\). Each \(S^g\) is a permutation of
the coordinates followed by coordinatewise measure-preserving maps, hence
preserves \(\nu\).

### Standardness and section audit

Because \(\Gamma\) is countable, \(C\) is countable. A countable product of
standard probability spaces is standard modulo completion, so (3.3) is an
ordinary standard p.m.p. action whether \([\Gamma:H]\) is finite or infinite.

If \(s'(c)=s(c)\rho(c)\), where \(\rho(c)\in H\), then

\[
\alpha'(g,c)=\rho(c)^{-1}\alpha(g,c)\rho(g^{-1}c).
\]

The two coinduced actions are conjugate by the coordinatewise map

\[
(\Phi x)_c=A^{\rho(c)^{-1}}x_c.                      \tag{3.4}
\]

Thus none of the conclusions depends on the chosen section.

This countability is essential to the legal construction. For an
uncountable index set \(I\) and a nontrivial base event of probability
\(p\in(0,1)\), its copies in \(X^I\) form an uncountable family at fixed
symmetric-difference distance \(2p(1-p)\). The product measure algebra is
then nonseparable, hence not a standard probability space. No such product
is used here.

## 4. The exact two-cylinder criterion

Take finite \(E,F\subset C\) and tensor cylinders

\[
P(x)=\prod_{a\in E}p_a(x_a),\qquad
Q(x)=\prod_{b\in F}q_b(x_b).                         \tag{4.1}
\]

The support of \(Q\circ S^g\) is \(g^{-1}F\). Independence of product
coordinates gives the exact, finite formula

\[
\begin{aligned}
\int_Y P\,(Q\circ S^g)\,d\nu
={}&\prod_{\substack{a\in E\\ga\in F}}
 \int_X p_a(x)q_{ga}\!\left(A^{\alpha(g,ga)}x\right)d\mu(x)\\
&\times\prod_{\substack{a\in E\\ga\notin F}}\int p_a\,d\mu
 \prod_{\substack{b\in F\\g^{-1}b\notin E}}\int q_b\,d\mu . \tag{4.2}
\end{aligned}
\]

For fixed \(a,b\in C\), the collision condition \(ga=b\) is the transporter

\[
\operatorname{Trans}(a,b)
=\{g\in\Gamma:ga=b\}
=s(b)Hs(a)^{-1}.                                     \tag{4.3}
\]

On it,

\[
g\longmapsto \alpha(g,b)=s(b)^{-1}gs(a)             \tag{4.4}
\]

is a bijection onto \(H\), with inverse
\(h\mapsto s(b)hs(a)^{-1}\). It is proper for the discrete escape
structures: along the transporter,

\[
g_n\to\infty\text{ in }\Gamma
\quad\Longleftrightarrow\quad
\alpha(g_n,b)\to\infty\text{ in }H.                 \tag{4.5}
\]

There are only finitely many collision pairs in (4.2). Hence a mixing
\(H\)-action makes every colliding factor tend to the product of its means,
while noncolliding coordinates are already exactly independent. Conversely,
take the single coordinate \(H\in C\) and \(g=h\in H\); then

\[
h^{-1}H=H,\qquad \alpha(h,H)=h.                     \tag{4.6}
\]

Thus (4.2)--(4.6) are an exact cylinder criterion, not merely an estimate:

\[
S\text{ is twofold mixing}
\quad\Longleftrightarrow\quad
A\text{ is twofold mixing}.                          \tag{4.7}
\]

## 5. The all-order collision-partition formula

The same calculation retains every higher-order collision. Let

\[
P_i(x)=\prod_{a\in E_i}p_{i,a}(x_a),\qquad i=1,\ldots,k,       \tag{5.1}
\]

and choose \(g_1,\ldots,g_k\in\Gamma\). On the finite occurrence set

\[
\Omega=\{(i,a):1\leq i\leq k,\ a\in E_i\},
\]

put

\[
(i,a)\sim_g(j,b)
\quad\Longleftrightarrow\quad
g_i^{-1}a=g_j^{-1}b.                                 \tag{5.2}
\]

Write \(\mathcal P_g\) for the resulting partition. Product-coordinate
independence gives the exact identity

\[
\boxed{
\int_Y\prod_{i=1}^k P_i\circ S^{g_i}\,d\nu
=\prod_{B\in\mathcal P_g}
 \int_X\prod_{(i,a)\in B}
 p_{i,a}\circ A^{\alpha(g_i,a)}\,d\mu .}            \tag{5.3}
\]

A block contains at most one occurrence from each role \(i\), since
\(g_i^{-1}a=g_i^{-1}b\) forces \(a=b\).

Suppose \((i,a)\) and \((j,b)\) lie in one block. Then

\[
g_i g_j^{-1}b=a                                      \tag{5.4}
\]

and cancellation of the common section at the collided source coordinate
gives

\[
\alpha(g_i,a)\alpha(g_j,b)^{-1}
=s(a)^{-1}(g_i g_j^{-1})s(b)\in H.                  \tag{5.5}
\]

For fixed \(a,b\), the map

\[
q\in\{q:qb=a\}\longmapsto s(a)^{-1}qs(b)\in H       \tag{5.6}
\]

is again a proper bijection. Therefore, if all
\(g_i(n)g_j(n)^{-1}\to\infty\), every pair of \(H\)-times inside every
nonsingleton block of (5.3) separates in \(H\).

There are finitely many partitions of \(\Omega\). From any subsequence one
may take a further subsequence on which \(\mathcal P_g\) is fixed. Mixing
through order \(k\) of \(A\), applied separately to every block, turns the
right side of (5.3) into

\[
\prod_{i=1}^k\prod_{a\in E_i}\int_Xp_{i,a}\,d\mu
=\prod_{i=1}^k\int_YP_i\,d\nu .                     \tag{5.7}
\]

Every subsequence has the same further-subsequence limit, so the original
sequence converges. Tensor cylinders form a bounded dense algebra; bounded
conditional expectations onto finite-coordinate algebras and a telescoping
\(L^1\) estimate extend (5.7) to arbitrary bounded observables.

For the reverse implication, the coordinate projection

\[
\pi_H:Y\longrightarrow X,\qquad \pi_H(x)=x_H,       \tag{5.8}
\]

satisfies, for every \(h\in H\),

\[
\pi_H(S^h x)=A^h\pi_H(x).                            \tag{5.9}
\]

An escaping \(H\)-configuration is also escaping in \(\Gamma\), and (5.9)
identifies its correlations exactly. This proves the theorem in Section 1
for every finite \(r\).

For \(H=\mathbb Z\), write \(A^n=T^n\). Equations (5.3) and (5.5) allow
positive and negative cocycle integers, and (5.9) returns every arbitrary
signed scalar configuration of \(T\). There is no one-sided-time gap.

## 6. The subgroup-inheritance barrier

Assume \(\mathsf{AMM}(\Gamma)\), and let \(A\) be an arbitrary mixing p.m.p.
\(H\)-action. The theorem makes \(S=\operatorname{CoInd}_H^\Gamma(A)\) a
mixing \(\Gamma\)-action. The assumed group property makes \(S\) mixing of
all orders. Projection (5.9), or the reverse half of the theorem, makes
\(A\) mixing of all orders. Hence

\[
\boxed{\mathsf{AMM}(\Gamma)\Longrightarrow\mathsf{AMM}(H)
\quad\text{for every countable subgroup }H\leq\Gamma.} \tag{6.1}
\]

This is the exact hypothesis audit for an overgroup route. A theorem about
an overgroup helps only if all of the following hold:

1. the group is treated with its **discrete** escape structure;
2. the theorem covers **every** standard p.m.p. action, including the
   coinduced action (3.3);
3. its conclusion is ordinary multiple mixing for every pairwise escaping
   group configuration;
4. restriction to \(H\) uses the same notion of escape.

Under these hypotheses, the theorem already contains the \(H\)-problem by
(6.1). Each tempting positive theorem below drops at least one hypothesis.

## 7. Howe--Moore does not furnish a discrete overgroup

For a locally compact group, the Howe--Moore property says that every
matrix coefficient of every unitary representation without invariant
vectors vanishes at infinity. No countable discrete Howe--Moore group can
contain \(H\cong\mathbb Z\). This has a short representation-theoretic
proof.

Suppose first that \(H<\Gamma\) has infinite index. In the quasi-regular
representation on \(\ell^2(\Gamma/H)\), there is no nonzero invariant vector,
because a constant function on the infinite transitive set is not square
summable. But

\[
\langle \lambda(h)\delta_H,\delta_H\rangle=1
\qquad(h\in H),                                      \tag{7.1}
\]

which does not vanish as \(h\to\infty\).

If \(H<\Gamma\) is proper of finite index \(N\), use the invariant-vector
orthocomplement in \(\ell^2(\Gamma/H)\). The nonzero vector

\[
v=\delta_H-N^{-1}{\bf 1}                             \tag{7.2}
\]

is fixed by every \(h\in H\), so its coefficient is constantly
\(\lVert v\rVert^2\). This representation has no \(\Gamma\)-invariant
vector. Finally, if \(\Gamma=H\cong\mathbb Z\), any nontrivial
one-dimensional character has no invariant vector and has coefficients of
modulus one. These exhaust the possibilities.

Thus a discrete Howe--Moore hypothesis is impossible in the proposed setup,
before one even asks whether it implies higher mixing. The ordinary
Howe--Moore examples are nondiscrete locally compact groups: connected
simple real Lie groups with finite center, analogous simple groups over
non-Archimedean local fields, and certain highly transitive tree groups.
Their topology is doing essential work.

If a countable subgroup is dense in such a group \(G\), a sequence can
escape every finite subset of the discrete subgroup while converging to the
identity in \(G\). Restricting a mixing \(G\)-action therefore need not even
give a mixing action for the subgroup's discrete escape notion. If the
subgroup is a lattice, its embedding is proper and escape does agree, but
arbitrary lattice actions do not extend to \(G\); Section 8 records the exact
failure of induction as a reflection device.

## 8. Explicit Mozes/lattice-induction audit

### 8.1 What the Lie theorem actually supplies

In the formulation quoted by Björklund--Einsiedler--Gorodnik, Mozes's 1992
qualitative theorem assumes that \(G\) is a connected **Ad-proper** Lie
group: its center is finite and its image under
\(\operatorname{Ad}:G\to\operatorname{Aut}(\mathfrak g)\) is closed. For
every measure-preserving \(G\)-action, twofold mixing then implies mixing of
all orders. In particular this applies to connected semisimple Lie groups
with finite center. This is a theorem about escape in the Lie topology.
Modern quantitative multiple-mixing theorems impose additional spectral-gap
and regularity hypotheses to obtain rates; those quantitative hypotheses
must not be silently attributed to the qualitative 1992 assertion.

There are two natural attempts to import this theorem. Neither reflects an
arbitrary countable action.

### 8.2 Direct induction from an infinite cyclic subgroup

For a closed discrete cyclic \(H<G\) in the intended noncompact semisimple
groups, \(G/H\) has infinite invariant Haar measure: \(H\) is not a lattice.
The usual induced space

\[
G\times_H X\longrightarrow G/H                     \tag{8.1}
\]

therefore has no invariant probability measure obtained from Haar measure,
so Mozes's p.m.p. theorem does not apply.

Replacing (8.1) by a Bernoulli-style product over \(G/H\) is not a repair.
The index set is uncountable, the nontrivial product has nonseparable measure
algebra as noted in Section 3, and point evaluation/reindexing does not give
the required standard continuous p.m.p. \(G\)-action. This is precisely the
nonstandard-product route excluded in the problem statement.

### 8.3 Finite-covolume lattice induction: the null fiber

Now let \(\Lambda<G\) be a lattice and let \(A\) be a p.m.p.
\(\Lambda\)-action. The induced space

\[
Z=G\times_\Lambda X,\qquad
[g\lambda,x]=[g,A^\lambda x]                        \tag{8.2}
\]

does carry a probability measure over \(G/\Lambda\). Grant every favorable
analytic step: suppose the induced \(G\)-action is mixing, apply Mozes, and
obtain all-order mixing on \(Z\). The original \(X\) still does not follow
as a factor of the restricted \(\Lambda\)-action.

The tempting map is evaluation on

\[
\{[e,x]:x\in X\}=\text{the fiber over }e\Lambda.     \tag{8.3}
\]

But \(G/\Lambda\) is nonatomic, so (8.3) has measure zero. Measurable
functions on \(Z\) are defined only modulo null sets; restriction to (8.3)
is not a well-defined map on the probability algebra. There is no
positive-measure coordinate analogous to \(x_H\) in (5.8). This is the
exact point at which countable coinduction reflects and lattice induction
does not.

Choosing a measurable fundamental domain merely writes the restricted
\(\Lambda\)-action as a skew action over \(G/\Lambda\). Its lattice return
cocycle depends on the base point. If \(u=s(z)\) and
\(u'=s(\lambda z)\), its exact return element is
\(u'^{-1}\lambda u\in\Lambda\): a section-corrected moving conjugate, not
the fixed scalar \(\lambda\) uniformly in \(u\). Thus conjugation/return
distortion remains even before taking a limit.

One can average an \(X\)-observable over a neighborhood \(U\) of
\(e\Lambda\), but its \(L^p\) mass is proportional to \(m(U)\). To recover a
fiber correlation one must divide by a vanishing power of \(m(U)\), producing
unbounded densities. Mozes's mixing statement controls each **fixed**
bounded observable and gives no estimate uniform as
\(U\downarrow\{e\Lambda\}\) and the lattice tuple escapes. Interchanging
these two limits is exactly the missing assertion, not a consequence of
multiple mixing on \(Z\).

This is not a cosmetic concern. Section 9 gives mixing lattice actions that
are not threefold mixing. **No claim is made here that induction preserves
mixing for every such action.** Conditionally, whenever a particular induced
\(G\)-action is mixing, Mozes makes that ambient action all-order mixing;
there is no contradiction because the original lattice action cannot be
recovered from the null fiber of the ambient probability algebra.

## 9. Exact stresses for the proposed discrete classes

### 9.1 A reusable \(\mathbb Z^2\) seed

Let

\[
L=\{x\in\mathbb F_2^{\mathbb Z^2}:
x_v+x_{v+e_1}+x_{v+e_2}=0\text{ for all }v\}
\]

with Haar measure and the shift action of \(K=\mathbb Z^2\). This is the
classical Ledrappier action. It is twofold mixing but not threefold mixing.

For completeness, its character module is

\[
M=\mathbb F_2[u^{\pm1},v^{\pm1}]/(1+u+v).            \tag{9.1}
\]

Embedding (9.1) in \(\mathbb F_2(u)\) by \(v=1+u\), the equation between two
fixed nonzero characters at displacement \((a,b)\) has the form

\[
p(u,1+u)=u^a(1+u)^bq(u,1+u).                         \tag{9.2}
\]

The valuations at \(u\) and \(1+u\) determine \(a,b\), so (9.2) cannot hold
along an escaping sequence. Character density proves twofold mixing.
On the other hand, Frobenius gives

\[
(1+u+v)^{2^n}=1+u^{2^n}+v^{2^n}=0\quad\text{in }M.  \tag{9.3}
\]

Hence the three centered coordinate characters at
\(0,2^ne_1,2^ne_2\) have product identically one although all pairwise
differences escape.

By the theorem, every countable group \(\Gamma\) containing \(\mathbb Z^2\)
has a mixing, non-threefold-mixing action:

\[
\operatorname{CoInd}_{\mathbb Z^2}^{\Gamma}(L).      \tag{9.4}
\]

This single seed gives the following exact class audits.

### 9.2 Simplicity

The countable group \(\operatorname{PSL}_3(\mathbb Q)\) is simple and contains
\(\mathbb Z^2\). For example, the commuting classes of

\[
\operatorname{diag}(2,2^{-1},1),\qquad
\operatorname{diag}(1,3,3^{-1})                     \tag{9.5}
\]

generate \(\mathbb Z^2\). Coinduction (9.4) is a mixing action of this
countable simple group which is not threefold mixing. Abstract simplicity
therefore supplies no automatic-all-orders theorem for arbitrary actions.

### 9.3 High transitivity

Let \(\Omega=\mathbb Z^2\), let
\(\operatorname{Sym}_{\mathrm{fin}}(\Omega)\) be the countable group of
finitely supported permutations, and form

\[
\Gamma_{\mathrm{ht}}
=\operatorname{Sym}_{\mathrm{fin}}(\Omega)\rtimes\mathbb Z^2.             \tag{9.6}
\]

The natural action on \(\Omega\) is highly transitive because its finitary
subgroup maps any ordered finite tuple of distinct points to any other. The
group contains the translation \(\mathbb Z^2\), so (9.4) again refutes
automatic threefold mixing. High transitivity of some permutation action
says nothing sufficient about all p.m.p. actions.

### 9.4 Free products

The class of free products is disposed of by

\[
\Gamma=\mathbb Z^2*K.                               \tag{9.7}
\]

For any nontrivial countable \(K\), it contains the first factor, so (9.4)
applies. For the special free group \(F_2=\mathbb Z*\mathbb Z\), this stress
does not decide \(\mathsf{AMM}(F_2)\). But (6.1) shows exactly why a theorem
\(\mathsf{AMM}(F_2)\) would already imply \(\mathsf{AMM}(\mathbb Z)\). Free
product or nonamenable geometry alone is not an independent shortcut.

### 9.5 Higher-rank lattices versus their Lie ambient groups

\(\operatorname{SL}_3(\mathbb Z)\) contains the commuting unipotents

\[
I+E_{12},\qquad I+E_{13},                            \tag{9.8}
\]

which generate \(\mathbb Z^2\). Therefore it has the mixing non-threefold
action (9.4), even though its ambient connected semisimple Lie group lies in
the scope of Mozes's theorem. This gives an explicit checksum on Section 8:
ambient all-order mixing cannot reflect an arbitrary lattice action through
the zero-measure induction fiber.

### 9.6 Algebraic automatic-mixing theorems

The Schmidt--Ward theorem says, under its algebraic hypotheses (a
\(\mathbb Z^d\)-action by automorphisms of a compact connected
finite-dimensional abelian group), that mixing implies mixing of all orders.
This is a theorem about a restricted **class of actions**, not the group
\(\mathbb Z^d\). Connectedness is visible in the contrast with the
zero-dimensional Ledrappier system (9.1). The coinduced action (3.3) of an
arbitrary p.m.p. \(T\) is neither forced to be algebraic nor to have a
connected compact model, so such theorems do not accept the universal input
needed for (6.1).

The same audit applies to PID, singular-spectrum, rank-one, homogeneous, or
algebraic-number-theoretic multiple-mixing results: unless the hypothesis is
automatic for every countably coinduced action, it is an action-class theorem
rather than an overgroup transfer.

## 10. What remains usable

The route yields two reusable exact facts.

1. **Safe transfer.** Countable coinduction is a standard p.m.p.
   construction and preserves and reflects every finite mixing order. It
   can transport known failures from a subgroup to any countable overgroup.
2. **Sharp screening rule.** Any proposed group property implying
   all-order mixing for arbitrary discrete actions must descend to every
   subgroup. Thus a candidate overgroup containing \(\mathbb Z\) cannot be
   easier for purely group-theoretic reasons.

It also yields a sharp prohibition: locally compact induction, dense
restriction, uncountable Bernoulli products, and shrinking-fiber
normalizations change the category or lose exact reflection. None may be
inserted between Mozes's theorem and the original \(\mathbb Z\)-action
without a new uniform theorem that explicitly repairs the null-fiber and
conjugation-cocycle defects.

## 11. References and reproducibility

Background used here is ordinary named group-action theory, not a search for
the target Rokhlin problem.

- S. Mozes, *Mixing of all orders of Lie groups actions*, Inventiones
  Mathematicae **107** (1992), 235--241,
  [DOI 10.1007/BF01231889](https://doi.org/10.1007/BF01231889).
- M. Björklund, M. Einsiedler, and A. Gorodnik, *Quantitative multiple
  mixing*, [arXiv:1701.00945](https://arxiv.org/abs/1701.00945) (for a
  modern statement of the qualitative Mozes theorem and the separate
  quantitative hypotheses).
- C. Ciobotaru, *A unified proof of the Howe--Moore property*,
  [arXiv:1403.0223](https://arxiv.org/abs/1403.0223) (for the locally compact
  examples and topology).
- K. Schmidt and T. Ward, *Mixing automorphisms of compact groups and a
  theorem of Schlickewei*, Inventiones Mathematicae **111** (1993), 69--76.

The deterministic checker verify_r623_group_coinduction.py verifies the
cocycle, action law, section conjugacy, exact two- and three-cylinder
collision formulas on a nonnormal finite inclusion, the \(\mathbb Z^2\)
transporter arithmetic, the quasi-regular Howe--Moore obstructions, the
Ledrappier Frobenius relation, and the explicit commuting \(\mathbb Z^2\)
embeddings.

**Status:** exact countable transfer and candidate-class audit completed.
The result is a reduction/no-go for the proposed overgroup strategy, not an
order-drop theorem for \(\mathbb Z\).
