# R-629 — Markov information deletion, asymptotic couplings, and the deletion-core wall

**Status.** Completed independent audit of the proposed information-deletion
constructions. The report gives an exact single-kernel/coupling equivalence,
complete conditional-expectation and random-mask criteria, and sharp no-go
statements for stationary erasures and the two standard Rokhlin-tower
resamplings. It does **not** construct the required kernel for every mixing
automorphism and does not claim an unrestricted multiple-mixing theorem.

## 0. Verdict

Let \(T\) be an invertible mixing probability automorphism and use

\[
Uf=f\circ T^{-1}.
\]

The target of R-629 is a family of bistochastic Markov operators satisfying

\[
U^{-n}KU^n\longrightarrow I\quad\hbox{strongly},\qquad n\to+\infty,
\tag{0.1}
\]

whose common fixed space consists only of the constants. The shared-source
criterion of R-626, Theorem 3.1, says that such a family forces \(T\) to mix
of every finite order. Thus a universal construction for arbitrary mixing
\(T\) would settle the unrestricted Rokhlin multiple-mixing problem; it is
not a formal consequence of twofold mixing.

The exact conclusions of this audit are as follows.

1. **A family is equivalent to one reversible kernel.** On separable
   \(L^2\), any family satisfying the target can be reduced to a countable
   subfamily, symmetrized, made Hilbert-positive, and packed into one
   self-adjoint bistochastic Markov operator \(K\) such that (0.1) holds and
   \(\ker(K-I)=\mathbb C1\). Thus countability, adjoint closure, and the use
   of many deletion scales are not the missing issues.

2. **The coupling formulation is exact.** Such a \(K\) is equivalent to a
   symmetric self-coupling \(\rho\) of \(\mu\) for which

   \[
   \int |f(T^{-n}x)-f(T^{-n}y)|^2\,d\rho(x,y)\longrightarrow0
   \tag{0.2}
   \]

   for every \(f\in L^2(\mu)\), while every measurable set having zero
   \(\rho\)-boundary is null or conull. This is an ergodic backward
   asymptotic-diagonal graphing. For mixing \(T\), every non-diagonal part
   of such a coupling must be singular with respect to \(\mu\otimes\mu\).

3. **Conditional expectations have a complete criterion.** For a
   sub-\(\sigma\)-algebra \(\mathcal A\),

   \[
   U^{-n}E_{\mathcal A}U^n=E_{T^{-n}\mathcal A}.       \tag{0.3}
   \]

   Hence \(E_{\mathcal A}\) satisfies (0.1) exactly when the single
   translates \(T^{-n}\mathcal A\) asymptotically approximate every
   measurable set. A countable family works exactly when all its members
   are asymptotically full in this sense and their completed intersection is
   trivial.

4. **Random masks solve motion but expose an exact core.** For a countable
   generating name \(\mathcal P_k=T^k\mathcal P\), condition on all
   coordinates outside a random deletion set \(S\). If
   \(\Pr(j\in S)\to0\) as \(j\to+\infty\), the compressed kernel satisfies
   (0.1). Its fixed space is precisely the information measurable after
   almost every mask. Finite masks are a universal special case. In a
   Bernoulli coordinate generator, rare independent masks with positive
   inclusion probability at every site give only constants fixed. In a
   finite-entropy zero-entropy generator every mask bounded above deletes
   nothing. More sharply, for a finite-alphabet zero-entropy name, every
   independent-site mask whose retention probabilities are uniformly
   positive outside a finite set also deletes nothing, even when its
   forward deletion probabilities have divergent sum.

5. **Half-lines stop exactly at the tail.** The expectations onto
   \(\sigma(\mathcal P_k:k\ge j)\) satisfy (0.1), and their common fixed
   algebra is the future tail. They therefore give the desired kernels for
   a generator with trivial future tail, in particular in the usual
   \(K\)/Rokhlin--Sinai setting. For a zero-entropy finite generator every
   remote future and past half-line is the whole factor, so every one of
   these kernels is \(I\).

6. **The other proposed resamplings fail for exact reasons.** A stationary
   infinite erasure mask gives a kernel commuting with \(U\), and is
   homoclinic only if it is already \(I\). R-223/R-231 show that every
   finite-alphabet zero-entropy source is recovered from every positive
   stationary visible-erasure channel (and every nondegenerate binary
   symmetric channel), so the corresponding compressed posterior kernel is
   exactly \(I\), not an ergodic deletion. Monotone mask coupling extends
   this no-go to nonstationary independent masks with a global positive
   retention floor outside finitely many sites. A finite tower partition
   has conjugates tending strongly to the constants projection, not to
   \(I\). Resampling by moves between levels of one orbit is orbit-supported,
   and strong homoclinicity forces it to be \(I\). Letting the mask density,
   tower height, or kernel itself depend on \(n\) reverses the quantifiers
   in (0.1).

The remaining object is therefore genuinely singular and off-orbit on the
hostile zero-entropy mixing rank-one class. Within independent coordinate
masks, retention must additionally degenerate along the opposite
\((j\to-\infty)\) tail; correlated masks are not covered by the domination
argument. Constructing any surviving object with trivial fixed algebra
would be the missing all-orders-mixing mechanism itself.

---

## 1. Conventions and the exact imported criterion

All probability spaces are standard and all \(\sigma\)-algebras are
completed. A bistochastic Markov operator \(K\) on \(L^2(X,\mu)\) is a
positive contraction satisfying

\[
K1=K^*1=1.
\]

It has a kernel and a self-coupling

\[
Kf(x)=\int f(y)q(x,dy),\qquad
d\rho_K(x,y)=d\mu(x)q(x,dy),                          \tag{1.1}
\]

and both marginals of \(\rho_K\) are \(\mu\). Put

\[
\alpha_n(K)=U^{-n}KU^n.                               \tag{1.2}
\]

With this orientation, the coupling of \(\alpha_n(K)\) is

\[
\rho_{K,n}=(T^{-n}\times T^{-n})_*\rho_K.             \tag{1.3}
\]

Indeed, the source and sampled point in (1.1) are both moved by \(T^{-n}\).
This is the orientation used in R-626: its remote-factor error is

\[
\int |f(T^{-n}y)-f(T^{-n}x)|^2\,d\rho_K(x,y).         \tag{1.4}
\]

The only imported result is the following exact statement.

### Theorem 1.1 (R-626, Theorem 3.1: shared-source Markov criterion)

Suppose \(\mathcal K\) is an adjoint-closed family of bistochastic Markov
operators such that

\[
\alpha_n(K)\to I\quad\hbox{strongly for every }K\in\mathcal K,
\qquad
\bigcap_{K\in\mathcal K}\ker(K-I)=\mathbb C1.         \tag{1.5}
\]

Then \(T\) is mixing of every finite order.

The proof uses one coupling sample \((x,y)\) for all roles. The original
graph integral is written with all roles evaluated at \(y\); all remote
roles are telescoped from \(T^{-d_i}y\) to \(T^{-d_i}x\) by (1.4), leaving
\(K\) on the anchor. Adjoint closure and the common fixed-space condition
make the anchor conditional expectation constant. No identity of the form
\(K(fg)=K(f)K(g)\) is assumed.

The quantifiers that must be retained are

\[
\boxed{\quad K\text{ fixed},\ f\text{ fixed},\quad
       \lim_{n\to\infty}\|\alpha_n(K)f-f\|_2=0.\quad} \tag{1.6}
\]

A triangular assertion for \(K_n\), a Cesaro assertion, or convergence only
along mask-dependent times is not (1.6).

---

## 2. One kernel and one asymptotic coupling are enough

The first result removes inessential architecture from the target.

### Lemma 2.1 (energy, adjoints, and fixed edges)

Let \(K\) be bistochastic Markov with coupling \(\rho=\rho_K\). For every
\(f\in L^2(\mu)\),

\[
\mathcal E_K(f):=
\frac12\int|f(y)-f(x)|^2\,d\rho(x,y)
=\operatorname {Re}\langle(I-K)f,f\rangle,            \tag{2.1}
\]

and

\[
\|Kf-f\|_2^2\le2\mathcal E_K(f).                      \tag{2.2}
\]

Moreover,

\[
Kf=f
\quad\Longleftrightarrow\quad
f(x)=f(y)\quad\rho\text{-a.e.}
\quad\Longleftrightarrow\quad K^*f=f.                 \tag{2.3}
\]

Consequently \(\alpha_n(K)\to I\) strongly if and only if

\[
\int|f(T^{-n}y)-f(T^{-n}x)|^2\,d\rho(x,y)\to0
\quad(f\in L^2),                                      \tag{2.4}
\]

and this condition automatically holds for \(K^*\) as well.

#### Proof

Expanding the square in (2.1) uses the two marginal identities. Inequality
(2.2) follows from \(\|Kf\|_2\le\|f\|_2\). If \(Kf=f\), equality in the
conditional Jensen inequality gives \(f(y)=f(x)\) on the coupling; reversing
the two coordinates then gives \(K^*f=f\). The converse is immediate.
Apply (2.1)--(2.2) to \(\alpha_n(K)\), whose coupling is (1.3). \(\square\)

Thus adjoint closure can always be added without a second convergence
argument. More generally, for contractions \(C_n\),

\[
C_n\to I\text{ weakly}\quad\Longrightarrow\quad C_n\to I\text{ strongly},
\tag{2.5}
\]

because
\(\|C_nf-f\|^2\le2\|f\|^2-2\operatorname {Re}\langle C_nf,f\rangle\).

### Theorem 2.2 (countable reduction and positive reversible packing)

The following are equivalent.

1. There is an arbitrary adjoint-closed family \(\mathcal K\) satisfying
   (1.5).
2. There is a countable family of self-adjoint Hilbert-positive Markov
   contractions \((S_j)_{j\ge1}\) satisfying (1.5).
3. There is one bistochastic Markov operator \(S\) such that

   \[
   0\le S=S^*\le I,\qquad
   \alpha_n(S)\to I\text{ strongly},\qquad
   \ker(S-I)=\mathbb C1.                              \tag{2.6}
   \]

More explicitly, after selecting a countable subfamily \(K_j\), choose any
\(p_j>0\) with \(\sum_jp_j=1\) and set

\[
S_j=\frac{2I+K_j+K_j^*}{4},\qquad
S=\sum_{j\ge1}p_jS_j.                                 \tag{2.7}
\]

Then \(S\) has all the properties in (2.6).

#### Proof

For closed subspaces \(M_i=\ker(K_i-I)\) of the separable Hilbert space,

\[
\left(\bigcap_iM_i\right)^\perp
=\overline{\operatorname {span}}\bigcup_iM_i^\perp.  \tag{2.8}
\]

Choose a countable dense set on the left and approximate it by finite sums
from the right. Only countably many indices occur, and their fixed-space
intersection is still \(\mathbb C1\).

Lemma 2.1 shows that \(S_j\) is homoclinic and
\(\ker(S_j-I)=M_j\). Since \(K_j\) is a contraction,

\[
0\le \frac12I+\frac12\operatorname {Re}K_j\le I,
\]

so \(S_j\) is Hilbert-positive as well as order-positive Markov. The series
in (2.7) converges in operator norm. For fixed \(f\), truncate it: the
finite head converges under \(\alpha_n\), while the tail is bounded by
\(2\|f\|_2\sum_{j>J}p_j\). Finally,

\[
\langle(I-S)f,f\rangle
=\sum_jp_j\langle(I-S_j)f,f\rangle.                   \tag{2.9}
\]

All terms are nonnegative, so \(Sf=f\) exactly when every \(S_jf=f\).
This proves (3). The converse is the singleton family. \(\square\)

This theorem rules out a possible countability or synchronization escape:
one fixed reversible Markov step already contains the whole target. Writing
\(D=I-S\), the problem is equivalently to find one bounded Markov Dirichlet
form with

\[
\ker D=\mathbb C1,\qquad \|D\,U^nf\|_2\to0
\quad(f\in L^2).                                      \tag{2.10}
\]

### Theorem 2.3 (asymptotic-diagonal graphing equivalence)

Fix a countable Boolean algebra \((C_r)_{r\ge1}\) dense in the measure
algebra and put

\[
d_0(x,y)=\sum_{r\ge1}2^{-r}
    |1_{C_r}(x)-1_{C_r}(y)|.                          \tag{2.11}
\]

The property in Theorem 2.2 is equivalent to the existence of a symmetric
self-coupling \(\rho\) of \(\mu\) such that

\[
\int d_0(T^{-n}x,T^{-n}y)\,d\rho(x,y)\to0,            \tag{2.12}
\]

and

\[
\rho(A\times A^c)+\rho(A^c\times A)=0
\quad\Longrightarrow\quad \mu(A)\in\{0,1\}            \tag{2.13}
\]

for every measurable \(A\).

#### Proof

Take the coupling of the self-adjoint operator in Theorem 2.2. Symmetry is
equivalent to self-adjointness. Lemma 2.1 gives convergence of every term
in (2.11), and dominated convergence gives (2.12). Conversely, (2.12)
gives the indicator version of (2.4) on the dense Boolean algebra. Measure-
algebra approximation and the two marginal identities extend it to every
measurable set and then every \(L^2\) function. Condition (2.13) is exactly
the indicator form of \(\ker(K-I)=\mathbb C1\), by (2.3). \(\square\)

The phrase *tail-phase coupling* will mean such a coupling before condition
(2.13) is imposed: the two samples share enough phase information that
their backward images become indistinguishable. The obstruction is the
exact phase algebra consisting of the zero-boundary sets in (2.13).

### Proposition 2.4 (mixing excludes diffuse resampling mass)

Assume \(T\) is nontrivial and mixing. If \(K\) satisfies (0.1), then the
Lebesgue decomposition of \(\rho_K\) with respect to
\(\mu\otimes\mu\) has zero absolutely continuous part.

#### Proof

The product transformation \(T\times T\) is mixing. If a positive
subcoupling has density \(r\in L^1(\mu^2)\) and mass \(a>0\), its translates
under \(T^{-n}\times T^{-n}\) converge weakly to \(a\mu^2\), first for
bounded densities and then by \(L^1\) approximation. Homoclinicity and
Lemma 2.1 force the full coupling translates to converge to the diagonal
coupling. Positivity would then make the diagonal coupling dominate
\(a\mu^2\). For \(0<\mu(A)<1\), this is impossible on
\(A\times A^c\). Hence \(a=0\). \(\square\)

In particular, global independent refreshment and finite-atom resampling
have the wrong coupling type. Successful information deletion on a
nonatomic mixing system must be singular.

### Proposition 2.5 (factor compression and the zero-entropy reduction)

Let \(\mathcal C\) be a \(T\)-invariant factor, let \(P_{\mathcal C}\) be
conditional expectation, and suppose \(K\) satisfies (2.6). On
\(L^2(\mathcal C)\) define

\[
K_{\mathcal C}=P_{\mathcal C}K\big|_{L^2(\mathcal C)}. \tag{2.14}
\]

Then \(K_{\mathcal C}\) is bistochastic Markov,

\[
U^{-n}K_{\mathcal C}U^n\to I\text{ strongly},\qquad
\ker(K_{\mathcal C}-I)=\mathbb C1.                    \tag{2.15}
\]

Indeed, \(P_{\mathcal C}\) commutes with \(U\). If
\(P_{\mathcal C}Kh=h\) for \(h\in L^2(\mathcal C)\), then

\[
\|h\|=\|P_{\mathcal C}Kh\|\le\|Kh\|\le\|h\|.
\]

Equality for the orthogonal projection forces \(Kh=h\), proving the fixed-
space statement. Thus any global solution compresses to every factor, in
particular to the zero-entropy Pinsker factor. The relative positive-entropy
part cannot hide the hard case.

### Proposition 2.6 (spectral and compactness no-go)

Assume \(T\) is mixing and \(S\) satisfies (2.6). For every nonzero centered
\(f\), the sequence \(U^nf/\|f\|_2\) is weakly null and

\[
\|(I-S)U^nf\|_2\to0.                                  \tag{2.16}
\]

Hence \(1\) belongs to the essential spectrum of
\(S|_{L^2_0}\); \(S\) has no centered spectral gap and is not compact.
There is also no nonidentity Markov operator on a diffuse probability space
for which \(I-K\) is compact.

For the last assertion, replace \(K\) by
\(L=(K+K^*)/2\). Then \(A=I-L\) is positive compact. For the symmetric
coupling of \(L\), let
\(\delta f(x,y)=f(x)-f(y)\). One has \(\delta^*\delta=2A\), so
\(\delta\) is compact. Choose diffuse unimodular functions
\(u_m\to0\) weak-* in \(L^\infty\). For bounded \(f\), both \(u_m\) and
\(fu_m\) are weakly null in \(L^2\), hence
\(\delta u_m,\delta(fu_m)\to0\) in norm. The identity

\[
\delta(fu_m)=f(x)\delta u_m+u_m(y)\delta f             \tag{2.17}
\]

forces \(\|\delta f\|_2=0\). Thus \(A=0\), and (2.2) gives \(K=I\).
Compact approximation cannot supply the needed singular tail coupling.

---

## 3. Conditional expectations: the exact subalgebra theorem

Let \(\mathcal A\subseteq\mathcal B\) be a completed sub-\(\sigma\)-algebra
and \(E_{\mathcal A}\) its conditional expectation.

### Proposition 3.1 (orientation and asymptotic fullness)

For every integer \(n\),

\[
U^{-n}E_{\mathcal A}U^n=E_{T^{-n}\mathcal A}.         \tag{3.1}
\]

The following are equivalent.

1. \(U^{-n}E_{\mathcal A}U^n\to I\) strongly.
2. For every \(f\in L^2\),

   \[
   \|f-E_{T^{-n}\mathcal A}f\|_2\to0.                 \tag{3.2}
   \]

3. For every measurable \(B\),

   \[
   \inf_{C\in T^{-n}\mathcal A}\mu(B\mathbin\triangle C)
      \to0.                                           \tag{3.3}
   \]

4. For every finite measurable partition \(\beta\),

   \[
   H_\mu(\beta\mid T^{-n}\mathcal A)\to0.             \tag{3.4}
   \]

5. The relatively independent self-joinings over
   \(T^{-n}\mathcal A\) converge to the diagonal joining.

If

\[
e_{\mathcal A}(B)=\|1_B-E_{\mathcal A}1_B\|_2^2,
\qquad
d_{\mathcal A}(B)=\inf_{C\in\mathcal A}
                     \mu(B\mathbin\triangle C),        \tag{3.5}
\]

then the useful quantitative comparison is

\[
e_{\mathcal A}(B)\le d_{\mathcal A}(B)
\le2e_{\mathcal A}(B).                                \tag{3.6}
\]

#### Proof

The left side of (3.1) is the orthogonal projection onto
\(U^{-n}L^2(\mathcal A)=L^2(T^{-n}\mathcal A)\). This proves
(3.1)--(3.2). Condition on \(\mathcal A\) and write
\(p=E_{\mathcal A}1_B\). The best \(\mathcal A\)-measurable set is
\(\{p\ge1/2\}\), so

\[
e_{\mathcal A}(B)=\int p(1-p),\qquad
d_{\mathcal A}(B)=\int\min(p,1-p).
\]

Pointwise, \(p(1-p)\le\min(p,1-p)\le2p(1-p)\), which gives
(3.3) and (3.6). For a finite partition, vanishing conditional entropy is
equivalent to convergence in probability of every atom to a
\(T^{-n}\mathcal A\)-measurable classifier; (3.6), summed over atoms, gives
(3.4). Formula (2.1) for the relative-independent joining gives (5).
\(\square\)

The join condition
\(\bigvee_{n\ge N}T^{-n}\mathcal A=\mathcal B\) for every \(N\) is not by
itself sufficient: (3.2) asks for approximation by each single translated
algebra, not by their join. Monotonicity makes the distinction disappear
for the half-lines in Section 5.

### Theorem 3.2 (complete conditional-expectation criterion)

Let \((\mathcal A_j)_{j\ge1}\) be completed subalgebras and let \(p_j>0\),
\(\sum_jp_j=1\). Define

\[
K=\sum_{j\ge1}p_jE_{\mathcal A_j}.                    \tag{3.7}
\]

Then

\[
\alpha_n(K)\to I\text{ strongly}
\quad\Longleftrightarrow\quad
E_{T^{-n}\mathcal A_j}\to I\text{ strongly for every }j, \tag{3.8}
\]

and

\[
\ker(K-I)=L^2\!\left(\bigcap_{j\ge1}\mathcal A_j\right). \tag{3.9}
\]

Here the intersection is completed modulo null sets. Consequently a
conditional-expectation solution to R-629 exists exactly when there is a
countable family of asymptotically full translates whose common algebra is
trivial.

#### Proof

For every \(f\),

\[
\langle(I-\alpha_n(K))f,f\rangle
=\sum_jp_j\|f-E_{T^{-n}\mathcal A_j}f\|_2^2.          \tag{3.10}
\]

If the left side tends to zero, every fixed positive summand does; the
converse follows by truncating the probability sum. The same nonnegative
identity at \(n=0\) gives (3.9). \(\square\)

A single conditional expectation cannot solve R-629: if its fixed space is
the constants then it is \(\Theta\), and all its conjugates remain
\(\Theta\). A mixture is useful only because the component fixed algebras
can have trivial intersection.

---

## 4. Coordinate deletions and random masks

Let \(\mathcal P\) be a countable generating partition and put

\[
\mathcal P_k=T^k\mathcal P,\qquad
\mathcal A_S=\bigvee_{k\notin S}\mathcal P_k
\quad(S\subseteq\mathbb Z).                            \tag{4.1}
\]

Here \(S\) is the set of **deleted** sites. The exact orientation is

\[
T^{-n}\mathcal A_S=\mathcal A_{S-n},\qquad
U^{-n}E_{\mathcal A_S}U^n=E_{\mathcal A_{S-n}}.       \tag{4.2}
\]

### Proposition 4.1 (every fixed finite mask is homoclinic)

For every finite \(F\subset\mathbb Z\),

\[
K_F=E_{\mathcal A_F},\qquad
U^{-n}K_FU^n=E_{\mathcal A_{F-n}}\longrightarrow I
\quad\hbox{strongly}.                                 \tag{4.3}
\]

No entropy or mixing hypothesis is used.

#### Proof

If \(g\) is measurable with respect to
\(\bigvee_{k\in G}\mathcal P_k\) for finite \(G\), then the operator in
(4.3) fixes \(g\) whenever \((F-n)\cap G=\varnothing\), hence for all large
\(n\). Such finite-cylinder functions are dense. Conditional expectations
are contractions, so for a cylinder approximation \(g\),

\[
\|E_{\mathcal A_{F-n}}f-f\|_2\le2\|f-g\|_2.           \tag{4.4}
\]

This proves strong convergence without a rate. \(\square\)

The coupling of \(K_F\) samples two conditionally independent points given
all coordinates outside \(F\). For an iid process this literally keeps the
outside coordinates and independently resamples \(F\); for a constrained
process the conditional law, not the one-coordinate marginal, is required
to preserve \(\mu\).

### Theorem 4.2 (general random-mask ledger)

Let \(\nu\) be a probability law on subsets \(S\subseteq\mathbb Z\). On the
source-mask product, condition on the mask and all undeleted coordinates,
then compress this conditional expectation back to the source. Equivalently
write

\[
K_\nu=\int E_{\mathcal A_S}\,d\nu(S).                 \tag{4.5}
\]

This is a self-adjoint bistochastic Markov operator and

\[
\langle(I-K_\nu)f,f\rangle
=\int\|f-E_{\mathcal A_S}f\|_2^2\,d\nu(S).            \tag{4.6}
\]

Consequently

\[
\ker(K_\nu-I)=
\{f:f\in L^2(\mathcal A_S)\text{ for }\nu\text{-a.e. }S\}. \tag{4.7}
\]

Put

\[
a_j=\nu\{S:j\in S\}.                                  \tag{4.8}
\]

If

\[
a_j\longrightarrow0\qquad(j\to+\infty),              \tag{4.9}
\]

then \(K_\nu\) satisfies (0.1). More quantitatively, for
\(g\in L^2(\bigvee_{k\in G}\mathcal P_k)\) and finite \(G\),

\[
\|\alpha_n(K_\nu)g-g\|_2
\le\|g\|_2\,\nu\{S:S\cap(G+n)\ne\varnothing\}
\le\|g\|_2\sum_{k\in G}a_{n+k}.                       \tag{4.10}
\]

#### Proof

Condition (4.6) follows by decomposing the conditional expectation over the
mask fibres. It gives (4.7). If \(S\cap(G+n)=\varnothing\), then
\((S-n)\cap G=\varnothing\), so \(E_{\mathcal A_{S-n}}g=g\). Integrate the
contraction bound over the exceptional masks and use the union bound. Then
(4.9), cylinder density, and (4.4) give strong convergence. \(\square\)

Finite masks are the universal special case: if \(S\) is finite almost
surely, the first probability in (4.10) tends to zero by dominated
convergence, even without using the marginal bound. A full-support law on
singletons has fixed algebra

\[
\mathcal D_1(\mathcal P)=
\bigcap_{j\in\mathbb Z}\mathcal A_{\{j\}},             \tag{4.11}
\]

and a full-support law on all finite subsets has fixed algebra

\[
\mathcal D_{\rm fin}(\mathcal P)=
\bigcap_{F\Subset\mathbb Z}\mathcal A_F.              \tag{4.12}
\]

These are the leave-one deletion core and the outside-finite-sets, or
double-tail, core. Both contain the future tail of the name.

### Proposition 4.3 (Bernoulli success model)

Let \(T\) be the shift on \((A^{\mathbb Z},\kappa^{\mathbb Z})\), with
\(\kappa\) non-Dirac, and let \(\mathcal P_k\) be the coordinate
partitions. If every site has a positive chance of deletion, while (4.9)
holds, then independent site inclusions give a kernel satisfying (2.6).

In the fair-sign case, take independent inclusions with probabilities
\(0<a_j<1\). For every finite Walsh character
\(\chi_F=\prod_{k\in F}x_k\),

\[
K_\nu\chi_F=\prod_{j\in F}(1-a_j)\chi_F,\qquad
\alpha_n(K_\nu)\chi_F=
\prod_{k\in F}(1-a_{n+k})\chi_F.                      \tag{4.13}
\]

The second multiplier tends to \(1\) under (4.9). The first equals \(1\)
only for the empty Walsh set because every \(a_j>0\). Finite Walsh
characters are dense, so constants are the only fixed vectors.

The single-site mixture with weights \(p_j>0\), \(\sum_jp_j=1\), is the
finite-mask special case:

\[
K\chi_F=\left(1-\sum_{j\in F}p_j\right)\chi_F,\qquad
\alpha_n(K)\chi_F=
\left(1-\sum_{k\in F}p_{n+k}\right)\chi_F.            \tag{4.14}
\]

This is a completely explicit shared-source Markov-homoclinic model.

### Proposition 4.4 (redundant generators can erase nothing)

On the fair Bernoulli shift let

\[
Q_j=(x_j,x_{j+1}).                                    \tag{4.15}
\]

The \(Q\)-name is a finite generating name, but

\[
\sigma(Q_k:k\ne j)=\mathcal B\quad\hbox{for every }j. \tag{4.16}
\]

Indeed, \(x_j\) is visible in \(Q_{j-1}\), \(x_{j+1}\) is visible in
\(Q_{j+1}\), and every other coordinate is directly visible away from the
hole. Hence every leave-one-\(Q\)-site kernel is \(I\), even though the
same system with its one-coordinate generator satisfies Proposition 4.3.
Triviality of a deletion core must be proved for the chosen generator; it
is not implied by Bernoullicity or positive entropy alone.

### Theorem 4.5 (zero-entropy finite-deletion collapse)

Suppose \(H_\mu(\mathcal P)<\infty\), \(\mathcal P\) generates, and
\(h_\mu(T)=0\). Then for every deletion set \(S\) bounded above,

\[
\mathcal A_S=\mathcal B,\qquad E_{\mathcal A_S}=I.    \tag{4.17}
\]

Consequently every finite-mask kernel, every leave-one-site-out heat bath,
and every random-mask kernel supported on bounded-above sets equals \(I\).

#### Proof

Entropy zero for \(T^{-1}\) gives

\[
H\!\left(\mathcal P_j\mid\bigvee_{k>j}\mathcal P_k\right)=0
\quad(j\in\mathbb Z).                                 \tag{4.18}
\]

If \(S\) is bounded above, the undeleted algebra contains a future
half-line. Starting immediately to the left of that half-line and recursing
backwards with (4.18) recovers every deleted coordinate. Since the full
name generates, (4.17) follows. \(\square\)

The same conclusion for a finite \(S\) also follows by forward recovery
from the past. In particular, for every finite-entropy zero-entropy
generator,

\[
\mathcal D_1(\mathcal P)=
\mathcal D_{\rm fin}(\mathcal P)=\mathcal B.          \tag{4.19}
\]

This applies to finite generators of mixing rank-one zero-entropy
automorphisms. It is an exact algebraic collapse, not a slow-prediction
estimate.

### Corollary 4.6 (first necessary rare-mask conditions at zero entropy)

Under the hypotheses of Theorem 4.5, if

\[
\sum_{j\ge0}a_j<\infty,                               \tag{4.20}
\]

then Borel--Cantelli makes \(S\) bounded above almost surely, and
\(K_\nu=I\). Thus a nontrivial random-erasure attempt must at least satisfy

\[
a_j\to0,\qquad \sum_{j\ge0}a_j=\infty,                \tag{4.21}
\]

and put mass one on deletion sets unbounded above. Independent inclusions
with (4.21) do so by the second Borel--Cantelli lemma. Whether the exact
random-erasure core (4.7) is trivial is not settled by (4.21) alone.

### Proposition 4.7 (iid-retention domination deletes nothing)

Suppose \(\mathcal P\) is a finite generating partition and
\(h_\mu(T)=0\). For a retained set \(L\subseteq\mathbb Z\), write

\[
\mathcal R_L=\bigvee_{j\in L}\mathcal P_j.
\]

Fix a finite \(F\subset\mathbb Z\) and \(0<p<1\). Let
\(\lambda_{p,F}\) be the law of a retained set \(L\) having no points in
\(F\) and independent Bernoulli-\(p\) inclusions off \(F\). Let \(O\) be
another random retained set, independent of the source. Assume the exact
stochastic-domination hypothesis

\[
\lambda_{p,F}\preccurlyeq\mathcal L(O):
\quad\text{there is a coupling with }L\subseteq O
\text{ almost surely}.                                  \tag{4.22}
\]

Then

\[
\mathcal R_O=\mathcal B\quad\text{for almost every }O.   \tag{4.23}
\]

Consequently, if \(O=S^c\) is the retained set in Theorem 4.2, then

\[
\mathcal A_S=\mathcal B\quad\text{for \(\nu\)-a.e. }S,
\qquad K_\nu=I.                                         \tag{4.24}
\]

#### Proof

R-231 Theorem 2A.2, equivalently its mask-fibre formulation (6.3), says
that for an iid Bernoulli-\(p\) retained set \(L_0\),

\[
\mathcal R_{L_0}=\mathcal B
\quad\text{modulo \(\mu\), for almost every }L_0.        \tag{4.25}
\]

The event \(L_0\cap F=\varnothing\) has probability
\((1-p)^{|F|}>0\). Conditioning on it preserves the conull statement
(4.25), and its conditional law is exactly \(\lambda_{p,F}\).

Take the domination coupling (4.22) independently of the source. For almost
every coupled pair,

\[
\mathcal B=\mathcal R_L\subseteq\mathcal R_O
            \subseteq\mathcal B\quad\text{modulo \(\mu\)}. \tag{4.26}
\]

Here is the completion/Fubini detail. Choose a countable algebra generating
\(\mathcal B\) modulo \(\mu\). For each of its events \(C\), (4.25) gives
\(E(1_C\mid\mathcal R_L)=1_C\) on a conull set of source-mask pairs.
Because \(\mathcal R_L\subseteq\mathcal R_O\), the same identity holds with
\(\mathcal R_O\). Fubini, followed by the countable intersection over
\(C\), gives it for almost every \(O\); monotone closure and completion
then give (4.23). Taking \(O=S^c\) proves (4.24), and (4.5) gives
\(K_\nu=I\). \(\square\)

The finite exceptional set is harmless precisely because conditioning the
iid recovery mask to avoid it costs only the positive probability
\((1-p)^{|F|}\).

### Corollary 4.8 (uniformly positive independent retention collapses)

Let the site deletions be independent, with probabilities \(a_j\), and put

\[
b_j=1-a_j=\Pr(j\notin S).                              \tag{4.27}
\]

If there are a finite \(F\subset\mathbb Z\) and a number \(\beta>0\) such
that

\[
b_j\ge\beta\qquad(j\notin F),                           \tag{4.28}
\]

then \(\mathcal A_S=\mathcal B\) for \(\nu\)-almost every \(S\), and
\(K_\nu=I\).

Indeed, choose \(0<p<\min(1,\beta)\) and independent uniforms \(U_j\).
The coupling

\[
L_j=\mathbf1_{\{j\notin F\}}\mathbf1_{\{U_j\le p\}},
\qquad
O_j=\mathbf1_{\{U_j\le b_j\}}                           \tag{4.29}
\]

has \(L\sim\lambda_{p,F}\), gives \(O\) the target independent-retention
law, and has \(L\subseteq O\). Proposition 4.7 applies.

### Corollary 4.9 (correct independent-mask frontier)

Under the homoclinic condition \(a_j\to0\) as \(j\to+\infty\), one has
\(b_j\to1\) in that direction. Hence an independent mask which escapes
Corollary 4.8 must satisfy

\[
\liminf_{j\to-\infty} b_j=0.                            \tag{4.30}
\]

Indeed, if the negative-tail liminf were positive, both tails would have a
common positive retention floor; putting the finite middle interval into
\(F\) would give (4.28).

Thus (4.21) is necessary but not sufficient even to define a live
independent candidate: retention must also degenerate along a sequence in
the opposite tail. For example, one may delete every negative site and use
rare nonsummable deletions on the positive half-line. This example is only
a surviving regime, not a proof that its random core is trivial or that its
kernel is nonidentity.

Correlated mask laws need not stochastically dominate an iid retained field
from their one-site marginals alone. Their cores, and the independent
negative-tail-degenerate core in (4.30), remain the exact coordinate gaps;
zero entropy and mixing provide no uniform reconstruction rate that settles
either one.

---

## 5. Half-lines, deterministic sparse sets, and stationary erasure

### Theorem 5.1 (one-sided kernels are exactly tail kernels)

For \(j\in\mathbb Z\), put

\[
\mathcal A_j^+=\bigvee_{k\ge j}\mathcal P_k,\qquad
K_j^+=E_{\mathcal A_j^+},\qquad
\mathcal T_{\mathcal P}^+=\bigcap_{j\in\mathbb Z}\mathcal A_j^+. \tag{5.1}
\]

Then

\[
\alpha_n(K_j^+)=E_{\mathcal A_{j-n}^+}\to I
\quad\hbox{strongly},                                 \tag{5.2}
\]

and, for any positive probability weights \(p_j\),

\[
K^+=\sum_jp_jK_j^+,\qquad
\ker(K^+-I)=L^2(\mathcal T_{\mathcal P}^+).            \tag{5.3}
\]

The first assertion is the increasing martingale theorem because
\(\mathcal A_{j-n}^+\uparrow\mathcal B\). Thus this construction solves
R-629 exactly when the chosen future tail is trivial. For a finite
generating partition, the Rokhlin--Sinai tail theorem identifies the
invariant one-sided tail with the corresponding Pinsker tail, up to time
orientation. In particular, the standard \(K\)-generator case is positive.

At zero entropy, (4.18) and its time reverse give

\[
\bigvee_{k\ge j}\mathcal P_k
=\bigvee_{k\le j}\mathcal P_k=\mathcal B
\quad(j\in\mathbb Z).                                 \tag{5.4}
\]

Hence every half-line kernel is \(I\), and the common tail is all of
\(\mathcal B\).

### Proposition 5.2 (exact sparse-set criterion and Bernoulli necessity)

For an arbitrary deterministic deletion set \(S\subseteq\mathbb Z\),

\[
E_{\mathcal A_S}\text{ satisfies (0.1)}
\quad\Longleftrightarrow\quad
\|f-E_{\mathcal A_{S-n}}f\|_2\to0
\quad(f\in L^2).                                      \tag{5.5}
\]

If \(S\) is bounded above, then (5.5) holds for every generating process.
For a nontrivial Bernoulli coordinate process, the converse holds.

#### Proof

Only the converse needs comment. If arbitrarily large \(n\in S\), take a
nonzero centered function \(f=f(x_0)\). At each such \(n\), coordinate zero
belongs to \(S-n\) and is independent of all retained coordinates, so

\[
E_{\mathcal A_{S-n}}f=0,\qquad
\|f-E_{\mathcal A_{S-n}}f\|_2=\|f\|_2.                \tag{5.6}
\]

Thus ordinary convergence fails. \(\square\)

A fixed deterministic sparse deletion set unbounded in the homoclinic
direction already fails on Bernoulli. Random rare masks differ because
their probability of hitting any fixed translated cylinder tends to zero,
as in (4.10).

### Proposition 5.3 (stationary randomized erasure commutes)

Let the random mask law in Theorem 4.2 be shift invariant. Then

\[
K_\nu U=UK_\nu.                                       \tag{5.7}
\]

Consequently

\[
\alpha_n(K_\nu)=K_\nu\quad\hbox{for every }n,\qquad
\alpha_n(K_\nu)\to I\text{ strongly}
\Longleftrightarrow K_\nu=I.                          \tag{5.8}
\]

Shift covariance of the observation channel and stationarity of the mask
give (5.7). This covers iid Bernoulli masks at every fixed positive density
and nested visible-erasure fields. On a Bernoulli source \(K_\nu\) is a
genuine nonidentity stationary noise operator and fails (0.1).

The zero-entropy endpoint is stronger and universal. R-223 Theorem 2.1 and
R-231 Theorems 2A.2 and 2A.4 state:

> Every stationary finite-alphabet zero-entropy process is recovered
> measurably from every iid visible-erasure output with positive retention.
> Every stationary zero-entropy sign process is recovered from every
> nondegenerate binary symmetric channel.

For visible erasure, take two conditionally independent posterior source
paths \(X',X''\) over one output. Their joint process has zero entropy and is
independent of the iid mask. On a retained site visibility forces
\(X'_0=X''_0\); independence and positive retention force this equality
unconditionally, and stationarity makes the two paths equal. Thus the
posterior is Dirac. The BSC proof applies the same square to
\(D=X'X''\) and the iid channel noise; nonzero attenuation forces \(D=1\).
Consequently the compressed posterior kernel of either stationary channel
is \(I\) on every finite-alphabet zero-entropy source. Stationary full-
channel recovery is therefore the opposite of the needed ergodic deletion.

The singular spectral decoder is a concrete linear realization, not the
reason for the universal theorem. Take a fair sign process \(X_j\), an
independent Bernoulli-\(\delta\) retention mask \(M_j\), and the visible scalar

\[
Z_j=M_jX_j=\delta X_j+W_j.                             \tag{5.9}
\]

The noise \(W\) has Lebesgue spectral type and is orthogonal to a source
with singular maximal spectral type. The singular spectral projection of
the observed path recovers \(\delta X_0\), hence the whole generating path.
Classical mixing rank-one singular-spectrum models realize this linear
stress. Zero-entropy systems with Lebesgue spectrum still recover by the
nonlinear posterior-square theorem, so no spectral hypothesis belongs in
the recovery statement.

The stationary proof alone does not treat a nonstationary mask, but its
conull iid-mask decoder can be coupled monotonically into a larger observed
set. Proposition 4.7 therefore closes every mask law which stochastically
dominates a positive-density iid retained field, including all independent
masks with retention uniformly positive outside a finite set. When
\(a_j\to0\) with \(\sum_{j\ge0}a_j=\infty\), a genuinely remaining
independent candidate must have retention degenerating along the negative
tail as in (4.30). Correlated masks not satisfying the domination hypothesis
also remain. Only these narrower cores, not the whole nonsummable regime,
are left open by R-223/R-231.

### 5.4 Why sparse prediction does not supply the missing limit

For a zero-entropy finite name, every fixed symbol is measurable in every
remote half-line. A finite approximation at accuracy \(\varepsilon\),
however, uses a window length \(L(\varepsilon)\). A sparse shifted algebra
\(\mathcal A_{S-n}\) must reconstruct the needed windows at **every**
sufficiently large phase \(n\). Zero entropy gives

\[
\forall\varepsilon>0\ \exists L<\infty
\]

for one fixed target; it gives no bound that permits \(L=L(n)\) to be
inserted before the limit in (5.5). Mixing rank-one names can postpone the
next useful coding scale arbitrarily far. Selecting a subsequence after
seeing \(L(n)\), or replacing \(E_{\mathcal A_S}\) by
\(E_{\mathcal A_{S_n}}\), is the triangular quantifier reversal excluded
by (1.6).

The exact statement available without a rate is therefore (5.5) and the
random-core formula (4.7), not a universal sparse-coding theorem.

---

## 6. Rokhlin towers: the two resamplings and their limits

There are two standard meanings of tower resampling, and both have complete
no-go statements.

### Proposition 6.1 (finite tower partitions go strongly to the product kernel)

Let \(\mathcal Q\) be any finite measurable partition of a nontrivial mixing
system. Then

\[
U^{-n}E_{\mathcal Q}U^n\longrightarrow\Theta
\quad\hbox{strongly},                                 \tag{6.1}
\]

where \(\Theta f=\int f\,d\mu\). In particular it cannot converge to \(I\).

#### Proof

The centered part of \(L^2(\mathcal Q)\) is finite-dimensional. Choose an
orthonormal basis \(v_1,\ldots,v_s\). For centered \(f\),

\[
\|U^{-n}E_{\mathcal Q}U^nf\|_2^2
=\|E_{\mathcal Q}U^nf\|_2^2
=\sum_{i=1}^s|\langle U^nf,v_i\rangle|^2\longrightarrow0, \tag{6.2}
\]

because mixing makes every centered matrix coefficient tend to zero.
Constants are fixed, which gives (6.1). \(\square\)

The same conclusion holds for a fixed countable probability mixture of
finite-partition expectations by truncating the mixture. Resampling a point
independently inside a tower level, tower atom, or finite column partition
is of this type. Equivalently, its coupling has an absolutely continuous
component and falls under Proposition 2.4.

There is also a direct fixed-slice ledger. Let \(0<\mu(B)<1\), and let
\(K_B\) preserve \(B^c\) pointwise while averaging on \(B\). For
\(B_n=T^{-n}B\) and bounded centered \(f\),

\[
\|(I-K_{B_n})f\|_2^2
=\int_{B_n}|f|^2\,d\mu
-\frac{|\int_{B_n}f\,d\mu|^2}{\mu(B)}
\longrightarrow\mu(B)\|f\|_2^2.                      \tag{6.3}
\]

Mixing equidistributes a fixed positive-measure slice; it does not make the
slice disappear.

### Proposition 6.2 (orbit-level tower moves collapse)

Suppose a bistochastic Markov kernel is supported on the \(T\)-orbit
relation:

\[
Kf(x)=\sum_{j\in\mathbb Z}w_j(x)f(T^jx),\qquad
w_j\ge0,\quad\sum_jw_j=1.                              \tag{6.4}
\]

If \(T\) is nontrivial and mixing and \(K\) satisfies (0.1), then \(K=I\).

#### Proof

Direct substitution with the convention of Section 1 gives

\[
\alpha_n(K)f(x)=\sum_jw_j(T^nx)f(T^jx).               \tag{6.5}
\]

For bounded \(f,g\), mixing and a finite-\(j\) truncation show that the weak
limit is

\[
Pf=\sum_j\alpha_j f\circ T^j,\qquad
\alpha_j=\int w_j\,d\mu.                              \tag{6.6}
\]

Strong convergence to \(I\) forces \(P=I\). Equality in the norm triangle
inequality for this convex combination implies \(f\circ T^j=f\) whenever
\(\alpha_j>0\). Mixing is aperiodic, so \(\alpha_0=1\) and \(w_0=1\)
almost everywhere. \(\square\)

Permuting or randomly walking between levels of one Rokhlin tower is
orbit-supported and falls under Proposition 6.2. Thus finite-atom
resampling tends toward independent refreshment, while level transport
collapses to the identity. A tower \(\mathcal Q_{h(n)}\) chosen anew at
conjugation time \(n\) may approximate a moving test, but no fixed
\(E_{\mathcal Q_h}\) satisfies (0.1). Tower height cannot be diagonalized
through the strong-homoclinic quantifier.

---

## 7. Tail phases and common-source couplings

Conditional expectations make the phase picture explicit. Disintegrate
\(\mu\) over \(\mathcal A\) as \(\mu=\int\mu_z\,d\nu(z)\). The coupling of
\(E_{\mathcal A}\) is

\[
\rho_{\mathcal A}=\int\mu_z\otimes\mu_z\,d\nu(z).     \tag{7.1}
\]

The two points share exactly the \(\mathcal A\)-phase. After conjugation,
they share the \(T^{-n}\mathcal A\)-phase. Proposition 3.1 says that their
backward images coalesce precisely when this moving phase asymptotically
determines every event.

For a general symmetric coupling \(\rho\), define its exact phase algebra

\[
\mathcal F_\rho=
\{A:\rho(A\times A^c)+\rho(A^c\times A)=0\}.          \tag{7.2}
\]

Lemma 2.1 identifies

\[
L^2(\mathcal F_\rho)=\ker(K_\rho-I).                  \tag{7.3}
\]

Thus the two requirements in R-629 point in opposite directions:

\[
\begin{array}{c}
\text{backward translates of a coupled pair become indistinguishable},\\
\text{but the pair has no nontrivial exact common phase at time zero}.
\end{array}                                           \tag{7.4}
\]

Bernoulli finite-site resampling realizes (7.4): the pair agrees outside a
finite mask, the disagreement drifts to \(-\infty\), and the equivalence
relation generated by all finite resamplings has trivial tail. Zero-
entropy finite deletion has the diagonal coupling instead. A global noisy
coupling

\[
(1-\varepsilon)\Delta+\varepsilon\mu^2               \tag{7.5}
\]

commutes with the diagonal action and never coalesces for
\(\varepsilon>0\). A compact or stationary random phase returns to every
local region with positive mass; it likewise cannot drift out in the
ordinary limit. There is no translation-invariant probability law for one
distinguished site of \(\mathbb Z\).

Theorem 2.3 is therefore the sharp tail-phase equivalence: a universal
construction must produce an ergodic singular asymptotic-diagonal coupling,
not merely a phase representation or an approximate diagonal sequence.

---

## 8. K systems, zero entropy, rank one, and concrete stresses

The audited mechanisms can be summarized without suppressing their fixed
algebras.

| candidate \(K\) | conjugate behavior | exact fixed algebra | verdict |
|---|---|---|---|
| finite-mask \(E_{\mathcal A_F}\) | strong \(\to I\) by cylinder escape | \(\mathcal A_F\) | motion succeeds; one kernel is nonergodic |
| rare random mask, \(a_j\to0\) | strong \(\to I\) by (4.10) | random erasure core (4.7) | Bernoulli succeeds; zero-entropy requires the refined rows below |
| independent mask with \(b_j\) uniformly positive off a finite set | strong \(\to I\) when \(a_j\to0\) | full algebra at zero entropy | posterior kernel is \(I\), even if \(\sum_{j\ge0}a_j=\infty\) |
| correlated mask or independent mask with \(\liminf_{j\to-\infty}b_j=0\) | strong \(\to I\) when \(a_j\to0\) | unresolved random core | surviving coordinate regime; not proved nonidentity or ergodic |
| future half-line family | strong \(\to I\) by martingale convergence | future/Pinsker tail | succeeds for trivial-tail \(K\) names |
| fixed sparse deterministic mask | exact criterion (5.5) | \(\mathcal A_S\) | Bernoulli forces the mask bounded above |
| stationary iid sparse mask | commutes with \(U\) | recoverable observed core | homoclinic only when already \(I\) |
| finite tower partition | strong \(\to\Theta\) | tower algebra | wrong limit |
| orbit-level tower move | weak limit (6.6) | orbit-edge invariants | homoclinic forces \(I\) |
| global independent refresh | fixed under conjugacy | constants if noise is nonzero | ergodic but not homoclinic |
| singular off-orbit tail coupling | must satisfy (2.12) | zero-boundary phase (2.13) | exact unresolved object |

### 8.1 The K-side

For a finite generator with trivial future tail, Theorem 5.1 and reversible
packing give one self-adjoint kernel satisfying (2.6). This includes the
standard Bernoulli and \(K\)-generator models and is consistent with their
known all-order mixing. More generally the half-line construction fixes
exactly the Pinsker-tail remnant; it does not silently remove a zero-entropy
factor.

### 8.2 The zero-entropy side

Zero entropy by itself is not a no-go for arbitrary homoclinic Markov
kernels: there are zero-entropy systems with rich strong homoclinic
automorphism groups. What is proved here is narrower and exact. For every
finite-entropy generating name,

* every bounded-above coordinate deletion is conditionally deterministic;
* every past or future half-line already generates the whole factor;
* summably rare forward deletion is almost surely bounded above and gives
  the identity kernel.

For a finite generating name, the posterior results add:

* every positive stationary visible-erasure or nondegenerate BSC output
  recovers the whole source by the R-223/R-231 posterior-square theorem;
  singular spectral projection is only one concrete linear decoder;
* stochastic domination by a positive-density iid retained field preserves
  that conull recovery, so every independent mask with retention uniformly
  positive outside finitely many sites also gives the identity kernel.

Thus entropy deletion removes innovations but not the deterministic core.
There is no entropy budget from which to infer an ergodic kernel. Conditions
(4.21) are only the first gate. A live independent coordinate proposal must
also escape Corollary 4.8, necessarily by
\(\liminf_{j\to-\infty}b_j=0\); this negative-tail degeneration is not
sufficient for nonidentity or for a trivial core. Correlated masks outside
the domination hypothesis form the other surviving coordinate class.

### 8.3 Mixing rank-one stress

Take a nontrivial mixing rank-one zero-entropy automorphism with a finite
generator. Theorem 4.5 and (5.4) make all finite-deletion and half-line
kernels equal \(I\). Ordinary tower level moves are orbit-supported and
collapse by Proposition 6.2; finite tower atom resampling has strong limit
\(\Theta\) by Proposition 6.1. Mixing rank-one systems also stress
deterministic versions of the route by having trivial strong and weak
homoclinic automorphism groups.

This does **not** prove that every nondeterministic Markov-homoclinic kernel
on a mixing rank-one system is \(I\). Such a statement would go beyond the
orbit-supported theorem. The only surviving possibility is a singular,
off-orbit, nondeterministic coupling satisfying (2.12), for example through
a correlated rare mask or an independent negative-tail-degenerate mask if
its core can be shown trivial. Uniformly positive independent retention is
excluded by Corollary 4.8. If the surviving coupling's edges make (2.13)
ergodic, Theorem 1.1 immediately proves all-order mixing. Rank-one
approximation and tower heights provide no rate-free construction of that
coupling.

Nor does a fixed countable convex mixture of deterministic Koopman kernels
evade triviality. If \(K=\sum_ip_iV_i\) and its conjugates tend to \(I\),
then the nonnegative energy sum

\[
\sum_ip_i\bigl(\|f\|^2-
\operatorname {Re}\langle V_{i,n}f,f\rangle\bigr)\to0 \tag{8.1}
\]

forces every positive-weight \(V_{i,n}\to I\) strongly. Each deterministic
component must itself be homoclinic.

### 8.4 Redundancy stress

Propositions 4.3 and 4.4 use the same Bernoulli system with two finite
generators. The coordinate generator has trivial deletion core; the
overlapping-pair generator has full leave-one deletion core. Therefore an
argument that says only “choose a generator and erase one far coordinate”
is false even in the friendliest model. It must establish the exact core
condition (4.7), (4.11), or (4.12), or use the half-line tail with its
Pinsker hypothesis.

---

## 9. Quantifier audit and strongest surviving theorem

Every proposed proof should verify the following in this order.

1. Fix one kernel \(K\), including its mask law, tower, coding algebra, and
   latent phase.
2. Prove \(U^{-n}KU^n\to I\) strongly for every fixed \(L^2\) function and
   all sufficiently large integers \(n\), not merely along a selected
   subsequence.
3. Add adjoints; Lemma 2.1 shows this is automatic.
4. Compute the exact fixed algebra. Approximate recoverability or positive
   entropy loss is not enough.
5. Only then apply the shared-source theorem to an arbitrary signed
   separated row. No mixing rate is available for a mask radius, predictor
   length, or tower height chosen after that row.

The strongest unconditional conclusion of R-629 is the following
equivalence/no-go boundary.

### Theorem 9.1 (universal information-deletion frontier)

For a fixed invertible mixing \(T\), the following three statements are
equivalent.

1. The R-626 adjoint-closed Markov-homoclinic criterion is realizable on
   \(T\).
2. There is one self-adjoint Hilbert-positive bistochastic \(K\) satisfying
   (2.6).
3. There is one symmetric self-coupling satisfying (2.12)--(2.13).

Any of them implies that \(T\) is mixing of all orders. Within the class of
conditional-expectation constructions they are further equivalent to a
countable family of subalgebras satisfying (3.2) with trivial intersection.
Rare random masks realize (3.2) whenever their one-site deletion
probabilities vanish forward, but at zero entropy Proposition 4.7 makes the
kernel \(I\) whenever the retained-set law dominates a positive-density iid
field. In particular, globally uniformly positive independent retention is
not a live core, even in the nonsummable forward-deletion regime. Future
half-lines leave the Pinsker tail; stationary erasures, finite tower
resampling, and orbit-supported tower moves cannot realize the criterion
unless they collapse to \(I\).

No implication from twofold mixing alone to any of these equivalent
properties is proved. Conversely, no counterexample to the properties is
claimed outside the audited construction classes. Reopening the universal
route requires a genuinely singular off-orbit asymptotic coupling, a
correlated random mask outside iid domination, an independent mask whose
retention degenerates in the opposite tail and whose core is trivial, or an
equally strong new deletion mechanism on every zero-entropy mixing factor.

The deterministic checker
`verify_r629_markov_information_deletion.py` verifies the finite exact
orientation, conditional-expectation energy, random-site Walsh spectrum,
rare-mask multiplier, tail-class fixed space, and redundant-generator
collapse used above.
