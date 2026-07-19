# R-632 — Diffuse homoclinic distributions and the typewriter wall

**Status.** Completed and registered after independent construction,
obstruction, orientation, and quantifier audit. The finite-horizon,
topology, orbit-full-group, typewriter, and extension ledgers below are
complete. No unrestricted multiple-mixing theorem is claimed.

## 0. Verdict

Let \(T\) be an invertible mixing probability automorphism of a standard
nonatomic probability space, let

\[
 G=\operatorname{Aut}(X,\mu),\qquad
 \alpha(g)=TgT^{-1},                                   \tag{0.1}
\]

where \(G\) has its weak Polish topology, and let
\(\mathfrak I\subset G\) be the closed set of involutions. The target is a
nonatomic probability law \(\eta\) on \(\mathfrak I\) such that

\[
 \int_{\mathfrak I}
   \|V_{\alpha^n(g)}f-f\|_2^2\,d\eta(g)\longrightarrow0
 \quad(f\in L^2(\mu)),                                 \tag{0.2}
\]

while

\[
 \{f:V_gf=f\text{ for }\eta\text{-a.e. }g\}=\mathbb C1. \tag{0.3}
\]

The exact conclusion is a sharp finite-versus-infinite split.

1. **The distributional target is exactly one Markov-homoclinic
   kernel.** Put

   \[
    K_\eta=\int V_g\,d\eta(g),\qquad
    S_\eta={I+K_\eta\over2}.                            \tag{0.4}
   \]

   Because \(g^2=e\), \(K_\eta\) is a self-adjoint bistochastic Markov
   contraction, \(0\leq S_\eta=S_\eta^*\leq I\), and

   \[
    \ker(S_\eta-I)=\ker(K_\eta-I)
      =\{f:V_gf=f\text{ for }\eta\text{-a.e. }g\}.       \tag{0.5}
   \]

   Formula (0.2) is equivalent to strong convergence
   \(U^nS_\eta U^{-n}\to I\), where \(U=V_T\). This is the reverse
   orientation of the convention in R-626; applying its shared-source
   theorem to \(T^{-1}\) shows that (0.2)--(0.3) for every mixing \(T\)
   would prove all finite mixing orders. The present report analyzes the
   construction rather than assuming it.

2. **Every finite horizon can be programmed, with no use of mixing.**
   Given a finite partition \(\mathcal P\), a finite time set
   \(I\subset\mathbb Z\), and \(\varepsilon>0\), put

   \[
    \mathcal Q=\bigvee_{n\in I}T^{-n}\mathcal P.         \tag{0.6}
   \]

   There is a nonatomic law \(\lambda_{\mathcal Q}\) on involutions which
   preserve every \(\mathcal Q\)-atom and whose common fixed space is
   exactly \(L^2(\mathcal Q)\). Mixing it with weight \(\varepsilon\)
   with a nonatomic globally ergodic involution law gives a nonatomic law
   \(\eta_{\mathcal Q,\varepsilon}\) satisfying (0.3) and

   \[
    \int\|V_{\alpha^n(g)}f-f\|_2^2\,d\eta_{\mathcal Q,\varepsilon}(g)
       \leq4\varepsilon\|f\|_2^2                       \tag{0.7}
   \]

   for every \(\mathcal P\)-measurable \(f\) and every \(n\in I\).
   Arbitrary finite \(L^2\) tests follow by one fixed simple
   approximation.

3. **The canonical diagonal passage loses both required properties.**
   If \(\mathcal P_k\) generates, \(I_k\) exhausts the times, and
   \(\varepsilon_k\downarrow0\), the laws just constructed converge weakly
   to \(\delta_e\). Nonatomicity and the ergodicity of the essential
   generated relation are not weakly closed. Keeping a positive mass of
   an old ergodic component does not help: nonnegativity in (0.2) makes
   every positive-mass restriction of a successful law satisfy (0.2)
   separately. Finite Prokhorov compactness therefore supplies no
   projectively compatible typewriter.

4. **A genuine diffuse typewriter exists on a Bernoulli shift.** There is
   a nonatomic law \(q\) on binary schedules
   \(b\in\{0,1\}^{\mathbb Z}\) with

   \[
    q(b_n=1)\longrightarrow0\quad(n\to+\infty),
    \qquad
    \limsup_N{1\over N}\sum_{n=1}^N b_n=1
       \quad q\text{-a.s.}                              \tag{0.8}
   \]

   Let \(g_b\) flip the \(j\)-th sign coordinate exactly when \(b_j=1\).
   Then \(\eta=(b\mapsto g_b)_*q\) satisfies (0.2)--(0.3), even though
   \(g_b\) is not weakly homoclinic for \(q\)-almost every \(b\). Thus the
   diffuse proposal is genuinely stronger than an atomic or pointwise
   homoclinic construction; triviality of the individual weak homoclinic
   group does not by itself refute it.

5. **Ordinary tower and orbit-full-group typewriters cannot pass to one
   law.** Here

   \[
    [T]=\{g\in G:gx\in\{T^jx:j\in\mathbb Z\}
                    \text{ for a.e. }x\}              \tag{0.8a}
   \]

   is the orbit full group of \(T\), not the ambient automorphism group
   \(G=\operatorname{Aut}(X,\mu)\). For \(g\in[T]\), mixing gives the
   exact weak limit

   \[
    V_{\alpha^n(g)}\longrightarrow
       \sum_{j\in\mathbb Z}\mu\{c_g=j\}V_{T^j}.          \tag{0.9}
   \]

   Integrating (0.9) proves a law-level no-go: any probability \(\eta\)
   supported on \([T]\) and satisfying (0.2) is \(\delta_e\). This includes
   nonatomic randomizations of finite orbit-tower permutations, not merely
   fixed or atomic maps. A weak limit of moving tower laws can escape
   \([T]\), but then exact map-level compatibility and (0.3) have to be
   proved anew.

6. **An external Bernoulli parameter is an exact reformulation, not a
   construction.** On
   \((X\times\mathfrak I^{\mathbb Z},T\times\sigma)\), define

   \[
    R(x,\omega)=(\omega_0x,\omega).                     \tag{0.10}
   \]

   Then \(R\) is an involution, \(J^*V_RJ=K_\eta\), and \(R\) is strongly
   homoclinic upstairs if and only if (0.2) holds downstairs.
   Homoclinicity does not force the base compression to be \(I\); it can
   have fixed space \(\mathbb C1\), as the Bernoulli typewriter shows. For
   a nonatomic target \(\eta\), the nontrivial fiber sigma-field remains
   pointwise fixed, so the upstairs relation is not ergodic. The extension
   has repackaged precisely the missing law.

7. **Zero entropy blocks the exact good-time algebra implementation.**
   If a finite zero-entropy generator is preserved at every time in a
   cofinite future set, the preserving involution is the identity because
   every future half-line generates the whole factor. For independent
   good-time masks with a uniform positive retention floor, the stronger
   zero-entropy erasure-recovery theorem makes the retained algebra full
   almost surely. Therefore an exact coordinate-preserving typewriter is
   trivial in the hostile zero-entropy class. Correlated long bad blocks
   and merely approximate preservation evade that theorem, but no
   compatible involution field has been constructed there.

The surviving structural input is not another finite tower lemma. It is an
\(\alpha\)-equivariant, ergodically acting field of involutions on which a
nonstationary typewriter schedule can be realized. Bernoulli coordinate
flips provide such a field. Arbitrary mixing, especially zero-entropy
mixing rank one, does not presently provide it.

---

## 1. Polish-law and Markov-kernel equivalences

All sigma-fields are completed. Write

\[
 V_gf=f\circ g^{-1},\qquad U=V_T.                      \tag{1.1}
\]

Then \(g\mapsto V_g\) is a strongly continuous unitary representation of
the weak Polish group \(G\), and

\[
 V_{\alpha^n(g)}=U^nV_gU^{-n}.                         \tag{1.2}
\]

The involution space

\[
 \mathfrak I=\{g\in G:g^2=e\}                          \tag{1.3}
\]

is closed, since multiplication is continuous.

### Theorem 1.1 (one diffuse law equals one reversible Markov step)

For a probability \(\eta\) on \(\mathfrak I\), define \(K_\eta\) weakly by

\[
 \langle K_\eta f,h\rangle
   =\int\langle V_gf,h\rangle\,d\eta(g).                \tag{1.4}
\]

Then \(K_\eta\) is a self-adjoint bistochastic Markov contraction. For
every \(f\in L^2(\mu)\),

\[
 \langle(I-K_\eta)f,f\rangle
   ={1\over2}\int\|V_gf-f\|_2^2\,d\eta(g).              \tag{1.5}
\]

Consequently,

\[
 \ker(K_\eta-I)
  =\{f:V_gf=f\text{ for }\eta\text{-a.e. }g\}.          \tag{1.6}
\]

The operator

\[
 S_\eta={I+K_\eta\over2}                                \tag{1.7}
\]

is order-positive Markov and Hilbert-positive,
\(0\leq S_\eta=S_\eta^*\leq I\), with the same fixed space. Moreover,
(0.2) is equivalent to

\[
 U^nK_\eta U^{-n}\longrightarrow I
 \quad\text{and}\quad
 U^nS_\eta U^{-n}\longrightarrow I
 \quad\text{strongly}.                                 \tag{1.8}
\]

#### Proof

Order positivity, preservation of constants and integrals, and the
contraction bound pass through (1.4). Since an involution has
\(V_g=V_g^*\), \(K_\eta=K_\eta^*\). Expanding the square gives (1.5).
If \(K_\eta f=f\), its nonnegative right side is zero, hence
\(V_gf=f\) for \(\eta\)-almost every \(g\); the converse is immediate.
The spectrum of a self-adjoint contraction lies in \([-1,1]\), proving the
Hilbert positivity of (1.7).

Apply (1.5) to the pushforward law \(\alpha_*^n\eta\). Equation (0.2)
gives convergence of every quadratic coefficient to that of \(I\), hence
weak operator convergence by polarization. Contractions which converge
weakly to \(I\) converge strongly to \(I\):

\[
 \|C_nf-f\|_2^2
 \leq2\|f\|_2^2-2\operatorname{Re}\langle C_nf,f\rangle.
\]

The reverse implications follow again from (1.5). \(\square\)

### Corollary 1.2 (exact theorem strength and orientation)

If \(\eta\) satisfies (0.2)--(0.3), then \(S_\eta\) is one reversible
Markov contraction with scalar fixed space and forward homoclinicity
(1.8). Apply R-626, Theorem 3.1, to the mixing transformation \(T^{-1}\):
its Koopman conjugates are exactly the forward conjugates in (1.8).
Therefore \(T^{-1}\), and hence \(T\), is mixing of every finite order.

This corollary classifies the strength of the target. It is not used to
manufacture \(\eta\).

### 1.2 The essential generated relation

The averaged graph coupling of \(\eta\) is

\[
 \rho_\eta(A\times B)
   =\int\mu(A\cap g^{-1}B)\,d\eta(g).                   \tag{1.9}
\]

It is symmetric because \(g=g^{-1}\). For a measurable set \(A\),

\[
 \rho_\eta(A\times A^c)+\rho_\eta(A^c\times A)
 =\int\mu(gA\mathbin\triangle A)\,d\eta(g).             \tag{1.10}
\]

Thus (0.3) is equivalent to the exact graphing condition

\[
 \int\mu(gA\mathbin\triangle A)\,d\eta(g)=0
 \quad\Longrightarrow\quad \mu(A)\in\{0,1\}.           \tag{1.11}
\]

This is what “the essential generated relation is ergodic” means here.
It avoids choosing an uncountable pointwise orbit relation: the edges are
measured by \(\mu(dx)\eta(dg)\), and zero-boundary sets are precisely the
common invariant sets.

### Proposition 1.3 (convergence of laws)

Let \((f_j)_{j\ge1}\) be dense in the unit ball of \(L^2(\mu)\), and put

\[
 d_s(g,e)=\sum_{j\ge1}2^{-j}
  \min\{1,\|V_gf_j-f_j\|_2\}.                           \tag{1.12}
\]

After the usual symmetrization this is part of a compatible metric for the
weak topology of \(G\). For a probability \(\eta\) on \(\mathfrak I\), the
following are equivalent:

1. (0.2) holds for every \(f\in L^2(\mu)\);
2. \(\int d_s(\alpha^n(g),e)\,d\eta(g)\to0\);
3. \(\alpha_*^n\eta\Rightarrow\delta_e\) weakly in
   \(\mathcal P(G)\); and
4. for \(g\sim\eta\), \(\alpha^n(g)\to e\) in probability.

#### Proof

Strong continuity makes every summand in (1.12) continuous. Density,
the unitary bound, and dominated convergence give \(1\Leftrightarrow2\).
Convergence of the expected bounded distance to the point \(e\) is
equivalent to weak convergence to \(\delta_e\), which is equivalent to
convergence in probability to a constant. \(\square\)

The words **in probability** are indispensable. They need not imply that
one nonidentity \(g\) is strongly or even weakly homoclinic.

---

## 2. Exact finite-horizon programming

The finite construction is completely general and does not use mixing.

### Lemma 2.1 (diffuse local-swap law)

Let \(A\) be a standard nonatomic probability space. For every
\(\delta>0\) there is a nonatomic probability \(\lambda_A^\delta\) on
involutions supported inside \(A\) such that

\[
 \{f\in L^2(A):V_gf=f\text{ for }\lambda_A^\delta
   \text{-a.e. }g\}=\mathbb C1_A.                      \tag{2.1}
\]

Each sampled involution may be chosen with support of relative measure at
most \(2\delta\).

#### Proof

Identify \(A\), after normalizing its measure, with the circle
\(\mathbb T\). Replacing \(\delta\) by a smaller positive number if
necessary, assume \(\delta<1/4\). For \(t\in\mathbb T\) and
\(0<s<\delta\), let
\(\tau_{t,s}\) swap the adjacent arcs \([t,t+s)\) and
\([t+s,t+2s)\) by translations and fix their complement. The map
\((t,s)\mapsto\tau_{t,s}\) is Borel in the weak topology and is one-to-one
off a null parameter set, so the pushforward of normalized Lebesgue
measure on the parameter rectangle is nonatomic.

Suppose \(f\circ\tau_{t,s}=f\) for almost every \((t,s)\). For almost every
\(s\), integrate the equality \(f(x+s)=f(x)\) over \(x\in[t,t+s)\) and
then over \(t\). Every \(x\) is counted for a set of \(t\)'s of measure
\(s\), so

\[
 f(x+s)=f(x)\quad\text{for a.e. }x
\]

for almost every \(s\in(0,\delta)\). A nonzero Fourier coefficient at
frequency \(k\ne0\) would require \(e^{2\pi i k s}=1\) for almost every
such \(s\), which is impossible. Hence \(f\) is constant. The support
bound is immediate. \(\square\)

### Lemma 2.2 (relative diffuse graphing)

Let \(\mathcal Q\) be a finite partition of \(X\) into positive-measure
atoms. There is a nonatomic probability \(\lambda_{\mathcal Q}\) on
involutions such that every sampled map preserves every
\(\mathcal Q\)-atom and

\[
 \{f:V_gf=f\text{ for }\lambda_{\mathcal Q}\text{-a.e. }g\}
 =L^2(\mathcal Q).                                      \tag{2.2}
\]

#### Proof

On each atom use Lemma 2.1 and extend its involutions by the identity off
that atom. Mix the finitely many diffuse laws with positive weights. A
common invariant function is constant on each atom, and every
\(\mathcal Q\)-measurable function is fixed. A finite mixture of
nonatomic laws is nonatomic. \(\square\)

Taking \(\mathcal Q=\{X\}\) gives a fixed nonatomic law
\(\lambda_*\) whose common fixed space is \(\mathbb C1\).

### Theorem 2.3 (finite-horizon diffuse programming)

Let \(\mathcal P\) be a finite partition, let
\(I\subset\mathbb Z\) be finite, and let \(0<\theta<1\). Put

\[
 \mathcal Q=\bigvee_{n\in I}T^{-n}\mathcal P,
 \qquad
 \eta_{\mathcal P,I,\theta}
   =(1-\theta)\lambda_{\mathcal Q}+\theta\lambda_*.     \tag{2.3}
\]

Then \(\eta_{\mathcal P,I,\theta}\) is nonatomic, is supported on
involutions, satisfies (0.3), and for every
\(\mathcal P\)-measurable \(f\in L^2\) and every \(n\in I\),

\[
 \int\|V_{\alpha^n(g)}f-f\|_2^2
       \,d\eta_{\mathcal P,I,\theta}(g)
 \leq4\theta\|f\|_2^2.                                 \tag{2.4}
\]

More generally, if \(\|f-f^{\mathcal P}\|_2\leq a\) for a
\(\mathcal P\)-measurable \(f^{\mathcal P}\), then the left side is at
most

\[
 4(1-\theta)a^2+4\theta\|f\|_2^2.                      \tag{2.5}
\]

#### Proof

Positive mass on \(\lambda_*\) makes the common fixed space scalar. If
\(g\) preserves every \(\mathcal Q\)-atom, it preserves every atom of
\(T^{-n}\mathcal P\). Hence \(\alpha^n(g)\) preserves every
\(\mathcal P\)-atom and fixes \(f\). This makes the bulk term in (2.4)
zero. The unitary bound
\(\|V_hf-f\|_2^2\leq4\|f\|_2^2\) controls the
\(\lambda_*\)-term. For (2.5), the bulk difference is at most
Thus every finite list of \(L^2\) tests, finite list of conjugacy times,
and tolerance can be met after choosing one fixed simple approximation.
This is finite satisfiability with all involution, diffuseness, and
ergodicity quantifiers exact.

### 2.4 A finite Rokhlin-tower typewriter ledger

Let \(B,TB,\ldots,T^{2H-1}B\) be a Rokhlin tower. Define \(s_0\in[T]\)
to swap \(B\) with \(T^HB\) by \(T^H\) and \(T^{-H}\), and to fix the
complement. Put

\[
 s_j=\alpha^j(s_0),\qquad 0\leq j<H.                   \tag{2.6}
\]

Their supports are disjoint, so the \(s_j\) commute. For a schedule
\(b\in\{0,1\}^H\),

\[
 g_b=\prod_{j=0}^{H-1}s_j^{b_j}                        \tag{2.7}
\]

is an involution in \([T]\). With

\[
 z_j=\mathbf1_{T^jB}-\mathbf1_{T^{H+j}B},              \tag{2.8}
\]

one has, whenever the shifted indices remain in the displayed tower,

\[
 \|V_{\alpha^n(g_b)}z_j-z_j\|_2^2
   =8\mu(B)b_{j-n}.                                     \tag{2.9}
\]

Thus an arbitrary finite distribution of schedule bits programs an exact
finite conjugacy-energy profile. This is the tower version of the
typewriter idea. It has two limitations already visible in (2.7): the
map depends on \(H\), and every sampled map lies in the orbit full group.
Section 6 proves that no fixed probability law supported on \([T]\) can
satisfy (0.2) unless it is \(\delta_e\).

---

## 3. The compactness and Baire audit

Finite satisfiability does not contain the required compatibility.

### Proposition 3.1 (the canonical weak limit is the identity law)

Let \((\mathcal P_k)\) be increasing finite partitions whose union
generates \(\mathcal B\). Let \(I_k\subset\mathbb Z\) increase, put

\[
 \mathcal Q_k=\bigvee_{n\in I_k}T^{-n}\mathcal P_k,
\]

and assume \(\bigvee_k\mathcal Q_k=\mathcal B\). Choose the laws in
Lemma 2.2 with sampled transformations preserving every
\(\mathcal Q_k\)-atom, and let \(\theta_k\to0\). Then

\[
 (1-\theta_k)\lambda_{\mathcal Q_k}+\theta_k\lambda_*
 \Rightarrow\delta_e.                                  \tag{3.1}
\]

#### Proof

Fix a measurable set \(A\) and approximate it in measure by a union
\(A_k\) of \(\mathcal Q_k\)-atoms. Every \(g\) in the support of
\(\lambda_{\mathcal Q_k}\) fixes \(A_k\), so

\[
 \mu(gA\mathbin\triangle A)
 \leq2\mu(A\mathbin\triangle A_k)                      \tag{3.2}
\]

uniformly over that support. A countable dense measure algebra and the
weak metric show \(\lambda_{\mathcal Q_k}\Rightarrow\delta_e\). The
\(\lambda_*\)-weight vanishes. \(\square\)

Every law on the left of (3.1) is nonatomic and has scalar common fixed
space. Its limit has one atom and fixes all of \(L^2\). This is an exact
example showing that neither required property is weakly closed.

### Proposition 3.2 (positive-mass restrictions cannot be hidden)

Suppose \(\eta\) satisfies (0.2), and let \(C\subset\mathfrak I\) be
measurable with \(\eta(C)>0\). Then the normalized restriction
\(\eta_C=\eta(C)^{-1}\eta|_C\) also satisfies (0.2).

#### Proof

The integrand is nonnegative, so

\[
 \int_C\|V_{\alpha^n(g)}f-f\|_2^2\,d\eta_C(g)
 \leq {1\over\eta(C)}
 \int\|V_{\alpha^n(g)}f-f\|_2^2\,d\eta(g).             \tag{3.3}
\]

This tends to zero. \(\square\)

In particular, a countable mixture succeeds only if every positive-weight
component succeeds separately. One cannot retain a fixed globally
ergodic component of weight \(c>0\) while sending only the other components
toward the identity.

### 3.3 Exact descriptive complexity

Let \(\mathcal P(\mathfrak I)\) have its weak topology. Atomless measures
form a \(G_\delta\) subset. The ergodic-graphing condition (0.3) is also
\(G_\delta\). Indeed, for a dense sequence \((f_j)\) in \(L^2_0\), the
mean ergodic theorem gives

\[
 \ker(K_\eta-I)=\mathbb C1
 \Longleftrightarrow
 \forall j,m\ \exists N:\quad
 \left\|{1\over N}\sum_{r=0}^{N-1}K_\eta^r f_j\right\|_2<{1\over m}.
                                                               \tag{3.4}
\]

For fixed \(j,N\), the squared norm in (3.4) is continuous in \(\eta\):
each coefficient of \(K_\eta^r\) is an integral over
\(\eta^{\otimes r}\) of the continuous matrix coefficient of
\(V_{g_1\cdots g_r}\).

For the energy functions

\[
 a_{j,n}(\eta)=\int\|V_{\alpha^n(g)}f_j-f_j\|_2^2\,d\eta(g),           \tag{3.5}
\]

the target basin is the Borel set

\[
 \bigcap_{j,m}\ \bigcup_N\ \bigcap_{n\geq N}
 \{\eta:a_{j,n}(\eta)<1/m\}.                          \tag{3.6}
\]

Every \(a_{j,n}\) is continuous. The finite-horizon theorem meets only
finite intersections

\[
 \bigcap_{N\leq n\leq M}\{a_{j,n}<1/m\}.              \tag{3.7}
\]

It proves neither density of the infinite-tail sets in (3.6) nor a nested
choice of laws. Baire category cannot replace that missing tail theorem.
Likewise, Prokhorov identifies the collapsing limit for the canonical
sequence (3.1). For a different sequence it yields a subsequence only
after tightness is proved independently, and neither the tail condition
nor the two nonclosed requirements automatically pass to that limit. It
does not manufacture a single orbit of laws
\(\alpha_*^n\eta\Rightarrow\delta_e\).

---

## 4. A genuine diffuse typewriter on a Bernoulli shift

The next model proves that the distributional escape is real. It also
shows why an atomic or pointwise weak-homoclinic no-go is insufficient.

### Lemma 4.1 (vanishing marginals with maximal bad blocks)

There is a nonatomic probability \(q_+\) on
\(\{0,1\}^{\mathbb N}\) such that, for its coordinate process \(b_n\),

\[
 q_+(b_n=1)\longrightarrow0,                            \tag{4.1}
\]

but

\[
 \limsup_{N\to\infty}{1\over N}\sum_{n=1}^N b_n=1
 \quad q_+\text{-almost surely}.                       \tag{4.2}
\]

The law can additionally be chosen so that every coordinate has strictly
positive probability of being one.

#### Proof

Choose integers \(M_k\to\infty\). At stage \(k\), concatenate \(M_k\)
candidate intervals

\[
 I_{k,1},\ldots,I_{k,M_k}                              \tag{4.3}
\]

after all preceding stages. Choose their lengths successively so that if
\(a_{k,j}\) is the number of positions before \(I_{k,j}\), then

\[
 |I_{k,j}|\geq k(a_{k,j}+1).                           \tag{4.4}
\]

Independently choose \(J_k\) uniformly from \(\{1,\ldots,M_k\}\), and
first put

\[
 c_n=\mathbf1_{\{n\in I_{k,J_k}\}}.                   \tag{4.5}
\]

If \(n\) lies in stage \(k\), then \(P(c_n=1)=1/M_k\to0\). At the right
endpoint of the selected interval, the current block alone occupies at
least \(k/(k+1)-o(1)\) of the whole prefix. Thus the upper density of ones
is one for every schedule.

To give every coordinate positive toggle probability without destroying
the long blocks, take independent
\(d_n\sim\operatorname{Bernoulli}(r_n)\), where

\[
 0<r_n<1/2,\qquad \sum_nr_n<\infty,                    \tag{4.6}
\]

and set \(b_n=c_n\mathbin\oplus d_n\). Its marginal is at most
\(M_k^{-1}+r_n\to0\). Borel--Cantelli makes only finitely many \(d_n\)
equal one, so (4.2) survives. The independent infinite sequence
\((J_k)\) makes the law nonatomic. \(\square\)

Extend \(q_+\) to a nonatomic law \(q\) on
\(\{0,1\}^{\mathbb Z}\) by taking the coordinates \(b_j\), \(j\leq0\),
independently fair and independent of the positive schedule.

### Theorem 4.2 (Bernoulli diffuse homoclinic law)

Let

\[
 X=\{-1,1\}^{\mathbb Z},\qquad
 (Tx)_j=x_{j+1},                                       \tag{4.7}
\]

with product Haar measure. For a schedule \(b\), define the coordinate
flip involution

\[
 (g_bx)_j=(-1)^{b_j}x_j.                               \tag{4.8}
\]

Then \(\eta=(b\mapsto g_b)_*q\) is nonatomic, satisfies (0.2)--(0.3), and

\[
 g_b\notin WH^+(T)\quad\text{for }q\text{-almost every }b.             \tag{4.9}
\]

#### Proof: integrated convergence

For a finite nonempty \(F\subset\mathbb Z\), let

\[
 \chi_F(x)=\prod_{j\in F}x_j.                          \tag{4.10}
\]

The conjugacy relation and exact Walsh action are

\[
 \alpha(g_b)=g_{\sigma b},\quad (\sigma b)_j=b_{j+1},
 \qquad
 V_{g_b}\chi_F=(-1)^{\sum_{j\in F}b_j}\chi_F.          \tag{4.11}
\]

Hence

\[
\begin{aligned}
 \int\|V_{\alpha^n(g_b)}\chi_F-\chi_F\|_2^2\,dq(b)
 &=4q\left(\sum_{j\in F}b_{j+n}=1\pmod2\right)\\
 &\leq4\sum_{j\in F}q(b_{j+n}=1)\longrightarrow0.      \tag{4.12}
\end{aligned}
\]

Finite Walsh polynomials are dense in \(L^2\), and the unitary bound
extends (4.12) to every \(f\in L^2\).

#### Proof: scalar fixed space

The operator \(K_\eta\) is diagonal in the Walsh basis:

\[
 K_\eta\chi_F=m_F\chi_F,\qquad
 m_F=E_q(-1)^{\sum_{j\in F}b_j}.                       \tag{4.13}
\]

If \(F\) meets the nonpositive coordinates, conditioning on one fair bit
gives \(m_F=0\). If \(F\subset\mathbb N\), condition first on the block
choices \(J_k\). The independent noise in (4.6) gives

\[
 |m_F|\leq\prod_{j\in F}(1-2r_j)<1.                   \tag{4.14}
\]

Thus no nonconstant Walsh character is fixed. Expansion in the complete
Walsh basis proves (0.3). The map \(b\mapsto g_b\) is injective, so the
pushforward of the nonatomic law \(q\) is nonatomic.

#### Proof: failure of pointwise weak homoclinicity

For \(f(x)=x_0\),

\[
 V_{\alpha^n(g_b)}f=(-1)^{b_n}f.                       \tag{4.15}
\]

Therefore

\[
 {1\over N}\sum_{n=1}^NV_{\alpha^n(g_b)}f
 =\left(1-{2\over N}\sum_{n=1}^Nb_n\right)f.           \tag{4.16}
\]

By (4.2), the scalar on the right has subsequences tending to \(-1\), not
to \(1\). This proves (4.9). \(\square\)

The independent product schedule with \(q(b_n=1)\to0\) would usually make
the bad times density zero for almost every schedule. The growing
candidate blocks in Lemma 4.1 are the genuine typewriter feature: every
absolute time is bad with small probability, while every individual
schedule has arbitrarily dominant bad epochs.

---

## 5. External parameters and equivariant schedule fields

There are two different uses of an external shift. One is an exact
repackaging of \(\eta\); the other isolates the structural input which
makes the Bernoulli model work.

### Theorem 5.1 (vertical Bernoulli-extension equivalence)

Let \(\eta\) be any probability on \(\mathfrak I\), put

\[
 \Omega=\mathfrak I^{\mathbb Z},\qquad
 P=\eta^{\mathbb Z},\qquad S=T\times\sigma,             \tag{5.1}
\]

where \((\sigma\omega)_k=\omega_{k+1}\), and define

\[
 R(x,\omega)=(\omega_0x,\omega).                       \tag{5.2}
\]

Then \(R\) is a probability-preserving involution. If
\(J:L^2(X)\to L^2(X\times\Omega)\) is the base embedding, then

\[
 J^*V_RJ=K_\eta.                                       \tag{5.3}
\]

Moreover,

\[
 S^nRS^{-n}(x,\omega)
   =(\alpha^n(\omega_{-n})x,\omega),                   \tag{5.4}
\]

and

\[
 S^nRS^{-n}\longrightarrow e\text{ strongly on }L^2(X\times\Omega)
 \quad\Longleftrightarrow\quad (0.2).                  \tag{5.5}
\]

#### Proof

After choosing the usual jointly Borel realization of the evaluation
action of \(G\) on the standard probability space, \(R\) is measurable.
Fiberwise preservation of \(\mu\), Fubini, and \(\omega_0^2=e\) prove that
it is a p.m.p. involution. Formula (5.3) is conditional expectation over
\(\omega_0\sim\eta\). With the convention
\((\sigma\omega)_k=\omega_{k+1}\), direct calculation gives

\[
 \begin{aligned}
 S^nRS^{-n}(x,\omega)
 &=S^nR(T^{-n}x,\sigma^{-n}\omega)\\
 &=S^n(\omega_{-n}T^{-n}x,\sigma^{-n}\omega)\\
 &=(T^n\omega_{-n}T^{-n}x,\omega),
 \end{aligned}                                        \tag{5.4a}
\]

which is (5.4), with the asserted \(+n\) orientation.

For a bounded product function \(F(x,\omega)=f(x)h(\omega)\), the fact
that (5.4) leaves \(\omega\) fixed gives the exact identity

\[
 \|(V_{S^nRS^{-n}}-I)F\|_2^2
 =\int |h(\omega)|^2
   \|V_{\alpha^n(\omega_{-n})}f-f\|_2^2\,dP(\omega),  \tag{5.5a}
\]

and hence the bound

\[
 \|h\|_\infty^2
 \int\|V_{\alpha^n(g)}f-f\|_2^2\,d\eta(g).             \tag{5.6}
\]

For a finite sum of bounded products, Cauchy--Schwarz bounds its squared
displacement by a fixed finite sum of expressions of the form (5.6), so
(0.2) gives convergence. Such sums are dense in
\(L^2(X\times\Omega)\), and the uniform bound
\(\|V_{S^nRS^{-n}}-I\|\le2\) extends convergence to every \(F\).
Conversely, for the base function \(Jf\), (5.5a) is exactly

\[
 \|(V_{S^nRS^{-n}}-I)Jf\|_2^2
 =\int\|V_{\alpha^n(g)}f-f\|_2^2\,d\eta(g),           \tag{5.6a}
\]

because \(\omega_{-n}\) has law \(\eta\). This proves both directions of
(5.5). \(\square\)

Thus a fiber-conditioned strongly homoclinic involution can compress to a
nonidentity Markov kernel with scalar fixed space. Homoclinicity does not
force the compression to collapse. The map \(R\) fixes the entire
\(\Omega\)-coordinate. Whenever that coordinate sigma-field is
nontrivial---in particular for every nonatomic target law \(\eta\)---it
is a nontrivial fixed factor, so the relation generated by \(R\) upstairs
is not ergodic. (For a one-point law \(\eta=\delta_g\), \(\Omega\) can be
trivial, so no such blanket assertion is made.) Constructing \(R\) is
equivalent to constructing \(\eta\); the Bernoulli extension adds no
universal mechanism.

### Theorem 5.2 (equivariant typewriter coding)

Let \(Y\) be a Polish space with a homeomorphism \(\beta\), a fixed point
\(y_0\), and a Borel map

\[
 \Phi:Y\longrightarrow\mathfrak I,\qquad
 \Phi(y_0)=e,\qquad
 \Phi\circ\beta=\alpha\circ\Phi.                       \tag{5.7}
\]

Assume \(\Phi\) is continuous at \(y_0\). If a nonatomic probability \(q\)
on \(Y\) satisfies

\[
 \beta_*^nq\Rightarrow\delta_{y_0},                    \tag{5.8}
\]

then \(\eta=\Phi_*q\) satisfies (0.2). It is nonatomic if \(\Phi\) is
one-to-one \(q\)-almost surely, and it satisfies (0.3) exactly when the
essential \(\Phi(q)\)-graphing is ergodic.

Conversely, when \(\Phi\) is a topological embedding, (0.2) for
\(\Phi_*q\) is equivalent to (5.8) on the embedded orbit-profile space.

#### Proof

Equivariance gives

\[
 \alpha_*^n\Phi_*q=\Phi_*\beta_*^nq.                   \tag{5.9}
\]

Apply Proposition 1.3 and continuity at the limiting point. The remaining
claims are the definitions of a nonatomic pushforward and (1.11).
\(\square\)

Theorem 4.2 is (5.7)--(5.8) with
\(Y=\{0,1\}^{\mathbb Z}\), \(\beta=\sigma\), \(y_0=0\), and
\(\Phi(b)=g_b\). This \(\Phi\) is a continuous homomorphism from a compact
Boolean group, its image acts ergodically, and the law \(q\) is deliberately
nonstationary.

There is an exact stationarity no-go. If \(q\) in (5.7) is
\(\beta\)-invariant, then \(\eta\) is \(\alpha\)-invariant. Equations
(0.2) and (5.9) then force

\[
 \eta=\alpha_*^n\eta\Rightarrow\delta_e,\qquad
 \eta=\delta_e.                                        \tag{5.10}
\]

Thus an equivariant embedding over a stationary p.m.p. parameter cannot
itself carry the typewriter law. The nonstationary entrance law in (5.8)
is essential. For arbitrary \(T\), constructing an ergodic
\(\alpha\)-equivariant Boolean field such as (5.7) is precisely the missing
projective compatibility, not a consequence of finite tower programming.

---

## 6. Atomic, orbit-full-group, and summable-rate no-go theorems

### Proposition 6.1 (atoms are individually homoclinic)

If \(\eta\) satisfies (0.2) and \(\eta\{g\}=a>0\), then

\[
 \|V_{\alpha^n(g)}f-f\|_2^2
 \leq a^{-1}\int\|V_{\alpha^n(h)}f-f\|_2^2\,d\eta(h)
 \longrightarrow0                                     \tag{6.1}
\]

for every \(f\). Hence every atom belongs to the one-sided strong
homoclinic group. A countably atomic solution is therefore exactly an
ergodically generating family of individual homoclinic maps in disguised
form.

### Proposition 6.2 (a summable integrated rate becomes pointwise)

Let \((f_j)\) be dense in \(L^2\). If

\[
 \sum_{n\ge1}\int
 \|V_{\alpha^n(g)}f_j-f_j\|_2^2\,d\eta(g)<\infty
 \quad\text{for every }j,                              \tag{6.2}
\]

then \(\alpha^n(g)\to e\) strongly for \(\eta\)-almost every \(g\).

#### Proof

Tonelli makes the sum of the nonnegative pointwise energies finite for
almost every \(g\), simultaneously after intersecting the countably many
conull sets. Each energy tends to zero, and density plus the unitary bound
gives strong convergence. \(\square\)

Thus on a mixing rank-one transformation with trivial weakly homoclinic
group, a successful diffuse law must have a nonsummable integrated error
for some dense test. No universal summable rate can be inserted into
(0.2). The Bernoulli long-block law has exactly this nonsummable behavior.

### Theorem 6.3 (law-level orbit-full-group no-go)

Let \(T\) be nontrivial and mixing. If a probability law \(\eta\) is
supported on the orbit full group \([T]\) and satisfies (0.2), then

\[
 \eta=\delta_e.                                        \tag{6.3}
\]

This holds without assuming that \(\eta\) is atomic or supported on
involutions.

#### Proof

First note that nontrivial mixing makes the \(\mathbb Z\)-action generated
by \(T\) essentially free. Indeed, \(\operatorname{Fix}(T^m)\) is
\(T\)-invariant. If it had positive measure for some \(m\ne0\),
ergodicity would give \(T^m=e\) modulo null sets; correlations along the
subsequence \(nm\) would then force every measurable set to have measure
zero or one. That is the excluded trivial probability algebra.

For \(g\in[T]\), there is consequently a unique integer cocycle modulo
null sets, written

\[
 gx=T^{c_g(x)}x,\qquad E_j(g)=\{x:c_g(x)=j\}.           \tag{6.4}
\]

There is no hidden measurability assumption in averaging these cells.
Choose nested finite Borel partitions \(\mathcal Q_m\) which separate
points off a null set. For every \(g\in G\), set

\[
 a_j(g)=\mu\{x:gx=T^jx\}
 =\lim_m\sum_{A\in\mathcal Q_m}
       \mu(g^{-1}A\cap T^{-j}A).                       \tag{6.4a}
\]

Each finite sum is continuous in the weak topology, so \(a_j\) is Borel.
Essential freeness makes the events
in \(j\) disjoint, and

\[
 [T]=\left\{g:\sum_{j\in\mathbb Z}a_j(g)=1\right\}    \tag{6.4b}
\]

is a Borel subset of \(G\). On \([T]\), \(a_j(g)=\mu(E_j(g))\).

We next verify the R-054 limit without any bounded-cocycle hypothesis.
For bounded \(f,h\), the identity

\[
 \langle V_{\alpha^n(g)}f,h\rangle
 =\sum_{j\in\mathbb Z}
   \int_{T^nE_j(g)}f(x)\overline{h(T^jx)}\,d\mu(x)     \tag{6.4c}
\]

follows because \(\alpha^n(g)x=T^jx\) on \(T^nE_j(g)\).
For each fixed \(j\), twofold mixing sends the corresponding integral to

\[
 \mu(E_j(g))\int f(x)\overline{h(T^jx)}\,d\mu(x)
 =\mu(E_j(g))\langle V_{T^j}f,h\rangle.                \tag{6.4d}
\]

After truncating to \(|j|\le J\), the two tails in (6.4c)--(6.4d) are
bounded by

\[
 \|f\|_\infty\|h\|_\infty
 \mu\!\left(\bigcup_{|j|>J}E_j(g)\right),             \tag{6.4e}
\]

uniformly in \(n\). They vanish as \(J\to\infty\). Approximation by
bounded functions and the uniform contraction bound then proves, for
every \(g\in[T]\), including those with unbounded cocycle,

\[
 V_{\alpha^n(g)}\longrightarrow
 P_g:=\sum_{j\in\mathbb Z}\mu(E_j(g))V_{T^j}
 \quad\text{weakly}.                                   \tag{6.5}
\]

Both \(g\mapsto\langle V_{\alpha^n(g)}f,h\rangle\) and the limiting
coefficient
\(\sum_j a_j(g)\langle V_{T^j}f,h\rangle\) are Borel and bounded by
\(\|f\|_2\|h\|_2\). Thus dominated convergence applies to every law with
\(\eta([T])=1\). On the other hand, Cauchy--Schwarz and (0.2) give

\[
 \left|\int\langle(V_{\alpha^n(g)}-I)f,h\rangle
                  \,d\eta(g)\right|
 \le \|h\|_2
 \left(\int\|(V_{\alpha^n(g)}-I)f\|_2^2d\eta(g)\right)^{1/2}
 \longrightarrow0.                                   \tag{6.5a}
\]

Consequently,

\[
 I=\int P_g\,d\eta(g)
   =\sum_{j\in\mathbb Z}p_jV_{T^j},\qquad
 p_j=\int a_j(g)\,d\eta(g).                            \tag{6.6}
\]

The Borel functions in (6.4a) make every \(p_j\) well defined, and Tonelli
gives \(p_j\ge0\) and \(\sum_jp_j=1\). For completeness, associate to
\(V_{T^j}\) the graph coupling

\[
 \Gamma_j=(x\mapsto(x,T^jx))_*\mu .                   \tag{6.6a}
\]

It satisfies
\(\int f(x)\overline{h(y)}\,d\Gamma_j
  =\langle V_{T^j}f,h\rangle\).
If \(j\ne k\), then \(\Gamma_k\) gives the graph of \(T^j\) mass
\(\mu(\operatorname{Fix}(T^{k-j}))=0\). Hence the power-graph couplings
are mutually singular and, in particular, linearly independent even for
absolutely summable signed combinations. Equality in (6.6) is equality
of the corresponding couplings, so its mass on the diagonal graph is
\(p_0=1\). Therefore

\[
 \int\mu\{c_g\ne0\}\,d\eta(g)=0,                       \tag{6.7}
\]

so \(g=e\) for \(\eta\)-almost every \(g\). All graph and cocycle
statements are modulo null sets and therefore do not depend on chosen
Borel representatives. The only periodic mixing probability algebra is
the trivial one already excluded; no periodic edge case remains.
\(\square\)

The theorem closes the most literal tower passage. Each finite law in
(2.7) may be rich and its schedule nonatomic after extra local
randomization, but no one fixed law of orbit maps survives. Since
\([T]\) is not weakly closed, moving tower laws can have limits outside it;
that observation supplies neither a compatible limiting involution field
nor the scalar fixed-space condition.

### Proposition 6.4 (the averaged graph must remain singular)

If \(T\) is mixing and \(\eta\) satisfies (0.2), then the averaged graph
coupling \(\rho_\eta\) in (1.9) has no nonzero absolutely continuous part
relative to \(\mu\otimes\mu\).

#### Proof

Under diagonal conjugation, (0.2) sends \(\rho_\eta\) weakly to the diagonal
coupling. A positive absolutely continuous subcoupling of mass \(a>0\)
would, by mixing of \(T\times T\) and \(L^1\) approximation of its density,
converge weakly to \(a\mu\otimes\mu\). Positivity would then make the
diagonal dominate \(a\mu\otimes\mu\), impossible on
\(A\times A^c\) for \(0<\mu(A)<1\). \(\square\)

An uncountable average of singular graph measures can be absolutely
continuous. The target forbids that smoothing. Successful diffuseness
must coexist with a singular averaged coupling.

---

## 7. Zero-entropy and rank-one stress

### Proposition 7.1 (the exact good-time algebra)

Let \(\mathcal P\) be a finite generating partition and let
\(G_0\subset\mathbb Z\). Put

\[
 \mathcal A(G_0)=\bigvee_{n\in G_0}T^{-n}\mathcal P.    \tag{7.1}
\]

If an automorphism \(g\) preserves every atom of every
\(T^{-n}\mathcal P\), \(n\in G_0\), then it fixes
\(\mathcal A(G_0)\) pointwise as a sigma-field. In particular,

\[
 \mathcal A(G_0)=\mathcal B\quad\Longrightarrow\quad g=e.              \tag{7.2}
\]

If the \(\mathcal P\)-process has entropy rate zero and \(G_0\) contains a
future half-line, then \(\mathcal A(G_0)=\mathcal B\). Indeed,

\[
 H(\mathcal P\mid\bigvee_{n\ge1}T^{-n}\mathcal P)=0,   \tag{7.3}
\]

and translating and iterating recovers the whole two-sided name from every
future half-line.

The stronger random-erasure theorem used in R-629 says that, for a
finite-alphabet zero-entropy source, an independent good-time mask whose
retention probabilities have a positive lower bound outside a finite set
generates the whole name almost surely. Since a typewriter has
\(P(n\text{ good})\to1\), an **independent-site** exact implementation
would therefore satisfy (7.2) almost surely and give only \(g=e\).

The schedule in Lemma 4.1 evades the premise: its long selected blocks are
strongly correlated and have upper density one along every realization,
even though each fixed late coordinate is selected with small probability.
Whether such a correlated good-time algebra leaves enough room to build a
measurable involution, while the collection of all schedules generates
ergodically, is exactly the zero-entropy compatibility problem. Finite
laws say nothing about it.

### 7.2 Mixing rank-one audit

Mixing rank-one transformations have trivial weakly homoclinic group.
Therefore Propositions 6.1--6.2 imply that any successful law on this class
must be:

1. nonatomic, apart from a possible identity atom which contributes no
   ergodicity;
2. outside the orbit full group by Theorem 6.3;
3. nonsummable in at least one dense conjugacy-energy test;
4. supported on maps with no pointwise weak-homoclinic conclusion; and
5. singular even after averaging their graph couplings.

Theorem 4.2 proves that conditions 1 and 3--4 are mutually compatible in a
Bernoulli system. Rank-one triviality therefore is a stress, not a no-go
for diffuse laws. What is absent is the conjugacy-covariant Boolean field
of independent coordinate toggles. Long rigid tower names provide every
finite schedule in Section 2, but their canonical refining laws converge
to \(\delta_e\), and their orbit-supported schedules are excluded by
Theorem 6.3.

Zero entropy alone also does not imply homoclinic triviality: known
zero-entropy examples have ergodic strong homoclinic groups. Consequently
neither entropy nor rank one may be promoted to a universal hypothesis.
They locate opposite ends of the structural range which an arbitrary
mixing construction must cover.

---

## 8. Exact frontier and quantifier audit

### 8.1 What is unconditional

For every standard diffuse p.m.p. transformation, without mixing, this
report proves:

1. the exact law/kernel/relation equivalences (1.4)--(1.11);
2. weak-law convergence \(\alpha_*^n\eta\Rightarrow\delta_e\) is exactly
   the integrated strong condition;
3. nonatomic ergodic involution laws exist inside every finite relative
   partition graphing;
4. every finite family of tests and conjugacy times admits (2.4)--(2.5);
5. whenever the displayed finite Rokhlin tower exists, it programs an
   arbitrary finite binary profile (aperiodicity supplies towers of all
   heights); and
6. the canonical refinement/Prokhorov limit is \(\delta_e\).

For mixing \(T\), it additionally proves the law-level
orbit-full-group no-go and singularity of the averaged graph coupling. For the Bernoulli shift it
constructs a complete positive example which is not pointwise weakly
homoclinic.

### 8.2 A sufficient structural input

A concrete route would be to construct, for the given \(T\), a Polish
schedule system and map \(\Phi\) satisfying all of:

\[
\begin{array}{ll}
\text{equivariance:}&\Phi\circ\beta=\alpha\circ\Phi,\\
\text{involutions:}&\Phi(y)^2=e,\\
\text{continuity:}&\Phi(y)\to e\text{ as }y\to y_0,\\
\text{entrance law:}&\beta_*^nq\Rightarrow\delta_{y_0},\\
\text{diffuseness:}&\Phi_*q\text{ is nonatomic},\\
\text{ergodicity:}&\operatorname{Fix}\{V_{\Phi(y)}:q\text{-a.e. }y\}
                     =\mathbb C1.
\end{array}                                             \tag{8.1}
\]

Theorem 5.2 would then finish the construction. Bernoulli coordinate flips
realize (8.1). A stationary entrance law is impossible, orbit-full-group
images are impossible, and finite towers do not supply a compatible
\(\Phi\). Establishing (8.1) for every mixing \(T\) is a new
solution-strength structural theorem.

### 8.3 Invalid passages

The following substitutions are not justified.

* Take weak limits of the finite-horizon laws and retain nonatomicity or
  ergodicity of their graphings.
* Give a fixed positive weight to a global ergodic law while only the
  remaining weight becomes homoclinic.
* Replace the tail in (3.6) by arbitrarily long finite windows.
* Use an \(\alpha\)-invariant or stationary schedule law; it collapses by
  (5.10).
* Infer pointwise strong or weak homoclinicity from convergence in
  \(\eta\)-probability.
* Use a summable diagonal rate on a homoclinically trivial rank-one stress.
* Average orbit-full-group tower permutations and hope diffuseness evades
  the fixed-map no-go; Theorem 6.3 is already law-level.
* Preserve all good name coordinates in a zero-entropy source without
  computing the retained algebra.
* Claim that the Bernoulli-fiber extension creates the base kernel; (5.3)
  shows that it merely compresses the law already supplied.
* Let the law depend on the conjugacy time \(n\). The target has one fixed
  \(\eta\) before \(n\to\infty\).

### 8.4 Where mixing is used

In the general-\(T\) argument, apart from using aperiodicity to invoke
Rokhlin towers when desired, mixing is used exactly three times:

1. in R-626 after a successful law has already produced \(S_\eta\), to
   conclude all finite mixing orders;
2. in the orbit-full-group limit (6.5); and
3. in Proposition 6.4 through mixing of \(T\times T\).

The Polish-law equivalence, local-swap laws, finite-horizon programming,
compactness collapse, typewriter schedule, extension equivalence, and
equivariant coding theorem do not use mixing. The zero-entropy retained
algebra audit uses entropy, not a mixing rate.

The final boundary is therefore

\[
\boxed{
\begin{array}{c}
\text{finite diffuse ergodic conjugacy profiles at every horizon}\\
\not\Longrightarrow\\
\text{one compatible nonatomic entrance law};\\[2mm]
\text{one such entrance law with an ergodic essential graphing}\\
\Longrightarrow\\
\text{one ergodic Markov-homoclinic kernel and all-order mixing.}
\end{array}}
\tag{8.2}
\]

No universal entrance law, unrestricted order descent, or counterexample
is claimed.

---

## 9. Finite checker and references

The deterministic checker verify_r632_diffuse_homoclinic.py verifies:

1. a finite partition-relative transposition law has one fixed component
   per partition atom, while adding positive global transposition weight
   makes the common fixed space scalar;
2. the finite-horizon energy is exactly the global mixing weight times its
   energy and obeys (2.4);
3. a two-track tower of commuting involutions shifts a binary conjugacy
   schedule exactly; and
4. finite typewriter candidate blocks have marginal \(1/M_k\), while every
   selected block dominates its terminal prefix, with sparse one-site noise
   making finite Walsh modes strictly contract.

The checker makes no computational claim about infinite-dimensional weak
limits, zero-entropy erasure recovery, ergodicity of an uncountable measured
relation, or multiple mixing.

### Structural references already audited in the registry

* R-054, homoclinic_fullgroup_notes.md: the full-group conjugate limit and
  individual/weak homoclinic distinctions.
* R-212, homoclinic_group_row_r212.md: the mixing rank-one weak-homoclinic
  stress and orientation audit.
* R-626, permutation_homoclinic_extension_r626.md: the shared-source
  Markov-homoclinic theorem.
* R-629, markov_information_deletion_r629.md: single-kernel packing,
  averaged-coupling singularity, and zero-entropy erasure recovery.
