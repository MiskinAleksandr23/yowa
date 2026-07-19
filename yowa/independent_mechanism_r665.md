# R-665: real-stable generating polynomials and Rayleigh-difference descent

## 0. Operation and status

This branch tests a complex-analytic negative-dependence operation not used by
the current automata, toric-minor, inducing, rematching, or product-chart
families: **real stability of the multiaffine probability generating
polynomial**, and the resulting Rayleigh-difference inequalities.

For a sign vector \(Z=(Z_1,\ldots,Z_r)\in\{-1,1\}^r\), put
\(B_i=(1+Z_i)/2\) and

\[
 P(z_1,\ldots,z_r)=\mathbb E\prod_{i=1}^r z_i^{B_i}.
\]

If every proper sign marginal is fair product and
\(\rho=\mathbb E\prod_i Z_i\), Fourier inversion gives the exact polynomial

\[
 P_\rho(z)=2^{-r}\left\{\prod_i(1+z_i)
               +\rho\prod_i(z_i-1)\right\}.                 \tag{0.1}
\]

For a multiaffine polynomial define

\[
 \Delta_{ij}P=(\partial_iP)(\partial_jP)-P\,\partial_{ij}P.
\]

Putting \(z_k=x_k\in\mathbb R\) for \(k\ne i,j\), direct expansion of
(0.1) gives the first invariant of this branch:

\[
 \boxed{\Delta_{ij}P_\rho(x)
 =-2^{2-2r}\rho\prod_{k\ne i,j}(x_k^2-1).}                 \tag{0.2}
\]

A nonnegative-coefficient multiaffine real-stable polynomial has
\(\Delta_{ij}P(x)\ge0\) for every real \(x\).  Since the sign of the product
in (0.2) can be reversed when \(r\ge3\), real stability forces
\(\rho=0\).  The report below quantifies the approximate version and audits
whether scalar off-diagonal graph origin can supply stability.  It does not
assume that implication.

The exact verdict is that the operation gives a fully quantified descent
whenever the orbit catalogues are real stable, but scalar graph origin does
not imply stability.  One finite orbit catalogue of an all-orders-mixing
Bernoulli or primitive Markov automorphism can have polynomial (0.1),
including hard parity in the role-labelled Bernoulli construction.  No
finite stress below is mistaken for one persistent row of fixed readers.

## 1. Elementary Rayleigh theorem and exact rigidity

A polynomial with real coefficients is **real stable** if it is nonzero
whenever every variable lies in the open upper half-plane.  Real
specialization, differentiation, and locally uniform limits preserve real
stability or give the zero polynomial.

### Lemma 1.1 (the needed Rayleigh implication)

If a real multiaffine polynomial \(P\) is real stable, then for every pair
\(i\ne j\) and every real vector \(x\),

\[
 \Delta_{ij}P(x)
 :=\partial_iP(x)\partial_jP(x)-P(x)\partial_{ij}P(x)\geq0. \tag{1.1}
\]

**Proof.**  Specialize all variables other than \(i,j\) to the indicated
real values, using limits from the upper half-plane.  The resulting
bivariate polynomial is either zero or

\[
 q(s,t)=a+bs+ct+dst.
\]

For \(t\) in the upper half-plane, its root in \(s\) is

\[
 s(t)=-\frac{a+ct}{b+dt},\qquad
 \operatorname {Im}s(t)=
 \frac{ad-bc}{|b+dt|^2}\operatorname {Im}t.
\]

Stability excludes \(s(t)\) from the upper half-plane, so \(bc-ad\geq0\).
But \(bc-ad=\Delta_{st}q\), which is independent of \(s,t\) by
multiaffinity.  Degenerate denominators follow by continuity.  This proves
(1.1).  Only this implication, not the converse characterization, is used
below.  \(\square\)

### Lemma 1.2 (pure-top real-stability rigidity)

Let \(r\ge3\).  If a law on fair signs has every proper marginal equal to
the fair product law and its probability generating polynomial is real
stable, then the law is the full product law.

**Proof.**  Fourier inversion gives (0.1).  For \(i=1,j=2\), write

\[
 U=\prod_{k=3}^r(1+x_k),\qquad
 V=\rho\prod_{k=3}^r(x_k-1).
\]

After suppressing the harmless factor \(2^{-r}\), the coefficients of
\(1,z_1,z_2,z_1z_2\) are \(U+V,U-V,U-V,U+V\).  Hence

\[
 \Delta_{12}P_\rho=2^{-2r}\{(U-V)^2-(U+V)^2\},
\]

which is (0.2).  Taking all \(x_k=2\) and then taking \(x_3=0\),
\(x_4=\cdots=x_r=2\), produces opposite signs when \(\rho\ne0\).
Lemma 1.1 forces \(\rho=0\).  \(\square\)

### Lemma 1.3 (biased binary rigidity)

Let \(r\ge3\).  Let \(B_i\) have prescribed product marginal
\(\Pr(B_i=1)=p_i\in(0,1)\), and put \(q_i=1-p_i\).  If every proper
marginal of a law \(\mu\) is that product law, its generating polynomial
has the unique form

\[
 P_\mu(z)=\prod_{i=1}^r(q_i+p_i z_i)
              +\kappa\prod_{i=1}^r(z_i-1).                    \tag{1.2}
\]

Indeed, the difference from the product polynomial vanishes whenever any
\(z_i=1\); multiaffinity makes it a scalar multiple of the displayed full
product.  Direct summation also gives

\[
 \kappa=\mathbb E_\mu\prod_i(B_i-p_i).                         \tag{1.3}
\]

For any \(i\ne j\), set

\[
 U=\prod_{k\ne i,j}(q_k+p_kx_k),\qquad
 V=\kappa\prod_{k\ne i,j}(x_k-1).
\]

The four bivariate coefficients give the exact cancellation

\[
 \boxed{\Delta_{ij}P_\mu(x)=-UV.}                              \tag{1.4}
\]

Every factor in \(U\) is positive both when all \(x_k>1\) and when exactly
one \(x_k=0\).  The factor \(V\) changes sign.  Thus real stability forces
\(\kappa=0\).  If a marginal is degenerate, the corresponding centered
factor is zero and there is no full interaction to detect.

The restriction \(r\ge3\) is essential.  For \(r=2\), fair marginals and

\[
 P(z_1,z_2)=(z_1+z_2)/2
\]

give a real-stable polynomial (the sum of two upper-half-plane numbers
cannot vanish), while \(\kappa=-1/4\) and
\(\Delta_{12}P=1/4\).  There is then no third real test coordinate with
which to reverse the sign in (1.4).

## 2. A compact quantitative aperture

The stability obstruction is robust on two fixed real test points; no
global approximate-stability assertion is used.

Let \(\mu\) be a law on \(r\) signs, let

\[
 \rho=\mathbb E_\mu\prod_{i=1}^rZ_i,\qquad
 \epsilon=\max_{\varnothing\ne S\subsetneq[r]}
       \left|\mathbb E_\mu\prod_{i\in S}Z_i\right|.            \tag{2.1}
\]

Let \(\lambda_\rho\) be the pure-top law in (0.1), and define

\[
 \delta_r(\epsilon)=(1-2^{1-r})\epsilon.                       \tag{2.2}
\]

Fourier inversion gives, at every atom,

\[
 |\mu(z)-\lambda_\rho(z)|
 \le2^{-r}(2^r-2)\epsilon=\delta_r(\epsilon).                 \tag{2.3}
\]

At \(z_i=z_j=0\) and \(|x_k|\le2\), each of the four quantities
\(P,\partial_iP,\partial_jP,\partial_{ij}P\) changes by at most

\[
 e=3^{r-2}\delta_r(\epsilon),                                 \tag{2.4}
\]

because its coefficient sum has weight at most
\(\prod_{k\ne i,j}(1+|x_k|)\).  The four corresponding quantities for a
probability law have modulus at most \(M=2^{r-2}\).  Expanding the two
quadratic products therefore gives

\[
 |\Delta_{ij}P_\mu(x)-\Delta_{ij}P_{\lambda_\rho}(x)|
 \le L_r(\epsilon),                                           \tag{2.5}
\]

where

\[
 L_r(\epsilon)=4\,6^{r-2}\delta_r(\epsilon)
                 +2\,9^{r-2}\delta_r(\epsilon)^2.             \tag{2.6}
\]

If \(P_\mu\) is real stable, apply (2.5) at

\[
 x^+=(2,\ldots,2),\qquad x^-=(0,2,\ldots,2).                  \tag{2.7}
\]

For one of these points the pure-top Rayleigh difference is negative with
modulus at least \(2^{2-2r}3^{r-3}|\rho|\).  Hence

\[
 \boxed{|\rho|\le
 2^{2r-2}3^{3-r}L_r(\epsilon).}                               \tag{2.8}
\]

This deliberately crude constant is uniform in the moving tuple and tends
to zero with \(\epsilon\) for every fixed \(r\).

## 3. Conditional least-order descent for arbitrary signed rows

Let \(T\) be one fixed invertible probability-preserving transformation.
Fix \(r\ge3\), fixed events \(A_1,\ldots,A_r\), and an arbitrary integer
row \((n_{1,m},\ldots,n_{r,m})\) whose pairwise differences tend to
infinity.  Let \(\mu_m\) be the law of

\[
 (1_{A_1}\circ T^{n_{1,m}},\ldots,
  1_{A_r}\circ T^{n_{r,m}}).                                  \tag{3.1}
\]

### Proposition 3.1 (real-stable row descent)

Assume all mixing orders below \(r\) and assume every \(P_{\mu_m}\) is real
stable for all sufficiently large \(m\).  Then \(\mu_m\) converges to the
product of its fixed one-coordinate marginals.  In particular the
order-\(r\) event correlation converges to the product.

**Proof.**  Any subsequence has a further subsequence on which \(\mu_m\)
converges, since its alphabet is finite.  Lower-order mixing on every
inherited signed subrow makes every proper marginal of the limit the fixed
product marginal.  Coefficientwise limits of real-stable polynomials are
real stable or zero; the value at \((1,\ldots,1)\) is one, so the limit is
not zero.  If every one-coordinate marginal is nondegenerate, Lemma 1.3
forces its top coefficient \(\kappa\) to vanish.  If one is degenerate, the
joint law already equals that fixed coordinate times its proper
\((r-1)\)-marginal, which is product.  Thus every cluster point is the
product law, proving the ordinary full-sequence limit.  Negative times never
entered the argument.  \(\square\)

Beginning with twofold mixing and applying Proposition 3.1 inductively
would give all finite orders **if** scalar graph origin forced real
stability of every selected event catalogue.  It does not.  The proposition
is a special structural theorem, not the unrestricted Rokhlin conclusion.

For fair signs, (2.8) is a quantitative version: lower-order mixing makes
\(\epsilon_m\to0\), so stability forces the top moment to zero without a
rate comparison.  The readers are fixed before \(m\), and the row may be
signed, interlaced, or superlacunary.

## 4. Exact failure of graph-origin inheritance

### 4.1 One Bernoulli automorphism, every fixed signed tuple, hard included

Fix \(r\), \(|\rho|\le1\), and any one tuple of distinct integers
\((n_1,\ldots,n_r)\).  Let the base alphabet be \(\{-1,1\}^r\) with law

\[
 \lambda_\rho(z)=2^{-r}\left(1+\rho\prod_i z_i\right),         \tag{4.1}
\]

and let \(T\) be the Bernoulli shift on iid copies of this alphabet.  Write
\(x_k^{(i)}\) for component \(i\) of the symbol at site \(k\), and define
the fixed role reader

\[
 f_i(x)=x_{-n_i}^{(i)}.                                        \tag{4.2}
\]

With the convention \((Tx)_k=x_{k+1}\),

\[
 (f_1\circ T^{n_1},\ldots,f_r\circ T^{n_r})
 =(x_0^{(1)},\ldots,x_0^{(r)})                                \tag{4.3}
\]

has law \(\lambda_\rho\).  The ambient \(T\) is Bernoulli and mixing of all
orders, yet (0.2) says this literal graph catalogue is not real stable when
\(\rho\ne0\).  This works at hard parity \(|\rho|=1\) as well.  The readers
are fixed for the chosen catalogue but encode its tuple, so this is not an
infinite constant-reader counterexample.

### 4.2 One homogeneous reader in a primitive Markov/lane system

For a stronger soft finite-stage stress, take \(|\rho|<1\) and prescribe the
stationary \(r\)-block law (4.1) for consecutive signs.  Its prefix and
suffix of length \(r-1\) are both uniform.  The canonical
order-\((r-1)\) transition is

\[
 \Pr(z_{r-1}\mid z_0,\ldots,z_{r-2})
 =\frac{1+\rho\prod_{i=0}^{r-1}z_i}{2}.                        \tag{4.4}
\]

Both successors have positive probability.  The state graph is the full
binary de Bruijn graph, hence irreducible, and the all-plus state has a
positive self-loop.  The two-sided path shift \(R\) is therefore a
primitive finite-state Markov automorphism, mixing of every finite order,
whose one coordinate reader \(F(\omega)=\omega(0)\) has exact \(r\)-block
law \(\lambda_\rho\).

To put the block at any prescribed fixed gap \(D\ge1\), take \(D\)
independent lanes and define

\[
 T_D(\omega_0,\ldots,\omega_{D-1})
 =(\omega_1,\ldots,\omega_{D-1},R\omega_0).                    \tag{4.5}
\]

Then \(T_D^D=R^{\times D}\), so \(T_D\) is invertible and mixing of all
orders: on a putative bad row, pass to one of the finitely many constant
residue patterns modulo \(D\), then use all-order mixing of \(R^{\times D}\).
The single reader \(G(\omega)=\omega_0(0)\) satisfies

\[
 (G,G\circ T_D^D,\ldots,G\circ T_D^{(r-1)D})
 \sim\lambda_\rho.                                             \tag{4.6}
\]

Thus homogeneous readers and literal powers still do not provide real
stability at one finite scale.  For each fixed \(T_D\), all-order mixing
makes its top coefficient vanish when the gap subsequently tends to
infinity.  Changing \(D\) changes the automorphism/lane count and is not a
persistent bad row.

## 5. External fields and thinning cannot repair the failure

Two standard stability-preserving operations do not create the missing
property nondegenerately.

* A positive external field sends \(P(z)\) to
  \(P(a_1z_1,\ldots,a_rz_r)\), up to normalization, with every \(a_i>0\).
* Independent retention sends it to
  \(P(1-p_1+p_1z_1,\ldots,1-p_r+p_rz_r)\), with
  \(0<p_i\leq1\).

Each coordinate substitution is a real affine bijection of the upper
half-plane onto itself.  Consequently the transformed polynomial is real
stable **if and only if** the original polynomial is real stable.  Such an
operation cannot turn (4.1) into a stable law while retaining every role.
A degenerate \(p_i=0\) deletes a role and erases the top interaction; that
is not an order-preserving descent.  Marginalization and conditioning
preserve stability when it is already present, but graph origin supplies no
initial stability to preserve.

## 6. Registry classification and quantifier audit

The concrete invariant is the sign-changing Rayleigh difference (0.2), or
its biased form (1.4).  Its strongest proved consequence is Proposition 3.1
for one fixed scalar automorphism, fixed readers, every fixed finite arity,
and every ordinary arbitrary signed pairwise-separated row.

The first false inference is

\[
 \text{finite off-diagonal graph law of a mixing scalar }T
 \quad\Longrightarrow\quad\text{real-stable generating polynomial}.
\]

Equations (4.1)--(4.6) refute it inside all-orders-mixing systems.  The
materially revised possible input would be an **infinite-catalogue stability
aperture**: prove that every least-order persistent row has distance tending
to zero from the real-stable probability polynomials, or merely that its two
fixed Rayleigh tests in (2.7) have asymptotically nonnegative differences.
By (2.8), the latter already kills the top coefficient.  Formulated for
every least bad row, this assertion is target-sufficient and hence
theorem-strength; it is not derived here.

No compactness extraction is used as a final conclusion: Proposition 3.1
uses cluster points only to prove uniqueness and therefore ordinary
convergence.  No finite catalogue, Markov completion, role-dependent reader,
or changing lane system is presented as a persistent counterexample.  The
positive induction begins at order two and works one fixed \(r\) at a time;
there is no unjustified “three implies all” step and no restriction to
positive times or arithmetic progressions.

## 7. Verification

The script 'verify_r665_independent_mechanism.py' uses exact rational
arithmetic for the pure-top and biased Rayleigh identities, the compact
perturbation constant, nondegenerate affine reflection, the Bernoulli role
alignment, the canonical primitive Markov completion, and the lane identity.
It is a finite algebra ledger, not a computational claim about the
unrestricted conjecture.

The frozen commands are

    python3 -m py_compile verify_r665_independent_mechanism.py
    python3 verify_r665_independent_mechanism.py

and the output is

    R-665 real-stability, Rayleigh, perturbation, Markov, and lane ledgers passed

The frozen checker SHA-256 is

    9906b991bbf2eb6566ca699a4cb3004ea9276f706b5f74082ae8c44af605d9c5
    verify_r665_independent_mechanism.py

**Status:** conditional arbitrary-signed-row descent proved; finite
graph-origin inheritance falsified; the unrestricted multiple-mixing
assertion is not proved by this branch.
