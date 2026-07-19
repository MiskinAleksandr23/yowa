# R-817: the frozen mark closes attainment after saturation, not before

## 0. Verdict

The norm-attainment half of the R-815 hard-response route has a clean
positive answer once the missing same-row saturation estimate is supplied.
No graph-origin compactness theorem is needed for that half.

Let `Q:H->K` be a contraction and let `M<=H` be the closed pure-top
subspace.  Suppose a bounded sequence `h_n in M` satisfies

```text
||h_n||^2-||Qh_n||^2 ->0                            (0.1)
```

and one fixed output mark sees it with one persistent phase,

```text
Re <m,Qh_n> >= delta>0.                             (0.2)
```

Then a weak subsequential limit `h` is nonzero and obeys

```text
||Qh||=||h||.                                       (0.3)
```

Thus `Q|M` attains norm one.  The same result holds with the modulus in
(0.2), after a scalar phase subsequence.  This is merely weak compactness
plus the positive square root of `I-Q^*Q`; finite-dimensional orbit
compactness is not being assumed.

More importantly, the actual R-791 marked response can be put into this
form.  Let the invariant proper-product joining have source `X`, remote
roles `Y_1,...,Y_s`, and remote product marginal.  For uniformly bounded
`h_n in M`, put

```text
r_n=Qh_n,
d_n=||h_n||_2^2-||r_n||_2^2
   =E|h_n(Y)-r_n(X)|^2.                             (0.4)
```

If `d_n->0`, then the quadratic response has an approximately deterministic
pure-top lift

```text
k_n=P_top(|h_n|^2),
k_n(Y) = S(|r_n(X)|^2)+o_(L2)(1),
Qk_n   = S(|r_n|^2)+o_(L2)(1),
int Gamma_Q(k_n)->0.                                (0.5)
```

Here `S(f)=f-int f`.  The proof uses every strict proper face: `X` is
independent of `Y_I`, so the conditional expectation of `|r_n(X)|^2` on
any proper remote coalition is constant.  The finite Hoeffding formula
then gives (0.5), with the explicit error

```text
||k_n(Y)-S(|r_n(X)|^2)||_2
 <=2^(s+1) C sqrt(d_n),        ||h_n||_infinity<=C. (0.6)
```

Consequently, if the R-791 leaf-square barycenter retains one fixed marked
phase and the **average** carre-du-champ tends to zero on those same leaves,
one can select leaves with both properties.  On a subsequence either the
linear response

```text
2 Re(conjugate(c_n)Qh_n)                            (0.7)
```

or the quadratic response `S(|Qh_n|^2)` retains a fixed fraction of the
mark.  In the linear branch apply (0.1)--(0.3) to
`2 Re(conjugate(c_n)h_n)`.  In the quadratic branch apply it to `k_n` from
(0.5).  Both branches produce a nonzero attained pure-top equality.

This removes `G_hard-mode-attainment` as a separate gate **conditional on**
the actual saturation statement

```text
average_x int Gamma_Q(h_(d,x)) ->0.                 (0.8)
```

It does not prove (0.8).  R-804 and R-810 retain a marked current response,
but they do not control this conditional-variance average.  The surviving
graph-origin problem at this stage is therefore saturation / the
same-sequence diagonal-versus-offdiagonal release, not abstract norm
attainment.  After attainment, the zero-entropy deterministic top factor
still lands on the R-487 perfect-secret/PID frontier; no contradiction is
claimed here.

There is a sharp finite-palette firewall showing why the order of these
statements matters.  A mixing proper-independent joining of binary
Bernoulli roles can have

```text
||QP_top||=1,
no nonconstant equality vector,
MD(Q)=C1.                                            (0.9)
```

The construction uses a stationary mixing hard-core process of disjoint
adjacent swaps.  The source parity track is a randomly locally permuted
copy of the remote parity track.  Majority windows, built from one fixed
binary orbit palette, are approximate norm-one modes and converge weakly
to zero.  Adding an independent finite noisy-parity lane supplies an exact
fixed marked R-810 covariance at every time, but that mark is orthogonal to
the escaping hard modes.  Thus a finite palette and coexistence of a frozen
mark do not imply (0.2).

This firewall is not a separated scalar-power graph cluster.  Its hidden
site-dependent permutation changes word geometry, whereas a scalar graph
row translates every site by the same integer.  For its Bernoulli marginal,
licensed separated graph rows converge to product.  It is an analytic
firewall against an invalid compactness inference, not a graph-origin or
multiple-mixing counterexample.

---

## 1. Fixed-output-mark attainment

Let `Q:H->K` be a contraction between complex Hilbert spaces.  Write

```text
D=(I-Q^*Q)^(1/2).                                   (1.1)
```

Then for every `u in H`,

```text
||Du||^2=||u||^2-||Qu||^2.                          (1.2)
```

### Lemma 1.1 (marked approximate equality is attained)

Let `M<=H` be closed.  Suppose

```text
h_n in M,
sup_n||h_n||<infinity,
||Dh_n||->0,                                        (1.3)
```

and, for some fixed `m in K` and `delta>0`,

```text
Re<m,Qh_n> >=delta.                                 (1.4)
```

Then there is a nonzero `h in M` such that

```text
Dh=0,
||Qh||=||h||,
Re<m,Qh> >=delta.                                   (1.5)
```

#### Proof

The bounded sequence has a weakly convergent subsequence, still denoted
`h_n`, with `h_n weakly ->h`.  A closed subspace is weakly closed, so
`h in M`.  Since `D` is bounded,

```text
Dh_n weakly ->Dh.
```

But (1.3) says `Dh_n->0` strongly; hence `Dh=0`.  Weak continuity of the
fixed functional `Q^*m` passes (1.4) to the limit.  In particular `h!=0`.
Equation (1.2) gives (1.5).  QED.

The unit-norm version follows by taking

```text
||h_n||=1,             ||Qh_n||->1.                (1.6)
```

If only `|<m,Qh_n>|>=delta` is known, compactness of the unit circle gives
a subsequence of scalar phases on which (1.4) holds after rotating `h_n`.
The same proof works for a fixed input mark by replacing `m` with that
functional directly.

### Corollary 1.2 (all nonattained extremizers weakly escape)

If the equality space

```text
E={h in M:||Qh||=||h||}                             (1.7)
```

is `{0}`, every bounded sequence in `M` satisfying (1.3) converges weakly
to zero.  Hence

```text
<a,h_n>->0,              <m,Qh_n>->0               (1.8)
```

for every fixed input mark `a` and output mark `m`.

Indeed every weak cluster point belongs to `E` by the proof of Lemma 1.1.
This observation is the exact obstruction to combining a weakly escaping
norm-one sequence with the **same** fixed persistent mark.

It is not enough that a different bounded sequence `B_n` obey

```text
Re<m,B_n> >=delta.                                  (1.9)
```

To use Lemma 1.1 one needs, for example,

```text
||B_n-Qh_n||_2->0                                  (1.10)
```

on the approximate equality vectors.  R-810 currently gives

```text
B_n=P_0[Diag S_n^0+c_n],                            (1.11)
```

not (1.10).  This is the response-preserving spatialization issue; it must
not be hidden inside the word `mark`.

---

## 2. The quadratic response has a pure-top approximate lift

Let `lambda` be a joining of a source probability space `(X,mu)` and
remote role spaces `(Y_i,nu_i)`, `1<=i<=s`.  Assume:

1. the remote marginal is `nu=product_i nu_i`;
2. `X` is independent of every proper remote coalition `Y_I`;
3. `Q:L2(nu)->L2(mu)` is conditional expectation through `lambda`.

For `I subset [s]`, let `E_I` denote conditional expectation on the remote
product onto the coordinates in `I`.  The pure-top Hoeffding projection is

```text
P_top f=sum_(I subset [s])(-1)^(s-|I|)E_I f.        (2.1)
```

### Lemma 2.1 (square-to-top lift)

Let `h_n in Ran(P_top)` and suppose

```text
||h_n||_infinity<=C,
r_n=Qh_n,
d_n=E_lambda|h_n(Y)-r_n(X)|^2->0.                  (2.2)
```

Put

```text
a_n=int|r_n|^2dmu,
s_n=|r_n|^2-a_n,
k_n=P_top(|h_n|^2).                                (2.3)
```

Then

```text
||k_n(Y)-s_n(X)||_(L2(lambda))
 <=2^(s+1)C sqrt(d_n),                             (2.4)

||Qk_n-s_n||_2
 <=2^(s+1)C sqrt(d_n),                             (2.5)

int Gamma_Q(k_n)dmu
 <=2^(2s+2)C^2 d_n.                                (2.6)
```

#### Proof

The Markov `L_infinity` contraction gives `||r_n||_infinity<=C`.  Hence

```text
|||h_n(Y)|^2-|r_n(X)|^2||_2
 <=2C||h_n(Y)-r_n(X)||_2
 =2C sqrt(d_n).                                    (2.7)
```

Fix a proper `I`.  Independence of `X` and `Y_I` gives

```text
E_lambda(|r_n(X)|^2|Y_I)=a_n.                      (2.8)
```

Conditional expectation is an `L2` contraction, so (2.7)--(2.8) imply

```text
||E_I(|h_n|^2)-a_n||_2<=2C sqrt(d_n)               (2.9)
```

for every proper `I`.  The sum of the proper-set coefficients in (2.1) is
`-1`.  Therefore

```text
k_n-(|h_n|^2-a_n)
 =sum_(I proper)(-1)^(s-|I|)[E_I(|h_n|^2)-a_n].    (2.10)
```

There are `2^s-1` terms.  Combining (2.7), (2.9), and (2.10) proves
(2.4).  Applying conditional expectation over `X` proves (2.5).

Finally, `Qk_n(X)` is the orthogonal projection of `k_n(Y)` onto the
source sigma-field.  Since `s_n(X)` is an admissible source function,

```text
int Gamma_Q(k_n)
 =inf_g E|k_n(Y)-g(X)|^2
 <=E|k_n(Y)-s_n(X)|^2,                             (2.11)
```

which gives (2.6).  QED.

The lift remains uniformly bounded:

```text
||k_n||_infinity<=2^s C^2.                         (2.12)
```

Consequently, if a fixed centered mark satisfies

```text
Re<m,s_n> >=delta,                                  (2.13)
```

then (2.5) gives `Re<m,Qk_n>>=delta-o(1)`.  Equations
(2.6), (2.12), and Lemma 1.1 produce a nonzero attained equality vector in
the pure-top space.

This conclusion is stronger than merely observing that `|h_n|^2` is
approximately source measurable.  The all-proper-face hypothesis is what
removes every lower Hoeffding component and keeps a genuine top input.

---

## 3. Selecting one marked low-defect leaf

At depth `n`, let `J_n` be the finite leaf set with probability weights
`w_(n,x)`.  Suppose

```text
d_(n,x)>=0,
sum_x w_(n,x)d_(n,x)=bar d_n->0,                   (3.1)

|y_(n,x)|<=M,
sum_x w_(n,x)y_(n,x)>=delta>0.                     (3.2)
```

Here

```text
y_(n,x)=Re<m,Y_(n,x)>,                             (3.3)

Y_(n,x)=2Re(conjugate(c_(n,x))r_(n,x))
          +S(|r_(n,x)|^2),
r_(n,x)=Qh_(n,x).                                  (3.4)
```

The constants `c_(n,x)` and `h_(n,x)` are uniformly bounded, as in the
R-791 finite continuity-set catalogue.

Choose `tau_n=sqrt(bar d_n)` when `bar d_n>0`.  Markov's inequality gives

```text
sum_(x:d_(n,x)>tau_n)w_(n,x)<=sqrt(bar d_n).        (3.5)
```

The bad leaves contribute at most `M sqrt(bar d_n)` in absolute value to
(3.2).  Therefore, for all large `n`, there is a leaf `x_n` such that

```text
d_(n,x_n)<=sqrt(bar d_n)->0,
y_(n,x_n)>=delta/2.                                (3.6)
```

Split (3.4) into its linear and quadratic marked scalars.  At least one is
at least `delta/4`.  Passing to a subsequence fixes which branch occurs.

### 3.1 Linear branch

Put

```text
u_n=2Re(conjugate(c_(n,x_n))h_(n,x_n)).             (3.7)
```

This is a real pure-top input, is uniformly bounded, and

```text
Qu_n=2Re(conjugate(c_(n,x_n))r_(n,x_n)),

E|u_n(Y)-Qu_n(X)|^2
 <=4|c_(n,x_n)|^2 d_(n,x_n)->0.                    (3.8)
```

The fixed mark sees `Qu_n` by the branch choice.  Lemma 1.1 gives a
nonzero attained real pure-top equality.  No convergence of `c_(n,x_n)` is
needed; compactness of the scalar catalogue would also allow it.

### 3.2 Quadratic branch

Apply Lemma 2.1 to `h_(n,x_n)`.  The branch choice and (2.5) give

```text
Re<m,Qk_n> >=delta/4-o(1),                          (3.9)
```

while (2.6) gives vanishing defect.  Lemma 1.1 again gives a nonzero
attained pure-top equality.

### Theorem 3.1 (marked average saturation implies attainment)

Under the invariant proper-product hypotheses and the uniform boundedness
of the R-791 leaf catalogue,

```text
persistent fixed-phase marked leaf-square barycenter
+ average_x int Gamma_Q(h_(n,x))->0
=> a nonzero attained pure-top equality for Q.       (3.10)
```

The theorem is insensitive to whether the persistent leaf response chooses
the linear or quadratic part.  It is also compatible with a modulus-only
mark after a phase subsequence.

The missing premise is exactly the hard saturation statement in (0.8).
R-791 identifies it with the same-row diagonal/offdiagonal graph-limit
defect.  R-804 and R-810 have not proved it.

---

## 4. What a finite orbit palette does and does not give

Let `U` and `V` be the source and target Koopman unitaries, with

```text
QU=VQ.                                               (4.1)
```

If a candidate sequence is only a common translate of one fixed vector,

```text
h_n=U^(a_n)h,                                       (4.2)
```

then

```text
||h_n||^2-||Qh_n||^2=||h||^2-||Qh||^2.             (4.3)
```

Thus an asymptotically zero defect in (4.2) is already exact equality for
`h`.  The same holds for a finite catalogue `h^(1),...,h^(q)`: after a
subsequence the catalogue label is constant.

For products of a fixed finite color palette, reroot one exponent:

```text
U^(p_1(n))f_1 ... U^(p_d(n))f_d
=U^(p_1(n))[f_1 product_(j>1)U^(p_j(n)-p_1(n))f_j]. (4.4)
```

This yields an exact dichotomy.

1. If all relative integer patterns in (4.4) remain in a finite set, a
   subsequence has one fixed rerooted vector.  Intertwining reduces a
   vanishing defect to an attained equality immediately.
2. If a relative gap escapes, fixedness of the palette does not give norm
   precompactness or a finite-dimensional orbit span.  Pairwise-separated
   cofinal scalar-power rows lie in this second branch after collision
   groups have been removed.

Even one Bernoulli coordinate `e_0` has the orthonormal orbit

```text
e_n=U^n e_0,               n in Z.                 (4.5)
```

Hence a one-element palette may generate an infinite-dimensional, maximally
noncompact span.  Finite palette means finitely many colors, not finitely
many translated words or relative configurations.

Banach--Saks and Mazur do not repair the escaping branch.  A weakly null
approximate-extremizer sequence has convex blocks converging strongly to
zero; this extracts no nonzero equality vector.  Normalizing those small
blocks changes the estimate being used, and convex blocks are not literal
single graph rows.  If a fixed mark prevents the zero weak limit, Lemma 1.1
already gives the exact result without convexification.

---

## 5. Spectral and translate-correlation audit

For every fixed centered vector in a mixing system, its Koopman spectral
measure is Rajchman and has no atom at `1`.  Neither property is uniform
over a moving finite-palette word catalogue.  Majority windows in a fair
Bernoulli shift give the standard sharp stress:

```text
f_L=sign(sum_(t=1)^L H_t),             L odd,
||Uf_L-f_L||_2^2=O(L^(-1/2)).                       (5.1)
```

Each `f_L` has an absolutely continuous, hence Rajchman, spectral measure,
but those measures concentrate in shrinking arcs about `1`.  Also

```text
f_L weakly ->0.                                     (5.2)
```

Indeed its correlation with every fixed cylinder tends to zero by the
central binomial bound, and cylinders are dense in `L2`.

Thus pointwise Rajchman decay cannot turn a moving approximate mode into a
fixed vector.  The frozen mark changes the conclusion only if it pairs with
these same modes, in which case (5.2) is impossible by Lemma 1.1.

Fixed-lag translate correlations have the same quantifier issue.  For a
fixed `h`, mixing controls `<U^kh,h>` as `|k|->infinity`.  It gives no
uniform estimate when `h=h_n` is chosen after the lag window.  Graph-cycle
and reroot identities do close the bounded-relative-pattern branch of
Section 4.  On the escaping branch, their doubled correlation still
contains every original role, exactly as in R-798.

---

## 6. A stationary finite-binary-palette firewall

Fix `s>=2` remote roles.  For every role `i`, lane `a in {1,2}`, and
`t in Z`, let

```text
A_(i,t)^(a) in {-1,+1}                               (6.1)
```

be independent fair signs.  Put

```text
H_t^(a)=product_(i=1)^s A_(i,t)^(a).                (6.2)
```

Each `H^(a)` is a fair Bernoulli process and is independent of every proper
coalition of the role processes.

### 6.1 The mixing hard-core swap environment

Let `S=(S_t)` be the stationary Markov chain on `{0,1}` with

```text
P(1|0)=p,
P(0|0)=1-p,
P(0|1)=1,                 0<p<1.                   (6.3)
```

It is irreducible and aperiodic, hence mixing.  It has no adjacent ones.
Define the involutive permutation `pi_S` of `Z` by

```text
pi_S(t)=t+1    if S_t=1,
pi_S(t)=t-1    if S_(t-1)=1,
pi_S(t)=t      otherwise.                           (6.4)
```

Thus every marked edge `(t,t+1)` is swapped, all other sites are fixed,
and

```text
pi_S^2=Id,             |pi_S(t)-t|<=1.             (6.5)
```

The map `S->pi_S` is shift equivariant and finite radius.

Let `Z_t` be iid signs, independent of all previous variables, with

```text
E Z_t=rho,                    0<rho<1.              (6.6)
```

Define the two source lanes by

```text
U_t^(1)=H_(pi_S(t))^(1),
U_t^(2)=H_t^(2) Z_t.                                 (6.7)
```

Conditional on `S`, the first equation is only a coordinate permutation
of an iid fair process.  Conditional on `Z`, the second is a coordinatewise
sign change of another iid fair process.  Therefore `U=(U^(1),U^(2))` is a
two-lane Bernoulli process, with the same marginal system as every remote
role.

The full joining is a finite-radius factor of the product of the mixing
Markov chain `S` and iid processes.  It is therefore mixing.

### 6.2 Every strict role face is product

The remote roles are independent by construction.  Consider a face which
contains `U` but omits remote role `j`.  Conditional on `S`, `Z`, and all
the retained remote roles, equations (6.2)--(6.7) express each source lane
as a coordinate permutation and coordinatewise sign change of the missing
iid fair process `A_j^(a)`.  Its conditional law is therefore the fair
product law and does not depend on the conditioning variables.

Hence `U` is independent of every proper remote coalition.  The same
argument applies after omitting more roles.  All strict role-process
marginals are the corresponding products.

---

## 7. Exact channel norm and nonattainment in the firewall

Let `Q` be conditional expectation from all remote roles to the source.
The source depends on the remotes only through `(H^(1),H^(2))`, so first

```text
g ->E(g|H^(1),H^(2)).                               (7.1)
```

On that parity factor, `Q` is the product of the following channels.

For lane one, because `U^(1)` is independent of `S` and `pi_S` is an
involution,

```text
(Kf)(u)=E_S f(u o pi_S).                            (7.2)
```

For lane two, it is the ordinary binary-noise channel with parameter
`rho`.

### 7.1 Norm one from one fixed binary orbit palette

For odd `L`, let

```text
f_L(h)=sign(sum_(t=1)^L h_t).                       (7.3)
```

The symmetric difference between `[1,L]` and `pi_S([1,L])` has at most
four elements: only swaps crossing the two boundary edges matter.  Thus
the two majorities can differ only when

```text
|sum_(t=1)^L h_t|<=4.                               (7.4)
```

The central binomial bound gives, uniformly in `S`,

```text
P(f_L(h o pi_S)!=f_L(h))=O(L^(-1/2)),
||Kf_L-f_L||_2=O(L^(-1/4)).                         (7.5)
```

The functions `f_L` are centered unit vectors.  Viewed as functions of the
remote parities, they lie in the pure-top role sector: conditioning on any
proper role coalition leaves the missing role as a fair one-time pad.
Therefore

```text
||QP_top||=1.                                       (7.6)
```

Every `f_L` is a Boolean cylinder constructed from translates of the one
fixed binary coordinate palette.  The formula length grows with `L`; this
is precisely why `finite palette` does not mean `finite-dimensional`.
Normalized block sums give the same conclusion already in the linear span
of the orbit.

### 7.2 Equality vectors are constants

For `f in L2` on the first parity lane, Jensen's identity is

```text
int ||f o pi_S-Kf||_2^2 dnu(S)
 =||f||_2^2-||Kf||_2^2.                             (7.7)
```

If equality is attained, `f o pi_S` is the same `L2` vector for almost
every `S`.  Fix an edge `(t,t+1)` and condition on all hard-core variables
except `S_t`, on the positive event `S_(t-1)=S_(t+1)=0`.  Both values
`S_t=0` and `S_t=1` have positive conditional probability.  Their
permutations differ exactly by the adjacent transposition `tau_t`, while
all other swaps are disjoint from it.  Comparing the two versions in
(7.7) gives

```text
f o tau_t=f.                                        (7.8)
```

This holds for every `t`.  Adjacent transpositions generate all finite
coordinate permutations.  The finite-permutation invariant sigma-field of
an iid process is trivial (equivalently, approximate by cylinders and move
their coordinates to infinity).  Hence `f` is constant.

On the noisy second lane, Jensen equality forces invariance under every
finite coordinate sign flip, because both noise signs have positive
conditional probability.  Thus equality functions are independent of that
lane.  Combining the two lanes, and recalling (7.1), shows

```text
||Qg||=||g||  =>  g is constant.                   (7.9)
```

In particular the centered equality space and nontrivial multiplicative
domain are zero:

```text
E(QP_top)={0},                  MD(Q)=C1.            (7.10)
```

Equations (7.5), (7.9), and Corollary 1.2 also show directly that the
majority extremizers converge weakly to zero.

---

## 8. The frozen mark can coexist in the wrong sector

Choose a nonempty proper `I subset [s]` and, on lane two at time zero, put

```text
F=product_(i in I)A_(i,0)^(2),
G=product_(i notin I)A_(i,0)^(2),
m=U_0^(2).                                          (8.1)
```

Proper-face masking and the binary-noise equation give exactly

```text
QF=0,
QG=0,
Q(FG)=rho m.                                        (8.2)
```

Thus the R-810 same-fiber covariance is

```text
c=Q(FG)-(QF)(QG)=rho m,
Re<m,c>=rho,
||c||_2^2=rho^2.                                    (8.3)
```

The phase and mark are fixed, the color palette is finite and binary, and
the joining is mixing with all proper faces product.  Simultaneously,
lane one supplies (7.6) without attainment.  But

```text
<m,Qf_L>=0                                          (8.4)
```

for every majority extremizer, by independence of the lanes.  The mark in
(8.3) and the hard modes in (7.5) occupy orthogonal tensor sectors.

This is the sharp logical firewall:

```text
fixed persistent current mark
+ ||QP_top||=1
does not imply marked approximate extremizers.      (8.5)
```

Theorem 3.1 needs the stronger same-leaf statement supplied by average
carre-du-champ saturation.  Once that statement holds, the orthogonal-lane
escape in (8.4) is impossible.

---

## 9. Scalar graph chronology and cycle scope

At a literal scalar graph row, a role map sends every word coordinate by
one common translation:

```text
(h_t)_(t in E) ->(h_(t+n))_(t in E).               (9.1)
```

All internal differences in `E` are preserved exactly.  The firewall uses

```text
t ->pi_S(t),                                        (9.2)
```

whose displacement depends on the site.  A swap crossing the boundary of
a word changes its internal coordinate pattern.  Majority windows ignore
this `O(boundary)` error asymptotically, which creates (7.5), but the exact
graph-cycle identity (9.1) is absent.

The hidden process `S` is also not a scalar cofinal parameter.  It changes
along the orbit and is averaged inside the joining.  There is no sequence
of pairwise-separated scalar powers of the Bernoulli base whose graph
clusters give this joining: Bernoulli shifts are mixing of all orders, so
all such clusters are product.  Therefore (6.1)--(8.5) cannot be cited as a
dynamical counterexample.

Conversely, scalar-power chronology alone does not prove norm compactness
for the actual complete rows.  After rerooting, their relative scalar
powers are cofinal and pairwise separated, so they are in the escaping
relative-pattern branch of Section 4.  A graph-specific proof must instead
establish (0.8), or directly establish the response-preserving approximation
(1.10).  Once it does, Theorem 3.1 handles weak escape and attainment.

The exact graph-cycle ledger is therefore:

```text
bounded relative word pattern
 -> exact attainment by intertwining;                       PROVED

cofinal separated relative pattern
 -> finite-palette orbit compactness;                        FALSE

cofinal separated pattern + persistent marked barycenter
 -> marked approximate hard modes;                           OPEN
                                      equivalent saturation bridge

the same + average Gamma release
 -> nonzero attained pure-top equality;                      PROVED
                                      Theorem 3.1
```

---

## 10. Final implication table

```text
bounded approximate equality modes
+ one fixed output mark on those modes
 -> nonzero attained equality;                               PROVED

nonattained norm-one modes
 -> weak escape from every fixed mark;                        PROVED

small Gamma(h_n) + proper-product faces + uniform L_infinity
 -> quadratic pure-top lift k_n with small Gamma;             PROVED

persistent average marked R-791 leaf response
+ average leaf Gamma ->0
 -> attained nonzero pure-top equality;                       PROVED

R-804/R-810 persistent current mark
 -> average leaf Gamma ->0;                                   OPEN
                                      same-sequence saturation

one fixed finite binary orbit palette
 -> finite-dimensional/precompact orbit span;                 FALSE
                                      Bernoulli orbit / firewall

mixing + proper faces + finite palette
+ ||QP_top||=1
 -> norm attainment;                                          FALSE
                                      random-swap firewall

the same + an unrelated frozen marked covariance
 -> marked hard extremizers;                                  FALSE
                                      two orthogonal lanes

literal cofinal scalar graph origin
 -> exclusion of the random-swap firewall mechanism;          TRUE
                                      exact word geometry differs

literal graph origin
 -> average Gamma saturation;                                 OPEN

attained top equality after Pinsker localization
 -> mixing zero-entropy deterministic top factor;             PROVED

such a factor
 -> contradiction;                                            OPEN
                                      R-487/PID frontier
```

The gain of R-817 is therefore exact but conditional: after saturation,
there is no further norm-attainment compactness gap.  Before saturation,
finite palette, Rajchman spectra, Banach--Saks, graph rerooting, and a mark
living in another response sector do not supply the missing same-vector
coupling.

## Frozen inputs

```text
r791_carre_du_champ_multiplicative_domain_attack.md
r798_uniform_spectral_exclusion_graph_origin_attack.md
r804_positive_block_subcube_packet_bridge_attack.md
r810_current_energy_crossed_variance_comparison_attack.md
r813_finite_color_cluster_ergodicity_direct_attack.md
r815_hard_response_equality_pid_frontier_attack.md
zero_entropy_secret_factor_r487.md
```

