# Hostile audit of R-784: recursive antidiagonal depth

## 0. Verdict

**PASS after pre-freeze arithmetic, compactness-scope, and provenance
repairs.**

The frozen R-784 bundle makes no theorem-sized claim.  Its exact
two-child midpoint recursion, centered-square recursion, non-Folner count,
compact-test lemma, approximate-invariance lemma, sampled-amplitude
compactness lemma, and finite-cutoff stress all survive independent checks.

The full tree expansion gives no hidden separability contradiction.  For
`q<D`, a branch word `theta=(theta_q,...,theta_(D-1))` has

```text
y_theta=sum_(j=q)^(D-1) theta_j 3^(j-1),
S_theta=M_D-M_q-y_theta,
L_theta=2S_theta+epsilon_D-epsilon_q.               (0.1)
```

Iterating the primary recursion gives exactly

```text
H_D(xi)=2^(-(D-q))sum_theta
 V^(-S_theta)H_q((I tensor U^(L_theta))xi),          (0.2)

c_D(xi)=2^(-(D-q))sum_theta
 <V^(-(M_q+y_theta))m,
  H_q((I tensor U^(L_theta))xi)>.                   (0.3)
```

At `q=1`, (0.3) is just the original complement packet in a different
gauge: `y_theta` runs through `W_(D-1)` and the second physical endpoint
has exponent `C_D-2y_theta`.  The mark family in (0.3) can be
Blum--Hanson-separated, but its test family moves anti-diagonally with the
same branch.  Even two Bessel families may have constant diagonal pairing.
Thus one cannot replace (0.3) by a pairing against the coherent average of
the marks.

Even granting a uniformly positive phase-thinned tree barycenter produces
only a positive-measure limsup set of response-retaining branch
**sequences**.  Typical mark sequences are weakly null and have no nonzero
norm limit.  Pairwise asymptotically orthogonal branch sequences define an
uncountable orthogonal family only in a Hilbert ultrapower, which need not
be separable.  They do not define uncountably many orthogonal vectors in
the original separable `L2`.  The missing norm retention is precisely the
strong compactness gate, while the cross terms left by the energy expansion
are full-top relative-square terms rather than proper faces.

The sampled-amplitude compactness route is rigorous but only sufficient.
On a common `L_infinity` ball, the centered-square map is `L2`-Lipschitz;
compactness or weighted compact tightness of the **sampled responses**
therefore compactifies their averages.  This is an R-771-type analytic
branch.  It neither makes the graph conditional operator compact nor
derives compactness from graph origin.  On a mixing invariant cyclic
envelope, a nonzero compact intertwiner is impossible by R-771S.

The Bernoulli construction in the primary is correctly limited to every
fixed finite cutoff.  Its observables and mark are selected after the
cutoff, and `Q=I` is the diagonal graph rather than a pairwise-separated
off-diagonal cluster.  It disproves a depth-uniform qualitative mixing
modulus over a uniformly bounded class, not the actual cofinal graph gate.

No universal multiple-mixing theorem or graph counterexample follows.

---

## 1. Frozen bundle and audit order

The audit pins the exact frozen primary bundle:

```text
r784_recursive_antidiagonal_depth_attack.md
  8746b8bebbb6fd756d4774fe19749e1b62f829297831ace51b0918ba889e2163

verify_r784_recursive_antidiagonal_depth_attack.py
  3776550a0b606c42eec1787fb958bb35dcd730ed38601a75d1d9b11e88f72048

recursive_antidiagonal_depth_attack_r784.sha256
  7d61a5c3d4682e0de3f4153b5db680aed4716cc5467037a21451362bdd1266f0
```

The primary checker and manifest both pass.  The hostile audit then checks,
in order:

1. complement orientation, midpoint parity, and both child shifts;
2. functional and marked-scalar covariance;
3. the complete multi-level tree expansion;
4. the compact, weighted-compact, and approximate-invariant sufficient
   branches;
5. the failure of weak compactness, coherent-mark averaging, and the
   separability shortcut;
6. finite-row graph multiplicativity versus post-cluster WOT scope; and
7. the exact quantifiers of the Bernoulli finite-cutoff stress.

---

## 2. Arithmetic and one-step recursion

Put

```text
C_d=sum_(j<d)3^j,
epsilon_d=C_d mod 2=d mod 2,
M_d=(C_d-epsilon_d)/2,
W_d={sum_(j<d)w_j3^j:w_j in {0,1}}.                (2.1)
```

The canonical start of a depth-`d` complement edge has newest digit zero,
so

```text
K_d={M_d-x:x in W_(d-1)}.                          (2.2)
```

The frozen first packets are correct:

```text
K_1={0},
K_2={1,2},
K_3={2,3,5,6},
K_4={7,8,10,11,16,17,19,20}.                       (2.3)
```

Splitting `W_d` according to its newest digit gives

```text
K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d),
a_d=M_(d+1)-M_d=C_d+epsilon_d,
b_d=a_d-3^(d-1)=C_(d-1)+epsilon_d.                 (2.4)
```

In particular,

```text
2a_d+epsilon_(d+1)-epsilon_d=3^d,
2b_d+epsilon_(d+1)-epsilon_d=3^(d-1).              (2.5)
```

The audit checker enumerates (2.2)--(2.5) through depth twelve.  It also
checks the exact fixed boundary:

```text
|K_d intersect (K_d+1)|=|K_d|/2,
||unif(K_d)-unif(K_d+1)||_(ell1)=1.                (2.6)
```

Thus the packet is not Folner, and no ordinary mean-ergodic inference is
available.

For

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi,         (2.7)
```

the gauge identity

```text
A_(k+c)^r'(xi)
 =U^(-c)A_k^r((I tensor U^(2c+r'-r))xi)            (2.8)
```

is exact.  Combining (2.5), covariance `QU^n=V^nQ`, and centering of the
conditional square proves both child formulas and the primary recursion

```text
H_(d+1)(xi)
 =1/2 V^(-a_d)H_d((I tensor U^(3^d))xi)
 +1/2 V^(-b_d)H_d((I tensor U^(3^(d-1)))xi).       (2.9)
```

Since `M_(d+1)=M_d+a_d`, pairing (2.9) with the midpoint mark gives

```text
c_(d+1)(xi)
 =1/2 <V^(-M_d)m,H_d((I tensor U^(3^d))xi)>
 +1/2 <V^(-(M_d+3^(d-1)))m,
             H_d((I tensor U^(3^(d-1)))xi)>.       (2.10)
```

Both payloads move.  Equation (2.9) is therefore not a closed recurrence
for the one sequence `H_d(xi)`.

---

## 3. Complete tree expansion

Fix `q<D`.  At level `j`, let `theta_j=0` select the `a_j` child and
`theta_j=1` select the `b_j` child.  Define

```text
c_j(theta)=a_j-theta_j3^(j-1),
ell_j(theta)=3^j              if theta_j=0,
             3^(j-1)         if theta_j=1.         (3.1)
```

The telescoping identities are

```text
S_theta=sum_(j=q)^(D-1)c_j(theta)
       =M_D-M_q-y_theta,

y_theta=sum_(j=q)^(D-1)theta_j3^(j-1),

L_theta=sum_(j=q)^(D-1)ell_j(theta)
       =2S_theta+epsilon_D-epsilon_q.              (3.2)
```

All source shifts and all second-slot payload shifts commute.  Induction in
`D-q` now proves (0.2).  Applying the same common unitary shift to both
entries of each scalar product gives (0.3), because

```text
M_D-S_theta=M_q+y_theta.                           (3.3)
```

The special case `q=1` is a useful scope check.  Here `M_1=0`,
`epsilon_1=1`, and `y_theta` ranges over `W_(D-1)`.  Moreover

```text
L_theta=C_D-1-2y_theta.                            (3.4)
```

The base functional `H_1` applies `A_0^1`, so its actual second endpoint
is shifted by `1+L_theta=C_D-2y_theta`.  Hence the complete recursion has
only re-expanded the original complement matching; it has not manufactured
an independent averaging direction.

### 3.1 Why coherent Blum--Hanson does not follow

If the tests in (0.3) were one fixed vector, then the diffuse average of
the orbit marks could be treated by Blum--Hanson.  They are instead

```text
R_(D,theta)=H_q((I tensor U^(L_theta))xi),          (3.5)
```

and the target is

```text
2^(-(D-q))sum_theta
 <V^(-(M_q+y_theta))m,R_(D,theta)>.                (3.6)
```

There is no identity changing (3.6) into the pairing of two coherent
averages.  Abstractly, an orthonormal family `e_theta` with
`R_(D,theta)=e_theta` has perfect Bessel bounds on both sides and every
diagonal pairing equals one.  Thus Bessel marks plus bounded or Bessel
tests do not close the diagonal.

The primary energy identity says the same thing in the fixed midpoint
gauge.  A persistent `||H_D||_2` forces far terms

```text
<R_k,V^(k-l)R_l>,
R_k=S(Q[f U^(epsilon+2k)g]),                       (3.7)
```

but both `R_k` and `R_l` move.  In the relative-square representation the
term uses four remote replicas over a common source anchor.  It is a
full-top fiber-product coefficient, not a proper-role face supplied by
lower-order mixing.

---

## 4. The Cantor/separability shortcut fails

This section grants a stronger persistence hypothesis than the primary
needs, in order to test the proposed contradiction as favorably as
possible.

Let `Omega={0,1}^{N}` carry fair product measure and identify every
depth-`D` leaf scalar with a cylinder function `z_D(omega)`.  Suppose, after
one fixed phase choice,

```text
|z_D|<=A,
int Re z_D dP>=rho>0                               (4.1)
```

on infinitely many depths.  Then

```text
E_D={omega:Re z_D(omega)>=rho/2}
```

has

```text
P(E_D)>=rho/(2A-rho)=:delta>0.                     (4.2)
```

Indeed, the integral is at most
`P(E_D)A+(1-P(E_D))rho/2`.  Since every tail union
`union_(D>=N)E_D` has measure at least `delta`, continuity from above gives

```text
P(limsup_D E_D)>=delta.                            (4.3)
```

Thus even without martingale consistency there is a positive-measure, and
hence uncountable, set of paths retaining response infinitely often.
This still does not yield a separability contradiction.

For a path `omega`, its mark at the base level in (0.3) is

```text
e_D(omega)=V^(-(M_q+y_D(omega)))m.                 (4.4)
```

If `omega` has infinitely many one-digits, then `y_D(omega)->infinity`.
Mixing gives

```text
e_D(omega) ->0 weakly,
||e_D(omega)||_2=||m||_2.                          (4.5)
```

Along depths at which a new one-digit appears, the orbit gaps escape, so
the sequence has no norm-Cauchy subsequence unless `m=0`.

For two paths differing in infinitely many digits, let `J_D` be their
largest differing digit below depth `D`.  Balanced ternary dominance gives

```text
|y_D(omega)-y_D(omega')|
 >=3^(J_D-1)-sum_(j<J_D)3^(j-1)
 >=(3^(J_D-1)+1)/2 ->infinity.                    (4.6)
```

Hence their mark sequences are pairwise asymptotically orthogonal.  Each
tail-equivalence class of paths that differ only finitely often is
countable, so one may choose uncountably many pairwise inequivalent paths
from a positive-measure limsup set.

But (4.4) gives one **sequence** per path, not one vector in the original
Hilbert space.  Every weak limit in (4.5) is the same zero vector.  Taking
classes of these sequences in a Hilbert ultrapower can create an
uncountable orthogonal family, but the ultrapower of a separable
infinite-dimensional Hilbert space is nonseparable.  This is consistent and
proves nothing about separability of the original `L2`.

The response tests paired with (4.4) may also converge only weakly.  A
nonzero diagonal pairing of two weakly moving sequences is compatible with
both weak limits being zero.  A norm-precompact response catalogue would
upgrade this situation and force decay by Lemma 3.1; that is exactly the
unproved strong compactness premise, not a consequence of the tree.

---

## 5. Compactness and finite-rank audit

### 5.1 Compact tests and approximate invariance

For a norm-precompact `C subset L2` and escaping `n_d`, mixing is uniform
on a finite norm net:

```text
sup_(h in C)|<V^(-n_d)m,h>|->0.                    (5.1)
```

This proves the primary Lemma 3.1.  Weak compactness cannot replace norm
compactness: `e_d=V^(-n_d)m` is weakly null while
`<e_d,e_d>=||m||_2^2`.

The approximate-invariance Lemma 3.2 is also correct.  If

```text
sup_d||H_d||_2<infinity,
||(V-I)H_d||_2->0,                                 (5.2)
```

split the spectral resolution at
`B_eta={z:|z-1|<eta}`.  The centered mark has no mass at `1`, and on the
complement

```text
||E(B_eta^c)H_d||_2
 <=eta^(-1)||(V-I)H_d||_2.                         (5.3)
```

The resulting bound is uniform in every orbit exponent.  No approximate
invariance estimate follows from the packet itself because (2.6) has a
fixed boundary ratio.

### 5.2 Sampled amplitudes

On the `L_infinity` ball of radius `B`, put

```text
S(q)=|q|^2-int|q|^2.
```

Then

```text
||S(q)-S(r)||_2<=4B||q-r||_2.                     (5.4)
```

Therefore a norm-precompact sampled amplitude catalogue has a
norm-precompact centered-square image.  The closed convex hull of a compact
set in a Hilbert space is compact: a finite norm net reduces its convex
hull, up to the same error, to a compact polytope in a finite-dimensional
space.  All equal-weight square averages are contained in this compact
convex hull.

The weighted extension in the primary is valid.  Clip compact
approximants pointwise into the radius-`B` disk; clipping is `L2`-Lipschitz
and preserves compactness.  A weighted mean-square amplitude error
`eta^2`, followed by Cauchy--Schwarz and (5.4), puts the averaged centered
square within `4B eta` of the compact convex hull.  This is total
boundedness of the branch averages.

A uniformly controlled finite-dimensional approximation of the sampled
amplitudes is a concrete version of this condition.  It is important that
the finite-dimensional catalogue be common and tight as depth grows.
Stagewise finite-rank approximations with growing ranges give no uniform
compact set and do not control the moving diagonal.

### 5.3 Why this is not compactness of `Q`

Only the response-weighted sampled family is assumed compact above.  If an
intertwiner `Q` were compact on a reducing mixing cyclic envelope and
`h` belonged to that envelope, then

```text
h_j=mathcal R^j h ->0 weakly,
Qh_j=V^jQh,
||Qh_j||_2=||Qh||_2.                               (5.5)
```

Compactness would force `Qh=0`.  Thus R-771S correctly rules out a nonzero
global compact-intertwiner explanation.  The only possible compactness
route here is restricted sampled compactness or annihilation of the sampled
envelope.  Literal graph origin has not been shown to provide either.

---

## 6. Graph-WOT provenance scope

At one finite graph row, pullback is a unital multiplicative algebra
homomorphism on bounded functions and respects the Koopman action.  Its
isometry statement is with respect to that row's graph law, not one fixed
product Hilbert norm.  After clustering, only pointwise weak convergence on
each previously fixed input is retained.  Multiplication and squaring are
not weakly continuous.

The primary moving-vector stress

```text
U^(n_j) ->0 weakly on L2_0,
U^(n_j)U^(-n_j)x=x                                (6.1)
```

does not pretend that choosing the second input after `j` is the legal
nested chronology.  It proves only that same-`T` multiplicativity plus
pointwise WOT convergence does not imply uniform convergence on an
arbitrary moving catalogue.  A positive proof must retain the whole marked
response in one common finite row or establish a uniform compact envelope
before passing to the cluster.

The R-666 reflection bimeasure is likewise a soft stress only.  It survives
the entire recursive diagonal while each section is Rajchman, but its orbit
conjugates do not satisfy the commuting multiplication identity of a
finite one-`T` row.  Moreover the compressed post-cluster operator
`Q^*M_mQ` is not itself entitled to that commutation identity.  This defect
is explicitly recorded in the primary.

---

## 7. Finite-cutoff Bernoulli stress

For every prescribed `D`, the primary chooses a block length `L` after
`D`, two independent Bernoulli lanes, and bounded normalized clipped block
sums `f_L,g_L`.  The exact ingredients are:

```text
int f_L^2=int g_L^2=1,
||U^n f_L-f_L||_2+||U^n g_L-g_L||_2=O(sqrt(|n|/L)),

h_L=f_L^2g_L^2-1,
||h_L||_2^2=(int f_L^4)^2-1 ->c_*>0.               (7.1)
```

With `Q=I`, every relevant antidiagonal square through depth `D` is close
to `h_L`, and the shifted mark `V^(-M_d)h_L` is also close to `h_L` when
`L` dominates `M_D`.  This yields the claimed fixed positive lower bound
simultaneously for `d<=D`.

The quantifiers are

```text
for every finite D
  there exist L(D), f_(L(D)), g_(L(D)), m_(L(D))
  such that all depths d<=D retain response.        (7.2)
```

They are not

```text
there exist fixed f,g,m
  such that cofinally many depths retain response. (7.3)
```

In addition, `Q=I` is a diagonal graph joining and does not arise as the
required pairwise-separated off-diagonal cluster.  Hence the construction
rules out a qualitative depth-uniform modulus over a uniformly bounded
observable class, but it is neither a graph-origin counterexample nor a
cofinal antidiagonal counterexample.

---

## 8. Final ledger

```text
one-step midpoint arithmetic and covariance
 -> primary functional/scalar recursion;                         PASS

iteration over the binary depth tree
 -> exact formulas (0.1)--(0.3);                                 PASS

tree expansion
 -> a second independent averaging direction;                   FALSE
                                      it is the original complement packet

coherent Blum--Hanson decay of orbit marks
 -> decay of the moving diagonal pairings;                       FALSE

positive tree barycenter
 -> positive-measure limsup set of retaining branch sequences;  PROVED
                                      under the granted phase hypothesis

uncountably many retaining branch sequences
 -> uncountably many nonzero orthogonal vectors in original L2;  FALSE
                                      weak escape / no norm limits

persistent Hilbert energy
 -> far moving relative-square cross terms;                      PROVED

far relative-square cross terms
 -> proper face controlled by lower-order mixing;                NO ARROW

norm-precompact or weighted compact-tight sampled amplitudes
 -> norm-precompact branch square averages;                      PROVED

literal graph origin
 -> sampled amplitude compactness / fixed finite rank;           OPEN

weak compactness, stagewise finite rank, or pointwise graph WOT
 -> uniform moving-diagonal control;                             FALSE

finite-cutoff Bernoulli stress
 -> failure of a depth-uniform qualitative modulus;              PASS
                                      not fixed cofinal data, Q not separated

actual cofinal graph compiler
 -> G_recursive-branch-graph-compactness/transfer;                OPEN
```

The frozen primary's scope is correct.  The recursive attack sharpens the
remaining noncompact payload-changing gate but does not settle it.

