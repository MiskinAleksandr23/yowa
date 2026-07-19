# R-216: absolutely continuous spectrum does not spatialize a homoclinic symmetry

## 0. Verdict

Four rigorously necessary properties of an R-202 threshold-minimal bad
factor are:

1. ordinary twofold mixing;
2. zero entropy, with the retained defect localized in the Pinsker algebra;
3. a centered maximal spectral type which is not purely singular with
   respect to Haar measure;
4. triviality of the prescribed all-difference strong homoclinic group for
   the fixed bad array.

These four properties do not force a spatial homoclinic automorphism, a
Bernoulli factor, a Gaussian factor, or an entropy contradiction.  The
time-one map of the classical horocycle flow on a compact hyperbolic
surface is an exact stress: it is mixing, has zero entropy, has countable
Lebesgue spectrum, and has trivial prescribed-difference group for the
array `(0,m,2m)`.  It is in fact mixing of all orders, so it supplies every
structural property except a bad row, as required for a no-go stress.

The obstruction is exact.  An absolutely continuous spectral subspace is
only a reducing Hilbert subspace.  A measurable factor requires a positive
unital conditional-expectation projection and multiplicative closure;
neither is supplied by the spectral theorem.  Classical geodesic and
horocycle flows sharpen the point: they have isomorphic Koopman spectra but
opposite homoclinic behavior (ergodic versus trivial homoclinic group).

## 1. What Host's theorem actually contributes

Let `sigma_T` denote the maximal spectral type of the Koopman operator on
`L2_0(X,mu)`.  Host's 1991 theorem has the exact form relevant here:

> Every pairwise-independent joining of weakly mixing systems with purely
> singular maximal spectral types is the independent joining.  In
> particular, a mixing probability automorphism whose centered maximal
> spectral type is singular is mixing of all finite orders.

The probability, weak-mixing/mixing, and singularity hypotheses are all
essential parts of the imported statement.  Applied contrapositively to a
mixing automorphism which fails a finite mixing order, it gives only

```text
sigma_T is not singular with respect to Haar measure m_T.       (1.1)
```

Writing the Lebesgue decomposition

```text
sigma_T=(sigma_T)_s+(sigma_T)_ac,                             (1.2)
```

(1.1) says

```text
(sigma_T)_ac !=0.                                             (1.3)
```

It does not say that the whole maximal type is Lebesgue, that the
absolutely continuous part has finite or homogeneous multiplicity, that it
contains a bounded generator, or that its orthogonal projection is a
conditional expectation onto a factor.  No quantitative lower bound on
the density or spectral multiplicity is provided.

For comparison with R-212, use `C_n(S)=T^nST^(-n)`, fix the actual
separated array `a(m)`, and put

```text
G_a(T)={S:C_(a_i(m)-a_j(m))(S)->Id strongly
             for every ordered i!=j}.                         (1.4)
```

R-212 proves more than failure to find an ergodic group: in the
threshold-minimal bad factor, the factor fixed by `G_a(T)` retains the
entire fixed cluster defect, so minimality forces

```text
G_a(T)={Id}.                                                   (1.5)
```

Thus the proposed new inference would have to be

```text
mixing + h(T)=0 + (sigma_T)_ac!=0
  => some nontrivial spatial homoclinic automorphism,          (1.6)
```

or a variant using the specified array.  Section 3 gives an exact
counterexample to (1.6).

## 2. Hilbert spectral data versus a measurable factor

Let

```text
H_ac=E_U(ac)L2_0(X,mu)                                      (2.1)
```

be the absolutely continuous spectral subspace.  It is a nonzero closed
reducing subspace under (1.3), and the orthogonal projection `P_ac`
commutes with the Koopman unitary `U`.

A `T`-factor `F`, however, gives the much stronger projection

```text
E_F:L2(X,mu)->L2(F),                                        (2.2)
```

which is

```text
positive, unital, self-adjoint, idempotent,
an L-infinity contraction, and U-commuting.                  (2.3)
```

Its bounded range is a unital algebra and a lattice.  A spectral projection
has only self-adjointness, idempotence, and commutation with `U`; in general
it is neither positive nor multiplicatively closed.  Adding the constants
to `H_ac` does not repair these missing Markov properties.

Likewise, a unitary intertwiner from a regular representation into `H_ac`
does not preserve products or joint distributions.  Applying the Gaussian
functor to the regular representation constructs a new external Gaussian
system.  It does not construct a factor map from the original probability
space into that Gaussian system.

This distinction cannot be repaired by knowing that the whole centered
space is Lebesgue: systems with countable Lebesgue spectrum can have zero,
positive, or infinite entropy and radically different spatial
homoclinic groups.

## 3. Exact horocycle stress

Let

```text
G=PSL(2,R),
Gamma<G a torsion-free cocompact lattice,
X=Gamma\G,
mu=normalized Haar measure,                                (3.1)
```

and let

```text
u_t = [[1,t],[0,1]],
h_t(x)=x u_t,
T=h_1.                                                     (3.2)
```

This is a smooth invertible probability automorphism of a standard
nonatomic space.

### 3.1 Mixing

The Koopman representation of `G` on `L2_0(Gamma\G)` has no invariant
vectors.  The Howe--Moore theorem makes every matrix coefficient tend to
zero when the group element escapes compact sets.  Since `u_n->infinity`
in `G`,

```text
<U_T^n f,g> ->0    as |n|->infinity                    (3.3)
```

for all centered `f,g`.  Thus `T` is mixing.

### 3.2 Zero entropy and full Pinsker algebra

In a left-invariant frame, the derivative of `h_n` is represented by
`Ad(u_n)` up to a fixed change of norm.  Since `u_n` is unipotent,

```text
||D h_n|| <= C(1+|n|)^2.                               (3.4)
```

All Lyapunov exponents of the smooth map `T` therefore vanish.  Ruelle's
entropy inequality gives

```text
h_mu(T)=0.                                              (3.5)
```

Consequently the Pinsker algebra is the whole probability algebra.  By
Krieger's finite-generator theorem the system also admits a finite
generator, so the R-189 future-tail formulation may be used without adding
symbolic or finite-entropy assumptions.

### 3.3 Countable Lebesgue spectrum

The classical representation-theoretic spectral theorem for the
horocycle flow says that its restriction to `L2_0(X,mu)` has countable
Lebesgue spectrum.  Equivalently, the continuous-flow representation is a
countable sum of regular representations of `R`.  Restricting to time one
pushes Lebesgue measure on `R` to Haar measure on the circle and gives

```text
sigma_T equivalent to m_T
with countable multiplicity.                            (3.6)
```

In particular, (1.3) holds in the strongest possible form: the whole
centered maximal type is absolutely continuous.

### 3.4 Trivial strong homoclinic group

Ratner's rigidity for the classical horocycle flow implies that its strong
homoclinic group is trivial.  In the formulation recorded explicitly by
Ryzhikov,

```text
H_flow={S:h_(-t) S h_t ->Id strongly as t->+infinity}
       ={Id}.                                             (3.7)
```

The corresponding time-one group is also trivial.  Indeed, suppose

```text
T^(-n) S T^n ->Id strongly.                              (3.8)
```

For `t=n+s`, `0<=s<1`,

```text
h_(-t) S h_t
 =h_(-s)(h_(-n) S h_n)h_s.                              (3.9)
```

For a fixed `f in L2`, the set
`{V_(h_s)f:0<=s<=1}` is compact by strong continuity.  A uniformly bounded
sequence of operators converging strongly to zero converges uniformly on
compact subsets.  Hence (3.8) and (3.9) give convergence for all real
`t->infinity`, putting `S` in (3.7).  Thus `S=Id`.

Now take

```text
a(m)=(0,m,2m).                                          (3.10)
```

The ordered differences include `-m`, so the group (1.4) is contained in
the time-one group (3.8).  Therefore

```text
G_a(T)={Id}.                                            (3.11)
```

This is the same literal prescribed-difference property forced by R-212,
not merely triviality of the centralizer or absence of a known symmetry.

### 3.5 It is not a Rokhlin counterexample

Marcus's theorem applies to the geodesic renormalization of the horocycle
flow and proves that `h_t` is mixing of all degrees.  Hence its time-one
map `T` is mixing of every finite order for arbitrary pairwise-separated
integer tuples.  The example is deliberately a stress for the four
structural consequences, not a bad transformation.

Combining (3.3), (3.5), (3.6), and (3.11) proves that the four properties
listed in Section 0 are jointly consistent.

## 4. No Bernoulli or Gaussian spatialization

The horocycle stress also rules out two common hidden strengthenings of
(1.3).

First, `T` has no nontrivial Bernoulli factor.  Entropy decreases under a
factor, while every nontrivial Bernoulli `Z`-shift has strictly positive
(possibly infinite) entropy.  Equation (3.5) excludes such a factor.

Second, `T` has no nontrivial Gaussian factor.  If `Y` were one, its
nonzero first Gaussian chaos would embed as a reducing subspace of
`L2_0(X)`.  By (3.6) its spectral type would be nonzero and absolutely
continuous.  One nonzero first-chaos vector already generates a cyclic
Gaussian subfactor with such a spectral measure.  The standard Gaussian
entropy dichotomy says that a Gaussian
automorphism has zero entropy exactly when its first-chaos spectral type is
singular; a nonzero absolutely continuous part gives infinite entropy.
Thus `Y` would have infinite entropy,
contradicting monotonicity from (3.5).

So even *pure countable Lebesgue spectrum on the entire centered space*
does not produce either requested spatial factor.  A fortiori the mere
nonzero component (1.3) obtained from Host's contrapositive does not do so.

## 5. Spectral isomorphism does not control homoclinic groups

There is an even sharper paired audit on the same homogeneous space.
Classically, the geodesic flow and the horocycle flow have isomorphic
countable-Lebesgue Koopman representations on the centered spaces.  Their
homoclinic behavior is opposite:

* for the geodesic flow, a stable horocycle subgroup is contained in the
  strong homoclinic group and acts ergodically, so that homoclinic group is
  ergodic;
* for the horocycle flow, (3.7) says the strong homoclinic group is
  trivial.

Ryzhikov records this exact comparison as an illustration that homoclinic
ergodicity is a metric, not spectral, invariant.  Therefore no construction
depending only on the maximal spectral type, its multiplicity, tensor
powers, or a unitary model can select a nontrivial spatial homoclinic
automorphism.  Such a construction would give the same answer for these
spectrally isomorphic flows and contradict one of the two known groups.

## 6. Exact conclusion and reopening condition

The combined necessary package yields the following and no more:

```text
threshold-minimal bad factor
  => mixing, zero entropy, nonzero AC spectral component,
     and trivial prescribed-difference strong homoclinic group.          (6.1)
```

The horocycle time-one map satisfies the right side of (6.1) for the
explicit separated array (3.10), while possessing no nontrivial Bernoulli
or Gaussian factor and no nontrivial strong homoclinic automorphism.  Thus
the four properties cannot force a contradiction.

No assertion is made that every sparse `P`-homoclinic group of the
horocycle map is trivial.  The array (3.10) is chosen so that one ordered
difference runs through every integer and the rigorously known global
strong group applies.  This is sufficient to refute an implication using
only the four listed properties, but it does not erase additional
origin-specific information which a hypothetical bad sparse array might
carry.

A viable reopening must use additional structure tied simultaneously to
the *same nonproduct off-diagonal cluster* and to the AC spectral subspace,
for example a positive/unital intertwiner whose range is an algebra, or a
fixed bounded Gaussian family with verified joint Gaussian moments.  A
unitary spectral embedding, an AC spectral projection, or an externally
constructed Gaussian action is insufficient.

Named results used with their exact roles:

1. B. Host, *Mixing of all orders and pairwise independent joinings of
   systems with singular spectrum*, Israel J. Math. 76 (1991), 289--298:
   PID for weakly mixing singular-spectrum systems and the multiple-mixing
   corollary for mixing systems.
2. Howe--Moore matrix-coefficient decay for the mixing assertion (3.3).
3. The classical representation theorem giving countable Lebesgue spectrum
   for horocycle flows and each nonzero time map.
4. Ratner rigidity, in the homoclinic formulation recorded by V. V.
   Ryzhikov, *Weakly homoclinic groups of ergodic actions*,
   arXiv:1901.09028: trivial homoclinic group for the horocycle flow and
   the spectrally-isomorphic geodesic/horocycle comparison.
5. B. Marcus, *The Horocycle Flow is Mixing of all Degrees*, Invent. Math.
   46 (1978), 201--209.
6. M. Lemańczyk, *Entropy of Gaussian actions for countable Abelian
   groups*, Fund. Math. 157 (1998), 277--286, especially the classical
   `Z`-case recorded in Theorem 1: Gaussian entropy is zero exactly for
   singular first-chaos spectral measure and is otherwise infinite.
