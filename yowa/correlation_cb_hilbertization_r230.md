# R-230: actual Bernoulli correlations need not be Herz--Schur

## 0. Result

Put `G=Z^2`.  There is one invertible Bernoulli probability automorphism
`S`, on a standard probability space, and three fixed centered functions
`F_0,F_1,F_2 in L^infinity`, of norm at most one, such that

```text
C(n,m)=int F_0 (F_1 o S^n)(F_2 o S^m) dP                 (0.1)
```

belongs to `c_0(G)` but does **not** belong to the Fourier--Stieltjes
algebra `B(G)`.  Since `G` is amenable, `C` is consequently not a
Herz--Schur/completely bounded multiplier.  More strongly, it cannot be a
fixed scalar entry of any finite-matrix or bounded-operator-valued
Fourier--Stieltjes lift.

The example can moreover be chosen with each `F_i` a centered sign.  Hence
there are three measurable sets of measure `1/2` whose centered indicator
correlation, and therefore also whose raw three-set correlation, is not in
`B(Z^2)`.

This is an actual commutative multiplication correlation evaluated by a
positive probability state.  Thus literal multiplication, positivity, and
even Bernoulli/all-orders-mixing origin do not supply the global Hilbert
coefficient proposed after R-046.  The Toeplitz Hilbert norms of its finite
sections are necessarily unbounded.

The construction does not contradict multiple mixing: in fact `C in c_0`
is much stronger than the required vanishing on fully separated triples.
It shows that global `B(G)` membership is strictly stronger than the desired
conclusion, even within the most mixing classical systems.

## 1. A non-Fourier--Stieltjes seed

Let `X=T^2` with Haar probability, fix irrational `alpha`, and let

```text
R(x,y)=(x+alpha,y+x).
```

Write `e(t)=exp(2 pi i t)` and take

```text
f_0=e(y),              f_1=e(y),              f_2=e(-2y).                (1.1)
```

All three functions are centered and have modulus one.  Since

```text
R^n(x,y)=(x+n alpha,y+n x+alpha n(n-1)/2),
```

direct integration gives, for all signed integers `n,m`,

```text
C_*(n,m):=int f_0 (f_1 o R^n)(f_2 o R^m) dmu
          =1_(n=2m)e(alpha m^2).                         (1.2)
```

Let

```text
H={(2j,j):j in Z}<G.                                    (1.3)
```

Then `C_*|_H` is the irrational quadratic phase
`q(j)=e(alpha j^2)`.  This phase is not WAP.  For completeness, Weyl
equidistribution permits increasing integer sequences `a_i,b_j`, with every
`b_j` odd, such that

```text
alpha a_i -> 1/4,       alpha a_i^2 ->0,
alpha b_j -> 0,         alpha b_j^2 ->0                 (mod 1).
```

For fixed `i`, followed by `i->infinity`,

```text
lim_i lim_j q(a_i+b_j)=1,
```

whereas, in the reverse order, the cross term tends to
`e(2b_j/4)=-1`, so

```text
lim_j lim_i q(a_i+b_j)=-1.                              (1.4)
```

Grothendieck's double-limit criterion excludes WAP.  Restriction to a
subgroup maps `B(G)` contractively into `B(H)`, and every unitary
coefficient is WAP.  Hence

```text
C_* notin B(G).                                         (1.5)
```

Only the non-`B` seed in this section is nonmixing.  The next section puts
arbitrarily long finite pieces of it inside literal Bernoulli systems, with
an exact damping formula.

## 2. Regenerative Bernoulli damping

Fix `0<q<1`.  One may describe the construction as the stationary Markov
kernel

```text
P_q(x,.)=q delta_(Rx)+(1-q)mu,                           (2.1)
```

but it is useful to realize it on an iid shift.  At every time `t in Z`,
take independently a reset bit `epsilon_t`, with
`P(epsilon_t=0)=q`, and an innovation `xi_t` with law `mu`.  Let

```text
L_t=max{s<t:epsilon_s=1},
Z_t=R^(t-L_t-1)xi_(L_t).                                (2.2)
```

The maximum is finite almost surely.  Then

```text
Z_(t+1)=RZ_t          if epsilon_t=0,
Z_(t+1)=xi_t          if epsilon_t=1.                   (2.3)
```

Thus `(Z_t)` is stationary with marginal `mu` and transition (2.1).  It is
a factor of the two-sided iid shift on
`({0,1} x X)^Z`; below we simply use that Bernoulli shift itself as the
ambient invertible automorphism.  Put `a_i=f_i(Z_0)`.

For `n,m in Z`, define

```text
D(n,m)=max{0,n,m}-min{0,n,m}.                            (2.4)
```

There is an exact identity

```text
C_q(n,m):=E[a_0(a_1 o S^n)(a_2 o S^m)]
          =q^(D(n,m)) C_*(n,m).                         (2.5)
```

Indeed, the probability of no reset edge between the least and greatest of
`0,n,m` is `q^D`.  On that event all three states lie on one deterministic
`R`-orbit, with Haar starting state, and give `C_*`.  On the complement,
order the three observation times.  If a reset occurs in the first gap,
the left singleton is independent of the other observations and has mean
zero.  If the first gap has no reset but the second one does, the right
singleton is independent and centered.  These two cases partition the
complement, proving (2.5), including negative times.

By (1.2),

```text
C_q(2j,j)=q^(2|j|)e(alpha j^2),
C_q(n,m)=0 off H.                                       (2.6)
```

Consequently `C_q in l^1(G) subset B(G)`, with the elementary upper bound

```text
||C_q||_B <= sum_j q^(2|j|)=(1+q^2)/(1-q^2).            (2.7)
```

Nevertheless,

```text
||C_q||_B -> infinity             as q upwards 1.        (2.8)
```

To prove this without any norm estimate for chirp polynomials, suppose
that `q_l->1` while `||C_(q_l)||_B<=M`.  Since `G` is abelian, choose the
unique representing measures `nu_l in M(T^2)`, with
`||nu_l||=||C_(q_l)||_B`.  A weak-star cluster measure `nu` has Fourier
coefficients

```text
nu_hat(n,m)=lim_l C_(q_l)(n,m)=C_*(n,m),
```

contradicting (1.5).  This proves (2.8).

## 3. One fixed Bernoulli correlation outside `B(Z^2)`

Let

```text
b_k=2^(-k),                  h_k=(k,0),       k>=1.       (3.1)
```

Using (2.8), choose `q_k<1` so close to one that

```text
||C_(q_k)||_B >= k b_k^(-3)=k 2^(3k).                   (3.2)
```

For each `k`, take an independent iid reset/innovation track realizing
Section 2 with parameter `q_k`.  The product over `k`, with the common time
shift, is itself the two-sided Bernoulli shift on the countable product
alphabet

```text
A=product_(k>=1)({0,1} x T^2).                          (3.3)
```

This alphabet, its product probability, and `A^Z` are standard.  Thus the
single transformation `S` used below is invertible, probability preserving,
and mixing of all orders.

Let `a_(i,k)` be the three centered state observables on track `k`.  Embed
them into the product and define the fixed observables

```text
F_0=sum_(k>=1)b_k a_(0,k),
F_1=sum_(k>=1)b_k (a_(1,k) o S^(-k)),
F_2=sum_(k>=1)b_k a_(2,k).                              (3.4)
```

The sums converge absolutely and uniformly because
`sum_k b_k=1` and `|a_(i,k)|=1`.  Hence the `F_i` are fixed centered
`L^infinity` functions of norm at most one.

Expand their third correlation.  If three summands do not come from the
same track, some track occurs exactly once.  Independence of the tracks and
centeredness of that singleton make the term zero.  Uniform absolute
convergence justifies the expansion.  Therefore

```text
C(n,m)=sum_(k>=1)b_k^3 C_(q_k)(n-k,m).                  (3.5)
```

This is exactly (0.1).  Define the quotient homomorphism

```text
phi:G->Z,             phi(n,m)=n-2m.                    (3.6)
```

The `k`th summand in (3.5) is supported on the coset

```text
H+h_k={g:phi(g)=k}.                                     (3.7)
```

These cosets are pairwise disjoint.  Let `p_k=1_(H+h_k)`.  The subgroup
indicator `1_H` is a coefficient of the quasi-regular representation on
`l^2(G/H)` and has `B`-norm one.  Translating its argument gives `p_k`, also
with `B`-norm one.  If `C` belonged to `B(G)`, the Banach-algebra property
would give

```text
||C||_B >= ||p_k C||_B
          =b_k^3 ||C_(q_k)(.-h_k)||_B
          =b_k^3 ||C_(q_k)||_B
          >=k                                             (3.8)
```

for every `k`.  Argument translation is isometric in `B(G)`.  Equation
(3.8) is impossible, and hence

```text
C notin B(Z^2).                                         (3.9)
```

Every summand in (3.5) is in `c_0(G)`, its norm is at most `b_k^3`, and
the supports are disjoint.  Given `epsilon>0`, discard the tail for which
`b_k^3<epsilon`, and then use `c_0` for the finitely many remaining
summands.  This proves

```text
C in c_0(Z^2).                                          (3.10)
```

In particular every fixed translated inner limit along an escaping
sequence is zero.  Thus this example also passes the translated two-step
annihilation used in R-046; what fails is only the proposed global spectral
strengthening.

### 3.1 Real signs and measurable sets

The complex notation in (1.1) is inessential.  Write each `F_i` in (3.4)
as its real and imaginary parts.  Expanding (0.1) expresses `C` as a fixed
linear combination of eight triple correlations of real centered functions
in `[-1,1]`.  If all eight belonged to `B(G)`, then so would `C`.
Consequently one such real triple, say

```text
D(n,m)=E[G_0(G_1 o S^n)(G_2 o S^m)],                   (3.11)
```

does not belong to `B(G)`.

There is no loss of the vanishing conclusion.  For any mixing-of-order-
three transformation and centered bounded `G_0,G_1,G_2`, the array (3.11)
is in `c_0(Z^2)`: along a sequence escaping in `Z^2`, either all three time
differences escape, or, after a subsequence, one difference is a fixed
integer and ordinary mixing separates the resulting fixed two-function
block from the remaining centered singleton.

Now enlarge the Bernoulli alphabet by three independent iid uniform
`[0,1]` tracks.  Define role-specific signs

```text
sigma_i=+1  if u^(i)_0 <=(1+G_i)/2,
sigma_i=-1  otherwise.                                 (3.12)
```

Conditional on the original Bernoulli system, the three signs appearing at
times `0,n,m` use different role tracks and are independent, even when two
times coincide.  Their conditional means are respectively
`G_0,G_1 o S^n,G_2 o S^m`.  Hence

```text
E[sigma_0(sigma_1 o S^n)(sigma_2 o S^m)]=D(n,m).        (3.13)
```

The enlarged system is still one standard Bernoulli shift.  Each sign is
centered.  If `A_i={sigma_i=1}`, then `mu(A_i)=1/2` and

```text
E product_(i=0)^2 (1_(S^(-t_i)A_i)-1/2)=D(n,m)/8,
(t_0,t_1,t_2)=(0,n,m).                                 (3.14)
```

Thus the centered indicator correlation is not in `B(G)`.  The raw
three-set correlation is not in `B(G)` either: its other expansion terms
are constants or two-point correlations pulled back through one of
`n`, `m`, or `m-n`, hence are Fourier--Stieltjes functions; subtracting
them would otherwise put (3.14) in `B(G)`.

## 4. Herz--Schur and matrix-lift consequences

For an amenable discrete group, a bounded Toeplitz Hilbert factorization

```text
F(h-g)=<xi_h,eta_g>,
sup_h||xi_h|| sup_g||eta_g||<infinity                  (4.1)
```

implies `F in B(G)`.  One direct proof takes a translation-invariant mean
of the Hilbert-valued functions `h|->xi_h` and `g|->eta_g`; translation on
the resulting mean Hilbert space is unitary and has `F` as a coefficient.
The converse is immediate from a unitary coefficient.  Thus (4.1), the
Herz--Schur property, and `B(G)` membership coincide for the present
`G=Z^2`.

It follows from (3.9) that:

1. the Toeplitz kernel `K(g,h)=C(h-g)` has no bounded Hilbert
   factorization;
2. the completely bounded/Herz--Schur norms of its finite sections are
   unbounded (a uniform finite bound gives a global factorization by the
   usual compactness or Hilbert-ultraproduct argument);
3. if `Phi:G->M_N` or `Phi:G->B(K)` were an operator-valued
   Fourier--Stieltjes coefficient and `C(g)=<Phi(g)v,w>` for fixed vectors,
   then scalarization would put `C` in `B(G)`, so no such lift exists;
4. in particular, a positive matrix lift with `C` as one fixed entry cannot
   repair the failure.

Padding the correlation with constant observables gives the same no-go for
every order `r>=3`: if the resulting function on `Z^(r-1)` were in `B`, its
restriction to the subgroup on the first two configuration coordinates
would put `C` in `B(Z^2)`.

The divergent kernel here is the full configuration Toeplitz kernel,
indexed by two copies of `Z^2`.  It is not the coordinate matrix indexed by
`n` versus `m`.  R-051's dimension-free Hilbert factorization of the latter
remains valid and is not contradicted.

## 5. Quantifier and diagonal audit

- There is one fixed standard Bernoulli automorphism and one fixed triple
  of bounded observables after all `q_k` have been chosen.  No observable or
  system varies in (3.9).
- The series defining each observable converges in `L^infinity`, not merely
  in `L^2`; the triple expansion is absolutely summable.
- Signed times are included in (2.4)--(2.6).
- The supports `n-2m=k` are oblique affine lines, not the collision
  hyperplanes `n=0`, `m=0`, or `n=m`.  For fixed `k` and `|m|->infinity`,
  the times `0,m,2m+k` are pairwise separated and the value decays as
  `q_k^(2|m|+O(k))`.
- The final non-`B` phenomenon comes from coherence lengths tending to
  infinity on different cosets, while their amplitudes `b_k^3` tend to
  zero.  Hence it creates no persistent separated correlation and is fully
  compatible with Bernoulli multiple mixing.
- Coset localization is exact, not approximate: multiplication by `p_k`
  removes every other component, and `||p_k||_B=1`.  This is why no
  cancellation audit is needed in (3.8).

## 6. Route status

The proposed implication

```text
commutative probability-state correlation + mixing origin
   -> global B(Z^(r-1)) / Herz--Schur coefficient
```

is false already for `r=3`, even with a Bernoulli origin and even when the
correlation lies in `c_0`.  Any finite matrix or operator-valued lift from
which the scalar correlation is recovered by one fixed bounded entry is
equally impossible.

The conditional spectral argument of R-046 remains correct: global `B`
membership together with translated two-step annihilation would kill a bad
limit.  R-230 proves that this membership cannot be imported as a universal
structural fact about genuine correlations.  Reopen this operator-harmonic
family only with a strictly weaker, sequence-local Hilbertization that is
not inherited by arbitrary `c_0` correlations of Bernoulli systems and that
still excludes the particular coupled nilpotent limit.
