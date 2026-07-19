# R-688. Minimal zero-sum crossed-product words and the top-cumulant trap

## 0. Scope and verdict

This branch tests whether the amenable crossed product

```text
A=L^infinity(X,mu) subset M=A rtimes_T Z
```

adds an order-lowering identity to twofold mixing.  It does not produce a
proof of unrestricted multiple mixing.  Its strongest exact outputs are:

1. after ordering the physical times, every separated correlation is a
   closed word whose Fourier degrees form a *minimal zero-sum sequence*;
2. consequently every proper Cartan-valued submoment is identically zero,
   while the full Cartan-valued free (and Boolean) cumulant is exactly the
   original correlation density;
3. twofold mixing is the fixed-coefficient asymptotic-bimodule identity for
   the expectation onto `L(Z)`, but the part discarded by that expectation
   has asymptotically full `L2` norm and can be read perfectly by a moving
   outer word;
4. every standard positive-definite Fourier multiplier has an exact
   closed-loop multiplicativity defect equal to the full word, up to an
   explicit scalar;
5. a fixed one-generator parity system realizes these identities on an
   explicit broad family of signed pairwise-separated residue rows,
   although that system is deliberately nonmixing;
6. there is a valid descent if the remaining moving context is norm
   precompact in `L2`.  Neither mixing nor hyperfiniteness supplies that
   compactness, and a literal Bernoulli test already violates it.

Thus Cartan expectation, operator-valued cumulants, hyperfiniteness,
Popa-style two-letter mixing, and positive Fourier multipliers do not by
themselves expose a fixed proper reader.  The report records the exact
identities and their quantifiers; no all-order conclusion is claimed.

## 1. Conventions and the exact word for signed times

Put

```text
alpha_n(a)=a o T^(-n),
u^n a u^(-n)=alpha_n(a),
tau(a u^n)=1_(n=0) int a dmu.
```

The algebraic crossed product is dense in the finite von Neumann algebra
`M=A rtimes_alpha Z`, and the trace extends normally.  The trace-preserving
Cartan expectation and the group expectation are

```text
E_A(sum_n a_n u^n)=a_0,
E_B(sum_n a_n u^n)=sum_n tau_A(a_n)u^n,
B=W^*(u)=L(Z).                                           (1.1)
```

Fix distinct integers `s_0,...,s_(r-1)`.  Order them, carrying the letters
with them:

```text
t_0<...<t_(r-1),       t_j=s_(pi(j)),
b_j=a_(pi(j)).                                           (1.2)
```

Define the cyclic edge degrees

```text
g_j=t_(j+1)-t_j>0                 (0<=j<r-1),
g_(r-1)=t_0-t_(r-1)=-G,
G=sum_(j=0)^(r-2)g_j.                                  (1.3)
```

They sum to zero.  Set

```text
W_s=b_0u^(g_0)b_1u^(g_1)...b_(r-1)u^(-G).              (1.4)
```

Moving the unitaries to the right gives the exact identity

```text
W_s=product_(j=0)^(r-1) alpha_(t_j-t_0)(b_j) in A,
tau(W_s)=int product_(i=0)^(r-1)alpha_(s_i)(a_i)dmu.    (1.5)
```

The second equality is invariance of `tau_A` under the common translate
`alpha_(t_0)`.  No time is assumed positive.  Sorting is harmless because
`A` is commutative; it is not a reordering of noncommuting crossed-product
letters before (1.4) is formed.

For a sequence of tuples, pairwise separation says in particular

```text
min_(0<=j<r-1) g_j -> infinity.                         (1.6)
```

Conversely, after sorting, (1.6) implies all pairwise differences diverge.
The permutation `pi` may vary with the row.  Every identity above is
rowwise; if a fixed ordering is wanted in a contradiction argument, the
finite set of permutations permits passage to a subsequence.

For the desired theorem it is enough to prove that (1.5) tends to zero
when all `a_i` are bounded and centered.  Indeed, expanding
`a_i=tau(a_i)1+a_i^0` reduces the general correlation to centered
correlations of all subfamilies; the one-letter terms are zero and the
two-letter terms are handled by twofold mixing.  The finite expansion is
uniform in the times.

## 2. Minimal zero-sum grading

The edge sequence in (1.3) has more structure than merely summing to zero.

**Lemma 2.1 (minimal zero-sum edge sequence).**  For every nonempty
`J subset {0,...,r-1}`,

```text
sum_(j in J)g_j=0    iff    J={0,...,r-1}.              (2.1)
```

**Proof.**  If `r-1 notin J`, the sum is positive.  If `r-1 in J`, then

```text
sum_(j in J)g_j=-sum_(0<=j<r-1, j notin J)g_j,
```

which is zero exactly when no positive edge was omitted.  QED.

Let

```text
x_j=b_j u^(g_j),             W_s=x_0...x_(r-1).         (2.2)
```

If `j_1<...<j_k`, its product has Fourier degree
`g_(j_1)+...+g_(j_k)`, regardless of the coefficient in `A`.  Hence Lemma
2.1 gives

```text
E_A(x_(j_1)...x_(j_k))=0
```

for every nonempty proper subtuple.  This is an *algebraic identity*, not
an asymptotic consequence of mixing.

The same statement remains true if arbitrary elements of `A` are inserted
between the displayed `x_j`: insertions have Fourier degree zero.  This
observation determines the operator-valued cumulants exactly.

**Proposition 2.2 (Cartan-valued cumulant collapse).**  Let
`kappa_n^A` be the `A`-valued free cumulants associated with `E_A`.  Then

```text
kappa_k^A(x_(j_1),...,x_(j_k))=0
                     for every nonempty proper subtuple,
kappa_r^A(x_0,...,x_(r-1))=E_A(W_s)=W_s.               (2.3)
```

The same conclusion holds for the `A`-valued Boolean cumulants of this
uninserted word.

**Proof.**  Evaluate any nontrivial noncrossing partition from its
innermost blocks.  Such a block uses a proper subset of the edge indices.
Its conditional expectation is zero by Lemma 2.1, even after the
degree-zero `A` insertions produced by deeper blocks.  Thus every
non-one-block partition term vanishes in the operator-valued
moment-cumulant formula.  The one-block term is the entire expectation,
which is (2.3).  Interval partitions give the Boolean statement by the
same argument.  QED.

Taking `tau_A` shows that the desired scalar correlation is the trace of a
pure top `A`-valued cumulant.  This exact simplification is a trap rather
than a descent: the grading makes every proper Cartan-valued test zero for
*every* transformation, so those tests contain no information capable of
distinguishing a mixing action from a parity obstruction.

For `r=3`, with positive gaps `p,q`,

```text
x_0=b_0u^p,  x_1=b_1u^q,  x_2=b_2u^(-p-q),
kappa_3^A(x_0,x_1,x_2)
 =b_0 alpha_p(b_1)alpha_(p+q)(b_2).                    (2.4)
```

For `r=4`, the degrees are `p,q,h,-p-q-h`; all fourteen nonempty
proper subset sums are nonzero, and the fourth cumulant is again the full
correlation density.  No induction from the third to the fourth order is
hidden here.

## 3. What twofold mixing says about `B=L(Z)`

For monomials `x=a u^p` and `y=c u^q`,

```text
E_B(xu^ny)
 =tau_A(a alpha_(p+n)(c))u^(p+n+q),                    (3.1)
E_B(x)u^nE_B(y)
 =tau_A(a)tau_A(c)u^(p+n+q).                           (3.2)
```

It follows immediately that twofold mixing implies

```text
||E_B(xu^ny)-E_B(x)u^nE_B(y)||_2 ->0                  (3.3)
```

for all fixed algebraic `x,y` as `|n|->infinity`.
Conversely, (3.3) with `x=a`, `y=c` is exactly twofold mixing for bounded
observables.  Approximation by finite Fourier sums and `L2` contractivity
extend (3.3) to every fixed bounded `x,y in M`: for example,

```text
||E_B((x-x_0)u^ny)||_2<=||x-x_0||_2||y||_infinity,     (3.4)
```

and similarly in the other variable.  Thus (3.3) is a precise
fixed-coefficient operator formulation of twofold mixing.

It cannot be iterated along (1.4).  After the first cut, at least one of
the two outer coefficients contains the other moving gaps and hence
depends on the row.  Estimate (3.4) offers no compactness for that moving
coefficient.

There is an exact norm reason that replacing a two-letter block by its
`B`-expectation loses the potentially relevant part.  If `a,c` are
unitaries and

```text
y_n=a u^n c,
gamma_n=tau_A(a alpha_n(c)),
```

then

```text
E_B(y_n)=gamma_nu^n,
||y_n-E_B(y_n)||_2^2=1-|gamma_n|^2.                    (3.5)
```

For centered fixed letters, mixing gives `gamma_n->0`, so the discarded
part has norm tending to one, not zero.  A moving context can read all of
it:

```text
tau(y_n^* y_n)=1.                                      (3.6)
```

In a Bernoulli shift with a centered coordinate sign and `n!=0`, one even
has `gamma_n=0` exactly.  Equations (3.5)--(3.6) do not form a legal
separated higher-order counterexample because the inverse word repeats
the same block.  They do, however, refute the conditional-expectation
insertion required by a naive iteration of (3.3), inside one fixed mixing
crossed product.

The regular Cartan inclusion `A subset M` gives no alternative Popa
mixing estimate: every `u^n` normalizes `A`.  The useful mixing statement
is (3.3) for the group algebra `B`, and it is explicitly restricted to
fixed outer coefficients.

## 4. Positive Fourier multipliers preserve the closed loop

For `0<q<1`, the function `phi_q(n)=q^|n|` is positive definite on `Z`.
Consequently

```text
Phi_q(a u^n)=q^|n| a u^n                              (4.1)
```

extends to a normal unital completely positive, trace-preserving,
`A`-bimodular map on `M`.  Apply it to the edge factors (2.2).  Since the
full word has Fourier degree zero,

```text
Phi_q(W_s)=W_s,
Phi_q(x_0)...Phi_q(x_(r-1))
 =q^(sum_j|g_j|)W_s=q^(2G)W_s.                         (4.2)
```

Thus its exact multiplicativity defect is

```text
Phi_q(x_0...x_(r-1))-product_j Phi_q(x_j)
 =(1-q^(2G))W_s.                                       (4.3)
```

For a separated row, `G->infinity`, so at every fixed `q<1` the defect
converges in `L2` to the full closed word, not to zero.  Kadison--Schwarz
only bounds this defect by a constant; estimating its trace by lower
correlations would be the missing multiple-mixing estimate in new
notation.

The Fejer multiplier

```text
Phi_H(a u^n)=(1-|n|/H)_+ a u^n                        (4.4)
```

has the same behavior.  If all adjacent positive gaps exceed `H`, every
individual edge is killed while `Phi_H(W_s)=W_s`.  Hence amenable Fourier
cutoffs, Haagerup-type radial deformations, and their positivity do not
open a globally cancelling loop.

The algebra is already finite, so a Haagerup reduction from a semifinite
or type-III algebra adds no missing approximation.  Noncommutative Holder
inequalities bound the word by the product of fixed norms, but contain no
decaying factor.

## 5. Exact top-parity stress from one generator

For every `r>=3`, let

```text
K_r={epsilon in {+1,-1}^r: product_j epsilon_j=1}
```

with uniform measure.  Let `sigma` cyclically permute the coordinates and
let `f(epsilon)=epsilon_0`.  Then

```text
E product_(j in J) epsilon_j=0
       for every nonempty proper J,
E product_(j=0)^(r-1)epsilon_j=1.                       (5.1)
```

Indeed, the first `r-1` signs are independent and the last is their
product; every proper product is a nontrivial character.

There are two useful one-generator versions.

### 5.1 Large-gap suspension

For `L>=1`, take `Omega_(r,L)=K_r times Z/LZ` and define

```text
R_L(epsilon,k)=(epsilon,k+1),                  k<L-1,
R_L(epsilon,L-1)=(sigma epsilon,0).                    (5.2)
```

Then `R_L^L(epsilon,k)=(sigma epsilon,k)`.  The single observable
`F(epsilon,k)=epsilon_0` has conjugates at times
`0,L,...,(r-1)L` equal, up to cyclic order, to all `r` coordinate signs.
Every proper correlation is zero and the top correlation is one.  The
associated edge degrees are

```text
L,L,...,L,-(r-1)L,                                     (5.3)
```

so they are a minimal zero-sum sequence and the top Cartan cumulant in
Proposition 2.2 is the constant one.

This is an exact zero-entropy, finite, nonmixing stress.  It is not a
counterexample to the task.

### 5.2 One fixed action and signed separated rows

Use only the fixed cyclic action `sigma` on `K_r`.  Choose distinct
integers `q_0,...,q_(r-1)` and a complete set of distinct residues
`c_0,...,c_(r-1) modulo r`.  Put

```text
s_i^(m)=r q_i m+c_i.                                   (5.4)
```

Then every pairwise difference tends to infinity, while the residues make
the conjugates of `f` run through all coordinate signs.  Therefore every
proper tested correlation is zero and the top correlation is one for
every `m`.  The `q_i` may have both signs and any order, so (5.4) explicitly
tests negative and interlaced physical times.

Again, `sigma` is not mixing: lags divisible by `r` fix `f`.  This example
shows precisely that pairwise orthogonality of the particular letters on
the particular row is not enough.  A valid proof must use the global
fixed-system quantifier in twofold mixing, not only the pair data visible
inside a single alternating word.

For `r=3`, `K_3` is the XOR table `(X,Y,XY)` and the threefold product is
one.  For `r=4`, `(X,Y,Z,XYZ)` is three-wise independent with fourfold
product one.  Thus neither positivity nor passage from order three to four
removes the top cumulant.

## 6. Hyperfinite and finite-dimensional approximation audit

Because both `A` and `Z` are amenable, `M` is injective (hyperfinite in the
standard separable finite setting, interpreted componentwise if it is not
a factor).  This is pointwise approximation of fixed finite subsets.  It
is not uniform approximation of the moving powers in (1.4).

Indeed, `(u^n)_(n in Z)` is orthonormal in `L2(M)`.  If `V` is a fixed
finite-dimensional subspace and `P_V` is its orthogonal projection, then
Bessel's inequality gives

```text
sum_(n in Z)||P_Vu^n||_2^2<=dim(V).                    (6.1)
```

Consequently `||P_Vu^n||_2->0` and

```text
dist_2(u^n,V)->1.                                      (6.2)
```

A matrix stage chosen before the separated row therefore loses its edge
unitaries.  A stage chosen after the row can contain or approximate the
whole closed word, including its top parity.  Exchanging those choice
orders is not licensed by hyperfiniteness.

The boundary can also be computed exactly.  In the regular covariant
representation over `ell2(Z)`, insert the projection `P_H` onto
`{0,...,H-1}` between every factor of (1.4).  A diagonal path survives
precisely when all its partial exponent sums remain in that interval.
Those partial sums are `0,t_1-t_0,...,t_(r-1)-t_0,0`, whose range is

```text
D=t_(r-1)-t_0.
```

With normalized matrix trace on the finite section, direct path counting
gives

```text
tr_H(P_Hb_0P_Hu^(g_0)P_H...b_(r-1)P_Hu^(-G)P_H)
       =(1-D/H)_+ tau(W_s).                             (6.3)
```

Thus every fixed section is exactly zero once the moving range exceeds
its height.  Recovering the word within error `epsilon` requires choosing
`H>D/epsilon` after the row.  A Rokhlin tower of height `H` has the same
interior-path calculation; for contraction letters, uncovered mass
`eta` adds at most `eta`, so the error is at most `eta+D/H`.  This is a
moving tower approximation, not a tuple-uniform estimate.

The finite parity suspensions in Section 5 additionally show that
finite-dimensional diagonality, positivity, one-permutation provenance,
vanishing of every proper moment, and global exponent cancellation are
mutually compatible with a top word equal to one.  Their failure of
mixing is essential, but none of the listed static matrix properties sees
that failure.

## 7. A genuine compact-context descent

There is one clean way to make the fixed-coefficient estimate uniform.

**Lemma 7.1 (norm-compact reader).**  Let `T` be twofold mixing, let
`a,b in L^infinity(X)` with `tau_A(b)=0`, let `|d_m|->infinity`, and let
`C subset L2(A)` be norm precompact.  Then

```text
sup_(c in C)|tau_A(c a alpha_(d_m)(b))| ->0.            (7.1)
```

**Proof.**  Multiplication by the fixed bounded `a` sends `C` to a norm
precompact set.  Given `epsilon>0`, choose a finite `L2` epsilon-net
`h_1,...,h_N` for `aC`.  For every fixed `h_k`, density of bounded
functions in `L2`, followed by twofold mixing, gives

```text
tau_A(h_k alpha_(d_m)(b))->tau_A(h_k)tau_A(b)=0.
```

The finite maximum tends to zero.  Replacing `ac` by its net point costs
at most `epsilon||b||_2`, uniformly in `m`.  Let `epsilon` tend to zero.
QED.

Apply this to a centered `r`-correlation after translating role `i` to
time zero:

```text
C_m=tau_A(a_i alpha_(n_j-n_i)(a_j)c_m),
c_m=product_(k notin {i,j})alpha_(n_k-n_i)(a_k).        (7.2)
```

If `{c_m:m>=1}` is norm precompact in `L2`, Lemma 7.1 proves `C_m->0`.
This is a real order descent, but its extra hypothesis is not automatic.
In a Bernoulli shift, products of distinct moving coordinate signs form
an orthonormal (or repeatedly orthogonal) family, so the contexts in
(7.2) can be maximally nonprecompact even though all their correlations
already vanish.  Weak compactness is useless here: the `L2` unit ball is
weakly compact, while the supremum of a weakly null functional on that
ball is its nonvanishing norm.

Thus Lemma 7.1 identifies the exact kind of fixed proper reader that would
license iteration of (3.3).  Neither amenability nor twofold mixing creates
it for arbitrary separated tuples.

## 8. Adversarial checklist

- **Arbitrary signed tuples:** handled rowwise by (1.2)--(1.5); a common
  translation is trace invariance, and negative times are not discarded.
- **Full pairwise separation:** after sorting it is exactly divergence of
  every adjacent gap, not merely `t_j->infinity`.
- **Restricted configurations:** the word identities are unrestricted.
  The parity suspension is an arithmetic-progression stress only; the
  fixed residue construction (5.4) also tests signed and interlaced rows.
- **Ordinary versus Cesaro convergence:** all displayed limits are
  ordinary.  No averaging statement is substituted for the target.
- **Three versus all orders:** Lemma 2.1 and Proposition 2.2 hold for every
  finite `r`; the `r=4` test is separate from `r=3`.
- **Pairwise versus joint independence:** (5.1) is the explicit positive
  countermodel to that inference.
- **Moving approximants:** (6.1)--(6.2) prevent freezing a hyperfinite
  stage; no matrix stage is silently chosen uniformly in the row.
- **Conditional-expectation insertion:** (3.5)--(3.6) show the discarded
  kernel has full norm and a moving reader.
- **Positive multiplier:** (4.3) computes, rather than assumes small, its
  multiplicativity defect.
- **Global exponent cancellation:** the unique zero-sum subset is the full
  edge set, exactly the location of the unresolved correlation.
- **Status of stresses:** every parity action used here is explicitly
  finite and nonmixing; none is presented as a counterexample for a mixing
  `Z`-automorphism.

## 9. Comparison with prior mechanism families and frontier

This report was derived before consulting the registry map.  The later
comparison shows substantial overlap with R-014/R-374 (the exact
alternating word and the fixed-coefficient `L(Z)` expectation) and R-209
(hyperfiniteness, moving finite sections, and one-generator parity
matrices).  Those routes already give stronger finite-section and
transitive-permutation stresses.

The incremental exact content of R-688 is the following unified package:

```text
ordered physical gaps
 -> minimal zero-sum Fourier grading
 -> all proper E_A moments vanish identically
 -> the full A-valued free/Boolean cumulant equals the correlation density;

positive radial multiplier
 -> exact closed-loop defect (1-q^(2G))W_s;

fixed pairwise mixing estimate
 -> valid diagonal estimate precisely under norm-precompact context.
```

The surviving operator-algebraic frontier is to derive, from the fact that
all rows come from one fixed mixing automorphism and fixed `A`-letters, an
origin-sensitive restriction on the trace of this top Cartan cumulant.
Proper Cartan expectations cannot supply it because they vanish
identically before mixing is used.  Group-algebra expectations supply only
fixed-outer-coefficient estimates.  Radial completely positive maps place
the unknown word exactly in their multiplicativity defect.  Norm compactness
would give a proof, but is an additional condition and fails in basic
mixing examples.

No theorem in this package forces that top trace to vanish for every
separated row, so R-688 does not establish the requested all-order result.

## 10. Executable checks

`verify_r688_crossed_product_alternating.py` checks exactly:

1. the signed-time word identity on finite cyclic probability spaces;
2. minimal zero-sum subset sums for several arities and gap patterns;
3. all proper parity moments and the top moment for `3<=r<=7`;
4. the one-generator suspension and fixed signed-residue rows;
5. the `r=3,4` top-cumulant grading;
6. the exact Poisson and Fejer multiplier defects;
7. exact finite-section path counts;
8. Bernoulli pair orthogonality and nonprecompact reader Gram matrices.

The checker is a finite exact audit of the displayed algebraic claims.  It
does not computationally infer any infinite-system mixing theorem.
