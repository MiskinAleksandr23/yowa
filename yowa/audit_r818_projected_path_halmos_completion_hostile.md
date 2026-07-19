# Hostile audit of R-818: the Halmos block is exact and remains nonphysical

## 0. Audit verdict

**PASS, with one scope emphasis and no mathematical correction.**

The frozen primary bundle is internally consistent:

```text
r818_projected_path_halmos_completion_attack.md
  6cc44c3bc1497df6c5e6a7e484a619fbefcf98b672d9832ce66aba436e69f371

verify_r818_projected_path_halmos_completion_attack.py
  fbe6d7d81d049ece336417fb0172f3863e30230bdbee9b2ba875d48b3b8568d1

projected_path_halmos_completion_r818.sha256
  manifest check: PASS
```

The audit independently verifies the rectangular, noninjective and
nonsurjective polar-support case which the primary checker tests only in
scalar form.  For every `K:H_1->H_0` with `||K||<=1/2`, the displayed
blocks are orthogonal projections and

```text
[P,Q]=[0 K;-K^* 0].                                 (0.1)
```

The kernel of `K`, the unused final-space complement, the smaller
functional-calculus root, and the endpoint singular value `1/2` all have
the stated behavior.  Scaling an arbitrary bounded rectangular response
by `c=max(1,2||K||)` reproduces its matrix coefficient exactly.  The
conjugated weights in the first block vector are also correct for the
declared convention that the scalar product is conjugate-linear in its
first argument.

The primary's negative physical conclusion is equally correct.  The
Halmos sector projection fails to preserve the inherited constant, the
second projection has no inherited positivity or subalgebra range, and the
square-root/polar blocks are not the omitted finite sorting vertices.  No
abstract direct-sum or unitary re-representation constructs two legal
conditional expectations on the response-preserving graph law.

The R-751 consequence has the right direction and factor `2`: a persistent
actual conditional-expectation commutator with bounded test vectors forces
a positive conditional-maximal-correlation floor.  It cannot be paired
with `rho->0` unless new physical information first removes the persistent
branch.

Finally, the Bernoulli stress is reproduced independently:

```text
selected first-order response =1-(-1)=2,
actual reader projections     =I,I,
actual commutator              =0.                 (0.2)
```

The Halmos projections which encode `2` are therefore necessarily new
projections, not the physical readers.

The only emphasis is linguistic.  The scale in the phrase “harmless
scale” is harmless **algebraically**.  For an analytic R-751 conclusion,
`c_d` and the direct-sum vector norms must remain uniformly controlled.
The primary states both qualifications later, so no wording repair is
required.

No physical path completion, `rho` decay, matching-row closure, universal
multiple-mixing theorem, or graph-origin counterexample is certified by
this audit.

---

## 1. Independent rectangular Halmos calculation

Let

```text
K=V|K|:H_1->H_0,
0<=|K|<=I/2.                                        (1.1)
```

Set

```text
D=(I-sqrt(I-4|K|^2))/2.                            (1.2)
```

For every spectral value `s in [0,1/2]`,

```text
d(s)=(1-sqrt(1-4s^2))/2,
d(s)(1-d(s))=s^2,
0<=d(s)<=1/2.                                      (1.3)
```

Thus

```text
D(I-D)=|K|^2=K^*K.                                 (1.4)
```

At `s=0`, the smaller root is `d(0)=0`; hence `D=0` on `ker K`.  At
`s=1/2`, `D=I/2`, so the endpoint is included without a singularity.

Let `E=V^*V` be the support projection of `|K|` and `F=VV^*` the final
projection.  Define

```text
A=V(I-D)V^*                                        (1.5)
```

on `F H_0` and zero on `(I-F)H_0`.  Since the factor `|K|` kills
`I-E`,

```text
A-A^2=V(D-D^2)V^*=V|K|^2V^*=KK^*,                 (1.6)

AK+KD
 =V(I-D)E|K|+V|K|D
 =V|K|=K.                                          (1.7)
```

Together with (1.4), these are precisely the four block equations for

```text
Q=[A K;K^* D],             Q^2=Q=Q^*.              (1.8)
```

With `P=diag(I,0)`, direct multiplication gives (0.1).  The independent
checker realizes this on a `4 by 3` rectangular `K` of rank two.  It tests
one nontrivial complex polar column, one real polar column, a one-dimensional
kernel, and a one-dimensional unused final complement.  Both complementary
directions are killed by `Q`, exactly as (1.5), (1.8) require.

The threshold `1/2` is sharp for this off-diagonal projection block:
`K^*K=D(I-D)` and `0<=D<=I` imply `||K||<=1/2`.  Scaling is therefore the
correct general reduction rather than a hidden restriction on the response.

---

## 2. Scaling, rectangular grading, and phases

For arbitrary bounded `K`, let

```text
c=max(1,2||K||),             L=K/c.                (2.1)
```

Apply Section 1 to `L`.  For coordinate embeddings `i_0,i_1`,

```text
[P,Q]i_1H=i_0LH,
c<i_0U,[P,Q]i_1H>=<U,KH>.                          (2.2)
```

No adjoint or sign is missing in (2.2).  The lower-left block of the
commutator is `-L^*`, but it is not sampled by the `i_0/i_1` coefficient.

For one R-800 response component, the domain and output ordering are

```text
D=D^Q direct-sum D^P,
O=O^Q direct-sum O^P,
K=[0 K^Q;K^P 0],                                   (2.3)

H=(h^Q,h^P),
U=(conjugate(omega^Q)u^Q,
   -conjugate(omega^P)u^P).                        (2.4)
```

Because `<.,.>` is conjugate-linear in its first argument,

```text
<U,KH>
 =omega^Q<u^Q,K^Qh^P>
  -omega^P<u^P,K^Ph^Q>.                            (2.5)
```

The phase convention in the primary is therefore exact.  A finite direct
sum packages all terms without cross terms.  Its operator norm is the
maximum of the component norms, not their sum.  Uniform component bounds
give uniform `c_d`; boundedness of the direct-sum response vectors remains
a separate hypothesis, correctly retained in Sections 5 and 7 of the
primary.

The words “weights and tails stay in the vectors” mean only that their
matrix coefficient is unchanged.  They do not mean the Halmos square-root
blocks respect the original later-tail chronology.  The primary makes this
distinction explicitly.

---

## 3. Why orthogonal projection is insufficient

Every conditional expectation `E(.|A)` is an orthogonal projection in
`L2`, but the converse requires much more than self-adjoint idempotence.  In
the inherited probability representation it must at least

```text
fix 1,
preserve the positive cone,
commute with conjugation,
have a bounded range closed under products.         (3.1)
```

For a genuine positive-mass component direct sum, the constant has a
nonzero coordinate in both components (with square-root mass weights under
the standard isometry).  Hence

```text
P=diag(I,0)
```

does not fix it.  Adding the component label to the conditioning field
makes conditional expectation act within both components; it does not
delete the second one.

For complex `K`, the off-diagonal block of `Q` can send an inherited
coordinatewise positive vector to a vector with nonzero imaginary part.
More generally its range is an arbitrary graph-like Hilbert subspace, not
an inherited function algebra.  The polar partial isometry and
`sqrt(I-4K^*K)` depend on the completed response operator, including both
selected arms.

One can change the Hilbert representation and choose a new distinguished
constant so that a single projection resembles a coordinate projection.
That is irrelevant to the physical claim: it neither represents both
`P,Q` as conditional expectations on one response-preserving probability
law nor identifies their ranges with the two legal sorting sigma-fields.

This is a formal typing obstruction, not a proof that no specially
structured `K` can ever have a physical completion.  The conditional gate
`G_projected-anchor-physical-completion` correctly asks for that additional
structure.

---

## 4. The conditional-rho floor

Let `C subset A,B` be actual sigma-fields on one probability space.  Put

```text
Q_A=P_A-P_C,
Q_B=P_B-P_C,
rho(A,B|C)=||Q_AQ_B||.                              (4.1)
```

Nestedness yields

```text
[P_A,P_B]=Q_AQ_B-Q_BQ_A.                           (4.2)
```

Since `Q_A,Q_B` are self-adjoint projections,

```text
||Q_BQ_A||=||(Q_AQ_B)^*||=rho(A,B|C),
||[P_A,P_B]||<=2rho(A,B|C).                        (4.3)
```

Thus an exact physical coefficient satisfies

```text
|<Xi,[P_A,P_B]Psi>|
 <=2rho(A,B|C)||Xi||_2||Psi||_2.                   (4.4)
```

If the left side is at least `c>0` and the vector norms are bounded by
`M_X,M_Psi`, then

```text
rho(A,B|C)>=c/(2M_XM_Psi).                         (4.5)
```

The direction is important.  Equation (4.5) does not contradict the
persistent branch; it proves that the desired `rho=o(1)` is unavailable
there unless a new physical release first makes the response small or the
representation errors large.

For a finite physical component decomposition, the component label can be
put into `C` and the same estimate applied.  An abstract Hilbert direct sum
without a common probability law and nested sigma-fields is not enough to
invoke (4.4).  The primary consistently states (4.5) only conditionally on
the actual representation.

---

## 5. Equal readers and unequal tails

In the R-814 Bernoulli row, with independent fair signs `d,f`, write
`U^ng=g o T^n`.  The moving insertion and output are

```text
D_n=U^n d,                     u_n=U^n f,
```

and the two fixed-before-`n` tails are

```text
h^P=df,
h^Q=-U^(-1)(df).                                   (5.1)
```

For the actual ordered insertion operators

```text
K_n^P=P_0 M_(D_n)U^nP_top,
K_n^Q=P_0 M_(D_n)U^(n+1)P_top,
```

the inverse shift in `h^Q` cancels the extra reader shift, and multiplication
by the common insertion gives

```text
K_n^Ph^P=u_n,
K_n^Qh^Q=-u_n.                                     (5.2)
```

Therefore

```text
<u_n,K_n^Ph^P>-<u_n,K_n^Qh^Q>=1-(-1)=2.           (5.3)
```

On the literal graph law the anchor already determines both translated
readers.  Their conditional-expectation projections are both the identity,
so

```text
[P_A,P_B]=[I,I]=0.                                 (5.4)
```

There is no inconsistency between (5.3) and (5.4).  The first expression
keeps two selected corners with opposite tails; the second contains the
complete physical two-path compositions.  The omitted vertices cancel the
selected response in the full zero-loop.  An abstract Halmos block can
encode (5.3), but then its projections cannot be those in (5.4).

The example uses literal Bernoulli powers and fixed colors but not the full
critical-matching compiler.  It is a typing firewall, not a counterexample
to multiple mixing.

---

## 6. Scope audit of the proposed physical gate

The gate in primary Section 7 has the correct quantifier burden.  It asks
for all of the following on one common physical graph-row law:

1. actual nested sigma-fields and their conditional expectations;
2. every omitted intermediate sorting vertex;
3. chart/multiplier transport errors;
4. both normalized tails in the original chronology;
5. bounded response vectors and response-specific conditional `rho` decay.

Only after those identities are established does R-751 imply decay of the
anchor-visible scalar.  The Halmos construction proves none of items 1--5.

In particular, the following tempting chain is invalid:

```text
finite scalar response
 -> abstract projection commutator
 -> conditional-expectation commutator
 -> rho decay.                                             (6.1)
```

Only the first arrow is unconditional.  The next two arrows are exactly
the remaining physical work.

The primary correctly leaves the covariance, intermediate-vertex,
chart/tail, and `rho` releases open.  No result in the frozen bundle closes
the matching-row compiler or the global theorem.

---

## 7. Hostile conclusion

```text
primary manifest and checker;                                  PASS

rectangular K with kernel and unused final complement
 -> displayed Halmos Q is an orthogonal projection;             PASS

commutator sign and endpoint ||K||=1/2;                         PASS

arbitrary bounded K after real positive scaling;                PASS

complex response weights/phases;                                PASS

Halmos projections
 -> inherited Markov conditional expectations;                  NO

Halmos diagonal square-root blocks
 -> actual omitted sorting vertices;                            NO

actual persistent CE commutator + bounded vectors
 -> positive conditional-rho floor;                             PASS

Bernoulli selected response 2 + actual commutator 0;             PASS

abstract completion
 -> physical path completion or rho decay;                      NO

matching-row compiler / universal theorem;                      OPEN

graph-origin counterexample;                                    NONE.
```

The primary result is accepted without repair: its exact contribution is
an algebraic projection completion and a proof that this completion, by
itself, has no physical conditional-expectation force.
