# R-699/R-700/R-701 dependency synthesis

## 0. Current verdict

The three audited rounds materially narrow the proof frontier but do not
give a complete proof of multiple mixing.

R-700 closes the former common-square provenance gap `(C)` from the
R-693--R-698 synthesis in the only scope needed after a literal physical
hard Walsh pair line has already been exposed.  R-699 shows that the
earlier extraction gap `(E)` cannot be closed by positivity, hard equality,
finite history states, Hilbert--Schmidt bounds, or zero entropy alone.
R-701 gives an exact finite quotient and transport dual for the soft gap
`(S)`, but leaves a high-density diffuse all-odd sector.

The remaining dependency graph is

```text
arbitrary signed pairwise-separated bad row
  |
  |  (E) unresolved one-source response/payload tightness
  v
one fixed physical P/Q response in the oldest-role cochannel
  |
  +-- literal fixed-payload hard Walsh pair line
  |       |
  |       +-- R-700 face sandwich + R-697 thin moments
  |               => contradiction for r>=5
  |
  +-- licensed soft value-one response
          |
          +-- R-701 honest quotient/full face program
                  => high-density all-odd optimum unresolved

separately: the physical r=3,4 reductions remain unresolved.
```

Thus there is still no complete affirmative proof and no dynamical
counterexample.

## 1. What R-699 rules out

For odd `L`, let `A=Maj(U)Maj(V)` on two disjoint blocks.  The positive law
with density `1+product_i A_i` has all proper role marginals product and an
exact hard role relation.  Its complete injective pair response tends
`(2/pi)^r`, its pair tensor is rank one and obeys every original-role
operator/HS budget, yet every scalar pair coefficient tends to zero.

Putting successive payloads in orthogonal stage blocks makes every fixed
vector, finite-rank projection, or fixed finite payload algebra lose the
response.  Therefore a finite catalogue of matching histories or cuts does
not by itself yield a persistent response: the payload coordinate can
escape while the aggregate stays positive.

This compiler is not one ordered hierarchy of powers of a fixed
transformation and does not satisfy the full literal P/Q face program.
Accordingly it is a no-go for abstract compactness shortcuts, not a
counterexample.  A successful extraction theorem must use genuinely
one-source consistency, such as response-weighted tightness in a fixed
physical payload algebra.

## 2. What R-700 closes

Assume the hierarchy starts from the proper-product joining at a least
failed order.  Every internal face of `eta_D` is literally the inherited
ordered `eta_(D-1)` law.  If a hard pair relation lives in the actual
oldest-role physical cochannel of `eta_(d+1)`, four face pullbacks inside
the single law `eta_(2d+1)` produce both tensor orientations

```text
a_0 tensor a_i,          a_i tensor a_0.
```

Their target phases cancel.  The remote roles are a proper family of the
physical oldest slabs, hence are independent with marginal `eta_(2d)`.
Global injectivity makes each residual

```text
b_i=a_0 tensor a_i+a_i tensor a_0
```

nonzero of weight eight and width at most four in every axis.  For `r>=5`,
the inherited thin-character formula

```text
E_(eta_D) chi_beta=(E_mu z)^wt(beta)
```

excludes determinism.  For an approximate line it gives the uniform bound

```text
1-product_(i>0)|E_mu z_i|^8 <= 4 epsilon.
```

No axis is permuted, no nested limits are exchanged, and no independently
resampled Markov square is introduced.  Hence the old gap `(C)` is closed
for a literal physical line and a fixed positive remote payload gap.

The result does not type an arbitrary norm-one vector obtained after
occurrence rematricization into that cochannel.  That typing belongs to
hard-line exposure.  It also does not cover general Latin/nonabelian hard
decoders or `r=3,4`.

## 3. What R-701 reduces

In the full honest address cube, the crossed polynomial `W` has `h_r^2`
distinct orthogonal Walsh terms.  Parseval gives

```text
|L| <= h_r r^(-2r) sqrt(chi^2(lambda|beta)).
```

At `r=5`, a value-one density must have `chi^2>=9.705157...` and essential
supremum at least `10.705157...`.  Thus every single Boolean or semibent
constraint and every uniform constraint of size at most ten is excluded.

Even occurrence-flip averaging is exact.  With quotient variables `(y,g)`,
every invariant density is

```text
p=a+g b,       a>=|b|,       E a=1,
```

and the objective is `E(bV)`.  Every deleted P/Q edge annihilates the whole
all-odd `g b` sector; proper-role productness constrains only `a`.  After
temporarily dropping the additional forward/adjoint face equations, the
optimum is exactly the hypergraph-transport primal

```text
sup E[a|V|],       a>=0,       E_(y_e)a=1,
```

with the exact pointwise-cover dual.  A dual cost below `r^(2r)` would give
the desired strict gap.  No such cover and no high-density full-face primal
law are currently known.  The honest parity law proves nonemptiness but has
value only `r^(-2r)`.

Therefore hard pair-line exclusion does not by itself settle `(S)`: the
surviving candidate is diffuse and high rank.

## 4. Exact present frontier

The earliest global gap is still `(E)`:

```text
bad one-T row
  -> one fixed physical cut and a response-tight fixed payload family.
```

Conditional on that extraction, the hard Walsh branch is closed at
`r>=5`, while the soft branch asks for either

```text
full honest soft optimum < 1,
```

or an equality theorem which exposes a physically typed fixed-payload hard
line.  Neither is proved.  The lower arities `r=3,4` are an independent
physical frontier.

The active attacks following this synthesis are:

1. `R-703`: dimension-free classification of nearly Boolean homogeneous
   quadratic Walsh payloads and its applicability to soft equality;
2. `R-704`: one-source response-weighted tightness beyond the R-699 escape;
3. `R-705`: explicit symmetry-reduced dual covers or high-density primal
   laws for the R-701 transport/full-face program.

No statement in this synthesis weakens the arbitrary signed,
pairwise-separated row quantifier.
