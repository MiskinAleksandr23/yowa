# R-776: fixed-degree thin gaps, recursive Bessel bounds, and the affine-resonance split

## 0. Verdict

The thin-gap coefficient from R-773--R-774 is

```text
x_u=V_d^(-s_u)m_d,
y_g=j_g^(-1)sum_(u in D_g)x_u,
q_g=|h_g|^2,
a_g=<y_g,q_g>.                                      (0.1)
```

The starting sets `D_g` are disjoint because they come from one matching.
The R-730 hierarchy scales may be chosen recursively so that the orbit
family `(x_u)_(u in W_d)` has one depth-independent Bessel bound.  This is
useful, but by itself it gives only

```text
sum_g |a_g|^2 <= B C_q^2 sum_g 1/j_g.               (0.2)
```

The bound is sharp.  It is of order `N` when all gaps are singletons.
Thus recursive Bessel control of the inherited mark does not close R-774.

There are two genuine positive refinements.

1. If all `q_g` lie in one fixed finite-dimensional source catalogue, with
   a depth-independent coefficient bound, then Jensen followed by Bessel
   gives

   ```text
   sum_g|a_g|^2 <= C_cat B sum_(k<=K)||q_k||_2^2.   (0.3)
   ```

   This closes singleton gaps completely.
2. Conditional on a fixed finite **original-base physical orbit-template**
   catalogue, a persistent-child identity and a hereditary nonresonance
   partition, one can also close the nonresonant full-top part after one
   further recursive scale choice.  Here physical degree `q` must count
   fixed single-time original-`T` factors in the complete marked
   coefficient, including compiler/tail factors.  It is not scalar
   polynomial degree and not merely the number of formal factors on a
   directing source.  Under this typing, a term of `|h|^2` has at most
   `2q` arm factors and its marked coefficient has at most `2q+1` factors.
   Qualitative mixing through order `2q+1`, plus an explicitly centered
   separated composite block after collision collection, lets every newly
   created nonresonant coefficient be made square-summably small.  At a
   least failed order `r_0`, this conditional route is licensed only when

   ```text
   2q+1 < r_0.                                      (0.4)
   ```

   In particular `q=1` is licensed from the known lower orders when
   `r_0>=5`; `q=2` requires `r_0>=6`.  Coalescing fixed-time factors can
   lower the required order, but (0.4) is the safe general threshold.

The qualifications in item 2 are binding.  The R-773 directing source
supplies the two-point covariance identity for the inherited mark; this
does not make that source a factor known to mix through order `2q+1`.
Physical degree alone also does not say that a depth-`d` template restricts
to the same coefficient on the persistent `(0,u),(0,v)` child.  Section 4
proves a conditional recursion after these additional facts are assumed;
it does not derive them for the actual R-774 thin-gap payload.

Fixed degree alone is nevertheless insufficient.  For the binary radix
word set and its complement matching,

```text
t=C_d-s,             g=C_d-2s,
s=(C_d-g)/2.                                         (0.5)
```

On a Bernoulli source with independent signs `m,xi`, for every `0<c<1`
there is one fixed centered bounded payload

```text
h_0=xi sqrt(1+cm),
h_g=V^((g-C_d)/2)h_0,
|h_g|^2=1+c V^((g-C_d)/2)m.                         (0.6)
```

Thus `h_g` is one degree-one orbit translate of a fixed centered payload,
and its square is affine in one translated fixed mark.  Nevertheless on
every complement edge it gives

```text
|h_g|^2=1+cV^(-s)m,
a_g=c||m||_2^2,
sum_g|a_g|^2=(N/2)c^2||m||_2^4.                    (0.7)
```

After physical translation, `V^s h_g=h_0` is actually the same centered
feature on every edge.  Thus the obstruction is not high degree but a
macroscopic affine start-time resonance.  In the desired theorem such a
sector should release to a common-root/repeated-address/collision feature;
the square-sum itself is false.  Proving that the actual graph compiler
performs this release is still an origin lemma.

Neither R-767 nor R-772 supplies the positive premise above.  R-767 freezes
a finite polynomial list only after the depth, clipping and witness family
are fixed; its physical degree, number of orbit terms and boundary modulus
are not uniform in depth.  R-772 fixes a stochastic **rule**, not a common
feature.  Even its binary affine noisy label has a degree-one conditional
probability in a branch-dependent flat, while the hard indicator/root reader
moves with that flat.  On the complement matching the branch flat can be the
resonant translate in (0.5).  Hence scalar affine degree does not give a
fixed physical catalogue or exclude (0.7).

The minimal surviving statement is therefore

```text
G_fixed-degree-resonance-release:
  the actual same-row one-T compiler decomposes the thin matching into
  (i) a depth-uniform finite original-base physical catalogue with
      persistent-child compatibility and a hereditary nonresonant full-top
      part, which obeys (0.3) or the recursive ell2 estimate; and
  (ii) finitely many macroscopic affine start resonances, each of which
       releases its marked mass to a licensed common-root, collision, or
       lower/proper-face endpoint.                              (0.8)
```

R-776 proves the analytic nonresonant half conditional on the typing in
item (i), and shows why the resonant half
cannot be replaced by a blanket fixed-degree square-sum.  It proves neither
universal multiple mixing nor a graph-origin counterexample.

---

## 1. A depth-uniform Bessel orbit family is available

Write the recursive word times as

```text
s_(a,w)=p_a(n_d)+s_w,       a in [r], w in W_(d-1),
p_0(n_d)=0.                                          (1.1)
```

The common row gauge fixes one role at zero.  Let `m` be the inherited
centered mark, so that on every directing source

```text
<V_d^k m_d,m_d>=<U^k m,m>.                          (1.2)
```

Put `x_w=U^(-s_w)m` in the original Koopman representation and let `G_d`
be their Gram matrix.  Suppose `n_1,...,n_(d-1)` are chosen.  The old word
set is finite.  For every `a!=b`, all cross-block differences

```text
p_b(n)-p_a(n)+s_v-s_u                              (1.3)
```

escape as `n->infinity`.  The cases `a=b` are diagonal Gram blocks: their
common translate cancels from the inner product, so no additional escape
claim is used in (1.4).  Mixing and finiteness therefore allow `n_d` to be chosen, in addition to
all R-730 gap requirements, so that every off-diagonal `N_(d-1)` by
`N_(d-1)` block of `G_d` has operator norm at most `epsilon_d`.  It is enough
to make each entry at most `epsilon_d/N_(d-1)`.

The diagonal blocks are copies of `G_(d-1)`.  Hence

```text
||G_d||_op <= ||G_(d-1)||_op+(r-1)epsilon_d.        (1.4)
```

Choose `sum_d epsilon_d<infinity`.  Then

```text
||G_d||_op<=B<infinity                              (1.5)
```

at every depth.  Equivalently, for every scalar family `(c_w)`,

```text
||sum_w c_w U^(-s_w)m||_2^2<=B sum_w|c_w|^2.       (1.6)
```

The same assertion holds for `(V_d^(-s_w)m_d)` by (1.2).  This is a legal
finite-table addition to the recursive scale choice; it is not a mixing
rate assertion.

## 2. What Bessel alone gives, sharply

Let `D_g` be the disjoint start sets of the oriented matching and
`j_g=|D_g|`.  From (1.6),

```text
||y_g||_2^2
 =||j_g^(-1)sum_(u in D_g)x_u||_2^2
 <=B/j_g.                                           (2.1)
```

If `||q_g||_2<=C_q`, then

```text
|a_g|^2<=B C_q^2/j_g,
sum_g|a_g|^2<=B C_q^2 sum_g1/j_g.                  (2.2)
```

This cannot be improved from the Bessel premise.  Take an orthonormal
family `(x_u)`, singleton sets `D_g={u_g}`, and `q_g=x_(u_g)`.  Then

```text
B=C_q=1,              a_g=1,
sum_g|a_g|^2=#g.                                     (2.3)
```

This is the linear version of R-774's non-Schatten diagonal firewall.
Disjointness of the starting sets prevents repeated use of one `x_u`, but
does not prevent the moving test from norming each different `x_u` once.

## 3. A fixed finite vector catalogue closes all thin fibers

Suppose fixed vectors `q_1,...,q_K` and coefficient vectors `c_g in C^K`
satisfy

```text
q_g=sum_(k<=K)c_(g,k)q_k,
sup_g sum_k|c_(g,k)|^2<=C_cat.                      (3.1)
```

Jensen gives

```text
|a_g|^2
 <=j_g^(-1)sum_(u in D_g)|<x_u,q_g>|^2
 <=C_cat j_g^(-1)sum_(u in D_g)sum_k|<x_u,q_k>|^2. (3.2)
```

Since `j_g>=1` and the `D_g` are disjoint,

```text
sum_g|a_g|^2
 <=C_cat sum_k sum_(u in W_d)|<x_u,q_k>|^2
 <=C_cat B sum_k||q_k||_2^2.                       (3.3)
```

This proves (0.3).  A fixed finite set is the special case in which one
coefficient vector is a standard basis vector.  Notice that a moving orbit
family `q_g=V^(k_g)q` is not a fixed vector catalogue, even if every member
has orbit-monomial degree one.

## 4. The conditional original-base physical-monomial gain

There is a second route which allows moving orbit functions, but only after
their physical endpoint provenance, original-base lift, persistent-child
compatibility and resonance partition have been typed.

For this section, a **uniform physical orbit-template catalogue of degree
`q`** means a fixed finite list of arm monomials of the form

```text
H_(tau,d,e)
 =product_(ell<=k_tau)
    U^(A_(tau,ell)s_u+B_(tau,ell)s_v+c_(tau,ell,d)) f_(tau,ell),
k_tau<=q.                                           (4.0)
```

The functions `f_(tau,ell)` are fixed bounded original-`T` observables;
the affine coefficients and number of templates are depth independent;
the depth gauges are declared in advance; and every exponent is
integer-valued on its declared edge sector.  Uniformly bounded finite
linear combinations and phase polarizations are allowed.  If one nominal
`f_(tau,ell)` is itself a product of several original-time observables,
those observables count separately in `q` after time coalescence.  Extra
frozen compiler or inverse-shifted tail factors count as well.  Thus `q` is
not the scalar degree of a polynomial in a normalized flat.

Assume additionally that the **entire marked coefficient**, not just the
two-point covariance of its mark, is the corresponding original-base
one-`T` correlation.  Polarization then expands `|H_(tau,d,e)|^2` into a
fixed finite list with at most `2q` arm factors.  Inserting one fixed
centered mark gives at most

```text
2q+1                                                (4.1)
```

fixed bounded original-base factors.  Fixed-time collisions are first
merged into composite functions, so this is an upper bound rather than
always the exact number of separated clusters.

The original-base clause cannot be replaced by (1.2).  Equality of the
spectral covariance of `m_d` with that of `m` controls two factors only.  It
does not imply that `V_d`, its conditional arm payloads, or their products
mix through order `2q+1`.

Call one such full-top coefficient `c_(d,tau)(u,v)`.  The recursion also
requires **persistent-child compatibility**:

```text
c_(d,tau)((0,u),(0,v))=c_(d-1,tau)(u,v).           (4.1a)
```

The identification in (4.1a) includes the source, mark, phase and template.
An `o(1)` entrywise replacement is insufficient unless its total squared
error is summable.  A moving depth gauge does not automatically satisfy
(4.1a).  Subject to this identity, the `(0,0)` child is the one persistent
old coefficient and every other child is new.

Assume the following endpoint-template conditions.

1. Outside a fixed finite list of declared affine collision/resonance
   templates, the occupied time clusters of every new child separate
   according to one of finitely many partitions.
2. After all within-cluster collisions have been collected, every limiting
   factorization of a new nonresonant child contains a centered fixed
   composite block.  Merely saying that proper faces were removed is not a
   substitute: a product of centered factors at one collided time need not
   be centered.
3. The nonresonant table is hereditary under (4.1a).  A reclassification
   or changing depth gauge is allowed only if the removed/added total square
   mass is separately summable.  Terms missing an endpoint block have
   already been assigned to the registered proper-face catalogue.

Under the original-base lift, mixing through order `2q+1` makes each new
nonresonant coefficient tend to zero.  There are finitely many at a
completed stage, so choose the next scale so late that

```text
|c_(d,tau)(u,v)|<=sqrt(eta_d)/(r N_(d-1))          (4.2)
```

for every new nonresonant child and every member of the fixed template
catalogue.  There are `O(r^2N_(d-1)^2)` new entries, with a constant
depending only on the fixed catalogue.  If `S_d` is the sum of squared
coefficients over the hereditary complete nonresonant table, (4.2) gives

```text
S_d<=S_(d-1)+C eta_d.                               (4.3)
```

Taking `sum_d eta_d<infinity` gives `sup_d S_d<infinity`.  For the matching
fibers, Jensen now gives

```text
sum_g|a_g|^2
 <=sum_g j_g^(-1)sum_(e in E_g)|c_d(e)|^2
 <=S_d<=C.                                          (4.4)
```

Thus the qualified nonresonant original-base part satisfies the R-774
joint square-sum, including singleton gaps.

The order audit is binding.  It counts separated original-base composite
blocks in the **complete coefficient**, including the mark and all
compiler/tail factors, rather than the visible degree of `h` alone.  At a
least failed order `r_0`, all orders strictly below `r_0` are available.
Hence the safe general use of (4.1) requires `2q+1<r_0`.  Using only Bessel
control of degree-`q` arm vectors instead faces the quadratic diagonal of
`Q^*M_mQ` and does not prove (4.4); this is the R-774 firewall.

## 5. Degree-one affine resonance saturates the singleton sector

Let

```text
W_d={0,1}^d,
s_w=sum_(ell<d)w_ell 3^ell,
C_d=sum_(ell<d)3^ell.                               (5.1)
```

Pair `w` with its bitwise complement and retain the orientation with newest
bit zero.  This is a matching of `N/2` edges and all its positive gaps are
singletons.  For every edge,

```text
t=C_d-s,             g=t-s=C_d-2s.                 (5.2)
```

Let `m,xi` be independent fair Bernoulli signs at the same source time, with
`||m||_2=1`.  Fix `0<c<1` and put

```text
alpha=(sqrt(1+c)+sqrt(1-c))/2,
beta =(sqrt(1+c)-sqrt(1-c))/2.                      (5.3)
```

Then `alpha^2+beta^2=1` and `2alpha beta=c`.  The fixed payload

```text
h_0=xi(alpha+beta m)=xi sqrt(1+cm)                 (5.4)
```

is bounded and centered.  Since `m^2=xi^2=1`, define its single moving orbit
translate

```text
h_g=V^((g-C_d)/2)h_0.                              (5.5)
```

The exponent is integral on every complement gap.  Equations (5.2)--(5.5)
give

```text
|h_g|^2=1+cV^(-s)m,
a_g=<V^(-s)m,|h_g|^2>=c.                            (5.6)
```

Consequently

```text
sum_g|a_g|^2=(N/2)c^2.                              (5.7)
```

This is not an adaptive choice of the base payload `h_0`: (5.5) is one orbit
translate of one fixed centered function.  It has affine-template degree
one in the broad sense of (4.0), but it is not a fixed vector catalogue and
not a fixed-offset orbit catalogue: its exponent is decoded from `g` and
contains the moving depth gauge `C_d`.  The complement matching also need
not respect the persistent `(0,0)` child of Section 4.  Thus the example
targets a blanket “bounded affine-template degree” square-sum, not the
fully qualified nonresonant recursion.

The moving `-C_d/2` in (5.5) is not essential.  There is an equivalent
depth-independent midpoint template after an abstract mark gauge.  Double
every word time and write

```text
stilde=2s,       ttilde=2t,       gtilde=2g,
mtilde_d=V^(C_d)m.                                  (5.6a)
```

All midpoint exponents are then integral.  Put

```text
y_(gtilde)=V^(-stilde)mtilde_d=V^(gtilde/2)m,
htilde_(gtilde)=V^(gtilde/2)h_0.                   (5.6b)
```

The translate `gtilde/2` is a depth-independent affine function of the
displayed gap, while

```text
<y_(gtilde),|htilde_(gtilde)|^2>=c,
V^stilde htilde_(gtilde)=V^(C_d)h_0.               (5.6c)
```

The last feature is common to every edge at depth `d`.  The gauged mark
`mtilde_d` has the same two-point covariance as `m`, so it is valid for the
abstract directing-source stress.  It is not automatically the inherited
previsible mark of the actual compiler, and it need not satisfy Section
4's persistent-child identity.  This version shows that excluding only a
moving offset in `h_g` does not remove the resonance; start, gap and mark
gauges must be audited jointly.

The square in the original gauge is the fixed affine formula in (5.6).  The
physical edge response exposes the meaning of the resonance:

```text
V^s h_g=h_0.                                        (5.8)
```

for every edge.  Thus (5.7) is compatible with a strongest possible common
feature.  It refutes

```text
fixed degree-one orbit payload with affine square
 -> joint thin square-sum,                           FALSE,    (5.9)
```

but suggests a release alternative.  Both gauges are Bernoulli
directing-source/one-orbit algebra stresses; neither is shown to be the
actual conditional arm output of the R-425/R-519 compiler.  Declaring
(5.8) a licensed disjoint
graph endpoint is not automatic: depending on its actual R-425/R-519
origin, the common source feature may be a retained anchor, repeated address
or collision term.  That typing is the missing half of (0.8).

For a general affine orbit template, the corresponding resonance equation
has the form

```text
-s=lambda g+b_d,
(1+lambda)s-lambda t=-b_d.                         (5.10)
```

Fixed degree bounds the number of such template equations, but not the
number of matching edges on one equation.  Equation (5.2) puts `Theta(N)`
singleton edges on one of them.  Additive energy does not forbid this: the
same complement matching has normalized word-gap energy `(3/4)^d->0`.

## 6. R-767/R-772 do not provide a depth-uniform physical degree

R-767 has the legal quantifier order

```text
fixed depth and witnesses
 -> clipped compact law
 -> finite continuous catalogue
 -> finite polynomial catalogue.                  (6.1)
```

Its truncation level and polynomial degree may depend on the depth.  More
importantly, a polynomial of fixed scalar degree in a normalized flat which
already reads `N` orbit coordinates is not a fixed physical orbit catalogue:
its number of monomials, coefficient mass and Walsh support can grow with
`N`.  It also supplies neither Section 4's original-base lift for the full
marked coefficient, nor persistent-child compatibility, nor a hereditary
finite affine-resonance partition.  Therefore R-767 implies neither (3.1)
nor the qualified catalogue used in Section 4.

R-772 replaces the hard boundary by a fixed stochastic rule.  In the binary
example its conditional law is already affine,

```text
P(L=ell|Z=z)=(1+rho ell z)/2.                       (6.2)
```

This has scalar degree one.  But the atom event is a function of `(Z,A)` and
the input `Z` changes with the branch.  The resulting projectors and root
readers are adapted.  If the singleton gap decodes its start as in (5.2),
one may take the branch input `Z_g=V^((g-C_d)/2)m`; then even the affine
conditional probability follows the resonant track.  Independent tag times
give different features, while one shared exact tag retains the anchor and
the R-772 residual/collision term.  Neither implementation yields the
depth-uniform fixed source catalogue needed for (3.3) or eliminates the
resonance in Section 5.

## 7. Final ledger

```text
R730 recursive scales + one fixed inherited mark
 -> depth-uniform Bessel orbit family;                         PROVED

that Bessel family + arbitrary bounded moving q_g
 -> sum_g|a_g|^2<=B C_q^2 sum_g1/j_g;                         PROVED, sharp

same + one fixed finite-dimensional q catalogue
 -> depth-uniform joint square-sum;                           PROVED

uniform original-base affine-template degree q
+ persistent-child compatibility + hereditary full-top nonresonance
+ mixing through order 2q+1 for the complete coefficient
 -> depth-uniform joint square-sum;                           PROVED
                                                        conditionally typed

least failure r_0>=5
 -> the preceding statement for every fixed q;               FALSE
                                       only 2q+1<r_0 is licensed

fixed degree-one orbit payload with affine marked square
 -> depth-uniform joint square-sum;                           FALSE
                                       complement resonance (5.7)

R742 additive-energy decay
 -> exclusion of the affine resonance;                       FALSE

R767 finite-at-depth polynomial surrogate
 -> depth-uniform physical degree/catalogue;                  NO ARROW

R772 fixed stochastic rule, even affine
 -> one fixed physical feature or nonresonance;               FALSE

actual one-T compiler
 -> G_fixed-degree-resonance-release;                         OPEN.
```

No affirmative proof or counterexample to the universal multiple-mixing
problem is claimed.
