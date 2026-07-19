# R-315 — Bounded-complexity information certificates from a fixed defect

## 1. Finite-alphabet certificate

Let `P` be a probability law on `A_0 x ... x A_(r-1)`, with every
proper marginal equal to the corresponding product marginal, and fix a
role `i`.  Write `Z=X_{-i}`, `p=p_i`, and

`K_z(a)=P(X_i=a | Z=z)`

on the positive atoms of the product law of `Z`.  If `P` is not the full
product, then for at least one `i` the random probability vector `K_Z` is
not a.s. equal to `p`.  More quantitatively, after deleting null symbols,

`chi_i = E sum_a (K_Z(a)-p(a))^2/p(a) > 0`.

If, conditionally on `Z`, `Y_1,...,Y_q` are iid with law `K_Z`, the
empirical vector `L_q=q^(-1) sum_j delta_(Y_j)` satisfies

`E ||L_q-K_Z||_2^2 <= 1/q`.

Consequently every bounded Borel function of `K_Z` is an `L2` limit of
bounded functions of finitely many replicas.  In particular a fixed
nonproduct finite law has a finite replica depth (depending only on that
law and the requested error) at which a nonconstant statistic of its
conditional kernel is recovered with positive correlation.  The statement
also follows for a finite quantization of an arbitrary standard-space
joining.  No rate of mixing is used.

## 2. Exact dynamical realization audit

For a finite partition `Pcal`, let `P_m` be the law of
`(Pcal(T^(n_0^m)x),...,Pcal(T^(n_(r-1)^m)x))`.  Conditional squaring is a
continuous rational operation on the finite probability simplex once the
conditioning marginal has positive atoms, so `P_m -> P` implies convergence
of the abstract finite conditional squares.

This does **not** make those squares off-diagonal joinings of a fixed product
power of `T`.  For example, the square over roles `-i` is represented on two
independent orbit points by the tuple-dependent weight

`1_{Z_m(x)=Z_m(x')}/P_(m,-i)(Z_m(x))`.

After replacing the denominator by its product limit, the weight factors
over the `r-1` moving time clusters, but the root observable is one further
cluster.  Thus the expression is still an `r`-cluster correlation for
`T x T`; order `r-1` mixing gives no conclusion.  The reweighting is not an
ordinary off-diagonal probability law, and conditioning is precisely the
operation that is discontinuous on the singular graph carriers before
finite observation.

## 3. Sharp probabilistic stress model

Let `X,Y` be independent fair bits, let `N` be an independent Bernoulli
noise bit with parameter strictly between `0` and `1/2`, and put

`Z=X xor Y xor N`.

The law of `(X,Y,Z)` has all pair marginals product and is nonproduct.
Conditionally iid replicas of `Z` sharing `(X,Y)` recover `X xor Y` at a
finite accuracy from finitely many samples and exactly in the infinite
tail.  Nevertheless no statistic of a single `X`- or `Y`-coordinate carries
that recovered bit, and independently rematching the roles destroys it.
Hence the finite certificate above does not supply the external-to-internal
coupling identity needed in R-292/R-300.

Moreover R-307 shows that every fixed finite sum-grid request of this kind
can be approximated inside literal powers of an all-orders-mixing host when
the conjugacy is allowed to vary with the stage.  Therefore a contradiction
cannot depend only on a bounded-depth list of finite laws; it must use a
constant-generator compatibility across unbounded depths or a genuinely
new identity special to the original off-diagonal sequence.

## 4. Classification

- Strongest proved lemma: a fixed finite-alphabet top-order defect has a
  finite, quantitatively accurate replica statistic.
- Exact unresolved step: realize two copies of that statistic as fixed
  observables in separated translates of one fixed system, or otherwise
  descend the recovered internal kernel statistic to the original external
  off-diagonal joining.
- Strength: this descent is theorem-strength; without an additional
  constant-generator or interchange identity it is another form of the
  multiple-mixing problem.
- Status: the bounded-certificate mechanism alone is blocked.  It does not
  refute routes that obtain new unbounded-depth coherence.
