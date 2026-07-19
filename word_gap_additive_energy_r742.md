# R-742: word-gap additive energy and self-generated moving tests

## 0. Verdict

R-730's exact signed-gap multiplicity has a useful quadratic refinement.
After the same licensed thinning, every nonzero digit-gap equivalence class
has size at most `r-1`, not merely `r`.  With the same recursively separated
hierarchy scales, the word-time additive energy therefore satisfies

```text
E_d=sum_g M_d(g)^2
   <=(r^3-r^2+r)^d.                                  (0.1)
```

Since `N_d=r^d`,

```text
E_d/N_d^3
 <=theta_r^d,
theta_r=1-1/r+1/r^2<1.                              (0.2)
```

This closes a structured moving-test case which is not covered by R-736's
compact/uniform-Rajchman theorem.  Let

```text
A_d=N_d^(-1)sum_(u in [r]^d)U^(s_u)                 (0.3)
```

on one mixing Koopman representation, and let a fixed centered `f` have
spectral density `rho_f` with respect to Haar measure satisfying
`||rho_f||_infinity<=L`.  For the canonical reverse word polynomial

```text
F_d=sqrt(N_d) A_d^*f
   =N_d^(-1/2)sum_v U^(-s_v)f,                       (0.4)
```

one has the exact bound

```text
||A_dF_d||_2^2<=L theta_r^d.                         (0.5)
```

For a Bernoulli coordinate sign, `L=1` and (0.5) is an equality with
`E_d/N_d^3`.  These `F_d` need not have a uniform Rajchman envelope: a
top-digit gap correlates a complete address slice with another one.  Thus
(0.5) is a genuine additive-energy extension beyond R-736's sufficient
compactness condition.

The origin bridge is not closed.  R-445 supplies a moving nonlinear
full-role-top regression, not a finite combination of vectors (0.4), and no
registered theorem gives its cross-spectral measures uniformly bounded Haar
densities.  Singular Rajchman spectrum is allowed for a general mixing
transformation.  R-742 proves a structured positive theorem and isolates the
remaining typing/spectral-density gap; it proves neither multiple mixing nor
a counterexample.

---

## 1. The nonzero digit classes have a strict deficit

Retain the notation and the thinned row of R-730.  For an oriented digit
edge `e=(a,b)` (loops included), put

```text
Delta_e(m)=p_b(m)-p_a(m).                            (1.1)
```

After thinning once, every difference `Delta_e-Delta_f` is either eventually
constant or escapes in absolute value, and

```text
e~f iff Delta_e(m)-Delta_f(m) is eventually constant. (1.2)
```

R-730 proves that every class is a partial matching: no two distinct edges
in one class have the same initial or terminal role.  The zero class consists
of the `r` loops.

### Lemma 1.1 (strict size of a nonzero class)

Every nonzero class has at most `r-1` oriented edges.

#### Proof

Suppose a class `C` had `r` edges.  The partial-matching property makes it
the graph of a permutation `sigma` of all `r` roles.  Choose one representative
gap `delta(m)` in the class.  There are fixed integers `c_a` such that,
eventually,

```text
p_(sigma(a))(m)-p_a(m)=delta(m)+c_a,
a in [r].                                             (1.3)
```

Summing (1.3) over `a` and using that `sigma` is a permutation gives

```text
0=r delta(m)+sum_a c_a.                              (1.4)
```

Hence `delta(m)` and every gap in `C` are eventually constant.  Pairwise
separation of the row then forces `sigma(a)=a` for every `a`; otherwise
`|p_(sigma(a))(m)-p_a(m)|` would tend to infinity.  Thus `C` is exactly the
zero loop class.  A nonzero class cannot have size `r`.  QED.

This strict deficit uses the one-row coboundary identity
`sum_a(p_(sigma(a))-p_a)=0`.  It is stronger than the partial-matching count
alone.

---

## 2. Additive-energy recursion

Choose hierarchy scales `m_1,m_2,...` by the R-730 recursive separation.
For

```text
s_u=sum_(j=1)^d p_(u_j)(m_j),
M_d(g)=#{(u,v) in [r]^d times [r]^d:s_v-s_u=g},     (2.1)
```

put

```text
E_d=sum_(g in Z)M_d(g)^2.                            (2.2)
```

The sum is finite and counts the ordered additive quadruples
`s_v-s_u=s_(v')-s_(u')`.

At level `j`, let `C` range over the digit-gap classes and write `k_C=|C|`.
R-730's scale choice makes the contributions of distinct top classes have
disjoint supports as functions of the target gap.  Indeed, an overlap would
equate two top digit gaps up to the difference of two lower word gaps,
contradicting the chosen separation.  Therefore

```text
M_j=sum_C sum_(e in C) T_(Delta_e(m_j)) M_(j-1)      (2.3)
```

is an orthogonal support sum across `C` in counting `ell2(Z)`.  Within one
class, Cauchy--Schwarz gives

```text
||sum_(e in C)T_(Delta_e)M_(j-1)||_2^2
 <=k_C sum_(e in C)||M_(j-1)||_2^2
 =k_C^2 E_(j-1).                                    (2.4)
```

Hence

```text
E_j<=Big(sum_C k_C^2Big)E_(j-1).                    (2.5)
```

The zero class has size `r`; the remaining classes contain altogether
`r^2-r` oriented nonloop edges, and Lemma 1.1 gives `k_C<=r-1` for each of
them.  Consequently

```text
sum_C k_C^2
 <=r^2+(r-1)sum_(C nonzero)k_C
 =r^2+(r-1)(r^2-r)
 =r^3-r^2+r.                                        (2.6)
```

Since `E_0=1`, iteration proves (0.1).  Division by
`N_d^3=r^(3d)` proves (0.2).

The estimate deliberately keeps same-class constant offsets.  It does not
assert mixed-radix uniqueness of the complete digit-gap word.  Only the
support separation between distinct classes and Cauchy--Schwarz within a
class are used.

---

## 3. A noncompact moving family killed by the collective average

Let `U` be the Koopman unitary on the centered space and use normalized Haar
measure `m_T` on the circle.  Suppose

```text
d sigma_f=rho_f dm_T,
0<=rho_f<=L.                                         (3.1)
```

Expanding (0.3)--(0.4) gives

```text
A_dF_d
 =N_d^(-3/2)sum_(u,v)U^(s_u-s_v)f
 =N_d^(-3/2)sum_g M_d(g)U^(-g)f.                    (3.2)
```

The spectral theorem and Parseval yield

```text
||A_dF_d||_2^2
 =int |N_d^(-3/2)sum_g M_d(g)z^(-g)|^2 rho_f(z)dm_T(z)
 <=L N_d^(-3)sum_g M_d(g)^2
 <=L theta_r^d.                                     (3.3)
```

This proves (0.5).  More generally, the same calculation controls any fixed
finite family whose matrix of cross-spectral densities is essentially
bounded, with the corresponding finite operator-valued density bound.

### 3.1 Bernoulli equality and failure of uniform Rajchman control

In the two-sided Bernoulli shift take the coordinate sign `f(x)=x_0`.
Its orbit is orthonormal and `rho_f=1`, so the first inequality in (3.3) is
an equality:

```text
||A_dF_d||_2^2=E_d/N_d^3<=theta_r^d.                 (3.4)
```

Nevertheless the family `(F_d)` is not uniformly Rajchman.  For two
distinct newest-level digits `a,b`, put

```text
h_d=p_b(m_d)-p_a(m_d).                               (3.5)
```

Every lower word `w in [r]^(d-1)` gives

```text
s_((b,w))-s_((a,w))=h_d.                             (3.6)
```

The word times are distinct by R-730, so orthogonality gives

```text
<U^(h_d)F_d,F_d>
 =M_d(h_d)/N_d>=1/r,                                (3.7)
```

up to replacing `h_d` by `-h_d` according to the convention in (0.4).
Pairwise separation gives `|h_d|->infinity`.  Thus there is no common
Rajchman autocorrelation envelope, even though the particular matched
operator `A_d` kills `F_d` exponentially by (3.4).

This does not contradict R-736: its uniform-Rajchman condition is sufficient,
not necessary.  R-742 uses the extra algebraic relation
`F_d=sqrt(N_d)A_d^*f` and the additive energy of the same word-time set.

---

## 4. Origin interface and firewalls

The theorem applies to a real but limited moving class.

1. **Fixed bounded spectral density.**  A general mixing unitary has Rajchman
   spectral measures which may be singular.  Qualitative mixing does not
   imply (3.1), and no approximation by absolutely continuous spectrum is
   uniform on a moving response family.
2. **Matched polynomial provenance.**  Equation (3.2) uses the exact same
   word-time polynomial in `A_d` and `A_d^*`.  An arbitrary moving bounded
   test, including R-736's majority products, has no additive-energy formula
   of this type.
3. **R-445 remains outside the theorem.**  Its positive vector is the
   full-role-top component of a nonlinear conditional regression.  It is not
   shown to be `sqrt(N_d)A_d^*f`, a fixed finite combination of such vectors,
   or to have a uniformly bounded cross-spectral density after a physically
   typed embedding.
4. **No endpoint typing.**  Even a positive application of (3.3) would still
   need the canonical-flat pair-arm provenance, collision removal and fixed
   local-projective control required by R-730/R-733.
5. **No counterexample.**  The Bernoulli calculation is an all-orders-mixing
   implication stress and a sharp example for the analytic hypotheses.  It
   is not a bad proper-product off-diagonal cluster.

The exact new conditional arrow is therefore

```text
moving response lies in a fixed bounded-spectral-density span of
the reverse physical word polynomials
 -> collective R-736 average vanishes exponentially.             PROVED

marked beta -> such a typed span with a retained lower frame.     OPEN
```

The companion checker is `verify_r742_word_gap_additive_energy.py`.  It
enumerates legal digit rows and word sums, checks the strict class deficit,
the energy recursion and normalized decay, and verifies the Bernoulli
coefficient identity exactly.

**Status:** candidate primary result pending independent hostile audit.  No
full multiple-mixing proof or dynamical counterexample is claimed.
