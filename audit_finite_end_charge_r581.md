# R-581: independent audit of finite end charges and the four-record stress

## 0. Verdict

The substantive results of R-578 survive independent audit.

The following are accepted with their exact hypotheses:

1. a unit tail gcd contradicts centeredness once one has a homogeneous
   ground set, full-other-indicator insertion for the finitely many Bezout
   types, and the exact ES span identity;
2. a nonunit tail gcd defines only a boundary-relative class in
   `A_g=F_2[u,u^(-1)]/(g)`, with full Hasse jets required at repeated
   roots;
3. the least positive binomial period is
   `2^ceil(log_2 max e_i)` times the lcm of the irreducible root orders;
4. the measurable attainable charge space is deterministic under mixing
   and is exactly an ideal `(h)/(g)`;
5. the all-residue record construction is a mixing factor of iid, has
   full-other-row insertion, is locally finite and one-ended, and admits
   one explicit current exhaustion wiring `1`;
6. the stable `h(u^(3m+1))`, repeated-root `h(u^(2^N))`, and squarefree
   `h(u^(5^N))` tail chains have the stated gcds, dimensions, and periods.

One wording qualifier is necessary.  A covariant frame contradicts mixing
only when it is nonconstant or has a nontrivial `u`-orbit.  A deterministic
nonzero `u`-fixed element is compatible with mixing; R-578 itself correctly
notes this in its detailed finite-frame analysis.  The verdict sentence is
therefore read with “nontrivial frame” meaning a nontrivial finite/compact
factor, not merely a nonzero vector.

The Section 5 stress has six-point rows made from two adjacent triples and
has no exact spin/ES origin.  It disproves only the abstract inference from
mixing row geometry, insertion, and one end to one selected algebraic
charge.  It is not broadened into the separated ternary ES target and is
not a Rokhlin counterexample.

No multiple-mixing order descent is obtained.

---

## 1. Unit gcd: the exact fixed-certificate theorem

Let

```text
R=F_2[u,u^(-1)],
partial(m,t)=u^tP_m,
W_fin(eta)=span{u^tP_m:eta_(m,t)=1}.                         (1.1)
```

Fix a tail `m>=M`.  The proof uses exactly:

```text
(H1) every typed translate (m,t) is a potential row;
(H2) P(eta_e=1 | sigma(eta_h:h!=e))>=kappa_m>0;
(H3) E(chi_f(X)|eta)=1_(f in W_fin(eta)).                    (1.2)
```

No uniform lower bound over all tail types is needed.

If `gcd(P_m:m>=M)=1`, the tail ideal is the whole Laurent PID.  Hence a
finite subfamily has a fixed Bezout identity

```text
sum_(i=1)^s Q_iP_(m_i)=1.                                   (1.3)
```

After mod-two cancellation, let `E_0` be the finite set of typed
occurrences in (1.3), and let `c_i` be its number of occurrences of type
`m_i`.  Sequential full conditioning is legitimate because, when the last
required edge is exposed, the event that all previously exposed required
edges are open belongs to its complete other-edge sigma algebra.  Induction
gives

```text
P(E_0 subset eta)>=product_i kappa_(m_i)^c_i>0.              (1.4)
```

On this event `1 in W_fin`; (H3) then gives

```text
nu_hat(1)=P(1 in W_fin)>0.                                  (1.5)
```

For a centered fair sign, `nu_hat(1)=E X_0=0`.  Thus the unit branch already
contradicts centeredness, before mixing, one-endedness, Fourier
nonnegativity, or a persistent coefficient lower bound is used.

For the remote formulation, take `|n|` larger than the diameter of the
base sites in `E_0`.  The two typed sets `E_0` and `E_0+n` are disjoint and
their XOR boundary is

```text
(1+u^n)sum_iQ_iP_(m_i)=1+u^n.                              (1.6)
```

Therefore

```text
nu_hat(1+u^n)
 >=product_i kappa_(m_i)^(2c_i)
 >=product_i kappa_(m_i)^(2wt(Q_i))>0                       (1.7)
```

uniformly for all sufficiently large positive and negative `n`.  Negative
translations require no positivity convention: translated Laurent
occurrences are still in the homogeneous ground set.

The exact binary-matroid ES conditional was independently recomputed.  If
the new row is dependent on the already open rows, its conditional open
probability is `a_e`; if it raises rank, it is

```text
a_e/(2-a_e)=tanh(lambda_e).                                 (1.8)
```

The character/current identity follows from the full finite
high-temperature expansion, including loops and dependent rows.

### Adversarial model for missing full conditioning

Let two required types be mutually exclusive: exactly one of their two
specified occurrences is open.  Both one-edge marginals are positive, but
the Bezout occurrence event has probability zero.  This model violates
(H2), since after observing the other edge open the omitted edge has
conditional probability zero.  It confirms that marginal, local, or
past-only insertion cannot replace full-other-indicator insertion.

---

## 2. Tail versus prefix is a genuine scope boundary

For

```text
g_M=gcd(P_m:m>=M),
```

every tail row lies in `(g_M)`.  A prefix consists of finitely many
**types**, but homogeneity supplies infinitely many translates of every
one.  If one prefix polynomial is not divisible by `g_M`, its remote
translates inject nonzero classes into `A_(g_M)` at arbitrarily distant
locations.  They are not a finite geometric perturbation.

An explicit abstract stress is obtained by taking all tail rows divisible
by `g=1+u+u^2` and adding one prefix monomial type.  Tail currents conserve
the class modulo `g`; full currents do not.  Deterministically opening the
prefix monomials even gives a trivially mixing row factor with full
insertion, but it has no fair-spin ES coupling.  Thus mixing of the row law
does not repair the algebraic scope.

Every root/jet statement must consequently be read under one of:

```text
tail-only currents;
g divides every allowed row type;
or a separately proved prefix-screening theorem.             (2.1)
```

One-endedness of the full hypergraph does not imply connectivity or
wiredness of every tail-only hypergraph.

---

## 3. Relative flux and Hasse jets

Normalize the nonunit Laurent gcd so that

```text
g in F_2[u],             g(0)=1.                            (3.1)
```

Then `A_g=R/(g)` is finite dimensional and `u` is invertible in it.  If a
tail-only current has

```text
partial C_R=f+r_R,
supp(r_R) disjoint from [-R,R],                              (3.2)
```

then `partial C_R in (g)`, and characteristic two gives

```text
[r_R]_g=[f]_g.                                               (3.3)
```

This identity is independent of the current and exhaustion but depends on
the injected boundary `f`.  A unique end locates the residual; it does not
make `[f]_g` independent of `f`.

Over a splitting field write

```text
g=product_alpha (u-alpha)^(e_alpha).                         (3.4)
```

All roots are nonzero.  For Laurent monomials define

```text
D^[j](u^n)=binom(n,j)u^(n-j),                               (3.5)
```

using generalized integer binomial coefficients for negative `n`, reduced
modulo two.  The jet vector

```text
J_g(f)=(D^[j]f(alpha):0<=j<e_alpha)_alpha                    (3.6)
```

has kernel `(g)` after scalar extension.  Thus (3.3) is exactly

```text
J_g(r_R)=J_g(f).                                             (3.7)
```

The Hasse product formula gives, for every integer `t`,

```text
D^[j](u^t f)(alpha)
 =sum_(ell=0)^j binom(t,ell)alpha^(t-ell)
                    D^[j-ell]f(alpha).                      (3.8)
```

Its diagonal coefficient is `alpha^t!=0`, so translation acts by an
invertible triangular jet matrix.  Ordinary root values are complete only
when `g` is squarefree.

The independent checker evaluates (3.8) for positive and negative
translations at both roots of `1+u+u^2`, and verifies that jets through
order `e-1` separate every residue modulo `(1+u+u^2)^e` for `e<=3`.

---

## 4. Exact least binomial period

Factor

```text
g=product_i h_i^(e_i),                                      (4.1)
```

where the `h_i` are distinct irreducibles with nonzero constant term.  Let
`o_i` be the multiplicative order of a root of `h_i`, set

```text
O=lcm_i o_i,
a=ceil(log_2 max_i e_i).                                    (4.2)
```

Every `o_i` is odd.  Write an arbitrary positive `L` uniquely as
`L=2^bq`, with `q` odd.  In characteristic two,

```text
1+u^L=(1+u^q)^(2^b).                                       (4.3)
```

The derivative of `1+u^q` is `u^(q-1)`, so this odd polynomial is
squarefree.  It contains `h_i` exactly when `o_i|q`; after Frobenius, that
factor has multiplicity exactly `2^b`.  Hence necessity and sufficiency are

```text
O|q,                    2^b>=max_i e_i.                     (4.4)
```

The least period is therefore

```text
L(g)=2^aO.                                                   (4.5)
```

This proves the repeated-root formula without replacing jets by radical
evaluation.  The checker exhausts every normalized nonunit binary
polynomial through degree seven, factors it independently, computes all
root orders, and verifies (4.5) against a direct binomial search.

A fixed collision `g|(1+u^L)` is not a remote mixing contradiction.  A
certificate for `1+u^(qL)` generally repeats a geometric multiplier `q`
times, and its direct insertion lower bound may decay exponentially in
`q`.

---

## 5. Measurable attainable charge spaces

For a tail-only configuration let

```text
f in W_w(eta)
 iff for every R some finite open current has boundary f on [-R,R],
C_g(eta)=pi_g(W_w(eta))<=A_g.                               (5.1)
```

For fixed `f,R`, the event in (5.1) is a countable union over finite
currents of finite cylinder events.  Intersecting over `R`, then taking a
countable union over Laurent representatives of each of the finitely many
classes, proves measurability of `C_g`.

XOR of two radius-`R` currents proves linearity.  Opening rows proves
monotonicity.  Rerooting translates the boundary, so, with the convention
of R-578,

```text
C_g(T eta)=u^(-1)C_g(eta).                                  (5.2)
```

The opposite shift convention reverses the exponent and changes nothing
else.

Because `A_g` is finite, its set of binary subspaces is finite, and
`C|->u^(-1)C` is a permutation.  A mixing finite permutation factor cannot
carry a cycle of length greater than one; its fixed-point sigma algebra is
also trivial.  Therefore

```text
C_g(eta)=C_*                almost surely,
uC_*=C_*.                                                     (5.3)
```

An `F_2`-subspace invariant under invertible multiplication by `u` is an
`R`-submodule of `R/(g)`.  Submodules of this cyclic module correspond to
ideals between `(g)` and `R`, hence

```text
C_*=(h)/(g)                for one divisor h|g.              (5.4)
```

If a coprime class `[f]` occurs with positive probability, then it is a
unit of `A_g`; an ideal containing it is all of `A_g`.  Thus

```text
P(f in W_w)>0, gcd(f,g)=1   implies   C_*=A_g.               (5.5)
```

The checker enumerates all invariant binary subspaces for both
`g=(1+u+u^2)^2` and `g=(1+u)(1+u+u^2)` and obtains exactly the divisor
ideals.

An ergodic but nonmixing periodic environment can cycle several subspaces,
so mixing is essential.  Even under mixing, (5.5) supplies the whole
charge channel, not a distinguished element.  A covariant element

```text
q(T eta)=u^(-1)q(eta)                                       (5.6)
```

defines a finite factor.  Mixing makes it deterministic and `u`-fixed.  It
contradicts mixing only if it is nonconstant or has a nontrivial orbit; a
nonzero deterministic fixed element is harmless.

---

## 6. Audit of the mixing four-record-tree stress

Put

```text
g=1+u+u^2,
P_d=g(1+u^(4d)),
kappa_d=2^(-(d+3)).                                         (6.1)
```

For iid continuous labels define

```text
p(t)=min{t+4d:d>=1,U_(t+4d)<U_t}.                           (6.2)
```

Open the row based at `(t,d(t))` for every `t`, and independently OR it
with a private Bernoulli sprinkle at every potential `(t,d)`.

### 6.1 Mixing and exact insertion

The parent rule is measurable and commutes with the unit shift.  The row
environment is therefore a factor of the iid shift on the alphabet

```text
[0,1] times product_(d>=1){0,1},                            (6.3)
```

and is mixing, not merely ergodic.  For an omitted edge `e`, no other open
indicator depends on its private bit `xi_e`; since `xi_e<=eta_e`,

```text
P(eta_e=1 | sigma(eta_h:h!=e))>=P(xi_e=1)=kappa_d.           (6.4)
```

Latent record information learned from the other indicators cannot reveal
the unused private bit.

### 6.2 Local finiteness

On each residue class, after division of coordinates by four, (6.2) is the
first-lower record tree.  For a quotient vertex `j`, let `L_j` be the last
earlier label lower than `U_j`.  Every child lies strictly between `L_j`
and `j`, so there are finitely many children.  Forward record rays from any
two vertices coalesce at the first later label below both intervening
minima, and every descendant cone is trapped in one finite interval.
Thus each residue tree is locally finite and one-ended.

A physical vertex belongs to only three blocks `B_t={t,t+1,t+2}`.  Each
such quotient base has finite record degree, proving finite backbone
degree.  It lies in at most six potential translates of each sprinkle
type, and

```text
sum_(d>=1)6kappa_d=3/4<infinity.                             (6.5)
```

Finite expected sprinkle degree implies finite degree almost surely,
simultaneously at all countably many vertices.

### 6.3 Exactly one end

Delete an arbitrary finite physical set `F` and put

```text
H={t:B_t intersects F}.                                     (6.6)
```

This is finite.  In each residue record tree, deletion of `H` leaves one
infinite component `K_r`; local finiteness implies there are only finitely
many other components, and one-endedness makes each finite.  Their total
base set is finite.  Hence `K_r` contains every base of residue `r` outside
one finite set.

Choose a sufficiently large run of consecutive bases outside all four
exceptional sets and outside `H`.  Consecutive blocks overlap:

```text
B_t intersection B_(t+1)={t+1,t+2}.                        (6.7)
```

The corresponding surviving backbone hyperedges therefore join all four
`K_r` into one component outside `F`.  Every quotient base outside these
four components belongs to a finite set, whose blocks also have finite
union.  Thus the backbone minus `F` has exactly one infinite component.

The backbone uses blocks at every integer base, so its physical vertex set
is all of `Z`.  Adding the locally finite sprinkled hyperedges can merge
components but cannot add a second infinite component.  In incidence-graph
language, only finitely many new row vertices meet any finite exceptional
physical set, by local finiteness.  Hence the full hypergraph is one-ended.

### 6.4 One explicit current sequence wires `1`

After cancelling `g`, a backbone row is the graph edge

```text
u^t+u^(p(t)).                                                (6.8)
```

For radius `R`, set `K=R+1` and

```text
q_K=(1+u)sum_(j=0)^(K-1)u^(3j),
gq_K=1+u^(3K).                                               (6.9)
```

Choose the common cutoff

```text
B_R=3K+R+3.                                                  (6.10)
```

For every exponent in the finite support of `q_K`, follow its actual
record parent ray to the first endpoint beyond `B_R`.  XOR all these finite
paths.  Internal vertices and shared edges cancel automatically, leaving
quotient boundary

```text
q_K+r_R,              supp(r_R) subset (B_R,infinity).       (6.11)
```

Lifting the same selected edges gives one finite original current with

```text
partial C_R=1+u^(3K)+g r_R.                                 (6.12)
```

Both error terms lie outside `[-R,R]`, so this single sequence converges
locally to `1`.  There is no incompatible choice of separately wired
representatives.

For a translated monomial one reruns the same finite construction with
the shifted support and a sufficiently large cutoff; it does not require
the realized environment itself to be translation-periodic.  XOR at a
common radius wires every finite Laurent polynomial.  Therefore

```text
C_g=A_g isomorphic to F_4.                                  (6.13)
```

All three nonzero classes `[1],[u],[u^2]` traverse the same unique
geometric end.  Separately, the record tree on residue zero has a finite
path from `0` to `4d`; lifting it is an exact finite certificate for
`P_d`.

The independent checker uses genuinely nontrivial finite first-lower
parents, rather than replacing every record edge by `t->t+4`, and verifies
the entire polynomial boundary ledger in (6.9)--(6.12).

---

## 7. Audit of all three tail chains

Let `h=1+u+u^2`.

### 7.1 Stable chain

For

```text
P_m=h(u^(3m+1)),                                            (7.1)
```

the exponent is congruent to one modulo three, so `h|P_m`.  For consecutive
exponents `a=3m+1` and `b=a+3`, `gcd(a,b)=1`.  A common root satisfies
`z^(3a)=z^(3b)=1`, hence `z^3=1`; it is not one, and therefore is a root of
`h`.  One of `a,b` is odd, so one of the two trinomials is squarefree and
the common multiplicity is one.  Thus

```text
gcd(P_m,P_(m+1))=h,                                         (7.2)
```

and every tail gcd equals `h`.  Exact division gives

```text
wt(P_m/h)=4m+1.                                              (7.3)
```

The two-occurrence identity is

```text
P_m(1+u^(3m+1))=1+u^(3(3m+1)).                              (7.4)
```

Its insertion bound uses the moving constant `kappa_m`; typewise positivity
does not make it uniform.

The general quotient-load assertion also survives.  If a fixed nonunit
`g` and a bounded-weight quotient subsequence `a_m` produced separated
bounded-weight products `ga_m`, split `supp(a_m)` into clusters at the
fixed diameter of `g`.  Bounded quotient weight makes every cluster have
uniformly bounded span.  For sufficiently separated `ga_m`, each nonzero
cluster product would have at most one term, so `g` would divide a monomial,
forcing `g` to be a unit.  Contradiction.

### 7.2 Repeated-root Frobenius chain

For

```text
P_N=h(u^(2^N))=h^(2^N),                                     (7.5)
```

Frobenius gives `P_N|P_(N+1)`, so the `N`th tail gcd is `P_N`.  Its two
roots have multiplicity `2^N`, and (4.5) gives

```text
dim A_(P_N)=2^(N+1),
L(P_N)=3*2^N.                                                (7.6)
```

The exact two-row identity is

```text
P_N(1+u^(2^N))=1+u^(3*2^N).                                 (7.7)
```

### 7.3 Squarefree dilation chain

For

```text
P_N=h(u^(5^N)),                                              (7.8)
```

reduction modulo `h(y)` gives `y^3=1` and
`h(y^5)=h(y^2)=0`; hence `P_N|P_(N+1)`.  Since `5^N` is odd,

```text
P_N'(u)=u^(5^N-1),                                          (7.9)
```

which is coprime to `P_N`; the chain is squarefree.  A primitive
`3*5^N`-th root is a root of `P_N`, while
`P_N|(1+u^(3*5^N))`, so the least root-order lcm is exactly `3*5^N`.
Thus

```text
dim A_(P_N)=2*5^N,
L(P_N)=3*5^N.                                               (7.10)
```

These examples respectively realize stable, nilpotent-thickening, and
new-squarefree-root behavior.  Fixed sparse weight does not force one of
them.

---

## 8. Abstract countermodel ledger

Each tempting strengthened inference was tested against a literal model.

| Proposed inference | Countermodel and exact missing hypothesis |
|---|---|
| Positive marginals imply a Bezout occurrence | Mutually exclusive type masks; full conditioning fails. |
| Unit catalog ideal gives a spin contradiction | Morton/4-adic fiber catalog; homogeneous coexistence and ES fail. |
| Tail charge is conserved by full currents | Add a nondivisible prefix type at every translate; tail-only scope fails. |
| Ergodicity makes `C_g` deterministic | A finite periodic phase cycles charge subspaces; mixing fails. |
| Mixing, insertion, and one end select one charge | The Section 5 four-record factor is mixing and has `C_g=A_g`; separation and ES fail. |
| A nonunit algebra gives a measurable phase | Primitive noisy recurrence has the algebraic kernel but attenuates quotient load and has no phase. |
| Every strict fixed-weight gcd chain is Frobenius | The squarefree `5^N` chain. |
| A fixed binomial period gives a remote bound | Repetition count grows and the insertion product decays. |

None of these models satisfies every hypothesis of the separated ternary
ES target.  In particular, the four-record stress has

```text
supp P_d={0,1,2,4d,4d+1,4d+2},
wt(P_d)=6,
min gap(supp P_d)=1.                                        (8.1)
```

It cannot be used as a counterexample to any assertion exploiting exact
ES origin and pairwise-separated weight-three filters.

---

## 9. Exact surviving lemma and gap

The strongest accepted conclusion is:

> Under homogeneous full insertion and exact ES compatibility, every tail
> gcd is nonunit.  For a fixed nonunit tail gcd, the boundary-relative
> root/Hasse charge is exact, and mixing makes the space of attainable
> charges one deterministic divisor ideal.  If one coprime boundary is
> wired with positive probability, that ideal is the whole quotient
> algebra rather than a selected charge.

The missing step is a tail-persistent, origin-specific selector: either a
nonconstant covariant frame, compatible frames throughout the gcd tower, a
uniformly bounded-energy remote binomial certificate, or a theorem that
wired one-endedness survives deletion of every prefix type.  Each would add
information not present in the PID, Hasse jets, insertion, or the number of
ends.  No such selector is proved here.

## 10. Verification artifact

`verify_r581_finite_end_charge_audit.py` independently checks:

* exact ES/current coefficients and every random-cluster conditional;
* a separate unit-gcd Bezout certificate at positive and negative lags;
* generalized Hasse translation formulas and jet injectivity;
* the exact period theorem for all normalized polynomials through degree
  seven;
* invariant-subspace/divisor-ideal classification beyond `F_4`;
* all stable, Frobenius, and squarefree chain ledgers;
* nontrivial finite record parents and the single-current wiring boundary;
* the block-overlap ledger joining all four residue components.

It passes, as do both original R-578 checkers.

**Status:** accepted subject only to the explicit fixed-orbit frame
qualification; no order descent is claimed.
