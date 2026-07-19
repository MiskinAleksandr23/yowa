# R-347: off-diagonal graph origin does not uniformize Laurent load

## 0. Verdict

Fix one finite partition of one mixing `Z`-system and form literal
off-diagonal rows from its translates.  This origin supplies no rate-free
uniform bound on a Laurent certificate unless the persistent top-order
defect is used through a genuinely new theorem.

There are three exact conclusions.

1. For a hard finite-phase row, the right sufficient condition is the
   existence of tail circuits whose **weighted** approximate-row error
   tends to zero and whose one- or two-site boundary escapes.  A uniformly
   bounded circuit on a cofinal set of rows is enough.  Pointwise existence
   of a finite circuit is not: `epsilon_m->0` and `kappa_m<infinity` do not
   imply `liminf kappa_m epsilon_m=0`.
2. A Laurent coefficient fixed before a separated row index cannot cancel
   that row on a tail.  Any successful coefficient must contain gaps
   depending on the new row.  Qualitative mixing controls every finite
   package fixed before the row is selected, but it is not uniform over
   these after-the-fact moving block observables.  The familiar attempt
   “choose an error tail, inspect the row's certificate load, then enlarge
   the error tail” is circular because the new row has a new load.
3. The failure is realizable at the level actually claimed.  In one
   Bernoulli shift with one fixed binary coordinate partition, AP and
   prescribed-superlacunary four-site graph rows have exactly the same iid
   finite row law.  The AP rows have a load-two binomial telescope, whereas
   the superlacunary rows can have tail sparse-certificate cost larger than
   any prescribed function.  In the same system a two-coordinate block
   chosen after a lag is known has a fixed self-overlap covariance at that
   lag, even when the lag beats every threshold declared beforehand.

The Bernoulli stresses do not have a persistent hard fourfold defect; an
all-orders-mixing system cannot.  Constructing a cyclic mixing stress with
that defect would itself construct a mixing but not fourfold-mixing
transformation.  Conversely, proving that the defect forces the weighted
certificate condition below would be an origin-specific order-lowering
theorem, not a consequence of finite-simplex compactness or ordinary
twofold mixing.

---

## 1. Literal graph rows of one finite partition

Let `(X,mu,T)` be mixing and let `P` be one fixed finite partition.  Write

```text
xi_n=P o T^n.                                         (1.1)
```

For a finite integer row

```text
A_m={p_0(m),...,p_(r-1)(m)},                          (1.2)
```

the law of `(xi_(p_0(m)),...,xi_(p_(r-1)(m)))` is a
literal cyclic off-diagonal graph law.  No extension, moving conjugacy, or
change of partition is involved.

When `P` is binary, put `G=(-1)^xi_0`.  The homogeneous sign check of the
row is represented by

```text
P_m(z)=sum_(i<r)z^(p_i(m)),
E_m=chi_(P_m)=product_i U^(p_i(m))G.                  (1.3)
```

Everything below has a typed analogue using the module of R-339.  The
scalar notation isolates the coefficient-load issue.

---

## 2. Four different quantifiers for a Laurent circuit

Assume first that every `P_m` is a separated `r`-term row.  A multiplier
`a` has expanded load `||a||_exp`.  Say it is sparse for row `m` if
`aP_m` has one term or two terms with a gap tending to infinity along the
chosen rows.

The following assertions are different.

```text
(F)  There are fixed a and M such that a is sparse for every m>=M.

(B)  There is C such that, for every M, some m>=M has an adaptive
     sparse a_m with ||a_m||_exp<=C.

(P)  For every m there is some finite adaptive sparse a_m.

(W)  For every j there are m>=j and an adaptive sparse a_m with
     ||a_m||_exp epsilon_m<1/j.                       (2.1)
```

For a hard row `||E_m-1||_2<=epsilon_m`, assertion (W) is the exact useful
one.  Assertion (B), together with `epsilon_m->0`, implies (W).  Assertion
(P) does not imply (W).  Assertion (F) is much stronger than (B), and in
fact is impossible for a nonzero fixed multiplier on every separated
`r>=3` tail.

### Lemma 2.1 (a coefficient fixed before the row cannot cancel it)

Let `a in F_p[z,z^(-1)]` be fixed and nonzero, and suppose

```text
Delta_m=min_(i!=j)|p_i(m)-p_j(m)|->infinity.          (2.2)
```

Then, for all sufficiently large `m`,

```text
wt(aP_m)=r wt(a).                                    (2.3)
```

The same holds for a full-support weighted row
`sum_i lambda_i z^(p_i(m))`.

#### Proof

Let `D` be the diameter of `supp(a)`.  Once `Delta_m>D`, the sets
`p_i(m)+supp(a)` are pairwise disjoint.  No terms belonging to different
role sites can cancel, and each translated copy has weight `wt(a)`.
QED.

The lemma also excludes any finite menu of fixed coefficients.  A bounded
load does not repair it: the normalized family `1+z^L` has load two but no
convergent subsequence inside the discrete Laurent ring as `L->infinity`.
In the coefficientwise compactification it converges to `1`, losing the
escaping monomial and the cancellation identity.  Thus a finite-simplex
or vague compactness argument cannot silently turn (B) into (F).

---

## 3. The exact weighted tail criterion

Return to the typed hard-phase setup of R-339.  Thus

```text
s=(1,...,1),
v_m=(z^(p_0(m)),...,z^(p_(r-1)(m))),
||chi_(v_m)-1||_2<=epsilon_m,
chi_s=1.                                             (3.1)
```

A tail circuit `C` based at `N` is a finite presentation

```text
w_C=b_Cs+sum_(m>=N)a_(C,m)v_m.                       (3.2)
```

Define its analytic cost

```text
err(C)=sum_(m>=N)||a_(C,m)||_exp epsilon_m.           (3.3)
```

Only finitely many summands are nonzero.  Call its boundary admissible at
range `R` if it is a nonzero one-site vector, or is

```text
c z^A e_i+d z^B e_j,       c,d!=0,       |A-B|>=R.   (3.4)
```

Put

```text
Omega(N,R)=inf{err(C):C is a tail circuit based at N
                         with boundary admissible at range R}.     (3.5)
```

### Proposition 3.1 (rate-free criterion, with the needed premise stated)

If there are `N_j->infinity` and `R_j->infinity` such that

```text
Omega(N_j,R_j)->0,                                   (3.6)
```

then every role occurring nontrivially in such boundaries is constant.
In a minimal hard witness, one such boundary is a contradiction.

#### Proof

Choose circuits within `o(1)` of the infima.  The telescoping estimate from
R-339 gives

```text
||chi_(w_C)-1||_2<=err(C).                            (3.7)
```

A one-site boundary makes a nonzero power of a fixed role phase equal to a
constant in the limit.  For a two-site boundary, translate one endpoint to
zero.  Its expectation tends to one by (3.7), while twofold mixing along
`|A-B|->infinity` makes it tend to the product of the two fixed phase
means.  That product has modulus one.  Equality in the triangle inequality
forces both unit phases to be constant.  Since `p` is prime, a nonzero
power is invertible and the original role is constant.  QED.

For an unweighted sufficient condition, set

```text
bar_epsilon_N=sup_(m>=N)epsilon_m

kappa(N,R)=minimum total expanded approximate-row load of a tail
           circuit admissible at range R.             (3.8)
```

Then

```text
Omega(N,R)<=kappa(N,R) bar_epsilon_N.                 (3.9)
```

Consequently a bounded tail cost, or more generally
`kappa(N_j,R_j)bar_epsilon_(N_j)->0`, closes the hard witness.

### The circular diagonal

Convergence `epsilon_m->0` says

```text
for every C,delta there is N(C,delta) such that
m>=N(C,delta) implies epsilon_m<delta/C.              (3.10)
```

To use (3.10), a load bound `C` must be chosen first.  After selecting a
row in that tail and discovering its minimum load `kappa_m`, replacing
`C` by `kappa_m` changes the required tail and hence changes the row and
its load.  The valid cofinal condition is

```text
for every j, there are C_j and
m_j>=N(C_j,1/j) with kappa_(m_j)<=C_j.                (3.11)
```

Here `C_j` is fixed before `m_j` is selected.  Pointwise finiteness

```text
epsilon_m->0,             kappa_m<infinity for every m               (3.12)
```

does not imply (3.11): numerically, `epsilon_m=2^(-m)` and
`kappa_m=2^m` already refute the inference.  R-339's prescribed-rate
superlacunary construction realizes arbitrarily fast lower bounds on
`kappa_m` at the algebraic level, while every individual scalar Laurent
polynomial still has some finite binomial multiple.  What is not presently
realized is (3.12) together with a persistent hard defect in one mixing
system.

---

## 4. Why soft-row factorization has the opposite selection order

Suppose only that the moving row checks have a nonzero soft mean,

```text
|int E_m dmu|>=rho>0,                                 (4.1)
```

and a multiplier is written

```text
a_m=sum_(ell=1)^L c_ell z^(t_(m,ell)).                (4.2)
```

Algebra gives the exact identity

```text
chi_(a_mP_m)=product_(ell=1)^L
                  (U^(t_(m,ell))E_m)^(c_ell).        (4.3)
```

There are two completely different analytic ledgers.

* In the hard regime, (3.7) permits the translations in (4.2) to depend on
  the row; only their expanded load matters.
* From the soft mean (4.1), twofold mixing factors (4.3) only if `E_m` is
  first fixed and each still-free translation is then chosen beyond the
  mixing threshold of the already constructed product.  A sparse Laurent
  identity normally fixes the differences `t_(m,ell)-t_(m,k)` from the
  row exponents before those thresholds are known.

Choosing free translations after the thresholds destroys the prescribed
cancellations; choosing the cancellation shifts after seeing the row makes
the observables in the proposed diagonal mixing estimate move with `m`.
This is the analytic form of the same quantifier failure.

---

## 5. A one-partition cyclic stress for the moving diagonal

Let `T` be the fair Bernoulli shift on bits `(X_n)_(n in Z)`, and let
`P=sigma(X_0)` be the one fixed coordinate partition.  For every nonzero
integer `L`, put

```text
B_L={X_0=1,X_L=1}.                                   (5.1)
```

Then

```text
mu(B_L)=1/4,
mu(B_L intersection T^(-L)B_L)=1/8,
Cov(1_(B_L),U^L1_(B_L))=1/16.                        (5.2)
```

The two blocks share the coordinate at `L`.  Thus

```text
|L|->infinity
```

does not make the after-the-fact pair in (5.2) factor, even though the
system is Bernoulli and hence mixing of all orders.

The quantifier statement is adversarial and exact.  At stage `j`, let a
procedure name any finite family of previously constructed `P`-block
observables, accuracies, and lower bounds.  Choose `L_j` outside the finite
coordinate-difference sets of those blocks and larger than every named
bound and any prescribed function of `L_1,...,L_(j-1)`.  Every requested
old Bernoulli block factorization is then exact.  After `L_j` is chosen,
the new block `B_(L_j)` still satisfies (5.2).  Hence

```text
every finite pre-row package is controlled
```

does not imply

```text
the cancellation block created from that row is controlled.          (5.3)
```

There is an equally direct sign/Laurent version.  In a biased Bernoulli
shift let `G` be the coordinate sign with `int G dmu=alpha`, `0<|alpha|<1`,
and put

```text
E_L=G U^L G.
```

Then

```text
int E_L=alpha^2,
int E_L U^L E_L=int G U^(2L)G=alpha^2,
(int E_L)^2=alpha^4.                                 (5.4)
```

The fixed error `alpha^2(1-alpha^2)` is exactly at the adaptive
cancellation shift selected from the polynomial `1+z^L`.  This stress uses
one generator, one fixed two-atom partition, and literal translates only.

---

## 6. Identical graph laws with opposite Laurent costs

The coefficient-load obstruction itself is also realizable in one fixed
cyclic system.  Keep the Bernoulli shift and its coordinate partition.
Consider two four-site schedules.

### AP schedule

```text
A_m={0,L_m,2L_m,3L_m}.                               (6.1)
```

For the sign polynomial `P_m=1+x+x^2+x^3`, `x=z^(L_m)`,

```text
(1+x)P_m=1+x^4.                                      (6.2)
```

The sparse multiplier has load two.

### Prescribed-superlacunary schedule

Choose `h_n` as in R-339 and put

```text
A_m={h_(4m),h_(4m+1),h_(4m+2),h_(4m+3)}.             (6.3)
```

For any prescribed nondecreasing `K_M`, it may be chosen so that every
tail circuit with one- or two-site boundary has expanded row load greater
than `K_M`.

In the Bernoulli shift, every row in (6.1) and (6.3) consists of four
distinct coordinates.  Therefore all of their finite row laws are exactly

```text
Law(P-row)=nu^tensor4,                                (6.4)
```

with the same proper marginals and the same literal off-diagonal graph
origin from the same fixed partition.  Yet their Laurent costs have the
opposite behavior (6.2)--(6.3).

This proves that compactness of the finite row-law simplex, fixed-partition
approximation, and bare graph provenance do not carry coefficient-load
information.  A proof may of course inspect the integer exponents, but
R-339 shows that this inspection can return an arbitrarily large genuine
cost.

---

## 7. Exact strength of a positive origin theorem

For a true hard failing row sequence, any of the following would be new and
sufficient:

1. a constant `C` and cofinally many rows with sparse certificates of load
   at most `C`;
2. tail circuits satisfying (3.6), or the unweighted sufficient estimate
   in (3.9);
3. an origin-specific inequality bounding `kappa(N,R)` in terms of the
   already known hard error tail `bar_epsilon_N`;
4. algebraic freedom in a sparse certificate which leaves its translation
   parameters selectable successively after the relevant fixed-observable
   mixing thresholds.

None follows from exact twofold mixing.  Items 1--3 would lower a hard
least-order witness to a two-point relation by Proposition 3.1.  Item 4
would validate the otherwise circular soft factorization in Section 4.
For `r=4`, any universal assertion of this kind that applies to every
persistent off-diagonal defect would resolve the corresponding multiple-
mixing case.

The realizable stresses above deliberately stop one hypothesis short of
that theorem-strength claim: they have one fixed partition, literal cyclic
graph origin, arbitrary superlacunarity, and even all-orders mixing, but no
persistent top defect.  They prove that the missing conclusion must use the
defect in a way not encoded by row-law compactness, past-threshold
diagonalization, PID finiteness, or graph provenance alone.

All times may be negative or interlaced.  Common Laurent monomials remove
row bases, and every mixing use above concerns two fixed observables before
the shift is sent to infinity.
