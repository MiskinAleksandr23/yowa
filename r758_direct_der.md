# R-758: response-triangular fusion and the moving-diagonal firewall

## 0. Verdict

No unconditional direct triangular `DER` lemma is obtained.  In particular,
finite atom separability, a diagonal enumeration of finite catalogues,
Banach--Saks/Komlos averaging, Ramsey thinning, and an arbitrarily good
ordinary twofold-mixing rate do not by themselves convert the R-755
fixed-depth endpoint rectangles into one response-retaining branch.

There is a strictly sharper positive fusion criterion than the summable
total-variation criterion of R-756.  Full approximate projectivity of the
depth laws is unnecessary.  It is enough that

1. their natural prefix marginals are uniformly tight; and
2. every later law loses asymptotically nothing when tested only against the
   **earlier endpoint response scalar**.

More precisely, if `mu_j` is a positive endpoint law at depth `d_j`, put

```text
a_(n,j)=int Re K_(d_j)(pi_(d_j)m) dmu_n(m),       n>=j,

ell_j=sup_(n>=j) [a_(j,j)-a_(n,j)]_+.             (0.1)
```

Uniform prefix tightness and

```text
ell_j ->0                                           (TRF)
```

produce a countably additive compatible law `nu` with the old positive
responses preserved.  Hence one natural legal branch has `DER` along an
infinite subsequence.  A directly checkable incremental sufficient condition
is

```text
epsilon_n=sup_(j<=n)|a_(n+1,j)-a_(n,j)|,
sum_n epsilon_n<infinity.                          (0.2)
```

Only the finitely many old response functions are tested at step `n`; no
total-variation comparison of the laws is required.  The criterion is
strictly weaker than TV projectivity: compact binary laws can have adjacent
TV defect one forever while (0.1) is identically zero.

The two old firewalls remain independent and are detected exactly:

```text
H_d=1_(m_1>=d):     response-triangular, but not prefix-tight;
J_d=1_(0^(d-1)1):  prefix-tight, but ell_d=1.       (0.3)
```

There is also a strengthened literal one-`T` realization of the compact
spike.  With `B>2r-1`, use the marked row

```text
p_a(m)=a B^m,                  0<=a<r,             (0.4)
```

and at level `j` choose `m_j=2j+epsilon_j`.  For the target
`epsilon^d=0^(d-1)1`, put

```text
q_d=sum_(j<d) B^(2j+epsilon^d_j).                  (0.5)
```

Then `q_d` collides with a main word time at that depth if and only if

```text
epsilon=epsilon^d and the word is 1^d.             (0.6)
```

Thus the auxiliary payload has no unrecorded off-spike collision with any
main word, repairing the loose collision scope of the earlier compact-spike
model.  The main words are collision-free and every signed word gap has
multiplicity at most `r^d`, exactly at the R-730 scale.  In one Bernoulli
shift the majority conditional-square kernel is therefore a positive
constant times `J_d`.  Every off-spike comparison is exactly independent,
not merely asymptotically mixing.

The unique positive spike still uses synchronized label/payload data.  It is
not the completed deleted R-425/R-749 endpoint, and (0.4)--(0.6) do not turn
the Bernoulli system into a counterexample.  The Bernoulli shift mixes of all
orders.  The construction is a sharper moving-reader implication stress.

The exact surviving direct target is consequently origin-sensitive:

```text
actual R-425/R-749 endpoint laws
  -> uniform natural-prefix tightness + (TRF),       OPEN

or directly

actual physical endpoint scalar on one legal row
  -> Re I_d>=c_0 infinitely often (DER).             OPEN
```

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. A response-weighted triangular fusion theorem

Let `L_k` be countable discrete legal prefix spaces, closed under the prefix
maps.  Choose depths

```text
d_1<d_2<... .                                       (1.1)
```

Let `mu_j` be a probability on `L_(d_j)`, and let

```text
K_j:=K_(d_j):L_(d_j)->C,        |K_j|<=B,           (1.2)
int Re K_j dmu_j>=c>0.                              (1.3)
```

For `n>=j`, define `a_(n,j)` and `ell_j` by (0.1).  Assume uniform
prefix tightness: for every fixed `k` and `eta>0`, there is a finite
`F_(k,eta) subset L_k` such that

```text
mu_n{pi_k m notin F_(k,eta)}<=eta
                 whenever d_n>=k.                  (1.4)
```

### Proposition 1.1 (one-sided response-triangular fusion)

If

```text
ell_j ->0,                                          (1.5)
```

then there are compatible probability measures `nu_k` on all natural legal
prefix spaces such that, at every selected depth,

```text
int Re K_j dnu_(d_j)>=c-ell_j.                     (1.6)
```

In particular, one countably additive law `nu` on natural legal branches
satisfies

```text
nu{Re K_j>=c/4}>=c/(4B-c)                          (1.7)
```

for all sufficiently large `j`.  A positive set of branches meets these
events infinitely often, so at least one branch has direct endpoint response
along an infinite subsequence.

#### Proof

For each fixed prefix length `k`, (1.4) gives relative compactness in total
variation of the `k`-marginals of `(mu_n)`: on a countable discrete space,
extract pointwise limits on atoms and use one common finite tightness set to
prevent loss of mass.  Successive extraction at `k=1,2,...`, followed by the
usual diagonal subsequence, gives total-variation limits `nu_k` at every
fixed prefix length.  Exact finite-level projection identities pass to the
limit, so the `nu_k` are compatible probabilities supported on `L_k`.

Fix `j`.  Along the diagonal subsequence, the `d_j`-marginal of `mu_n`
converges in total variation to `nu_(d_j)`.  Boundedness of `K_j` gives

```text
int Re K_j dnu_(d_j)=lim_n a_(n,j).                (1.8)
```

The definition of `ell_j` says that every term on the right with `n>=j`
is at least `a_(j,j)-ell_j`.  Equations (1.3) and (1.8) prove (1.6).

For large `j`, (1.5) makes the last mean at least `c/2`.  If
`X=Re K_j<=B` and `E X>=c/2`, then with `E_j={X>=c/4}`,

```text
c/2 <=B nu(E_j)+(c/4)(1-nu(E_j)),
nu(E_j)>=c/(4B-c).                                  (1.9)
```

Every tail union of the `E_j` has at least this mass.  Continuity from above
therefore gives the same positive lower bound to `nu(limsup_j E_j)`.
Kolmogorov extension on the countable discrete prefix system supplies the
claimed branch law.  QED.

Only a one-sided loss occurs in (1.5), because a larger later expectation is
harmless.  The theorem does not compare the laws on any set other than the
old response cylinders and the finite sets used for tightness.

### Corollary 1.2 (incremental response-only rate)

For `n>=1`, let

```text
epsilon_n=sup_(j<=n)|a_(n+1,j)-a_(n,j)|.           (1.10)
```

If `sum_n epsilon_n<infinity`, then

```text
ell_j<=sum_(n>=j)epsilon_n ->0.                    (1.11)
```

Thus (1.4) and the summability of (1.10) imply Proposition 1.1.

#### Proof

For `N>j`, telescope the scalar sequence:

```text
|a_(N,j)-a_(j,j)|
 <=sum_(n=j)^(N-1)|a_(n+1,j)-a_(n,j)|
 <=sum_(n=j)^(N-1)epsilon_n.                       (1.12)
```

Take the positive loss, then the supremum in `N`.  QED.

This is the precise sequential rate isolated here.  At construction stage
`n`, it tests only the `n` previously retained endpoint scalars.  It is not
claimed to be logically necessary for every possible proof of DER.

---

## 2. Why this is genuinely weaker than TV projectivity

Work on the compact binary tree.  At depth `n>=2`, let

```text
x^(n)=(0, n mod 2, n mod 2, ..., n mod 2) in {0,1}^n,
mu_n=delta_(x^(n)).                                  (2.1)
```

At depth one take `x^(1)=(0)`.  For every `j`, use the response

```text
K_j(epsilon_1,...,epsilon_j)=1_(epsilon_1=0).       (2.2)
```

Then every current and later response is one:

```text
a_(n,j)=1,          ell_j=epsilon_n=0.              (2.3)
```

All prefix families are automatically tight.  Nevertheless, for every
`n>=2`,

```text
||(pi_n)_*mu_(n+1)-mu_n||_TV=1,                    (2.4)
```

because the two point masses already disagree in their second bit.  Hence
neither exact nor summably approximate TV projectivity is present.  A parity
subsequence converges to a compatible branch law with first bit zero, and
that is all the response functions need.

Full TV is convenient when every bounded past observable must be preserved.
For DER, Proposition 1.1 shows that preserving the actual earlier endpoint
scalars is sufficient.

---

## 3. The two fusion firewalls under the new criterion

### 3.1 Natural-prefix escape

Put

```text
H_j(m_1,...,m_j)=1_(m_1>=j),
mu_j=delta_((j,j+1,...,2j-1)).                      (3.1)
```

For `n>=j`, the old response under `mu_n` is still one, so

```text
ell_j=0.                                            (3.2)
```

But the first marginals satisfy `mu_j{m_1>=j}=1`; they are not uniformly
tight on the natural numbers.  Thus response-triangularity alone selects a
point at infinity, exactly as in R-755.

### 3.2 Compact moving spike

On the binary tree put

```text
J_j(epsilon)=1_(epsilon=0^(j-1)1),
mu_j=delta_(0^(j-1)1).                              (3.3)
```

Tightness is automatic and `a_(j,j)=1`.  For every `n>j`, the first `j`
bits under `mu_n` are `0^j`, whence

```text
a_(n,j)=0,                 ell_j=1.                 (3.4)
```

The supports are an antichain: one branch belongs to at most one of them.
This is precisely the failure of response-triangularity, with no escape from
a compact prefix space.

Moreover, for every probability `theta` on branches and every finite set
`D` of depths,

```text
sum_(j in D) int J_j dtheta<=1,
min_(j in D) int J_j dtheta<=1/|D|.                 (3.5)
```

Thus even finite simultaneous response deteriorates at the sharp reciprocal
rate.  Enumerating more future catalogues before selecting a prefix cannot
repair the spike.

---

## 4. Strong averaging and randomized prefixes lose diagonal response

Let `(e_m)` be an orthonormal sequence in a Hilbert space and put

```text
f_m=psi_m=e_m.                                      (4.1)
```

For any probability vector `p=(p_m)`,

```text
sum_m p_m <f_m,psi_m>=1,                            (4.2)

<sum_m p_m f_m, sum_m p_m psi_m>=sum_m p_m^2
 <=max_m p_m.                                       (4.3)
```

Thus strong control of both barycentric vectors does not control the
diagonal sum of their moving pairings.  For uniform weights on `J` indices,
both average vectors converge strongly to zero at norm `J^(-1/2)`, while the
average diagonal scalar stays one.  An independent randomized prefix pair
retains only the collision probability `sum p_m^2`; every diffuse schedule
loses the response.

This also disposes of a Banach--Saks shortcut.  Every subsequence of the
orthonormal readers has Cesaro averages converging strongly to zero, but its
Cesaro average of diagonal responses is identically one.  In the Bernoulli
model the readers may be independent signs; Komlos-type almost-sure Cesaro
convergence to zero changes none of the diagonal identities.

The same failure is visible directly on the compact spike.  Since one branch
meets at most one support,

```text
sup_epsilon [L^(-1)sum_(j in D_L)J_j(epsilon)]<=1/L (4.4)
```

for every set `D_L` of `L` distinct depths.  Convexifying the moving readers
therefore erases the response even uniformly, although each reader has its
own point mass of mean one.

Ramsey thinning cannot turn the diagonal into an off-diagonal lower frame.
The kernel

```text
R(m,n)=1_(m=n)                                      (4.5)
```

has positive diagonal and identically zero off-diagonal entries on every
infinite subset.  Ramsey produces the zero off-diagonal colour.  A positive
semidefinite or nonnegative kernel hypothesis does not change this example.

Finite label range is equally irrelevant.  Independent binary signs
`L_m` have the same two atoms and

```text
||L_m-L_n||_2=sqrt(2),             m!=n.            (4.6)
```

so atom separability supplies no norm-precompact future-reader envelope.

---

## 5. A collision-sharp additive one-`T` compact spike

Fix `r>=2` and an integer

```text
B>2r-1.                                             (5.1)
```

Use one marked row

```text
p_a(m)=aB^m,                  a in {0,...,r-1}.     (5.2)
```

At hierarchy level `j=0,...,d-1`, a binary branch selects

```text
m_j=2j+epsilon_j.                                   (5.3)
```

For a role word `u in {0,...,r-1}^d`, its literal additive time is

```text
s_u(epsilon)=sum_(j<d)u_j B^(2j+epsilon_j).         (5.4)
```

Let

```text
epsilon^d=(0,...,0,1),
q_d=sum_(j<d)B^(2j+epsilon^d_j).                   (5.5)
```

### Lemma 5.1 (unique marked collision)

For every branch and every main role word,

```text
s_u(epsilon)=q_d
 iff epsilon=epsilon^d and u=1^d.                  (5.6)
```

For a fixed branch the main word times are pairwise distinct.  Every signed
gap has at most `r^d` ordered word-pair representations.

#### Proof

All coefficients in (5.4) are base-`B` digits in `{0,...,r-1}` and the
digits of (5.5) are zero or one.  Since `B>r`, equality has no carry.  At
each level it forces the occupied exponent `2j+epsilon_j` to equal
`2j+epsilon^d_j` and its digit to equal one.  This proves (5.6), and the same
digit uniqueness makes the word-time map injective.

For the gap statement, let

```text
delta_j=v_j-u_j in {-(r-1),...,r-1}.                (5.7)
```

If two digit-difference vectors gave the same integer gap, subtract them.
The coefficient at every occupied base exponent would lie between
`-2(r-1)` and `2(r-1)`.  At the largest nonzero exponent its magnitude times
the corresponding power of `B` is larger than the sum of all possible lower
contributions because `B-1>2(r-1)`.  Hence the two vectors coincide.  For a
fixed `delta_j`, there are exactly `r-|delta_j|` ordered digit pairs at level
`j`.  The gap multiplicity is therefore

```text
product_(j<d)(r-|delta_j|)<=r^d.                   (5.8)
```

QED.

Now take one two-sided fair Bernoulli shift with an odd number `N>=3` of
independent tracks.  At integer time `n`, write

```text
S_n=sum_(w<=N)X_(w,n),
v_n=N^(-1/2)S_n,
L_n=sign(S_n),
P_n=E(.|sigma(L_n)).                                (5.9)
```

As in R-749/R-751,

```text
e_N(n,k)
 :=||P_n v_k||_2^2
   -N^(-1)sum_w||P_nX_(w,k)||_2^2
 =gamma_N 1_(n=k),                                  (5.10)

gamma_N=c_N^2(1-1/N)>0,
c_N=E|S_n|/sqrt(N).                                 (5.11)
```

Equations (5.6) and (5.10) give the literal one-`T` scalar

```text
K_d(epsilon)
 :=e_N(s_(1^d)(epsilon),q_d)
 =gamma_N J_d(epsilon).                             (5.12)
```

Unlike the earlier superincreasing presentation, (5.6) audits the auxiliary
time against **every** main word: there is no off-spike auxiliary collision.
Every off-spike label/payload block is independent, so the zero in (5.12)
holds with exact Bernoulli mixing error zero.  The main additive hierarchy
has the exact signed-gap capacity required by R-730.

The positive point in (5.12) is still the unique synchronized marked block.
It has not been identified with the completed collision-deleted endpoint or
with the fixed R-749 retained catalogue across all depths.  The label and
payload move with `d`, and the rule (5.5) is an auxiliary moving reader.
The arithmetic gap bound does not by itself supply the full R-425/R-730
proper-face convergence catalogue.
Thus (5.12) is not a bad graph cluster and not a multiple-mixing
counterexample.

---

## 6. Consequences for the proposed direct mechanisms

The preceding calculations give the following exact ledger.

1. **Finite atom separability.**  Binary labels with atoms of mass `1/2`
   can form an infinite `sqrt(2)`-separated reader family.  Alphabet size and
   rare-atom truncation do not imply future-reader compactness.
2. **Diagonal scheduling.**  Every fixed depth can be solved after its reader
   is known, but (3.5) shows that no law responds uniformly to even a growing
   finite catalogue of compact spikes.
3. **Banach--Saks/Komlos.**  Strong or almost-sure convergence of averaged
   readers controls the rectangular barycentre (4.3), not the diagonal
   average (4.2).
4. **Ramsey/fusion.**  Ramsey can stabilize the off-diagonal value of a PSD
   kernel at zero.  It supplies no lower frame from the diagonal.
5. **Quantitative twofold mixing.**  The off-spike Bernoulli correlations in
   (5.12) are already exactly zero.  A better decay rate for fixed separated
   tests cannot recover a response which lives on moving synchronization.

What would suffice is not an ordinary mixing-rate estimate but an
origin-sensitive triangular estimate on the actual readers:

```text
sup_(n>=j)
 [ int Re K_j dmu_j
  -int Re(K_j o pi_(d_j))dmu_n ]_+ =o(1),           (6.1)
```

together with uniform tightness of natural prefixes.  A two-arm
future-reader modulus of R-756 strong enough to give summable errors in
(1.10) is one sufficient way to prove (6.1), but it is stronger than the
response-only conclusion actually used.

The status is therefore

```text
TV projectivity -> endpoint fusion;                         PROVED R-756
response-triangularity + prefix tightness -> fusion;         PROVED here
response-only incremental summability -> triangularity;     PROVED here

finite labels / Banach--Saks / Komlos / Ramsey / ordinary
mixing rate -> response-triangularity;                       CLOSED NO
                                                               softly

actual one-T ordered endpoint provenance -> (6.1);           OPEN
actual one-T ordered endpoint provenance -> direct DER;      OPEN.
```

The word `softly` is essential: the strengthened Bernoulli spike is a
moving-reader implication stress, not the genuine R-425/R-749 endpoint.
