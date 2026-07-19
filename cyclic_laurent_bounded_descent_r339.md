# R-339: cyclic Laurent circuits, typed roles, and the superlacunary rate boundary

## 0. Verdict

Let `T` be an invertible mixing transformation, let `omega` be a primitive
`p`-th root of unity (`p` prime), and suppose that the fixed phases

```text
u_i=omega^(X_i),              X_i:X->F_p,             0<=i<r,
```

satisfy

```text
product_i u_i=1,
epsilon_m:=||product_i U^(p_i(m))u_i-1||_2 ->0.       (0.1)
```

The exponents in each row are pairwise separated.  Put
`Lambda=F_p[z,z^(-1)]`.  The exact cyclic conclusion is the following.

1. If `s=(1,...,1)` and
   `v_m=(z^(p_0(m)),...,z^(p_(r-1)(m)))`, every finite relation obtainable
   from translates, products and inverses, rerootings, fixed-depth
   derivatives, and same-point cancellations is exactly

   ```text
   w=b(z)s+sum_(m in J)a_m(z)v_m.                    (0.2)
   ```

   Its universal error is at most
   `sum_m ||a_m||_exp epsilon_m`.  Conversely every word (0.2) is licensed.
   Coefficients depending separately on the role are not licensed.
2. One typed `r>=4` row cannot produce a nonzero relation supported on at
   most two role--time sites, no matter how complicated the scalar
   multipliers `a,b` are.  With `r-1` rows there is a genuine bounded
   adjugate construction: a determinant `D(z)` times any one role belongs
   to the module with `O_r(1)` error load.  In general `D` is not a
   binomial.  Although every nonzero `D` over a finite field divides some
   `z^L-1`, the quotient can have arbitrarily large expanded weight.
3. There are superlacunary exponent rows for which every circuit of any
   prescribed fixed expanded size has boundary zero or at least three
   sites.  Thus no bounded-word resultant or Bezout construction always
   lowers an `r=4` sign row to an escaping two-site relation.  The result
   includes arbitrary signed translates and all fixed-depth derivatives.
4. Equal-role arithmetic progressions are exceptional:
   `(1+x)(1+x+x^2+x^3)=1+x^4` over `F_2`.  Two translated row relations
   give an escaping binomial with error at most `2 epsilon_m`.  For four
   distinct typed roles, the cancellations which prove this identity occur
   between different roles and are unavailable.  Sidonicity excludes the
   simplest two-occurrence telescope but not all bounded affine cycles;
   bounded dissociation is the correct condition.
5. If certificate complexity is allowed to grow, the sufficient analytic
   condition is not merely `C_m epsilon_m->0`, but that an actual sparse
   certificate have expanded approximate-row load at most `C_m`.  The
   minimum such load can be forced to dominate any prescribed rate.  Hence
   the hypotheses contain no rate-free Laurent descent.
6. Tail modules form a descending chain.  Noetherianity says that each one
   is finitely generated; it does not make the chain stabilize and gives no
   uniform Smith/Bezout cost.  R-167's stabilizer theorem has a different
   conclusion and, in the typed setting, needs a fixed full-rank family of
   nonzero Fourier coefficients.  Even when that extension applies, it
   controls actual fibers, not coefficient load.

This is an algebraic obstruction and rate audit, not a mixing
counterexample.  Realizing an adversarial superlacunary schedule together
with the stated hard errors in one mixing `Z`-system would itself touch the
multiple-mixing problem.

---

## 1. Phase linearization and the exact reachable module

For `a=sum_t c_tz^t in Lambda`, let

```text
Phi_a X=sum_t c_t X o T^t,
|c|_p=min{j>=0:c=+/-j in F_p},
||a||_exp=sum_t |c_t|_p.                            (1.1)
```

For `w=(w_0,...,w_(r-1)) in Lambda^r`, write

```text
chi_w=omega^(sum_i Phi_(w_i)X_i).                    (1.2)
```

Then `chi_(w+w')=chi_w chi_(w')`, `chi_s=1` almost
surely, and the moving word in (0.1) is `chi_(v_m)`.  If `J` is finite,
define

```text
N_J=Lambda s+sum_(m in J)Lambda v_m subset Lambda^r. (1.3)
```

### Proposition 1.1 (licensed-circuit normal form)

The words produced from the rows in `J` by the following operations are
precisely the characters `chi_w` with `w in N_J`:

* an arbitrary common translate of a row;
* a finite product or inverse of available words;
* a common rerooting;
* a fixed number of multiplicative derivatives, with arbitrary offsets;
* a translate, product, or inverse of the exact same-point word.

More explicitly, if `w` is presented as in (0.2), then

```text
||chi_w-1||_2 <= sum_(m in J)||a_m||_exp epsilon_m.  (1.4)
```

#### Proof

A translate multiplies a module vector by a monomial.  Products add module
vectors and inverses negate them.  The exact relation supplies every
`b(z)s` at zero error.  Rerooting at role `k` is

```text
z^(-p_k(m))v_m-s
 =sum_i (z^(p_i(m)-p_k(m))-1)e_i.                   (1.5)
```

A derivative at offset `h` multiplies both `v_m` and `s` by `z^h-1`;
depth `d` therefore expands into at most `2^d` translates.  These facts
prove containment in (1.3).  Conversely, expand each Laurent coefficient
into monomials and realize it by translates, products, and inverses.
Finally, for unit phases,

```text
||product_l F_l-1||_2 <=sum_l ||F_l-1||_2,
||F^c-1||_2<=|c|_p||F-1||_2,                        (1.6)
```

which proves (1.4).  QED.

Offsets in a derivative may move at the purely algebraic level because
(1.6) remains valid.  Treating the resulting derivative observable as a
fixed test in a subsequent use of mixing would be an additional, generally
unlicensed, step.

### The role-dependent Bezout trap

After (1.5), the scalar component binomials have gcd

```text
gcd_i(z^(p_i-p_k)-1)=z^g-1,
g=gcd_i |p_i-p_k|.                                  (1.7)
```

But a Bezout identity for (1.7) uses a different coefficient on each
component:

```text
sum_i c_i(z)(z^(p_i-p_k)-1)e_i.                     (1.8)
```

The premise controls the product over all roles, hence scalar multiples of
the whole vector (1.5).  It does not control (1.8).  Replacing the one
coefficient `a_m` in (0.2) by coefficients `a_(m,i)` is exactly an
unlicensed role-dependent combination.

---

## 2. What bounded resultants really give

Call `z^Ae_i` one typed site.  An escaping two-site boundary has the form

```text
c z^A e_i+d z^B e_j,       c,d!=0,       |A-B|->infinity. (2.1)
```

### Proposition 2.1 (one-row typed obstruction)

If `r>=4` and the exponents in `v` are distinct, then

```text
(Lambda s+Lambda v) intersection
 {vectors of typed support at most 2}={0}.            (2.2)
```

#### Proof

Write `w=av+bs`; its `i`-th component is `az^(p_i)+b`.  If the total typed
support is at most two, at least two components vanish.  For distinct
`i,j` this gives

```text
a(z^(p_i)-z^(p_j))=0.
```

The Laurent ring is a domain, so `a=0`, and either vanished component then
gives `b=0`.  QED.

The conclusion allows arbitrary-degree `a,b`; it is stronger than a
bounded-circuit assertion.

### Proposition 2.2 (the licensed multirow determinant)

Choose `r-1` row indices `m_1,...,m_(r-1)` and form the `r` by `r` matrix

```text
A=[s;v_(m_1);...;v_(m_(r-1))],       D=det A.         (2.3)
```

If `D!=0`, then for every role `k`,

```text
D e_k in Lambda s+sum_a Lambda v_(m_a),              (2.4)
```

and its approximate error is bounded by

```text
(r-1)! sum_(a=1)^(r-1) epsilon_(m_a).                (2.5)
```

#### Proof

The adjugate identity expresses `D e_k` as a row combination of `A`.
Every coefficient on an approximate row is an `(r-1)` by `(r-1)` minor,
whose determinant expansion has at most `(r-1)!` monomial occurrences.
Apply (1.4).  QED.

Thus a bounded resultant can eliminate roles.  It generally leaves the
moving many-term filter `D`.  Rank deficiency supplies a bounded syzygy
with zero boundary, not a nonzero sparse boundary.

After multiplying by a monomial, every nonzero `D in Lambda` has nonzero
constant term.  All of its roots lie in finite extensions of `F_p`, hence
have finite multiplicative order.  Choose a common order `L_0` and then a
large enough `p`-power to cover root multiplicities.  It follows that

```text
D | z^L-1                                                (2.6)
```

for some `L`.  Applying the quotient to (2.4) does give a one-role
binomial.  Nothing here bounds the expanded weight of `(z^L-1)/D`, or the
error after it multiplies the cofactors.  This is the precise gap between
existence of a one-variable resultant and bounded descent.

---

## 3. Formal row geometry

The obstruction can be proved before evaluating independent row atoms as
integers.  Let `J` be finite and, for each `m in J`, introduce independent
Laurent variables `x_(m,1),...,x_(m,r-1)`.  Put `x_(m,0)=1` and

```text
R_J=F_p[x_(m,i)^(+-1):m in J,1<=i<r],
P_m=sum_(i<r)lambda_i x_(m,i),                       (3.1)
```

where every `lambda_i` is nonzero.

### Lemma 3.1 (no formal monomial or binomial)

For `r>=3`, the ideal `I_J=(P_m:m in J)` contains no nonzero polynomial
with one or two Laurent monomials.

#### Proof

Eliminate `x_(m,r-1)` from `P_m=0`.  The quotient is the localization of
the polynomial ring in `x_(m,1),...,x_(m,r-2)` obtained by inverting those
variables and the affine linear form

```text
lambda_0+sum_(i=1)^(r-2)lambda_i x_(m,i).            (3.2)
```

It is a domain, so no monomial vanishes.  In the underlying UFD the
variables and the affine linear forms (3.2), for all `m`, are pairwise
nonassociate irreducibles.  Unique factorization says that two distinct
Laurent monomials cannot have scalar-proportional images.  Hence no
nonzero binomial vanishes either.  QED.

Formal Koszul and resultant identities are included in the lemma; they
land in the zero-boundary alternative.

---

## 4. Superlacunary rows defeat every bounded circuit

Choose positive integers `h_n` so rapidly that

```text
h_n>n sum_(j<n)h_j                                      (4.1)
```

for all large `n`, and set

```text
p_i(m)=h_(rm+i),          0<=i<r.                    (4.2)
```

All within-row gaps escape.

### Lemma 4.1 (tail bounded dissociation)

For every `C` there is `M(C)` such that

```text
sum_n c_nh_n=0,  sum_n|c_n|<=2C,  c_n=0 for n<rM(C) (4.3)
```

implies every `c_n=0`.

#### Proof

At the largest used index `N`, (4.1) eventually makes `h_N` larger than
`2C` times the sum of all preceding `h_n`.  Its nonzero integer multiple
cannot be cancelled by the remaining terms.  QED.

For a role functional `lambda=(lambda_i)`, define the evaluated row

```text
Q_m(z)=sum_i lambda_i z^(h_(rm+i)).                  (4.4)
```

### Theorem 4.2 (bounded scalar-circuit classification)

Fix `C`.  On a sufficiently far tail, every network

```text
B(z)=sum_(ell=1)^L c_ell z^(t_ell)Q_(m_ell)(z),
L<=C,  c_ell in F_p\{0},  m_ell>=M(C),               (4.5)
```

with completely arbitrary signed translations `t_ell`, satisfies

```text
B=0                 or                 wt(B)>=3.     (4.6)
```

#### Proof

Make the bipartite incidence graph between the `L` row occurrences and
their physical sites.  Traversing any incidence cycle gives

```text
sum_(a=1)^q [h_(rm_a+i_a)-h_(rm_a+j_a)]=0,
q<=L.                                                    (4.7)
```

Its integer coefficient load is at most `2C`.  By Lemma 4.1, every
physical cycle relation is already the corresponding formal relation.
Choose one formal translation in each incidence component and propagate
labels across shared sites.  Equation (4.7) makes this path independent.
Two incidences have the same physical site exactly when their formal
labels agree; otherwise two paths would create a nonformal cycle killed by
the exponent evaluation.

The boundary of each lifted component is an element of the formal ideal
in Lemma 3.1, and its formal and physical support weights agree.  It is
therefore zero or has at least three sites.  Distinct incidence components
have disjoint physical supports, proving (4.6).  QED.

This counts expanded row occurrences, not the notation used to generate
them.  A product, derivative, determinant, or fixed arithmetic circuit
which expands into at most `C` translated rows is covered.

### Corollary 4.3 (typed `r=4` signs)

For `p=2,r=4`, apply the augmentation

```text
pi:Lambda^4->Lambda,        pi(w)=sum_i w_i.          (4.8)
```

Then `pi(s)=0` and `pi(v_m)=sum_i z^(p_i(m))`.  If a licensed typed
circuit had a nonzero one-site or an escaping two-site boundary, its image
would be a nonzero monomial or binomial.  Theorem 4.2 excludes this for
every bounded circuit on the superlacunary tail.

More generally the same proof works whenever there is a full-support
`lambda in F_p^r` with `sum_i lambda_i=0`: use
`pi_lambda(w)=sum_i lambda_iw_i`.  This projection is an obstruction, not
permission to manipulate roles separately.

Define the tail sparse-boundary cost

```text
kappa_M=min{L: a network of L translated rows from m>=M
                 has boundary weight 1 or 2},        (4.9)
```

with value infinity if no such network exists.  Theorem 4.2 gives
`kappa_M->infinity`.

There is also a prescribed-rate version.  Given any nondecreasing
`K_M->infinity`, choose recursively

```text
h_n>2K_(floor(n/r)) sum_(j<n)h_j.                    (4.10)
```

The largest-term proof then gives

```text
kappa_M>K_M                                           (4.11)
```

for every sufficiently large `M`.

---

## 5. The requested test rows

### 5.1 Four equal signs on an arithmetic progression

If all roles are the same sign `G`, `p_i(m)=id_m`, and `x=z^(d_m)`, then

```text
P=1+x+x^2+x^3,             (1+x)P=1+x^4             (5.1)
```

over `F_2`.  If `||chi_P-1||_2=epsilon_m`, multiplying the word by its
`d_m`-translate yields

```text
||G U^(4d_m)G-1||_2<=2epsilon_m.                     (5.2)
```

When `|d_m|->infinity`, twofold mixing forces `G` to be constant.

For four typed phases, `(1+x)v_m` still has role-labelled occurrences.
The apparent middle cancellations in (5.1) pair different roles.  They are
not same-point cancellations, and Proposition 2.1 rules out a typed
two-site output from this single row.

With three distinct AP scales `d_1,d_2,d_3`, the determinant in (2.3) is
the Vandermonde filter

```text
D=product_(a<b)(z^(d_b)-z^(d_a))                     (5.3)
```

up to a Laurent unit.  This is a licensed constant-load one-role relation,
but it is generally not a binomial.  If the three scales are fixed integer
multiples of one moving scale, its quotient pattern can be bounded; for
arbitrary scales no such bound follows.

### 5.2 Sidon and superlacunary rows

A global Sidon condition on oriented row differences prevents two
distinct translated rows from sharing two sites, so it eliminates the
two-occurrence AP telescope.  It says nothing about longer affine-cycle
relations.  The incidence-cycle proof shows exactly what is needed:
absence of all nonformal affine relations up to the proposed circuit
length.  Superlacunarity supplies that bounded dissociation simultaneously
for every fixed length after passing far enough down the tail.

### 5.3 The direct-sum `Z/4` stress

In R-332's action of `Gamma=direct_sum_m Z/4Z`, the four equal signs occur
at `0,e_m,2e_m,3e_m`.  The formal AP calculation gives

```text
(1+x)P=1+x^4=0                                        (5.4)
```

because translation by `e_m` has order four.  It produces the zero
boundary, not a binomial with an escaping gap.  This isolates the genuinely
cyclic-`Z` input in (5.2): `T^(4d_m)` still escapes, whereas `4e_m=0`.

---

## 6. Slowly growing circuits and the rate obstruction

Suppose an actual licensed certificate has boundary

```text
w_m=c z^(A_m)e_i+d z^(B_m)e_j,
c,d!=0,              |A_m-B_m|->infinity,            (6.1)
```

and presentation

```text
w_m=b_ms+sum_l a_(m,l)v_(j_(m,l)).                   (6.2)
```

Its accumulated error is

```text
E_m=sum_l ||a_(m,l)||_exp epsilon_(j_(m,l)).          (6.3)
```

If `E_m->0`, then (6.1) gives an asymptotically exact two-point phase
relation.  Twofold mixing forces the nonzero powers of the two fixed role
phases to be constant; since `p` is prime, the roles themselves are
constant.  A one-site boundary is even more immediate.

If every used row has error at most `eta_m` and total approximate-row load
at most `C_m`, the familiar sufficient condition is

```text
C_m eta_m->0.                                         (6.4)
```

The missing premise is `kappa_m<=C_m`.  By (4.10), `kappa_m` can dominate
any proposed slowly growing `C_m`.  Given merely an error envelope
`eta_M=sup_(j>=M)epsilon_j->0`, one may prescribe
`K_M>=1/eta_M` and obtain the algebraic lower bound

```text
kappa_M eta_M>=1.                                    (6.5)
```

Thus `C_m epsilon_m->0` is useful only after a certificate of load `C_m`
has been constructed.  It cannot create that certificate, and qualitative
mixing supplies no comparison between exponent lacunarity, `kappa_m`, and
`epsilon_m`.

---

## 7. Tail modules, Smith data, and the R-167 audit

Put

```text
M_N=Lambda s+sum_(m>=N)Lambda v_m subset Lambda^r.   (7.1)
```

Then `M_N superset M_(N+1)`.  The Laurent PID is Noetherian, so each fixed
`M_N` is generated by finitely many original tail rows.  Noetherianity is
an ascending-chain condition; it says nothing about stabilization of this
descending chain.

Let `I_N` be the ideal of all `r` by `r` minors of a tail presentation.  If
the tail has full rank, write

```text
I_N=(d_N).                                            (7.2)
```

Then

```text
I_N supset I_(N+1),              d_N | d_(N+1).      (7.3)
```

Factors can accrue forever.  Already for `r=2`, take

```text
s=(1,1),       v_m=(1,z^(q^m)),                     (7.4)
```

where `q>1`.  The gcd formula for binomials gives

```text
d_N=z^(q^N)-1.                                       (7.5)
```

If `q` is prime to `p`, new finite-order factors appear indefinitely (if
`p|q`, their multiplicities grow).  There is no algebraic tail
stabilization.

For each fixed `N`, finite generation and Bezout among finitely many
maximal minors imply

```text
d_N e_k in M_N                 for every k.           (7.6)
```

This has no uniform load estimate.  A sharp elementary example uses the
two binomials with lengths

```text
a=L,                  b=L^2+1.                       (7.7)
```

Their gcd is `z-1`, but a network of translated `z^a-1` and `z^b-1`
whose boundary is `z-1` needs at least `L+1` row occurrences.  Indeed its
incidence graph contains a path between the two odd boundary vertices,
and that path yields integers `A,B` with

```text
Aa+Bb=1,          |A|+|B|<=network length.           (7.8)
```

Every solution has `|A|+|B|>=L+1`, with equality in
`b-La=1`.  Hence a finite Smith/Bezout certificate may have arbitrarily
large active load, and multiplying its row errors can destroy convergence.

### What R-167 does and does not supply

R-167, Theorem 3.1, is a statement about **actual measure stabilizers** in
one scalar binary shift.  It fixes one nonzero Fourier coefficient
`muhat(q)` before taking the tail.  Invariance then puts the closure of all
tail stabilizers inside `ker Phi_q`; because a nonzero scalar Laurent
filter has finite kernel in one dimension, the increasing stabilizer
groups eventually stabilize.

That proof cannot be quoted verbatim for the typed module.  On the
same-point alphabet `sum_iX_i=0`, one typed character usually has an
infinite kernel of positive track rank.  The exact character `s` has
coefficient one but imposes only the same-point hyperplane, so it does not
provide the missing finite kernel.

There is a precise full-rank extension.  If one first proves that fixed
rows `v_(j_1),...,v_(j_(r-1))`, together with `s`, have nonzero determinant,
then their Fourier coefficients are nonzero after choosing the indices
large enough in (0.1).  The common cellular kernel of this fixed family is
finite.  R-167's invariance argument then bounds all actual tail
stabilizers by that finite group, so the actual finite-fiber tower
stabilizes.  If the tail rank is deficient, this argument is unavailable.

Even in the full-rank case, stabilizer stabilization neither makes `d_N`
stabilize nor bounds (7.6).  It is fully compatible with moving Smith
factors and exploding quotient/Bezout load.  Thus R-167 cannot be used as
the missing bounded or rate-free Laurent certificate.

---

## 8. Exact boundary left open

The cyclic algebra gives two genuine positive mechanisms: an AP telescope
after an equal-role identification, and a constant-cost determinant after
enough independent typed rows.  It also gives a complete negative answer
for bounded universal circuits: superlacunary rows make every such circuit
zero or at least three-site.

What remains is origin-specific.  A successful continuation must prove
that rows arising as off-diagonal correlations of one fixed mixing system
cannot realize the adverse algebraic/rate regime, or must produce actual
certificates satisfying (6.3).  Neither the Laurent-module abstraction,
PID Noetherianity, R-167 stabilizer stabilization, nor qualitative
twofold mixing supplies that uniform coefficient-load control.

All exponent arguments use differences and arbitrary Laurent monomials;
negative and interlaced times are included.  Circuit complexity always
means expanded row occurrence/load, not formal degree or the size of a
compressed resultant expression.
