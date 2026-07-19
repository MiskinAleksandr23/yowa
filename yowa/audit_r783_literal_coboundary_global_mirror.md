# Hostile audit of R-783: literal coboundary and global mirror sum

## 0. Verdict

```text
literal double-coboundary identities and 00/11 signs:       PASS
bare-pair cancellation:                                     PASS
complex-bilinear strengthening of the bare cancellation:    PASS
r=5 forward endpoints and both sorting paths:               PASS
termwise P-top and Q-top typing at both active orders:       PASS
active-axis reversal supports for K>5g:                      PASS
critical matching normalization:                            PASS
original claim that the replicated packet was one catalogue: FAIL
fixed-observable/cofinal/previsibility provenance:           NOT SUPPLIED
corrected finite triangular-array scope:                     PASS

FINAL AUDIT VERDICT: PASS AFTER TYPO AND MATERIAL SCOPE REPAIR
```

The finite Walsh calculation is correct.  In particular, the same literal
insertion has the two representations

```text
D=(U^K-I)(chi_0+chi_K)=(U^(2K)-I)chi_0=chi_(2K)-chi_0,
```

the forward natural and transported endpoint means are respectively one
and zero, both possible sorting telescopes give the same endpoint, and the
reversed endpoint means are both zero when `K>5g`.  Every expanded branch
is centered in every block of each of the two incidence matchings.

Three repairs were made during the hostile audit.

1. Formula (5.14) wrote `chi_2` where the construction requires
   `chi_(2K)`.  This was a typographical error; the prose, checker and all
   subsequent support calculations already used `2K`.
2. The bare cancellation was stated only through a real/Hermitian norm
   identity.  The symmetric Koopman-invariant bilinear pairing
   `B(u,v)=int uv` gives the stronger exact complex identity
   `B(D,f-g)=0`.  A Hermitian arm still uses the real part, and mixed
   conjugation flags must actually put both representations into one of
   these common invariant pairings.
3. The `omega/sqrt(2)` calculation is the normalization of a formal
   edge-labelled triangular array.  It is not the scalar of one actual
   shared finite response.  If all edge-designed monomials are placed in
   one polynomial and evaluated on all packet rows, uncomputed cross-edge
   evaluations appear.  No legal edge selector has been constructed.
   R-783 now says this explicitly.

The remaining limitation is decisive, not cosmetic.  At depth `d`, the
colors are selected after seeing the rows, `K` depends on the largest gap
in that packet, and the number of edge-labelled copies grows like
`2^(d-1)`.  This is neither one fixed observable catalogue nor one
previsible cofinal R-767 response.  The audit certifies a finite algebraic
firewall only.  It certifies no graph cluster, counterexample, or proof of
universal multiple mixing.

---

## 1. The literal coboundaries and signs

Let

```text
A=chi_0+chi_K,             h=chi_0,
D=chi_(2K)-chi_0.
```

Since `U^K chi_j=chi_(j+K)`, direct expansion gives

```text
(U^K-I)A
 =chi_K+chi_(2K)-chi_0-chi_K
 =D,

(U^(2K)-I)h=D.                                     (1.1)
```

For the `00` occurrence the primary report takes

```text
n_0=A,                 t_0=U^K A,
```

and therefore `n_0-t_0=-D`.  For the `11` occurrence it takes

```text
n_1=U^(2K)h,           t_1=h,
```

and therefore `n_1-t_1=+D`.  These are exactly the signs in the R-767
natural-minus-transported convention.  They also agree with the R-766
offset directions: the `00` transport adds `L_i-R_i`, whereas the `11`
transport adds `R_k-L_k`.

The role choices are legal at one displayed finite row.  In the canonical
cycle, `o_1=(P_1,Q_0)` is `00` and has active time `a`; choosing inactive
role `1` realizes a gap `K`.  The edge `o_0=(P_0,Q_4)` is `11` and has
active time `4b`; choosing inactive role `2` realizes a gap `2K`.  Common
outer gauges then produce the four colors above.  This is literal finite
R-767 syntax.  It does not make the gauges or colors previsible along a
nested sequence.

---

## 2. What the bare cancellation actually proves

For a real Hilbert pairing and `D=(U^a-I)f`, unitarity gives

```text
Re <D,f>=-(1/2)||D||_2^2.                           (2.1)
```

If also `D=(U^b-I)g`, subtracting the two copies of (2.1) gives

```text
Re <D,f-g>=0.                                       (2.2)
```

There is an equally exact identity for unconjugated complex graph
moments.  Put `B(x,y)=int xy dmu`.  This form is symmetric and satisfies
`B(U^n x,U^n y)=B(x,y)`.  Hence

```text
B(D,D)=2B(f,f)-2B(U^a f,f),
B(D,f)=B(U^a f,f)-B(f,f)=-(1/2)B(D,D).             (2.3)
```

The same formula with `g` yields

```text
B(D,f-g)=0.                                         (2.4)
```

Thus no conjugation is needed for the invariant symmetric bilinear
pairing.  For a sesquilinear Hermitian arm, only its real part has the
corresponding norm identity.  An arbitrary mixture of conjugation flags
is not licensed merely by writing `D` twice; the transported arm must
place both occurrences into the same bilinear or Hermitian pairing.

In the Walsh stress, `f=A`, `g=h`, and `f-g=chi_K`, so both (2.2) and
(2.4) reduce to

```text
int (chi_(2K)-chi_0)chi_K dmu=0.                   (2.5)
```

This cancellation is destroyed by the actual nonconstant full-top tail
`R=chi_K chi_(2K)`:

```text
int R D(A-h)dmu=1.                                  (2.6)
```

Consequently the stronger bilinear observation does not weaken the
weighted-tail firewall of R-783.

---

## 3. The forward `r=5` cycle and both sorting paths

The eight ordinary colors multiply to

```text
R=chi_K chi_(2K).
```

After the typo repair, the two endpoints are

```text
N=R A chi_(2K),              T=R(U^K A)chi_0.      (3.1)
```

Walsh parity gives

```text
E N=1,                        E T=0.                (3.2)
```

There are exactly two changed side occurrences in the canonical cycle.
The `00`-first telescope is

```text
R[-D t_1+n_0D],
```

whose summand means are `0,1`.  The `11`-first telescope is

```text
R[t_0D-Dn_1],
```

whose summand means are `1,0`.  Independent polynomial expansion confirms
that both paths equal `N-T` as functions, not only after integration.
Their difference is the tautological zero loop; it does not cancel the
single physical endpoint.

For top typing, each branch of `A` and `U^K A` must be checked separately.
At the forward row the occurrence coordinates are

```text
e_0,e_1:3K;  e_2,e_3:0;  e_4:K;
o_2,o_3:K;   o_4:2K;

o_1 natural:0 or K,       o_0 natural:2K;
o_1 transported:K or 2K,  o_0 transported:0.       (3.3)
```

In every one of the five `P` blocks `(e_i,o_i)` and every one of the five
`Q` blocks `(e_i,o_(i+1))`, the two coordinates are distinct.  Therefore
each quadratic block has zero mean in every expanded branch.  The term is
simultaneously in the all-two top sector for both incidence partitions at
that displayed row.

---

## 4. Active reversal

Let `g=b-a>0`.  Reversing the active axes adds `(i-j)g` to an occurrence
`(P_i,Q_j)`.  Thus every diagonal `e_i` is unchanged, `o_i` for
`1<=i<=4` gains `g`, and `o_0` gains `-4g`.  The eight ordinary colors
then have parity support

```text
{K,2K+g}.                                           (4.1)
```

The four endpoint branches have supports

```text
natural:
 {2K-4g,K,g,2K+g},       {2K-4g,K,K+g,2K+g};

transported:
 {-4g,K,K+g,2K+g},       {-4g,K}.                   (4.2)
```

If `K>5g`, every displayed support is nonempty.  The same inequality also
makes the two coordinates in every reversed `P` and `Q` block distinct.
Hence both reversed endpoint expectations vanish and all four expanded
terms retain their top typing.  The audit checker verifies these facts on
every complement gap through depth ten with one packet-wide
`K=6 max(g)+1`.

This only checks the two selected active orders.  It does not show that an
edge-designed color remains top when evaluated on every other row of a
shared response catalogue; those are precisely the unaudited cross-edge
terms discussed below.

---

## 5. Marked-orbit and complement-boundary algebra

For the fully marked active transpose `hatsigma`, reindexing gives

```text
sum_q kappa_q(F_q(a,b)-F_q(b,a))
 =sum_q (kappa_q-kappa_(hatsigma q))F_q(a,b).       (5.1)
```

This is exact when missing marked terms have coefficient zero.  It
vanishes under `hatsigma`-invariance of the complete marked coefficient
measure.  Natural-address invariance under `sigma_nat` does not imply that
condition because side offsets are transported by `hatsigma`.

The complement packet also supplies no Følner shortcut.  For

```text
S_d={sum_(ell<d-1) w_ell 3^ell : w_ell in {0,1}},
```

exactly half the elements stay in the packet after adding one.  Therefore

```text
|S_d intersect(S_d+1)|=2^(d-2),
|S_d symmetric_difference(S_d+1)|=2^(d-1)=|S_d|.   (5.2)
```

The summation-by-parts boundary is macroscopic at the critical scale.
Weighted tails would require an additional transfer relation; literal
coboundary syntax alone gives none.

---

## 6. Replication normalization and its exact scope

Let `N=2^d` and let the complement matching contain `N/2` edges.  If a
formal designated copy contributes the same scalar `omega` on every edge,
then

```text
[(N/2)omega]^2 / binomial(N,2)
 =omega^2 N/[2(N-1)] -> omega^2/2.                 (6.1)
```

Thus the formal normalized sum tends to `omega/sqrt(2)` up to its signed
choice.  The arithmetic in R-783 is correct.

It is essential not to identify (6.1) with one common response.  Let
`q_e` denote the monomial whose colors were selected for row `e`.  Putting
all of them into one response and evaluating it over the packet produces

```text
sum_(e' in S_d) sum_(e in S_d) F_(q_e)(row e').    (6.2)
```

R-783 computes only the diagonal terms `e=e'`.  The off-diagonal terms in
(6.2) were neither made zero nor summed.  Moving `q_e` to an independent
Walsh lane prevents interactions between different monomials inside a
product, but it does not make the scalar `F_(q_e)(row e')` vanish for
`e'!=e`.  A legal edge selector would be additional compiler structure.

The corrected report therefore treats (6.1) only as a formal finite
triangular direct sum.  It refutes a purported algebraic identity that
acts independently on arbitrary edge-labelled summands.  It does not
refute an identity using the fact that all packet rows evaluate one shared
fixed catalogue.

---

## 7. Fixed observables, previsibility, and cofinal scope

At one finite packet, after the row `(a_e,b_e)` is known, R-783 chooses

```text
f_x=chi_(c_x-tau_x(a_e,b_e)),
f_00=U^(-a_e)A,
f_11=U^(-4b_e)h,
K>5 max_e(b_e-a_e).                                (7.1)
```

All these colors are bounded and fixed after that finite choice.  They are
not fixed before the graph rows.  As depth changes, both `K` and the list
of edge-labelled translates may change, and the list length grows as
`2^(d-1)`.  Nothing in the construction extracts one finite subsequence on
which the same colors, the same response polynomial, and the same legal
selector work.

Accordingly, the stress lacks all three decisive provenance properties:

```text
one fixed finite observable catalogue;                    NOT SHOWN
previsibility before the cofinal graph chronology;         NOT SHOWN
one actual common R-767 response evaluated on every edge;  NOT SHOWN
```

This limitation is exactly preserved in the corrected verdict and gate.
The open target remains a response-weighted transfer/release statement for
one actual previsible same-row packet.  No theorem or counterexample is
certified.

---

## 8. Audit ledger

```text
literal Walsh double coboundary
 -> common D with signs -/+;                                  PROVED

bare real/Hermitian pairing
 -> Re<D,f-g>=0;                                              PROVED

bare symmetric complex-bilinear pairing
 -> B(D,f-g)=0;                                               PROVED

nonconstant full-top multiplier
 -> preserves the bare cancellation;                         FALSE
                                                      explicit mean 1

forward r=5 natural/transported endpoints
 -> means 1 and 0;                                            PROVED

both complete sorting paths
 -> same endpoint N-T, with means 1;                          PROVED

forward and reversed P/Q block ledgers
 -> termwise all-two top when K>5g;                           PROVED

active reversal
 -> both endpoint means zero;                                 PROVED

formal designated-edge normalization
 -> omega/sqrt(2);                                            PROVED

one shared finite response with no cross-edge terms
 -> same normalization;                                      NOT SHOWN

one fixed previsible cofinal catalogue
 -> realizes the finite construction;                        NOT SHOWN

G_literal-coboundary-global-mirror-transfer;                 OPEN
```

No proof or counterexample to universal multiple mixing is obtained.

