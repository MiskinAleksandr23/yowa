# Hostile audit of R-780: midpoint conditional-star covariance

## Verdict

`PASS WITH BINDING SCOPE QUALIFICATIONS.`

The corrected R-780 argument is valid for the declared **one-orbit input
branch**.  In particular, the covariance gauge is now consistent:

```text
P_s=U^(-s)P_0,  QU=VQ,  q=QP_0
        => QP_s=V^(-s)q,

Gamma_s=<m,|QP_s|^2>
       =<V^s m,|q|^2>.                              (A.1)
```

Thus a fixed `q` is killed by ordinary mixing.  For a depth-moving `q_d`,
the common signed complement average is killed by the stated R-776 Bessel
bound and a uniform `L4` bound.  The report no longer claims that the raw
gap-gauge square `<V^(-s)m,|QP_s|^2>` is the physical R-773/R-774
coefficient.

The quantitative covariance no-go is also correct.  After physicalizing,
all actual one-orbit responses are one common vector, whereas the proposed
private targets form an orthonormal family.  Orthogonal projection onto the
packet mean gives exactly

```text
sum_s ||QP_s-rho z_s||_2^2 >= |rho|^2(M-1).          (A.2)
```

The finite/static parity coupling is positive, Markov, proper-product and
full-top, but its displayed two-test diagonal-invariance defect is exactly
`rho`.  Hence that particular private lift cannot be an invariant graph
cluster.  The equivariant repair is legitimate and loses the desired
physical midpoint square by (A.1).

No fatal or major error remains after the gauge correction.  The following
scope restrictions are binding.

1. R-778's abstract tracks `P_s` are not themselves proved to be the orbit
   `U^(-s)P_0`; this is an additional R-780 branch assumption.
2. The actual R-767 input

   ```text
   (U^s f)(U^(C_d-s)g)
   ```

   becomes an anti-diagonal two-factor family after midpoint normalization,
   not a one-orbit family.  R-780 does not estimate it.
3. The R-776 Bessel constant applies to the recursively selected word-start
   packet.  It is not a uniform assertion for every literal base-three
   schedule under arbitrarily slow mixing.
4. The Bessel estimate controls the **common signed average**.  It does not
   permit arbitrary edge-dependent phase alignment.
5. Intertwining inside one conditional chart does not identify the two
   `P/Q` readers, kernels, inverse tails, offsets or response weights in the
   R-779 mirror telescope.
6. A stationary equivariant proper-product joining is not thereby a cofinal
   off-diagonal graph-cluster of the original transformation.

Consequently R-780 closes the proposed static-to-invariant promotion only
for its exact one-orbit subcase.  The multi-factor anti-diagonal graph-origin
gate and the fully typed `P/Q` mirror-tail transfer remain open.  The report
does not prove universal multiple mixing and does not construct a mixing
counterexample.

## Independent formula audit

With the report's Koopman convention, `QU=VQ` implies

```text
QP_s=QU^(-s)P_0=V^(-s)QP_0.
```

The physical coefficient is therefore

```text
<m,|V^(-s)q|^2>=<V^s m,|q|^2>,
```

by applying the common translation `V^s` inside the inner product.  If one
instead first defines the gap output `h_s^gap=V^(-s)QP_s`, then

```text
<V^(-s)m,|h_s^gap|^2>
 =<V^(-s)m,V^(-2s)|q|^2>
 =<V^s m,|q|^2>,
```

using the common translation `V^(2s)`.  The two gauges agree.

For an orthonormal packet `(a_s)`, write
`abar=M^(-1)sum_s a_s`.  Then `||abar||^2=1/M` and the exact variance
identity gives

```text
sum_s||q-rho a_s||^2
 =M||q-rho abar||^2+|rho|^2(M-1).
```

This proves (A.2) without using a mixing rate.  Finally, for
`J=|S_d|`, a `B`-Bessel family `(V^s m_d)` obeys

```text
||J^(-1)sum_s V^s m_d||_2 <= sqrt(B/J),
```

and Hölder gives the declared bound after pairing with `|q_d|^2`.

## Frozen conclusion

```text
one actual orbit + invariant conditional operator
 -> common physical response and vanishing normalized marked sum; PROVED

private orthogonal midpoint outputs on that orbit
 -> diagonal-invariance defect / quantitative no-go;              PROVED

actual anti-diagonal multi-factor packet
 -> one-orbit branch;                                             NOT PROVED

one-chart covariance
 -> weighted P/Q mirror-tail equality;                            NOT PROVED
```

