# R-705 working note — general GF(256) two-syndrome MDS transports

This is exploratory evidence, not a registered theorem.

The alternating even/odd syndrome code in R-705 repeats two syndrome
slopes.  A larger maximally dense family is obtained by identifying the
local shape alphabet with `GF(256)` and imposing

```text
sum_x y_x=0,                 sum_x s_x y_x=0,        (0.1)
```

where adjacent slopes `s_x` are distinct.  Deleting an adjacent pair then
leaves four arbitrary shapes and solves uniquely for the omitted two, so
the code is a genuine density-`256^2` feasible point of the relaxed
deleted-edge transport.  If all six slopes are distinct, every two-position
deletion is uniform: this is a linear `[6,4]` MDS transport.

The script `explore_r705_mds_codes.py` quotients the exact `168^2=28224`
honest history characters by such a code without enumerating its
`256^4` atoms.  For a slope tuple it reports the number of quotient
characters, the largest collision class, and

```text
M2=sum_q n_q^2,       E_coset V^2<=M2.               (0.2)
```

Current searches found no enhancement over the alternating syndrome code:

```text
2000 random distinct-slope tuples:
    best M2=28274, max class=2;

all 14P4=24024 tuples (0,1,s2,s3,s4,s5), sj in {2,...,15} distinct:
    best slopes=(0,1,4,9,2,8),
    classes=28179, max class=3, M2=28316,
    sqrt(M2)=168.273... .                            (0.3)
```

For comparison, R-705's repeated alternating slopes have

```text
classes=26299, max class=36, M2=34884,
sqrt(M2)=186.773... .                               (0.4)
```

All observed MDS values remain far below the target `3^6=729`.  This does
not prove an all-slope bound and does not control nonlinear MDS/quasigroup
transports or the full face-compatible `b` sector.  A proof would have to
classify intersections of the affine field orbit
`u+M_s^T v` with the local difference set of the nine address labels.

**Status.** Search evidence only; no registry claim.
