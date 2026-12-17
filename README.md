# signed-renewal-majorants

Exact coefficient prefixes of the reciprocal of an integer power series
whose constant term is one, plus a one-sided growth certificate for signed
renewal kernels. No third-party dependencies.

For a kernel written as `c[1], c[2], ...`, the reciprocal of
`1 - c[1]*x - c[2]*x**2 - ...` has `a[0]=1` and
`a[m+1] = sum(c[j]*a[m+1-j] for j in range(1,m+2))`.

If `B > r >= 0`, `C >= 0`, `c[1] >= B`,
`(B-r)*(c[1]-B) >= C`, and every `c[j] >= -C*r**(j-2)` for
`j >= 2`, then `a[m+1] >= B*a[m] > 0` for every `m >= 0`.
To see this, let `T[0]=0` and `T[m+1]=a[m]+r*T[m]`.
Inductively maintain `C*T[m] <= (c[1]-B)*a[m]`.
The lower coefficient bound gives
`a[m+1] >= c[1]*a[m]-C*T[m] >= B*a[m]`, and multiplying
the new envelope expression by `C` preserves the invariant.

Use `renewal_prefix(kernel, degree)` for arbitrary exact finite-kernel
prefixes. For a finite kernel with zero continuation,
`prefix_obstruction(kernel, B, r, C)` returns `None` when every
certificate premise holds; otherwise it reports the first violated
premise. Failure of this sufficient certificate does not disprove actual
growth. For an infinite kernel, the scalar check `budget_holds` and tests
of a finite prefix do not establish the unseen tail premise.

Run `python -m unittest` and `python -m doctest signed_renewal_majorants.py`.
