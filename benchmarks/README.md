# Taylor/Bernstein model range benchmark (F1)

Build the standalone Function project in Release, then run:

    cmake --build build --target benchmark_taylor_bernstein_range
    build/benchmarks/benchmark_taylor_bernstein_range --warmups 1 --summary median,min,max

Report the commit, host/CPU, compiler and build flags with the output.
The benchmark is DP validated, with 7 samples of 8 operations each.
The four workloads are a synthetic polynomial barrier B (degree 8),
a tanh barrier B, and their independently constructed residual functions
R = Lie + B for the field (y,-x/2). No Taylor value remainder is
differentiated. These are not measurements of the Barr3 fixture.

Sweep grades 2,4,6,8 on a fixed anisotropic physical box and one
asymmetric exact subbox. Model construction on the full box is timed
separately. For the subbox, native/prepared excludes restriction,
whereas native/restrict+range includes it; use the latter for fair
end-to-end comparison to Bernstein (which includes coordinate mapping,
basis conversion and any subdivision, with no precomputed control
coefficients). Depth 0,2,4 counts binary splits per path. The
native+Bernstein/2 row includes both operations and their intersection.
direct/apply is the independent interval baseline on the same box.
No assumption is made that the Bernstein hull is narrower than native.

Report actual polynomial degree, sparse term count and uniform error
for the full and restricted Taylor models separately from interval
endpoints, widths and timing statistics. Display conversion to double
is not part of certification or the timed region. Diagnostic point
intervals must overlap each bound; this is a necessary sanity check,
not a proof of containment. Subdivision nesting is checked using native
Bounds. Timings are microseconds per call, not solver-level performance.

A one-off Ubuntu x86 GCC Release CI run is enabled by the commit
message marker [benchmark-f1]; timings from shared runners should be
treated as diagnostic rather than controlled performance evidence.
