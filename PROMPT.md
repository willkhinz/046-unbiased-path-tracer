# SCALE & MEMORY CONSTRAINT — read this before writing any test

This whole project — building it AND verifying it — must run comfortably on a single
laptop with well under 1GB of RAM and well under a few minutes of wall-clock time for
the full test suite, even at maximum verification thoroughness. This is a hard
constraint, not a suggestion: a previous run of this exact harness crashed the host
machine (kernel panic from memory exhaustion) because verification harnesses were
generating and holding huge numbers of test cases, huge synthetic datasets, or huge
in-memory corpora simultaneously.

Wherever the brief below names a large scale — hundreds of thousands of fuzz cases,
millions of rows, billion-scale data, tens of thousands of benchmark instances — treat
that number as illustrative of the KIND of adversarial/thorough testing intended, not
a literal target. Replace it with a small, sharply chosen set: tens to a few hundred
cases is almost always enough if they're the right cases. Rigor comes from how well
you've targeted real edge cases and failure modes, not from statistical volume.

Concretely:
- Any generated test corpus must be small (KBs, not GBs) and should stream or be
  discarded rather than held entirely in memory when there's any chance it's large.
- Prefer a fixed, small, seeded set of adversarial/boundary cases over large random
  sampling. If you do randomized/property-based testing, cap it at a few hundred
  trials, not thousands or more.
- Never spawn more than a couple of heavy child processes (compilers, solvers,
  simulators) concurrently from within your own test harness.
- If a requirement below is only meaningful at large scale (e.g. "billion-scale
  storage", "10 million rows"), explicitly downscale it in your README (state the
  scale you actually tested at, e.g. "10,000 rows" or "50MB dataset") and explain why
  that's sufficient to validate the same algorithmic properties — the point is
  proving the mechanism is correct, not literally reproducing production scale.
- Your test suite's peak memory usage and wall-clock time are themselves things to
  measure and report in the README, the same way you report other metrics.

Everything else in this brief still applies at full rigor — this constraint governs
*scale*, not *correctness standards*.

---

# Build: a physically-based path tracer with unbiased global illumination, verified against analytic ground-truth solutions

Implement a Monte Carlo path tracer: full light transport (direct and indirect illumination, multiple importance sampling combining light and BSDF sampling), a real BSDF model (at minimum diffuse and specular/glossy microfacet), and at least one variance reduction technique — verified as genuinely unbiased and convergent by comparison against scenes with known, independently-derivable analytic radiance solutions, not just "the image looks realistic."

## Why brutal
- "Renders a nice-looking image" is a much weaker and more easily faked bar than "converges to the mathematically correct radiance value" — a renderer can have real bugs (missing a factor in the rendering equation, incorrect PDF in importance sampling, energy loss or gain at a BSDF boundary) that are invisible to the eye at typical sample counts but represent a genuine, quantifiable bias that never disappears no matter how many samples you take, and unbiased Monte Carlo methods should converge to the *exact* right answer as sample count increases — you must specifically test for this.
- Multiple importance sampling (combining light sampling and BSDF sampling with correct weights) is mathematically precise — the weighting formula has to be exactly right or you introduce bias or excess variance, and this is a very common source of subtle path tracer bugs that "look fine" while being measurably wrong.
- Microfacet BRDF models involve real subtlety in correct importance sampling (sampling the visible normal distribution, not just the normal distribution) and in maintaining energy conservation (the BRDF must not reflect more energy than arrived) — get this wrong and surfaces will slowly gain or lose energy, which is invisible in a single render and obvious in an energy-conservation test.
- Distinguishing a genuine implementation bug (bias) from expected Monte Carlo noise (variance) requires actually measuring convergence rate and comparing against known analytic solutions for at least some test scenes, which is real, deliberate metrology that most renderer projects skip in favor of "it looks right."

## Requirements
1. Full path tracing: recursive light transport with Russian roulette termination, correctly implementing the rendering equation (not a simplified/approximate ambient-occlusion-style shortcut).
2. Multiple importance sampling combining next-event estimation (light sampling) and BSDF sampling, with correctly derived and implemented MIS weights (balance heuristic or power heuristic, stated).
3. At least a diffuse (Lambertian) and a microfacet-based glossy/specular BSDF (e.g., GGX), with correct, verified importance sampling and energy conservation for each.
4. At least one variance reduction technique beyond basic MIS (e.g., stratified sampling, or a low-discrepancy sequence such as Sobol, with measured effect on convergence rate).
5. Support for area lights (not just point/directional lights, which trivialize the sampling problem) with correct solid-angle sampling.
6. Correct handling of at least one scene with occlusion/shadowing and indirect bounce lighting (a Cornell-box-style scene at minimum).
7. Report convergence behavior (error versus sample count) quantitatively, not just show final images.

## Harness and tests
- **Analytic ground-truth convergence, the centerpiece:** construct at least 3 test scenes with independently derivable analytic (or very-high-precision numerically integrated, treated as ground truth) radiance solutions — e.g., a simple diffuse sphere under a known area light with a closed-form or precisely numerically integrable solution, a Cornell-box-style scene with known analytic direct-lighting components — render each at increasing sample counts, and verify the rendered result's error versus the analytic ground truth decreases at the theoretically expected Monte Carlo rate (proportional to 1/sqrt(N)) and converges to the correct value, not to a biased value offset from it. A renderer with a subtle bug will plateau at a wrong value instead of continuing to converge — this test is specifically designed to catch that.
- **Energy conservation test:** verify your BSDF implementations (diffuse and microfacet) never reflect more energy (integrated over the hemisphere) than they receive, measured via numerical integration of the BSDF over many incident/outgoing direction pairs, across the full range of roughness parameters for the microfacet model.
- **MIS weight correctness:** for a scene where you can compute variance with light-sampling-only, BSDF-sampling-only, and MIS-combined strategies, verify MIS achieves lower variance than either strategy alone (the actual point of MIS) at matched sample counts, and verify all three converge to the same correct answer (confirming MIS isn't introducing bias while reducing variance).
- **Furnace test:** the standard graphics correctness test — render a scene with uniform environment lighting and a surface of albedo 1 (perfectly reflective, no absorption); the result should be uniformly the same radiance as the environment everywhere, with no darkening at grazing angles or other artifacts, for every BSDF you implement. Report specifically which BSDFs pass and by how much any fail.
- **Sampling-strategy variance reduction measurement:** compare pixel variance at a fixed sample count with your chosen variance reduction technique (stratification/low-discrepancy) enabled versus disabled (naive uniform random sampling), reporting the actual measured variance reduction.
- **Bias detection via extended convergence:** for at least one complex indirect-lighting scene without a closed-form solution, render at a very high sample count as a high-confidence reference, then verify that renders at lower sample counts converge toward that reference at the expected rate, with no visible plateau indicating hidden bias.

## Deliverable
A complete, buildable implementation plus the verification harness as a runnable CLI. Use git and commit incrementally so progress is inspectable. Write a README stating: the architecture and why you chose it, the invariants you rely on, your measured results against ground truth or the reference implementation, and an explicit limits section — what this cannot do, and why. Any number in the README you did not actually measure must be labeled unmeasured. Never report a metric you did not compute.

Scope note: this is a multi-day-sized problem for a human team. Do not deliver a sketch, a skeleton, a subset, or a "production-ready foundation". Build the real thing, run the harness, fix what it finds, and iterate until the numbers are genuinely good.

DO NOT ASK ME ANY QUESTIONS. MAKE ASSUMPTIONS. DO NOT STOP UNTIL YOU ARE CONVICTED OF THE PERFECTION OF YOUR WORK
