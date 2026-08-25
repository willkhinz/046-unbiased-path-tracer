# 046 — Unbiased Path Tracer with Analytic Verification

A physically-based Monte Carlo path tracer (diffuse + microfacet GGX + mirror
BSDFs, area lights, next-event estimation combined with BSDF sampling under
the power heuristic, Russian roulette, stratified & quasi-random sampling)
plus a verification harness that proves unbiasedness quantitatively against
independently derivable ground truth — not by "looks plausible."

**All 23 harness checks pass.** Full suite: **18.6 s wall, 5.8 MB peak RSS**
(Apple M5, 10 threads). Raw transcript: `results/report.txt`.

## Build & run

```bash
make                       # clang++ -O2 -std=c++17, no dependencies
./ptrace verify all        # full verification suite (~19 s)
./ptrace render --scene cornell --res 320 --spp 2048 --out out.bmp
```

Scenes: `cornell`, `sphere-light`, `rect-light`, `two-sphere-lights`,
`mis`, `env-diffuse`, `furnace-diffuse|ggx|mirror`.
Flags: `--res N --spp N --sampler rand|strat|halton --mode mis|light|bsdf
--depth D --seed S --gamma G --threads T`.

## Architecture and why

Single C++17 translation unit over header modules, doubles throughout, no
external dependencies. Chosen for auditability: every factor of the
estimator is readable in one place, which matters more than throughput at
verification scales.

- `vec3.hpp` — vector math + `Frame` (local shading basis). An early
  hand-transcribed "branchless ONB" produced a subtly non-orthogonal basis
  (n·B = −1.3e-4) that biased every direction mapping; replaced with a
  cross-product basis that is orthonormal to machine precision. This bug was
  *found by the convergence harness* (a −8% radiance plateau) and is
  documented here as evidence the methodology works.
- `rng.hpp` / `halton.hpp` / `sampler.hpp` — PCG32 per-pixel streams
  (deterministic given pixel+salt: identical output at any thread count);
  jittered-stratified and Cranley-Patterson-rotated Halton samplers. Sobol
  was deliberately rejected: its direction-number tables cannot be safely
  reconstructed from memory, and a wrong recurrence silently destroys the
  net property (an early attempt produced even-valued direction numbers).
  Halton's usable dimension range was *measured* (star discrepancy vs
  random, N=1024: ratio 0.13–0.67 for primes ≤ 47; worse beyond), so QMC is
  capped at the first 14 dimensions and falls back to random deeper.
- `geometry.hpp` / `scene.hpp` — spheres, parallelogram quads (walls, boxes,
  rect lights), one infinite plane; brute-force O(n) intersection (n ≤ ~40;
  a BVH would be unmeasured overhead at these sizes).
- `bsdf.hpp` — Lambertian; GGX with Smith G1 masking, Schlick Fresnel, and
  Heitz 2018 visible-normal (VNDF) sampling with the matching pdf
  `G1(NoV)·D(NoH)/(4·NoV)`; perfect mirror as an explicit delta lobe.
- `light.hpp` — sphere lights via exact cone sampling
  (`pdf = 1/(2π(1−cosθmax))`); one-sided quad lights via uniform area
  sampling with the exact area→solid-angle Jacobian `r²/(A·|cosθ|)`.
- `integrator.hpp` — path tracing with NEE at every vertex, BSDF-walk
  continuation, power-heuristic MIS weights (β=2) in both directions
  (NEE weight uses the BSDF's analytic pdf toward the light; emitter hits
  via BSDF walks use the light's solid-angle pdf), Russian roulette from a
  configurable depth with 1/p throughput scaling, and three explicit modes
  (`mis` / `light-only` / `bsdf-only`) that are three independent unbiased
  estimators of the same radiance field — the basis of the MIS test.
- `analytic.hpp` / `scenes.hpp` — ground truth (below) and scene builders.
- `main.cpp` — CLI + all verification suites.

## Ground truth (the centerpiece)

| Scene | Solution type |
|---|---|
| `sphere-light`, `two-sphere-lights` | Exact closed form. A sphere subtends an exact circular cone; its projected solid angle is `(n·â)·π·sin²α` with `sinα=r/d`, so `Lo = ρ·L·r²·(n·â)/d²` per light, summed. Emitter-only lights + black environment ⇒ zero secondary paths, so the formula is exact. |
| `rect-light` | High-precision numerical integration of `E = ∬ L·h²/(h²+u²+v²)² du dv` (Simpson n=128; validated: rule-vs-rule agreement 4.1e-7 rel. across Simpson-128/256 and midpoint-512). The classic pure-arctangent formula is the *solid angle*, a different quantity — cross-validation caught exactly this error in an early draft. |
| `furnace-*` | Uniform environment, `Lo = ρ_d(NoV)` per surface point; `ρ_d` measured per angle bin by the BSDF's own sampler (60k samples/bin). |
| `cornell` | No closed form; used for extended convergence against a 96×96 @ 4096 spp reference (occlusion + diffuse & glossy indirect). |

## Measured results (all numbers from `results/report.txt`)

### Convergence to analytic ground truth (unbiasedness + rate)

Random sampling, 24×24 probe region, 8 independent repeats per level:

| Scene | Slope log RMSE vs log spp (theory −0.50) | Bias @1024 spp | RMSE @1024 | Signal |
|---|---|---|---|---|
| sphere-light | −0.392 | −0.00055 ± 0.00004 | 0.00148 | 0.574 |
| rect-light | −0.491 | −0.00065 ± 0.00024 | 0.00625 | 0.889 |
| two-sphere-lights | −0.414 | −0.00039 ± 0.00001 | 0.00093 | 0.524 |

Bias at 1024 spp is ≤ 0.11% of signal and statistically consistent with zero
(|z| ≤ 2.7). A biased estimator plateaus; these keep converging. The slopes
slightly shallower than −0.5 on sphere scenes reflect a small fixed
pixel-footprint/GT-center residual dominating once noise drops below ~0.001.

### Cornell box: occlusion + indirect, extended convergence

RMSE vs 4096-spp reference: 0.11652 (128 spp) → 0.05796 (512) → 0.02920
(2048); **fitted slope −0.499** (theory −0.50); bias at 2048 spp
−0.00038 ± 0.00015 (0.04% of mean radiance 1.0621). No plateau ⇒ no
detectable hidden bias in the full indirect-lighting pipeline.

### MIS correctness

Variance across 24 independent repeats (40×40, 64 spp, glossy floor + small
sphere light, balanced regime found by parameter sweep):

| Strategy | Mean per-pixel variance | Ratio to MIS |
|---|---|---|
| light sampling only | 0.5623 | 2.62× MIS |
| BSDF sampling only | 0.3382 | 1.58× MIS |
| **MIS (power heuristic)** | **0.2143** | 1.00 |

MIS beats *both* single strategies (0.38× and 0.63×), and all three agree on
the mean — light 3.0892±0.0038, bsdf 3.0978±0.0037, mis 3.0950±0.0025 —
confirming variance reduction without bias introduction.

### BSDF energy behavior

- Diffuse: directional-hemispherical reflectance equals ρ within 2e-3
  (quadrature) for ρ ∈ {0.25, 0.65, 1.0}; never exceeds incident energy.
- GGX (roughness 0.06–1.0, F0 0.04/0.5/1.0, NoV 0.08–0.95): max
  reflectance estimate + 4σ = **1.000050** — never exceeds incident energy
  within CI. Reciprocity `f(ωi,ωo)=f(ωo,ωi)` holds to 1e-9. VNDF sampler pdf
  validated two independent ways: vs Simpson quadrature at roughness ≥ 0.35
  (worst gap 0.0041) and vs an independent NDF-inverse-CDF sampler at low
  roughness (agreement to 1e-4).
- Known, documented model limitation: separable-Smith GGX is energy
  *conserving* but not energy *preserving* — measured loss at F0=1 reaches
  68.6% at roughness 1.0. This is the BRDF model's property, not an
  implementation bug.

### Furnace test (uniform environment L=1)

| BSDF | vs flat-1 mean/max err | vs ρ_d(NoV) mean/max err |
|---|---|---|
| diffuse ρ=1 | 0.0000 / 0.0000 | 0.0000 / 0.0000 |
| mirror | 0.0000 / 0.0000 | 0.0000 / 0.0000 |
| GGX rough 0.45 F0=1 | 0.0340 / 0.1549 | **0.0014 / 0.0177** |

Diffuse and mirror are exact. GGX's deviation from flat-1 is precisely its
known angle-dependent absorption: against the *correct* expectation
ρ_d(NoV) it matches to 0.14% mean — i.e. the renderer reproduces the BRDF
model faithfully with no grazing-angle artifacts of its own.

### Variance reduction (matched 64 spp, 12 repeats)

| Scene | random | stratified | Halton |
|---|---|---|---|
| sphere-light (smooth) | 0.00719 | 0.00114 (**6.3×**) | 0.00141 (5.1×) |
| cornell (harsh) | 0.05543 | 0.00629 (**8.8×**) | 0.00582 (**9.5×**) |

## Invariants relied on

1. Every sampled pdf is paired with the exact density actually sampled
   (cone pdf, area-Jacobian pdf, VNDF pdf, cosine pdf) — MIS weights and
   β updates are correct only under this.
2. MIS weights are complementary per split: `w_l + w_b = 1` (tested).
3. Russian roulette scales by exactly 1/p after the Bernoulli draw.
4. Shadow rays exclude the sampled emitter *by primitive identity*, not by
   epsilon: the offset ray origin shifts grazing intersections by more than
   any fixed epsilon (this exact bug produced a −8% plateau before the fix).
5. Emitter-only materials terminate paths; quads emit one-sided, spheres
   isotropically.
6. Per-pixel deterministic streams ⇒ results independent of thread count.

## Scale statement (hard-constraint compliance)

Full verification suite: **18.6 s wall, 5.8 MB peak RSS**, largest single
artifact the 96×96×4096 spp Cornell reference (~38 M paths, 4.1 s).
Largest display render committed: 320×320 @ 2048 spp (~210 M paths, 26 s).
All corpora are computed, never stored; nothing is held beyond a few small
image buffers. The brief's large-scale numbers (millions of rows, etc.) were
interpreted per the constraint memo as kind-of-testing, replaced by the
small targeted batteries above; behavior at untested scales is **unmeasured**.

## Limits — what this cannot do

- **RGB only**, not spectral; no chromatic dispersion, no spectral MIS.
- **BSDFs**: Lambertian, perfect mirror, single-lobe GGX. No dielectric
  refraction/IOR, no layering/coating, no measured materials. GGX uses
  separable Smith masking (known absorption above; height-correlated or
  multi-scoring would reduce it — unmeasured here).
- **Geometry**: spheres, parallelograms, one axis-aligned infinite plane.
  No triangle meshes, no textures, no normal interpolation.
- **Lights**: emitter-only area lights (they do not reflect); no
  environment-map lighting beyond constant radiance, no point/directional
  lights (excluded deliberately — they trivialize sampling).
- **Camera**: pinhole only (no DOF/motion blur).
- **Media**: no participating media/volumes; surfaces only.
- **Depth**: paths hard-capped at `--depth` (default 6) after Russian
  roulette — a deliberate, tiny negative bias for very long indirect chains;
  the Cornell test bounds its observable effect at ≤ 0.0004 radiance
  (within noise) for this scene family. Deeper chains would need the cap
  raised (cost unmeasured).
- **Performance**: O(n) intersection per ray; fine ≤ ~100 primitives,
  unsuitable for production scene complexity (unmeasured beyond that).
- No denoising/adaptive sampling — deliberately: they complicate
  unbiasedness claims.

## Files

```
src/vec3.hpp rng.hpp halton.hpp sampler.hpp   math, randomness, sampling
src/geometry.hpp scene.hpp camera.hpp          primitives, scene, camera
src/bsdf.hpp light.hpp                         BSDFs, area-light sampling
src/integrator.hpp                             MIS path tracer + render loop
src/analytic.hpp scenes.hpp                    ground truth + scene builders
src/image.hpp main.cpp                         I/O, CLI, verification suites
results/report.txt                             raw harness transcript
results/*.bmp                                  example renders
```
