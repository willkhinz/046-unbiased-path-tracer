#pragma once
#include <cmath>

#include "geometry.hpp"
#include "vec3.hpp"

#ifndef PT_KPI_DEFINED
#define PT_KPI_DEFINED
constexpr double kPi = 3.14159265358979323846;
#endif

// ---------------------------------------------------------------------------
// Ground truth used by the verification harness.
//
// Scene A ("sphere-light", plus the two-light variant): infinite diffuse
// plane y=0 under emissive sphere light(s). A sphere occupies an exact
// CIRCULAR CONE in direction space as seen from any exterior point
// (half-angle alpha = asin(r/d), d = distance to CENTER). The projected
// solid angle of a tilted circular cone about axis a w.r.t. normal n is
//   Omega_proj = (n.a) * pi * sin^2(alpha),
// hence  E = L * (n.a) * pi * r^2 / d^2  and
//   Lo = rho/pi * E = rho * L * r^2 * (n.a) / d^2.
// (The untitled form rho*L*r^2/d^2 -- implicitly claiming n.a == 1 -- is
// WRONG for off-axis receivers; cross-validating the renderer against an
// independent brute-force integration is what exposed this.)
// With emitter-only lights (no reflection) and a black environment there
// are no secondary paths, so the formula is exact; multiple lights sum.
//
// Scene B ("rect-light"): axis-aligned uniform-radiance rectangle parallel to
// a diffuse floor. The projected-solid-angle integral of parallel rectangles
// has no simple closed form (the classic pure-arctangent formula computes the
// plain solid angle -- a different quantity), so this ground truth is
// high-precision numerical integration of
//   E = int int L*h^2 / (h^2+u^2+v^2)^2 du dv
// (for parallel planes both cosines equal h/r, hence dE = L*(h/r)*(h/r)/r^2
// dA). Normalization check: over an infinite plane the integral is exactly
// pi*L. Rule-vs-rule agreement is validated in the selftest; Simpson n=128
// is orders of magnitude below the Monte Carlo noise floor.
// ---------------------------------------------------------------------------

inline double sphereLightGT(const Vec3& p, const Vec3& c, double r, double L, double rho) {
    Vec3 toC = c - p;
    double d2 = length2(toC);
    if (d2 <= r * r) return 0;
    double nDotA = toC.y / std::sqrt(d2);  // receiver normal is +y
    if (nDotA <= 0) return 0;
    return rho * L * r * r * nDotA / d2;
}

inline double rectIrradianceSimpson(const Vec3& p, double cx, double cz, double hx, double hz,
                                    double h, double L, int n) {
    auto g = [&](double u, double v) {
        double r2 = h * h + u * u + v * v;
        return L * h * h / (r2 * r2);
    };
    double u0 = cx - hx - p.x, u1 = cx + hx - p.x;
    double v0 = cz - hz - p.z, v1 = cz + hz - p.z;
    int mv = 2 * n;
    double hv = (v1 - v0) / mv;
    auto inner = [&](double u) {
        double s = g(u, v0) + g(u, v1);
        for (int i = 1; i < mv; ++i) s += g(u, v0 + i * hv) * ((i & 1) ? 4.0 : 2.0);
        return s * hv / 3.0;
    };
    double hu = (u1 - u0) / n;
    double S = inner(u0) + inner(u1);
    for (int i = 1; i < n; ++i) S += inner(u0 + i * hu) * ((i & 1) ? 4.0 : 2.0);
    return S * hu / 3.0;
}

inline double rectIrradianceMidpoint(const Vec3& p, double cx, double cz, double hx, double hz,
                                     double h, double L, int n) {
    auto g = [&](double u, double v) {
        double r2 = h * h + u * u + v * v;
        return L * h * h / (r2 * r2);
    };
    double u0 = cx - hx - p.x, u1 = cx + hx - p.x;
    double v0 = cz - hz - p.z, v1 = cz + hz - p.z;
    double hu = (u1 - u0) / n, hv = (v1 - v0) / n;
    double S = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) S += g(u0 + (i + 0.5) * hu, v0 + (j + 0.5) * hv);
    return S * hu * hv;
}

// Ground truth for the rect-light scene.
inline double rectLightGT(const Vec3& p, double cx, double cz, double hx, double hz, double h,
                          double L, double rho) {
    return rho / kPi * rectIrradianceSimpson(p, cx, cz, hx, hz, h, L, 128);
}
