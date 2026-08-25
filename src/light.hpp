#pragma once
#include <cmath>

#include "geometry.hpp"
#include "scene.hpp"
#include "vec3.hpp"

// Area-light sampling. Both light types are sampled to produce a direction,
// distance and a solid-angle pdf (probability per steradian) w.r.t. the
// shading point `origin`. These pdfs are exactly what MIS needs.

struct LightSample {
    Vec3 dir{0, 0, 0};
    double dist = 0;
    double pdfW = 0;  // solid angle density; <=0 means invalid/degenerate
};

// Sphere light: exact cone sampling (uniform over the subtended cone), which
// is uniform sampling of the sphere's projected solid angle.
inline LightSample sampleSphereLight(const Vec3& origin, const SpherePrim& s, double u1, double u2) {
    LightSample ls;
    Vec3 toC = s.c - origin;
    double d2 = length2(toC);
    if (d2 <= s.r * s.r * 1.000001) return ls;  // inside/on sphere: undefined
    double d = std::sqrt(d2);
    double sinMax = s.r / d;
    double cosMax = std::sqrt(std::max(0.0, 1.0 - sinMax * sinMax));
    double cosT = 1.0 - u1 * (1.0 - cosMax);
    double sinT = std::sqrt(std::max(0.0, 1.0 - cosT * cosT));
    double phi = 2.0 * kPi * u2;
    Frame fr(normalize(toC));
    ls.dir = normalize(fr.toWorld(Vec3(sinT * std::cos(phi), sinT * std::sin(phi), cosT)));
    // distance along this ray to the sphere surface
    double b = dot(origin - s.c, ls.dir);
    double disc = b * b - d2 + s.r * s.r;
    ls.dist = -b - std::sqrt(std::max(0.0, disc));
    ls.pdfW = 1.0 / (2.0 * kPi * (1.0 - cosMax));
    return ls;
}

inline double pdfSphereLight(const Vec3& origin, const Vec3& dir, const SpherePrim& s) {
    Vec3 toC = s.c - origin;
    double d2 = length2(toC);
    if (d2 <= s.r * s.r * 1.000001) return 0;
    double cosMax = std::sqrt(std::max(0.0, 1.0 - s.r * s.r / d2));
    double c = dot(normalize(toC), dir);
    if (c < cosMax - 1e-9) return 0;
    return 1.0 / (2.0 * kPi * (1.0 - cosMax));
}

// Quad light: uniform area sampling with the exact area->solid-angle Jacobian.
// One-sided: the emitting face is the +n side (AreaLight.emitDir == q.n);
// samples are valid only when the light faces the origin (dot(n, dir) < 0,
// i.e. the direction of travel enters the emitting face).
inline LightSample sampleQuadLight(const Vec3& origin, const QuadPrim& q, const Vec3& emitDir,
                                   double u1, double u2) {
    LightSample ls;
    Vec3 p = q.p00 + q.e1 * u1 + q.e2 * u2;
    Vec3 toP = p - origin;
    double r2 = length2(toP);
    if (r2 < 1e-12) return ls;
    double dist = std::sqrt(r2);
    Vec3 dir = toP / dist;
    double cosL = dot(emitDir, dir);
    if (cosL > -1e-9) return ls;  // back-facing or edge-on -> no contribution
    double cosA = -cosL;
    ls.dir = dir;
    ls.dist = dist;
    ls.pdfW = (r2) / (q.area * cosA);
    return ls;
}

inline double pdfQuadLight(const Vec3& origin, const Vec3& dir, const QuadPrim& q,
                           const Vec3& emitDir) {
    Ray r{origin, dir};
    double t;
    if (!intersectQuad(r, q, t)) return 0;
    double cosL = dot(emitDir, dir);
    if (cosL > -1e-9) return 0;
    double cosA = -cosL;
    return (t * t) / (q.area * cosA);
}
