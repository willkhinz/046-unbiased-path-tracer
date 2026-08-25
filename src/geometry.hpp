#pragma once
#include <cmath>
#include <vector>

#include "vec3.hpp"

struct Ray {
    Vec3 o, d;
};

enum class PrimType : uint8_t { Sphere, Quad, Plane };

struct SpherePrim {
    Vec3 c;
    double r;
};

// Parallelogram p00 + u*e1 + v*e2, u,v in [0,1]. One-sided emitters use the
// geometric normal normalize(cross(e1,e2)).
struct QuadPrim {
    Vec3 p00, e1, e2, n;  // n unit
    double area;
};

struct PlanePrim {
    double y;  // infinite plane y=const, normal +y
};

struct Hit {
    bool hit = false;
    double t = 0;
    Vec3 p, gn;      // point, geometric normal (unit, oriented arbitrarily)
    PrimType type{};
    int idx = -1;    // index into the corresponding primitive list
};

inline bool intersectSphere(const Ray& r, const SpherePrim& s, double& tOut) {
    Vec3 oc = r.o - s.c;
    double b = dot(oc, r.d);
    double c = dot(oc, oc) - s.r * s.r;
    double disc = b * b - c;
    if (disc < 0) return false;
    double sq = std::sqrt(disc);
    double t = -b - sq;
    if (t < 1e-7) t = -b + sq;
    if (t < 1e-7) return false;
    tOut = t;
    return true;
}

inline bool intersectQuad(const Ray& r, const QuadPrim& q, double& tOut) {
    Vec3 h = cross(r.d, q.e2);
    double a = dot(q.e1, h);
    if (std::fabs(a) < 1e-12) return false;
    double f = 1.0 / a;
    Vec3 s = r.o - q.p00;
    double u = f * dot(s, h);
    if (u < 0 || u > 1) return false;
    Vec3 cr = cross(s, q.e1);
    double t = f * dot(q.e2, cr);
    double v = f * dot(r.d, cr);
    if (v < 0 || v > 1 || t < 1e-7) return false;
    tOut = t;
    return true;
}

inline bool intersectPlane(const Ray& r, const PlanePrim& pl, double& tOut) {
    if (std::fabs(r.d.y) < 1e-12) return false;
    double t = (pl.y - r.o.y) / r.d.y;
    if (t < 1e-7) return false;
    tOut = t;
    return true;
}
