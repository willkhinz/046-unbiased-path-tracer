#pragma once
#include <algorithm>
#include <cmath>

struct Vec3 {
    double x{}, y{}, z{};
    Vec3() = default;
    Vec3(double a, double b, double c) : x(a), y(b), z(c) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3 operator*(const Vec3& o) const { return {x * o.x, y * o.y, z * o.z}; }
    Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
    Vec3& operator*=(const Vec3& o) { x *= o.x; y *= o.y; z *= o.z; return *this; }
    Vec3& operator/=(double s) { x /= s; y /= s; z /= s; return *this; }
};
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double length(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline double length2(const Vec3& a) { return dot(a, a); }
inline Vec3 normalize(const Vec3& a) {
    double n = length(a);
    return n > 0 ? a / n : Vec3(0, 0, 0);
}
// v incident pointing toward the surface; returns mirrored direction.
inline Vec3 reflectVec(const Vec3& v, const Vec3& n) { return v - n * (2 * dot(v, n)); }
inline Vec3 operator*(double s, const Vec3& v) { return v * s; }
inline bool allFinite(const Vec3& v) { return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z); }
inline Vec3 clamp01(const Vec3& v) {
    return {std::min(std::max(v.x, 0.), 1.), std::min(std::max(v.y, 0.), 1.),
            std::min(std::max(v.z, 0.), 1.)};
}
inline double maxComponent(const Vec3& v) { return std::max(v.x, std::max(v.y, v.z)); }

// Orthonormal basis around unit normal n, built via cross products so that
// orthonormality holds to machine precision (an earlier hand-transcribed
// "branchless" variant produced a subtly non-orthogonal basis that biased
// every world<->local direction mapping).
struct Frame {
    Vec3 t, b, n;
    explicit Frame(const Vec3& nn) : n(nn) {
        if (std::fabs(n.z) < 0.999)
            t = normalize(cross(Vec3(0, 0, 1), n));
        else
            t = normalize(cross(Vec3(1, 0, 0), n));
        b = cross(n, t);
    }
    Vec3 toWorld(const Vec3& v) const { return t * v.x + b * v.y + n * v.z; }
    Vec3 toLocal(const Vec3& v) const { return Vec3(dot(v, t), dot(v, b), dot(v, n)); }
};
