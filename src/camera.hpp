#pragma once
#include <cmath>

#include "geometry.hpp"
#include "vec3.hpp"

struct Camera {
    Vec3 pos{0, 0, 0}, target{0, 0, -1}, upHint{0, 1, 0};
    double fovYdeg = 45;
    int width = 64, height = 64;
    mutable Vec3 fwd, right, up;
    mutable double tanHalf = 0.5;
    mutable bool ready = false;

    void init() const {
        fwd = normalize(target - pos);
        right = normalize(cross(fwd, upHint));
        up = cross(right, fwd);
        tanHalf = std::tan(fovYdeg * kPi / 360.0);
        ready = true;
    }
    void ensureReady() const {
        if (!ready) init();
    }

    // px,py in [0,w)x[0,h); jx,jy pixel jitter in [0,1)^2
    Ray genRay(double px, double py, double jx, double jy) const {
        ensureReady();
        double u = ((px + jx) / width) * 2.0 - 1.0;
        double v = 1.0 - ((py + jy) / height) * 2.0;
        double aspect = (double)width / (double)height;
        Vec3 dir = normalize(fwd + right * (u * tanHalf * aspect) + up * (v * tanHalf));
        return Ray{pos, dir};
    }
};
