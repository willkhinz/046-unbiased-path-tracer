#pragma once
#include <cmath>
#include <vector>

#include "bsdf.hpp"
#include "geometry.hpp"

// An area light is an emissive primitive: a sphere (uniform, all directions)
// or a quad (one-sided; emitDir == the quad's geometric normal n, i.e. it
// emits from the +n face).
struct AreaLight {
    PrimType type{};
    int idx = -1;      // index into spheres/quads
    Vec3 emitDir{0, -1, 0};  // quads only (== q.n)
    int matIdx = -1;
};

struct Scene {
    std::vector<SpherePrim> spheres;
    std::vector<QuadPrim> quads;
    std::vector<PlanePrim> planes;
    // parallel per-primitive material indices
    std::vector<int> sphereMat, quadMat, planeMat;
    std::vector<Material> mats;
    std::vector<AreaLight> lights;
    Vec3 envRadiance{0, 0, 0};

    int addMaterial(const Material& m) {
        mats.push_back(m);
        return (int)mats.size() - 1;
    }
    void addSphere(const SpherePrim& s, int mat) {
        spheres.push_back(s);
        sphereMat.push_back(mat);
    }
    void addQuad(const QuadPrim& q, int mat) {
        quads.push_back(q);
        quadMat.push_back(mat);
    }
    void addPlane(const PlanePrim& p, int mat) {
        planes.push_back(p);
        planeMat.push_back(mat);
    }

    bool intersect(const Ray& r, Hit& out) const {
        Hit h;
        double best = 1e30;
        for (size_t i = 0; i < spheres.size(); ++i) {
            double t;
            if (intersectSphere(r, spheres[i], t) && t < best) {
                best = t;
                h.hit = true; h.t = t; h.type = PrimType::Sphere; h.idx = (int)i;
                h.p = r.o + r.d * t;
                h.gn = (h.p - spheres[i].c) / spheres[i].r;
            }
        }
        for (size_t i = 0; i < quads.size(); ++i) {
            double t;
            if (intersectQuad(r, quads[i], t) && t < best) {
                best = t;
                h.hit = true; h.t = t; h.type = PrimType::Quad; h.idx = (int)i;
                h.p = r.o + r.d * t;
                h.gn = quads[i].n;
            }
        }
        for (size_t i = 0; i < planes.size(); ++i) {
            double t;
            if (intersectPlane(r, planes[i], t) && t < best) {
                best = t;
                h.hit = true; h.t = t; h.type = PrimType::Plane; h.idx = (int)i;
                h.p = r.o + r.d * t;
                h.gn = Vec3(0, 1, 0);
            }
        }
        if (h.hit) out = h;
        return h.hit;
    }

    bool occluded(const Ray& r, double tMax, PrimType ignoreType = (PrimType)255,
                  int ignoreIdx = -1) const {
        for (size_t i = 0; i < spheres.size(); ++i) {
            if (PrimType::Sphere == ignoreType && (int)i == ignoreIdx) continue;
            double t;
            if (intersectSphere(r, spheres[i], t) && t < tMax) return true;
        }
        for (size_t i = 0; i < quads.size(); ++i) {
            if (PrimType::Quad == ignoreType && (int)i == ignoreIdx) continue;
            double t;
            if (intersectQuad(r, quads[i], t) && t < tMax) return true;
        }
        for (size_t i = 0; i < planes.size(); ++i) {
            if (PrimType::Plane == ignoreType && (int)i == ignoreIdx) continue;
            double t;
            if (intersectPlane(r, planes[i], t) && t < tMax) return true;
        }
        return false;
    }

    const Material& hitMaterial(const Hit& h) const {
        switch (h.type) {
            case PrimType::Sphere: return mats[sphereMat[h.idx]];
            case PrimType::Quad: return mats[quadMat[h.idx]];
            default: return mats[planeMat[h.idx]];
        }
    }

    // Index of `h` in the lights list, or -1.
    int lightIndex(const Hit& h) const {
        for (size_t i = 0; i < lights.size(); ++i)
            if (lights[i].type == h.type && lights[i].idx == h.idx) return (int)i;
        return -1;
    }

    Vec3 envLe(const Vec3& dir) const { return envRadiance; }
};
