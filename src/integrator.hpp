#pragma once
#include <atomic>
#include <cmath>
#include <thread>
#include <vector>

#include "bsdf.hpp"
#include "camera.hpp"
#include "light.hpp"
#include "sampler.hpp"
#include "scene.hpp"

enum class IntegMode : uint8_t { MIS, LightOnly, BsdfOnly };

struct RenderParams {
    IntegMode mode = IntegMode::MIS;
    int maxDepth = 6;
    int rrStartDepth = 3;
};

inline double powerHeuristic(double a, double b) {
    double a2 = a * a, b2 = b * b;
    return a2 / (a2 + b2 + 1e-300);
}

// Solid-angle pdf of NEE-sampling light `li` along `dir` from `origin`.
inline double lightPdfW(const Scene& scene, const AreaLight& li, const Vec3& origin,
                        const Vec3& dir) {
    switch (li.type) {
        case PrimType::Sphere:
            return pdfSphereLight(origin, dir, scene.spheres[li.idx]);
        case PrimType::Quad:
            return pdfQuadLight(origin, dir, scene.quads[li.idx], li.emitDir);
        default:
            return 0;
    }
}

// Emitted radiance of `li` seen along propagation direction `dir` (0 when a
// one-sided quad emitter is hit on its back face).
inline Vec3 lightLe(const Scene& scene, const AreaLight& li, const Vec3& dir) {
    if (li.type == PrimType::Quad && dot(li.emitDir, dir) > -1e-12) return Vec3(0, 0, 0);
    return scene.mats[li.matIdx].emission;
}

struct PathTraceCtx {
    const Scene* scene = nullptr;
    RenderParams p;
};

inline Vec3 offsetOrigin(const Hit& h, const Vec3& n, const Vec3& dirOut) {
    double s = dot(n, dirOut) >= 0 ? 1.0 : -1.0;
    return h.p + n * s * 1e-4;
}

// Unbiased path tracer with three explicit strategies:
//   MIS       : next-event estimation + BSDF walking, power heuristic weights
//   LightOnly : NEE at every vertex; emitter hits via BSDF walk contribute 0
//   BsdfOnly  : no NEE; emitter hits via BSDF walk contribute with weight 1
Vec3 pathTrace(const PathTraceCtx& ctx, Ray ray, PixelStream& stream) {
    const Scene& scene = *ctx.scene;
    const RenderParams& P = ctx.p;

    Vec3 beta(1, 1, 1), L(0, 0, 0);
    bool lastSpecular = true;  // camera vertex behaves like a specular vertex
    double lastBsdfPdf = 0;
    Vec3 prevOrigin = ray.o;
    int depth = 0;

    while (true) {
        Hit h;
        if (!scene.intersect(ray, h)) {
            L += beta * scene.envLe(ray.d);
            break;
        }
        const Material& m = scene.hitMaterial(h);

        // ---- emission ----------------------------------------------------
        if (m.type == BSDFType::Emissive) {
            int lidx = scene.lightIndex(h);
            // one-sided quad emitters are black on their back face; spheres
            // emit in all directions
            Vec3 Le = (lidx >= 0) ? lightLe(scene, scene.lights[lidx], ray.d) : m.emission;
            double w;
            if (Le.x == 0 && Le.y == 0 && Le.z == 0)
                w = 0.0;
            else if (P.mode == IntegMode::LightOnly)
                w = (depth == 0) ? 1.0 : 0.0;
            else if (depth == 0 || lastSpecular)
                w = 1.0;
            else if (P.mode == IntegMode::MIS) {
                double pl =
                    (lidx >= 0) ? lightPdfW(scene, scene.lights[lidx], prevOrigin, ray.d) : 0.0;
                w = powerHeuristic(lastBsdfPdf, pl);
            } else
                w = 1.0;  // BsdfOnly
            L += beta * Le * w;
            break;
        }

        // ---- shading frame -------------------------------------------------
        Vec3 wo = -ray.d;
        Vec3 n = h.gn;
        if (dot(wo, n) < 0) n = -n;
        Frame fr(n);
        Vec3 woL = fr.toLocal(wo);

        // ---- next-event estimation ------------------------------------------
        if (P.mode != IntegMode::BsdfOnly) {
            for (const auto& li : scene.lights) {
                double u1, u2;
                stream.draw2(u1, u2);
                LightSample ls;
                if (li.type == PrimType::Sphere)
                    ls = sampleSphereLight(h.p, scene.spheres[li.idx], u1, u2);
                else
                    ls = sampleQuadLight(h.p, scene.quads[li.idx], li.emitDir, u1, u2);
                if (!(ls.pdfW > 1e-12) || !(ls.dist > 0)) continue;

                Vec3 wiL = fr.toLocal(ls.dir);
                if (wiL.z <= 0) continue;
                Vec3 f = bsdfEval(m, woL, wiL);
                if (!allFinite(f)) continue;
                if (f.x <= 0 && f.y <= 0 && f.z <= 0) continue;

                Ray shadow{offsetOrigin(h, n, ls.dir), ls.dir};
                double tMax = ls.dist * (1.0 + 2e-4);
                if (tMax <= 4e-4) continue;
                // The sampled emitter itself must not shadow its own sample:
                // the offset origin shifts grazing intersections by more than
                // any fixed epsilon, so exclusion is by primitive identity.
                if (scene.occluded(shadow, tMax, li.type, li.idx)) continue;

                Vec3 Le = lightLe(scene, li, ls.dir);
                double wl = 1.0;
                if (P.mode == IntegMode::MIS) wl = powerHeuristic(ls.pdfW, bsdfPdf(m, woL, wiL));
                L += beta * f * (wiL.z / ls.pdfW) * wl * Le;
            }
        }

        // ---- scatter -----------------------------------------------------------
        prevOrigin = h.p;
        double su1, su2;
        stream.draw2(su1, su2);
        BSDFSample s = bsdfSample(m, woL, su1, su2);
        if (!(s.pdf > 0) || !allFinite(s.weight) || maxComponent(s.weight) <= 0) break;
        beta *= s.weight;
        lastSpecular = s.delta;
        lastBsdfPdf = s.delta ? 1.0 : s.pdf;

        Vec3 newDirWorld = normalize(fr.toWorld(s.wi));
        if (!allFinite(newDirWorld) || length2(newDirWorld) < 0.5) break;
        ray.o = offsetOrigin(h, n, newDirWorld);
        ray.d = newDirWorld;

        ++depth;
        if (!allFinite(beta) || maxComponent(beta) <= 1e-9) break;
        if (depth >= P.maxDepth) break;
        if (depth >= P.rrStartDepth) {
            double q = std::min(1.0, maxComponent(beta));
            q = std::max(q, 0.05);
            if (stream.draw1() >= q) break;
            beta /= q;
        }
    }

    if (!allFinite(L)) return Vec3(0, 0, 0);
    return L;
}

// Render into accum as SUM over spp samples (caller divides). Deterministic
// given (salt); independent of thread count.
void renderImage(const Scene& scene, const Camera& cam, const RenderParams& P, SamplerType st,
                 int spp, uint64_t salt, std::vector<Vec3>& accum, int nThreads) {
    accum.assign((size_t)cam.width * cam.height, Vec3(0, 0, 0));
    PathTraceCtx ctx{&scene, P};
    std::atomic<int> nextRow{0};
    auto worker = [&]() {
        PixelStream ps;
        for (;;) {
            int y = nextRow.fetch_add(1);
            if (y >= cam.height) break;
            for (int x = 0; x < cam.width; ++x) {
                uint64_t pixelId = (uint64_t)y * cam.width + x;
                Vec3 sum(0, 0, 0);
                ps.start(pixelId, salt, st, spp);
                for (int i = 0; i < spp; ++i) {
                    ps.beginSample();
                    double jx, jy;
                    ps.draw2(jx, jy);
                    Ray r = cam.genRay((double)x, (double)y, jx, jy);
                    sum += pathTrace(ctx, r, ps);
                    ps.endSample();
                }
                accum[pixelId] = sum;
            }
        }
    };
    int nt = std::max(1, std::min(nThreads, 64));
    std::vector<std::thread> threads;
    threads.reserve(nt);
    for (int t = 0; t < nt; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();
}
