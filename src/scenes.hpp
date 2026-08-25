#pragma once
#include <string>

#include "analytic.hpp"
#include "camera.hpp"
#include "integrator.hpp"
#include "scene.hpp"

enum class GTKind : uint8_t { SphereLightPlane, RectLightFloor, Furnace, None };

struct SceneDef {
    Scene scene;
    Camera cam;
    std::string name;
    GTKind gt = GTKind::None;
    // analytic parameters
    Vec3 lightCenter{0, 2.2, 0};
    double lightRadius = 0.55, lightL = 18, rho = 0.65;
    double rectHx = 0.8, rectHz = 0.8, rectH = 2.5, rectCx = 0, rectCz = 0;
    Vec3 envL{0, 0, 0};
};

inline void makeBox(Scene& scene, const Vec3& mn, const Vec3& mx, int mat) {
    auto q = [&](const Vec3& p00, const Vec3& e1, const Vec3& e2) {
        QuadPrim quad;
        quad.p00 = p00;
        quad.e1 = e1;
        quad.e2 = e2;
        quad.n = normalize(cross(e1, e2));
        quad.area = length(cross(e1, e2));
        scene.addQuad(quad, mat);
    };
    Vec3 dx(mx.x - mn.x, 0, 0), dy(0, mx.y - mn.y, 0), dz(0, 0, mx.z - mn.z);
    // bottom
    q(Vec3(mn.x, mn.y, mn.z), dx, dz);
    // top
    q(Vec3(mn.x, mx.y, mn.z), dz, dx);
    // front (z = mz) / back (z = mn)
    q(Vec3(mn.x, mn.y, mx.z), dy, dx);
    q(Vec3(mn.x, mn.y, mn.z), dx, dy);
    // left (x = mn) / right (x = mx)
    q(Vec3(mn.x, mn.y, mn.z), dy, dz);
    q(Vec3(mx.x, mn.y, mx.z), dz, dy);
}

inline QuadPrim makeQuad(const Vec3& p00, const Vec3& e1v, const Vec3& e2v) {
    QuadPrim q;
    q.p00 = p00;
    q.e1 = e1v;
    q.e2 = e2v;
    q.n = normalize(cross(e1v, e2v));
    q.area = length(cross(e1v, e2v));
    return q;
}

SceneDef buildSphereLightScene() {
    SceneDef def;
    def.name = "sphere-light";
    def.gt = GTKind::SphereLightPlane;
    Material planeMat;
    planeMat.type = BSDFType::Diffuse;
    planeMat.albedo = Vec3(0.65, 0.65, 0.65);
    int pm = def.scene.addMaterial(planeMat);
    def.scene.addPlane(PlanePrim{0.0}, pm);
    Material lightMat;
    lightMat.type = BSDFType::Emissive;
    lightMat.emission = Vec3(18, 18, 18);
    int lm = def.scene.addMaterial(lightMat);
    SpherePrim sl{{0, 2.2, 0}, 0.55};
    def.scene.addSphere(sl, lm);
    AreaLight al;
    al.type = PrimType::Sphere;
    al.idx = 0;
    al.matIdx = lm;
    def.scene.lights.push_back(al);

    def.lightCenter = sl.c;
    def.lightRadius = sl.r;
    def.lightL = 18;
    def.rho = 0.65;

    def.cam.pos = {0, 3.4, 3.4};
    def.cam.target = {0, 0.1, 0};
    def.cam.upHint = {0, 1, 0};
    def.cam.fovYdeg = 42;
    return def;
}

// Two emissive spheres over the plane: still exactly solvable (sum of the
// per-light closed forms) while exercising multi-light NEE/MIS.
SceneDef buildTwoLightsScene() {
    SceneDef def;
    def.name = "two-sphere-lights";
    def.gt = GTKind::SphereLightPlane;
    Material planeMat;
    planeMat.type = BSDFType::Diffuse;
    planeMat.albedo = Vec3(0.65, 0.65, 0.65);
    int pm = def.scene.addMaterial(planeMat);
    def.scene.addPlane(PlanePrim{0.0}, pm);
    Material lightMat;
    lightMat.type = BSDFType::Emissive;
    lightMat.emission = Vec3(14, 14, 14);
    Material lightMat2;
    lightMat2.type = BSDFType::Emissive;
    lightMat2.emission = Vec3(26, 26, 26);
    int lm = def.scene.addMaterial(lightMat);
    int lm2 = def.scene.addMaterial(lightMat2);
    SpherePrim sl1{{-0.9, 2.2, -0.3}, 0.5};
    SpherePrim sl2{{0.95, 2.6, 0.45}, 0.35};
    def.scene.addSphere(sl1, lm);
    def.scene.addSphere(sl2, lm2);
    AreaLight a1;
    a1.type = PrimType::Sphere; a1.idx = 0; a1.matIdx = lm;
    AreaLight a2;
    a2.type = PrimType::Sphere; a2.idx = 1; a2.matIdx = lm2;
    def.scene.lights.push_back(a1);
    def.scene.lights.push_back(a2);

    def.cam.pos = {0, 3.4, 3.4};
    def.cam.target = {0, 0.1, 0};
    def.cam.upHint = {0, 1, 0};
    def.cam.fovYdeg = 42;
    return def;
}

SceneDef buildRectLightScene() {
    SceneDef def;
    def.name = "rect-light";
    def.gt = GTKind::RectLightFloor;
    Material floorMat;
    floorMat.type = BSDFType::Diffuse;
    floorMat.albedo = Vec3(0.7, 0.7, 0.7);
    int fm = def.scene.addMaterial(floorMat);
    def.scene.addQuad(makeQuad({-30, 0, -30}, {60, 0, 0}, {0, 0, 60}), fm);
    Material lightMat;
    lightMat.type = BSDFType::Emissive;
    lightMat.emission = Vec3(15, 15, 15);
    int lm = def.scene.addMaterial(lightMat);
    // e1=x, e2=z gives n=-y: emits downward toward the floor
    def.scene.addQuad(makeQuad({-0.8, 2.5, -0.8}, {1.6, 0, 0}, {0, 0, 1.6}), lm);
    AreaLight al;
    al.type = PrimType::Quad;
    al.idx = 1;  // quads[1]
    al.matIdx = lm;
    al.emitDir = def.scene.quads[1].n;
    def.scene.lights.push_back(al);

    def.rectHx = 0.8;
    def.rectHz = 0.8;
    def.rectH = 2.5;
    def.rectCx = 0;
    def.rectCz = 0;
    def.rho = 0.7;

    def.cam.pos = {0, 3.2, 4.2};
    def.cam.target = {0, 0.2, 0};
    def.cam.fovYdeg = 40;
    return def;
}

SceneDef buildFurnaceScene(const std::string& matName) {
    SceneDef def;
    def.name = "furnace-" + matName;
    def.gt = GTKind::Furnace;
    Material m;
    if (matName == "ggx") {
        m.type = BSDFType::GGX;
        m.albedo = Vec3(1, 1, 1);  // F0 = 1
        m.roughness = 0.45;
    } else if (matName == "mirror") {
        m.type = BSDFType::Mirror;
        m.albedo = Vec3(1, 1, 1);
    } else {
        m.type = BSDFType::Diffuse;
        m.albedo = Vec3(1, 1, 1);  // furnace uses rho=1; convergence variant overrides
        def.name = "furnace-diffuse";
    }
    def.envL = Vec3(1, 1, 1);
    def.scene.envRadiance = def.envL;
    int mm = def.scene.addMaterial(m);
    def.scene.addSphere(SpherePrim{{0, 0, 0}, 1.0}, mm);

    def.cam.pos = {0, 0, 3.6};
    def.cam.target = {0, 0, 0};
    def.cam.fovYdeg = 45;
    return def;
}

// Furnace-like analytic convergence scene with a non-trivial albedo.
SceneDef buildEnvDiffuseScene() {
    SceneDef def;
    def.name = "env-diffuse-sphere";
    def.gt = GTKind::Furnace;
    Material m;
    m.type = BSDFType::Diffuse;
    m.albedo = Vec3(0.75, 0.75, 0.75);
    def.envL = Vec3(1, 1, 1);
    def.scene.envRadiance = def.envL;
    def.rho = 0.75;
    int mm = def.scene.addMaterial(m);
    def.scene.addSphere(SpherePrim{{0, 0, 0}, 1.0}, mm);
    def.cam.pos = {0, 0, 3.6};
    def.cam.target = {0, 0, 0};
    def.cam.fovYdeg = 45;
    return def;
}

SceneDef buildCornellScene() {
    SceneDef def;
    def.name = "cornell";
    def.gt = GTKind::None;
    Material white;
    white.type = BSDFType::Diffuse;
    white.albedo = Vec3(0.73, 0.71, 0.69);
    Material red = white;
    red.albedo = Vec3(0.63, 0.065, 0.05);
    Material green = white;
    green.albedo = Vec3(0.14, 0.45, 0.09);
    Material gloss;
    gloss.type = BSDFType::GGX;
    gloss.albedo = Vec3(0.94, 0.78, 0.45);  // gold-ish F0
    gloss.roughness = 0.32;
    Material lightMat;
    lightMat.type = BSDFType::Emissive;
    lightMat.emission = Vec3(34, 34, 34);

    int wm = def.scene.addMaterial(white);
    int rm = def.scene.addMaterial(red);
    int gm = def.scene.addMaterial(green);
    int bm = def.scene.addMaterial(white);   // tall box
    int xm = def.scene.addMaterial(gloss);   // glossy box
    int lm = def.scene.addMaterial(lightMat);

    auto addW = [&](const QuadPrim& q) { def.scene.addQuad(q, wm); };
    // room x in [-2,2], y in [0,4], z in [-2,2]; open at +z
    addW(makeQuad({-2, 0, -2}, {4, 0, 0}, {0, 0, 4}));          // floor y=0
    addW(makeQuad({-2, 4, 2}, {4, 0, 0}, {0, 0, -4}));          // ceiling y=4
    addW(makeQuad({-2, 0, -2}, {4, 0, 0}, {0, 4, 0}));          // back z=-2
    addW(makeQuad({-2, 0, 2}, {0, 0, -4}, {0, 4, 0}));          // left x=-2 (red)
    def.scene.quadMat.back() = rm;
    addW(makeQuad({2, 0, -2}, {0, 0, 4}, {0, 4, 0}));           // right x=+2 (green)
    def.scene.quadMat.back() = gm;
    makeBox(def.scene, {-1.35, 0, -1.45}, {-0.35, 2.3, -0.45}, bm);   // tall box
    makeBox(def.scene, {0.35, 0, -0.15}, {1.35, 1.25, 0.85}, xm);     // glossy box

    // ceiling light, emitting downward (-y): e1=x, e2=z => n=-y
    def.scene.addQuad(makeQuad({-0.6, 3.98, -0.6}, {1.2, 0, 0}, {0, 0, 1.2}), lm);
    AreaLight al;
    al.type = PrimType::Quad;
    al.idx = (int)def.scene.quads.size() - 1;
    al.matIdx = lm;
    al.emitDir = def.scene.quads.back().n;
    def.scene.lights.push_back(al);

    def.cam.pos = {0, 2.0, 6.8};
    def.cam.target = {0, 1.9, 0};
    def.cam.fovYdeg = 38;
    return def;
}

SceneDef buildMisScene() {
    SceneDef def;
    def.name = "mis-glossy";
    def.gt = GTKind::None;
    Material floor;
    floor.type = BSDFType::GGX;
    floor.albedo = Vec3(0.92, 0.92, 0.92);
    // Balanced-regime config (found by parameter sweep): both single
    // strategies have substantial variance and MIS dominates both.
    floor.roughness = 0.20;
    int fm = def.scene.addMaterial(floor);
    def.scene.addPlane(PlanePrim{0.0}, fm);
    Material lightMat;
    lightMat.type = BSDFType::Emissive;
    lightMat.emission = Vec3(60, 60, 60);
    int lm = def.scene.addMaterial(lightMat);
    SpherePrim sl{{0.95, 1.5, 0.15}, 0.30};
    def.scene.addSphere(sl, lm);
    AreaLight al;
    al.type = PrimType::Sphere;
    al.idx = 0;
    al.matIdx = lm;
    def.scene.lights.push_back(al);

    def.cam.pos = {0, 1.6, 3.4};
    def.cam.target = {0, 0.35, 0};
    def.cam.fovYdeg = 44;
    return def;
}

// Ground truth radiance for the pixel whose primary ray is traced with a
// deterministic centered jitter. Returns false when no GT is defined here.
inline bool probeGroundTruth(const SceneDef& def, int x, int y, Vec3& out) {
    Ray r = def.cam.genRay((double)x, (double)y, 0.5, 0.5);
    Hit h;
    switch (def.gt) {
        case GTKind::SphereLightPlane:
            if (!def.scene.intersect(r, h)) return false;
            if (h.type == PrimType::Plane) {
                double v = 0;
                for (const auto& li : def.scene.lights) {
                    if (li.type != PrimType::Sphere) continue;
                    const SpherePrim& s = def.scene.spheres[li.idx];
                    v += sphereLightGT(h.p, s.c, s.r, def.scene.mats[li.matIdx].emission.x,
                                       def.rho);
                }
                out = Vec3(v, v, v);
            } else if (h.type == PrimType::Sphere) {
                out = def.scene.mats[def.scene.sphereMat[h.idx]].emission;
            } else
                return false;
            return true;
        case GTKind::RectLightFloor:
            if (!def.scene.intersect(r, h)) return false;
            if (h.type == PrimType::Quad && def.scene.quadMat[h.idx] != 1) {
                double v = rectLightGT(h.p, def.rectCx, def.rectCz, def.rectHx, def.rectHz,
                                       def.rectH, 15.0, def.rho);
                out = Vec3(v, v, v);
            } else if (h.type == PrimType::Quad)
                out = def.scene.mats[def.scene.quadMat[h.idx]].emission;
            else
                return false;
            return true;
        case GTKind::Furnace:
            if (!def.scene.intersect(r, h)) {
                out = def.envL;
                return true;
            }
            out = def.scene.hitMaterial(h).albedo * def.envL;
            return true;
        default:
            return false;
    }
}
