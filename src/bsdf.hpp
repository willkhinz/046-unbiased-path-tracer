#pragma once
#include <cmath>

#include "rng.hpp"
#include "vec3.hpp"

// All BSDF math is done in local shading space: z = surface normal,
// wo points toward the viewer, wi points toward the light. f(wi, wo) is the
// BRDF; radiance out = integral f(wi,wo) * Li(wi) * |cos wi| dwi.

#ifndef PT_KPI_DEFINED
#define PT_KPI_DEFINED
constexpr double kPi = 3.14159265358979323846;
#endif

enum class BSDFType : uint8_t { Diffuse, Mirror, GGX, Emissive };

struct Material {
    BSDFType type{};
    Vec3 albedo{0.5, 0.5, 0.5};  // diffuse reflectance / mirror tint / F0 for GGX
    double roughness = 0.5;      // GGX: alpha = roughness^2
    Vec3 emission{0, 0, 0};      // Emissive only
};

// ---------------------------------------------------------------- diffuse --
inline double ggxAlphaOf(const Material& m) { return m.roughness * m.roughness; }

inline double smithG1GGX(double cosX, double a) {
    if (cosX <= 1e-9) return 0;
    double c2 = cosX * cosX;
    return (2.0 * cosX) / (cosX + std::sqrt(a * a + c2 * (1.0 - a * a)) + 1e-12);
}

inline double ggxD(double NoH, double a) {
    double d = NoH * NoH * (a * a - 1.0) + 1.0;
    return (a * a) / (kPi * d * d);
}

inline Vec3 fresnelSchlick(double cosT, const Vec3& F0) {
    double m = 1.0 - cosT;
    double m2 = m * m;
    double m5 = m2 * m2 * m;
    return F0 + (Vec3(1, 1, 1) - F0) * m5;
}

// ------------------------------------------------------------ evaluation ---
struct BSDFSample {
    Vec3 wi{0, 0, 1};
    double pdf = 0;
    Vec3 weight{0, 0, 0};  // f * |cos| / pdf
    bool delta = false;
};

inline Vec3 bsdfEval(const Material& m, const Vec3& woL, const Vec3& wiL) {
    switch (m.type) {
        case BSDFType::Diffuse:
            if (woL.z > 0 && wiL.z > 0) return m.albedo / kPi;
            return Vec3(0, 0, 0);
        case BSDFType::Mirror:
            return Vec3(0, 0, 0);  // delta distribution: never evaluated
        case BSDFType::GGX: {
            if (wiL.z <= 0 || woL.z <= 0) return Vec3(0, 0, 0);
            double NoV = woL.z, NoL = wiL.z;
            Vec3 H = normalize(woL + wiL);
            double NoH = H.z;
            if (NoH <= 0) return Vec3(0, 0, 0);
            double VoH = dot(woL, H);
            if (VoH <= 0) return Vec3(0, 0, 0);
            double a = ggxAlphaOf(m);
            double D = ggxD(NoH, a);
            double G = smithG1GGX(NoV, a) * smithG1GGX(NoL, a);
            Vec3 F = fresnelSchlick(VoH, m.albedo);
            return (D * G / (4.0 * NoV * NoL)) * F;
        }
        default:
            return Vec3(0, 0, 0);
    }
}

inline double bsdfPdf(const Material& m, const Vec3& woL, const Vec3& wiL) {
    switch (m.type) {
        case BSDFType::Diffuse:
            if (woL.z > 0 && wiL.z > 0) return wiL.z / kPi;
            return 0;
        case BSDFType::Mirror:
            return 0;  // delta
        case BSDFType::GGX: {
            // pdf of the VNDF sampler (Heitz 2018): G1(V) * D(H) / (4 * NoV)
            if (wiL.z <= 0 || woL.z <= 0) return 0;
            Vec3 H = normalize(woL + wiL);
            double VoH = dot(woL, H);
            if (VoH <= 0) return 0;
            double a = ggxAlphaOf(m);
            return smithG1GGX(woL.z, a) * ggxD(H.z, a) / (4.0 * woL.z);
        }
        default:
            return 0;
    }
}

// -------------------------------------------------------------- sampling ---
inline void cosineHemisphere(double u1, double u2, Vec3& w) {
    double r = std::sqrt(u1);
    double phi = 2.0 * kPi * u2;
    w = Vec3(r * std::cos(phi), r * std::sin(phi), std::sqrt(std::max(0.0, 1.0 - u1)));
}

// Sample the GGX visible normal distribution (Heitz, JCGT 2018).
// Ve: view direction (local space, z up). Returns the half vector Nh.
inline void sampleGGXVNDF(const Vec3& Ve, double ax, double ay, double u1, double u2, Vec3& Nh) {
    // Section 3: stretch the view vector
    Vec3 Vh = normalize(Vec3(ax * Ve.x, ay * Ve.y, Ve.z));
    // Section 4.1: orthonormal basis around Vh
    Vec3 T1, T2;
    if (Vh.z < 0.999) {
        T1 = normalize(cross(Vec3(0, 0, 1), Vh));
        T2 = cross(Vh, T1);
    } else {
        T1 = Vec3(1, 0, 0);
        T2 = Vec3(0, 1, 0);
    }
    // Section 4.2: parameterization of the projected disk
    double r = std::sqrt(u1);
    double phi = 2.0 * kPi * u2;
    double t = r * std::cos(phi), s = r * std::sin(phi);
    // Section 4.3: vertical projection of the disk onto the upper hemisphere
    double sPrime = 0.5 * (1.0 + Vh.z);
    s = (1.0 - sPrime) * std::sqrt(std::max(0.0, 1.0 - t * t)) + sPrime * s;
    // Section 4.4: half vector in stretched space
    Vec3 Ns = T1 * t + T2 * s + Vh * std::sqrt(std::max(0.0, 1.0 - t * t - s * s));
    // Section 3: unstretch back to original space
    Nh = normalize(Vec3(ax * Ns.x, ay * Ns.y, std::max(0.0, Ns.z)));
}

inline BSDFSample bsdfSample(const Material& m, const Vec3& woL, double u1, double u2) {
    BSDFSample s;
    switch (m.type) {
        case BSDFType::Diffuse: {
            cosineHemisphere(u1, u2, s.wi);
            s.pdf = s.wi.z / kPi;
            s.weight = m.albedo;  // f*cos/pdf = (rho/pi * z)/(z/pi)
            s.delta = false;
            break;
        }
        case BSDFType::Mirror: {
            s.wi = Vec3(-woL.x, -woL.y, woL.z);
            s.pdf = 1.0;
            s.weight = m.albedo;
            s.delta = true;
            break;
        }
        case BSDFType::GGX: {
            if (woL.z <= 0) { s.pdf = 0; s.weight = Vec3(0,0,0); break; }
            double a = ggxAlphaOf(m);
            Vec3 H;
            sampleGGXVNDF(woL, a, a, u1, u2, H);
            if (H.z <= 0) { s.pdf = 0; s.weight = Vec3(0,0,0); break; }
            s.wi = reflectVec(-woL, H);  // -woL points away from viewer; reflect about H
            if (s.wi.z <= 0) { s.pdf = 0; s.weight = Vec3(0,0,0); break; }
            double VoH = dot(woL, H);
            if (VoH <= 0) { s.pdf = 0; s.weight = Vec3(0,0,0); break; }
            s.pdf = smithG1GGX(woL.z, a) * ggxD(H.z, a) / (4.0 * woL.z);
            if (s.pdf <= 1e-12) { s.pdf = 0; s.weight = Vec3(0,0,0); break; }
            Vec3 f = bsdfEval(m, woL, s.wi);
            s.weight = f * (s.wi.z / s.pdf);
            s.delta = false;
            break;
        }
        default:
            s.pdf = 0;
            break;
    }
    return s;
}
