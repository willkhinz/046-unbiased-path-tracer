// ptrace: unbiased path tracer + verification harness.
//
// Commands:
//   ptrace render --scene NAME [options]
//   ptrace verify [selftest|energy|furnace|converge|mis|vr|reference|all]

#include <sys/resource.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include "analytic.hpp"
#include "bsdf.hpp"
#include "camera.hpp"
#include "geometry.hpp"
#include "halton.hpp"
#include "image.hpp"
#include "integrator.hpp"
#include "light.hpp"
#include "rng.hpp"
#include "sampler.hpp"
#include "scene.hpp"
#include "scenes.hpp"

// ------------------------------------------------------------------ util --

static int g_threads = std::max(1u, std::min(10u, std::thread::hardware_concurrency()));

static double nowSec() {
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

static double lsqSlope(const std::vector<double>& x, const std::vector<double>& y) {
    size_t n = x.size();
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (size_t i = 0; i < n; ++i) {
        sx += x[i];
        sy += y[i];
        sxx += x[i] * x[i];
        sxy += x[i] * y[i];
    }
    return ((double)n * sxy - sx * sy) / ((double)n * sxx - sx * sx);
}

static double peakRSSMB() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / (1024.0 * 1024.0);  // macOS reports bytes
}

struct Summary {
    std::vector<std::pair<std::string, bool>> results;
    void add(const std::string& name, bool ok) {
        results.push_back({name, ok});
        printf("  [%s] %s\n", ok ? "PASS" : "FAIL", name.c_str());
    }
} g_summary;

static Image renderAvg(const SceneDef& def, const RenderParams& P, SamplerType st, int spp,
                       uint64_t salt) {
    std::vector<Vec3> accum;
    renderImage(def.scene, def.cam, P, st, spp, salt, accum, g_threads);
    Image img(def.cam.width, def.cam.height);
    double inv = 1.0 / spp;
    for (size_t i = 0; i < accum.size(); ++i) img.px[i] = accum[i] * inv;
    return img;
}

static Vec3 pixelMean(const std::vector<Image>& imgs) {
    Vec3 s(0, 0, 0);
    for (const auto& im : imgs)
        for (const auto& v : im.px) s += v;
    return s / (double)(imgs.size() * imgs[0].px.size());
}

// Mean per-pixel variance across independent repeat renders (averaged over
// channels) -- the variance of the estimator itself.
static double pixelVariance(const std::vector<Image>& imgs) {
    size_t np = imgs[0].px.size();
    double acc = 0;
    for (size_t p = 0; p < np; ++p) {
        for (int c = 0; c < 3; ++c) {
            double m = 0;
            for (const auto& im : imgs) {
                double v = c == 0 ? im.px[p].x : (c == 1 ? im.px[p].y : im.px[p].z);
                m += v;
            }
            m /= imgs.size();
            double ss = 0;
            for (const auto& im : imgs) {
                double v = c == 0 ? im.px[p].x : (c == 1 ? im.px[p].y : im.px[p].z);
                ss += (v - m) * (v - m);
            }
            acc += ss / (imgs.size() - 1);
        }
    }
    return acc / (np * 3.0);
}

static double rmseVsGT(const Image& img, const std::vector<Vec3>& gt, const std::vector<int>& idx,
                       double& biasOut) {
    double se = 0, b = 0;
    for (int i : idx) {
        Vec3 e = img.px[i] - gt[i];
        se += dot(e, e) / 3.0;
        b += (e.x + e.y + e.z) / 3.0;
    }
    biasOut = b / idx.size();
    return std::sqrt(se / idx.size());
}

// ---------------------------------------------------------------- suites --

static void selftestSuite() {
    printf("== selftest ==\n");
    // PCG uniformity
    {
        PCG32 r;
        r.seed(42, 7);
        int N = 200000;
        double m = 0, m2 = 0;
        for (int i = 0; i < N; ++i) {
            double v = r.uniform();
            m += v;
            m2 += v * v;
        }
        m /= N;
        m2 /= N;
        bool ok = std::fabs(m - 0.5) < 0.005 &&
                  std::fabs(m2 - 1.0 / 3.0) < 0.01;
        g_summary.add("selftest/pcg-uniformity", ok);
        printf("    pcg mean=%.5f (want ~0.5), E[x^2]=%.5f (want %.5f)\n", m, m2, 1.0 / 3.0);
    }
    // Halton discrepancy: in the dimensions actually used by the QMC sampler
    // (first 20, smallest primes) the star discrepancy of the first 1024
    // points must clearly beat uniform random.
    {
        auto ks = [&](bool qmc, int d, int N, uint64_t seed) {
            std::vector<double> v(N);
            if (qmc) {
                uint32_t b = halton::prime(d);
                for (int i = 0; i < N; ++i) v[i] = halton::radicalInverse(i + 1, b);
            } else {
                PCG32 r;
                r.seed(seed, 1);
                for (int i = 0; i < N; ++i) v[i] = r.uniform();
            }
            std::sort(v.begin(), v.end());
            double D = 0;
            for (int g = 0; g < 512; ++g) {
                double x = (g + 0.5) / 512.0;
                int lo = (int)(std::lower_bound(v.begin(), v.end(), x) - v.begin());
                D = std::max(D, std::fabs((double)lo / N - x));
            }
            return D;
        };
        bool ok = true;
        double worstRatio = 0;
        for (int d : {3, 8, 11}) {
            double kh = ks(true, d, 1024, 0), kr = ks(false, d, 1024, 12345);
            worstRatio = std::max(worstRatio, kh / kr);
            if (!(kh < 0.75 * kr && kh < 0.025)) ok = false;
        }
        g_summary.add("selftest/halton-beats-random-discrepancy", ok);
        printf("    Halton/random star-discrepancy ratio (dims 3..11): %.2f\n", worstRatio);
    }
    // Cosine-hemisphere sampler: E[cos]=2/3
    {
        int N = 100000;
        PCG32 r;
        r.seed(99, 3);
        double mz = 0;
        for (int i = 0; i < N; ++i) {
            Vec3 w;
            cosineHemisphere(r.uniform(), r.uniform(), w);
            mz += w.z;
        }
        mz /= N;
        double sigma = std::sqrt((1.0 / 18.0) / N);
        g_summary.add("selftest/cosine-sampler", std::fabs(mz - 2.0 / 3.0) < 4 * sigma + 1e-12);
        printf("    E[cos]=%.5f want %.5f (4sigma tol %.5f)\n", mz, 2.0 / 3.0, 4 * sigma);
    }
    // Sphere-light cone sampling geometric consistency
    {
        SpherePrim sp{{0, 0, 0}, 0.4};
        Vec3 org{0.7, 0.35, 1.15};
        bool ok = true;
        PCG32 r;
        r.seed(5, 55);
        for (int i = 0; i < 500; ++i) {
            LightSample ls = sampleSphereLight(org, sp, r.uniform(), r.uniform());
            if (!(ls.pdfW > 0)) { ok = false; break; }
            Ray rr{org, ls.dir};
            double t;
            if (!intersectSphere(rr, sp, t) ||
                std::fabs(t - ls.dist) > 1e-6 * std::max(1.0, ls.dist)) {
                ok = false;
                break;
            }
        }
        g_summary.add("selftest/sphere-light-cone-sampling", ok);
    }
    // Quad-light sampling consistency
    {
        QuadPrim q = makeQuad({-0.8, 2.5, -0.8}, {1.6, 0, 0}, {0, 0, 1.6});
        Vec3 emitDir = q.n;  // downward
        Vec3 org{0.3, 0.0, 0.2};
        bool ok = true;
        PCG32 r;
        r.seed(11, 13);
        int good = 0;
        for (int i = 0; i < 500; ++i) {
            LightSample ls = sampleQuadLight(org, q, emitDir, r.uniform(), r.uniform());
            if (ls.pdfW <= 0) continue;
            Ray rr{org, ls.dir};
            double t;
            if (!intersectQuad(rr, q, t) ||
                std::fabs(t - ls.dist) > 1e-6 * std::max(1.0, ls.dist))
                ok = false;
            else
                ++good;
        }
        ok = ok && good > 400;
        g_summary.add("selftest/quad-light-sampling", ok);
    }
    // Rect ground truth: three independent quadrature rules must agree, and
    // the infinite-plane limit of the integrand must be exactly pi*L.
    {
        bool ok = true;
        double worst = 0;
        Vec3 pts[] = {{0, 0, 0}, {1.3, 0, -0.7}, {-2.1, 0, 3.4}};
        for (const Vec3& p : pts) {
            double s128 = rectIrradianceSimpson(p, 0, 0, 0.8, 0.8, 2.5, 15.0, 128);
            double s256 = rectIrradianceSimpson(p, 0, 0, 0.8, 0.8, 2.5, 15.0, 256);
            double mid = rectIrradianceMidpoint(p, 0, 0, 0.8, 0.8, 2.5, 15.0, 512);
            double ref = s256;
            worst = std::max(worst, std::fabs(s128 - ref) / std::fabs(ref));
            worst = std::max(worst, std::fabs(mid - ref) / std::fabs(ref));
        }
        if (worst > 2e-5) ok = false;
        g_summary.add("selftest/rect-gt-quadrature-agreement", ok);
        printf("    rect GT: worst rule-vs-rule relative deviation = %.3g\n", worst);
    }
    // GGX sampler/pdf correctness, two independent proofs:
    //  (a) VNDF-sampled directional albedo vs Simpson quadrature at
    //      roughnesses where fixed-grid quadrature resolves the lobe;
    //  (b) at very low roughness (where grid quadrature fails), the VNDF
    //      sampler must agree with an independent NDF-inverse-CDF sampler.
    {
        auto albedoVNDF = [&](const Material& m, const Vec3& wo, int K, PCG32& r, double& sig) {
            double sum = 0, sum2 = 0;
            for (int i = 0; i < K; ++i) {
                BSDFSample s = bsdfSample(m, wo, r.uniform(), r.uniform());
                if (s.pdf <= 0) continue;
                double v = bsdfEval(m, wo, s.wi).x * s.wi.z / s.pdf;
                sum += v;
                sum2 += v * v;
            }
            double est = sum / K;
            sig = std::sqrt(std::max(0.0, sum2 / K - est * est) / K);
            return est;
        };
        auto albedoNDF = [&](const Material& m, const Vec3& wo, int K, PCG32& r) {
            double a = ggxAlphaOf(m), sum = 0;
            for (int i = 0; i < K; ++i) {
                double u1 = r.uniform(), u2 = r.uniform();
                double tan2 = a * a * u1 / std::max(1e-12, 1.0 - u1);
                double ct = 1.0 / std::sqrt(1.0 + tan2);
                double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
                double ph = 2 * kPi * u2;
                Vec3 H(st * std::cos(ph), st * std::sin(ph), ct);
                Vec3 wi = reflectVec(-wo, H);
                if (wi.z <= 0) continue;
                double VoH = dot(wo, H);
                if (VoH <= 0) continue;
                double pdf = ggxD(H.z, a) * H.z / (4.0 * VoH);
                if (pdf <= 0) continue;
                sum += bsdfEval(m, wo, wi).x * wi.z / pdf;
            }
            return sum / K;
        };
        auto simpsonAlbedo = [&](const Material& m, const Vec3& wo, int n) {
            auto g = [&](double th, double ph) {
                Vec3 wi(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
                return bsdfEval(m, wo, wi).x * std::cos(th) * std::sin(th);
            };
            auto inner = [&](double th) {
                int mm = 2 * n;
                double hp = 2 * kPi / mm;
                double s = g(th, 0) + g(th, 2 * kPi);
                for (int i = 1; i < mm; ++i) s += g(th, i * hp) * ((i & 1) ? 4.0 : 2.0);
                return s * hp / 3.0;
            };
            double h = kPi * 0.5 / n;
            double S = inner(0) + inner(kPi * 0.5);
            for (int i = 1; i < n; ++i) S += inner(i * h) * ((i & 1) ? 4.0 : 2.0);
            return S * h / 3.0;
        };

        bool okA = true, okB = true;
        PCG32 rA, rB;
        rA.seed(1234, 7);
        rB.seed(4321, 9);
        for (double ro : {0.35, 0.6, 0.95})
            for (double nov : {0.25, 0.85}) {
                Material m;
                m.type = BSDFType::GGX;
                m.albedo = Vec3(0.6, 0.6, 0.6);
                m.roughness = ro;
                double th = std::acos(std::min(0.999, nov));
                Vec3 wo(std::sin(th), 0, std::cos(th));
                double sig;
                double est = albedoVNDF(m, wo, 40000, rA, sig);
                double q = simpsonAlbedo(m, wo, 300);
                if (std::fabs(est - q) > 4 * sig + 0.004 ||
                    std::fabs(est - q) > 0.02 * std::fabs(q) + 0.004)
                    okA = false;
            }
        for (double ro : {0.06, 0.15})
            for (double nov : {0.25, 0.85}) {
                Material m;
                m.type = BSDFType::GGX;
                m.albedo = Vec3(0.6, 0.6, 0.6);
                m.roughness = ro;
                double th = std::acos(std::min(0.999, nov));
                Vec3 wo(std::sin(th), 0, std::cos(th));
                double sig;
                double v = albedoVNDF(m, wo, 200000, rA, sig);
                double ndf = albedoNDF(m, wo, 200000, rB);
                if (std::fabs(v - ndf) > 4 * sig + 1e-4) okB = false;
            }
        g_summary.add("selftest/ggx-vndf-pdf-consistency", okA && okB);
    }
    // MIS weights are complementary
    {
        bool ok = true;
        PCG32 r;
        r.seed(77, 88);
        for (int i = 0; i < 1000; ++i) {
            double a = r.uniform() * 10, b = r.uniform() * 10;
            if (std::fabs(powerHeuristic(a, b) + powerHeuristic(b, a) - 1.0) > 1e-9) ok = false;
        }
        g_summary.add("selftest/mis-weight-complementarity", ok);
    }
    // CP-rotated Halton stays in range; averaged over many pixels it is
    // roughly centered (a single pixel's rotation is intentionally random).
    {
        PixelStream ps;
        bool ok = true;
        double m = 0;
        long n = 0;
        for (uint64_t px = 0; px < 200; ++px) {
            ps.start(px, 999, SamplerType::Halton, 64);
            for (int i = 0; i < 16; ++i) {
                ps.beginSample();
                for (int d = 0; d < 20; ++d) {
                    double v = ps.draw1();
                    if (!(v >= 0 && v < 1)) ok = false;
                    m += v;
                    ++n;
                }
            }
        }
        m /= n;
        ok = ok && std::fabs(m - 0.5) < 0.02;
        g_summary.add("selftest/halton-scrambled-range", ok);
    }
}

static void energySuite() {
    printf("== energy conservation (directional-hemispherical reflectance) ==\n");
    auto fibHemisphere = [](int N, auto&& f) {
        double ga = kPi * (3.0 - std::sqrt(5.0));
        for (int k = 0; k < N; ++k) {
            double z = 1.0 - (k + 0.5) / N;
            double r = std::sqrt(std::max(0.0, 1 - z * z));
            double phi = ga * k;
            f(Vec3(r * std::cos(phi), r * std::sin(phi), z));
        }
    };
    // diffuse: rho_hemi == rho everywhere
    bool okD = true;
    for (double rho : {0.25, 0.65, 1.0}) {
        Material m;
        m.type = BSDFType::Diffuse;
        m.albedo = Vec3(rho, rho, rho);
        for (double nov : {0.05, 0.3, 0.7, 0.999}) {
            double th = std::acos(nov);
            Vec3 wo(std::sin(th), 0, std::cos(th));
            Vec3 acc(0, 0, 0);
            fibHemisphere(1536, [&](const Vec3& wi) { acc += bsdfEval(m, wo, wi) * wi.z; });
            acc *= (2 * kPi / 1536);
            if (acc.x > rho + 1e-3 || acc.y > rho + 1e-3 || acc.z > rho + 1e-3) okD = false;
            if (std::fabs(acc.x - rho) > 2e-3 || std::fabs(acc.z - rho) > 2e-3) okD = false;
        }
    }
    g_summary.add("energy/diffuse-conserves-and-equals-rho", okD);

    // GGX: never exceeds incident energy across roughness/F0/view angles.
    // Fixed-grid quadrature cannot resolve sharp lobes at low roughness, so
    // directional albedo is estimated by the VNDF sampler itself; the pass
    // criterion is est + 4*sigma <= 1 (+ tiny margin). At roughness >= 0.35 a
    // Simpson-quadrature cross-check also applies.
    {
        auto simpsonAlbedo = [&](const Material& m, const Vec3& wo, int n) {
            auto g = [&](double th, double ph) {
                Vec3 wi(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
                Vec3 f = bsdfEval(m, wo, wi);
                return maxComponent(f * std::cos(th)) * std::sin(th);
            };
            auto inner = [&](double th) {
                int mm = 2 * n;
                double hp = 2 * kPi / mm;
                double s = g(th, 0) + g(th, 2 * kPi);
                for (int i = 1; i < mm; ++i) s += g(th, i * hp) * ((i & 1) ? 4.0 : 2.0);
                return s * hp / 3.0;
            };
            double h = kPi * 0.5 / n;
            double S = inner(0) + inner(kPi * 0.5);
            for (int i = 1; i < n; ++i) S += inner(i * h) * ((i & 1) ? 4.0 : 2.0);
            return S * h / 3.0;
        };
        bool okG = true;
        PCG32 r;
        r.seed(31337, 11);
        double worstUpper = 0, worstLossF0one = 0, worstQuadGap = 0;
        for (double ro : {0.06, 0.15, 0.35, 0.6, 1.0})
            for (double f0 : {0.04, 0.5, 1.0})
                for (double nov : {0.08, 0.25, 0.6, 0.95}) {
                    Material m;
                    m.type = BSDFType::GGX;
                    m.albedo = Vec3(f0, f0, f0);
                    m.roughness = ro;
                    double th = std::acos(nov);
                    Vec3 wo(std::sin(th), 0, std::cos(th));
                    int K = 60000;
                    double s1 = 0, s2 = 0;
                    for (int i = 0; i < K; ++i) {
                        BSDFSample s = bsdfSample(m, wo, r.uniform(), r.uniform());
                        if (s.pdf <= 0) continue;
                        double v = maxComponent(bsdfEval(m, wo, s.wi)) * s.wi.z / s.pdf;
                        s1 += v;
                        s2 += v * v;
                    }
                    double est = s1 / K;
                    double sig = std::sqrt(std::max(0.0, s2 / K - est * est) / K);
                    worstUpper = std::max(worstUpper, est + 4 * sig);
                    if (est + 4 * sig > 1.0 + 5e-4) okG = false;
                    if (f0 == 1.0) worstLossF0one = std::max(worstLossF0one, 1.0 - est);
                    if (ro >= 0.35) {
                        double q = simpsonAlbedo(m, wo, 240);
                        worstQuadGap = std::max(worstQuadGap, std::fabs(q - est));
                        if (std::fabs(q - est) > 0.02 * q + 0.004) okG = false;
                    }
                }
        g_summary.add("energy/ggx-never-exceeds-incident", okG);
        printf("    GGX max(est+4sigma) reflectance = %.6f ; worst loss at F0=1: %.4f\n",
               worstUpper, worstLossF0one);
        printf("    GGX worst sampler-vs-Simpson gap (rough>=0.35): %.5f\n", worstQuadGap);
    }

    // reciprocity f(wi,wo) == f(wo,wi)
    bool okR = true;
    {
        Material mats[3];
        mats[0].type = BSDFType::Diffuse;
        mats[0].albedo = Vec3(.5, .5, .5);
        mats[1].type = BSDFType::GGX;
        mats[1].albedo = Vec3(.9, .7, .5);
        mats[1].roughness = 0.4;
        mats[2].type = BSDFType::Diffuse;
        mats[2].albedo = Vec3(1, 1, 1);
        PCG32 r;
        r.seed(2024, 1);
        for (auto& m : mats)
            for (int i = 0; i < 200; ++i) {
                auto rndDir = [&]() {
                    Vec3 w;
                    do {
                        w = Vec3(r.uniform() * 2 - 1, r.uniform() * 2 - 1, r.uniform());
                        ;
                    } while (length2(w) > 1 || w.z <= 1e-6);
                    return normalize(w);
                };
                Vec3 a = rndDir(), b = rndDir();
                Vec3 f1 = bsdfEval(m, a, b), f2 = bsdfEval(m, b, a);
                if (length(f1 - f2) > 1e-9 * (1.0 + length(f1))) okR = false;
            }
    }
    g_summary.add("energy/reciprocity", okR);
}

// Directional-hemispherical reflectance rho_d(NoV) estimated by the VNDF
// sampler; used as the physically correct expectation for the furnace test
// (single-lobe GGX + Smith masking absorbs energy -- the furnace test's job
// here is to verify the renderer reproduces that exactly, with no grazing
// artifacts beyond the BRDF's own known absorption).
static std::vector<double> albedoTable(const Material& m, int bins, int K) {
    std::vector<double> tab(bins);
    if (m.type == BSDFType::Mirror || m.type == BSDFType::Emissive) {
        double a = maxComponent(m.albedo);
        std::fill(tab.begin(), tab.end(), a);  // delta BRDF: rho_d == tint
        return tab;
    }
    PCG32 r;
    r.seed(60613, 5);
    for (int b = 0; b < bins; ++b) {
        double nov = 0.02 + (1.0 - 0.02) * (b + 0.5) / bins;
        double th = std::acos(nov);
        Vec3 wo(std::sin(th), 0, std::cos(th));
        double s1 = 0;
        for (int i = 0; i < K; ++i) {
            BSDFSample s = bsdfSample(m, wo, r.uniform(), r.uniform());
            if (s.pdf <= 0) continue;
            s1 += maxComponent(bsdfEval(m, wo, s.wi)) * s.wi.z / s.pdf;
        }
        tab[b] = s1 / K;
    }
    return tab;
}

static void furnaceSuite() {
    printf("== furnace test (uniform environment L=1) ==\n");
    struct Case {
        const char* name;
        const char* mat;
        double tolTable;  // vs angle-dependent expected radiance
    };
    Case cases[] = {
        {"diffuse rho=1", "diffuse", 0.008},
        {"mirror", "mirror", 0.008},
        {"ggx rough=0.45 F0=1", "ggx", 0.02},
    };
    for (auto& c : cases) {
        SceneDef def = buildFurnaceScene(c.mat);
        def.cam.width = def.cam.height = 48;
        RenderParams P;
        P.maxDepth = 8;
        std::vector<Image> reps;
        for (int r = 0; r < 4; ++r)
            reps.push_back(renderAvg(def, P, SamplerType::Stratified, 512, 1000 + r));
        Image mean(48, 48);
        for (auto& im : reps)
            for (size_t i = 0; i < im.px.size(); ++i) mean.px[i] += im.px[i] * 0.25;

        // expected radiance per pixel from the measured directional albedo
        Material m = def.scene.mats[0];
        auto tab = albedoTable(m, 64, 60000);
        auto lookup = [&](double nov) {
            double f = (nov - 0.02) / (0.98) * 64.0 - 0.5;
            f = std::max(0.0, std::min(63.0, f));
            int i0 = (int)f;
            int i1 = std::min(63, i0 + 1);
            double t = f - i0;
            return tab[i0] * (1 - t) + tab[i1] * t;
        };

        double meanAbsFlat = 0, maxAbsFlat = 0, meanAbsTab = 0, maxAbsTab = 0;
        for (int y = 0; y < 48; ++y)
            for (int x = 0; x < 48; ++x) {
                Vec3 v = mean.at(x, y);
                double eFlat = std::fabs(v.x - 1);
                meanAbsFlat += eFlat;
                maxAbsFlat = std::max(maxAbsFlat, eFlat);
                // view direction for this pixel
                Ray r = def.cam.genRay((double)x, (double)y, 0.5, 0.5);
                Hit h;
                if (!def.scene.intersect(r, h)) continue;
                // skip grazing/silhouette pixels: rho_d varies too steeply
                // there for a per-pixel NoV lookup to be meaningful
                bool stable = true;
                double js[4][2] = {{0.15, 0.15}, {0.85, 0.15}, {0.15, 0.85}, {0.85, 0.85}};
                for (auto& j : js) {
                    Hit h2;
                    if (!def.scene.intersect(def.cam.genRay((double)x, (double)y, j[0], j[1]), h2))
                        stable = false;
                }
                if (!stable) continue;
                Vec3 n = h.gn;
                Vec3 w = normalize(def.cam.pos - h.p);
                if (dot(w, n) < 0) n = -n;
                double nov = dot(w, n);
                if (nov < 0.12) continue;
                double eTab = std::fabs(v.x - lookup(nov));
                meanAbsTab += eTab;
                maxAbsTab = std::max(maxAbsTab, eTab);
            }
        int npix = 48 * 48;
        meanAbsFlat /= npix;
        meanAbsTab /= npix;
        bool ok = maxAbsTab < c.tolTable;
        g_summary.add(std::string("furnace/") + c.name, ok);
        double minAlb = *std::min_element(tab.begin(), tab.end());
        printf("    %-22s vs flat-1: mean|err|=%.4f max|err|=%.4f\n", c.name, meanAbsFlat,
               maxAbsFlat);
        printf("    %-22s vs rho_d(NoV): mean|err|=%.4f max|err|=%.4f (tol %.3f) -> %s\n", "",
               meanAbsTab, maxAbsTab, c.tolTable, ok ? "pass" : "FAIL");
        printf("    %-22s [info] min rho_d over NoV in [0.02,1]: %.4f\n", "", minAlb);
    }
}

// Classify which surface (or environment) the primary ray for a pixel/jitter
// hits -- used to reject probe pixels straddling silhouettes, where the
// pixel's ground truth is inherently ambiguous (coverage anti-aliasing), so
// that measured error reflects estimator quality alone.
static int classifyPrimary(const SceneDef& def, int x, int y, double jx, double jy) {
    Ray r = def.cam.genRay((double)x, (double)y, jx, jy);
    Hit h;
    if (!def.scene.intersect(r, h)) return -1;
    switch (h.type) {
        case PrimType::Sphere: return 100 + h.idx;
        case PrimType::Quad: return 200 + h.idx;
        default: return 300 + h.idx;
    }
}

static bool probeStable(const SceneDef& def, int x, int y) {
    int c = classifyPrimary(def, x, y, 0.5, 0.5);
    double js[4][2] = {{0.12, 0.12}, {0.88, 0.12}, {0.12, 0.88}, {0.88, 0.88}};
    for (auto& j : js)
        if (classifyPrimary(def, x, y, j[0], j[1]) != c) return false;
    return true;
}

static void convergeSuite() {
    printf("== analytic ground-truth convergence ==\n");
    const int RES = 24, PROBE0 = 6, PROBE1 = 18;
    const int R = 8;
    struct Ent {
        const char* label;
        SceneDef def;
    };
    std::vector<Ent> ents;
    ents.push_back({"sphere-light", buildSphereLightScene()});
    ents.push_back({"rect-light", buildRectLightScene()});
    ents.push_back({"two-sphere-lights", buildTwoLightsScene()});

    for (auto& e : ents) {
        e.def.cam.width = e.def.cam.height = RES;
        std::vector<Vec3> gt((size_t)RES * RES);
        std::vector<int> probes;
        double gtMean = 0;
        for (int y = PROBE0; y < PROBE1; ++y)
            for (int x = PROBE0; x < PROBE1; ++x) {
                if (!probeStable(e.def, x, y)) continue;
                Vec3 v;
                bool got = probeGroundTruth(e.def, x, y, v);
                if (!got) continue;
                gt[(size_t)y * RES + x] = v;
                probes.push_back((size_t)y * RES + x);
                gtMean += (v.x + v.y + v.z) / 3.0;
            }
        gtMean /= std::max<size_t>(1, probes.size());

        RenderParams P;
        for (int samplerCase = 0; samplerCase < 2; ++samplerCase) {
            SamplerType st = samplerCase == 0 ? SamplerType::Random : SamplerType::Stratified;
            std::vector<double> logN, logErr;
            double finalBias = 0, finalBiasSE = 0, finalRMSE = 0;
            for (int spp : {16, 64, 256, 1024}) {
                double rmseM = 0, biasM = 0, biasSS = 0;
                std::vector<double> biases;
                for (int r = 0; r < R; ++r) {
                    Image img = renderAvg(e.def, P, st, spp, 7000 + r);
                    double bias;
                    double rmse = rmseVsGT(img, gt, probes, bias);
                    rmseM += rmse;
                    biases.push_back(bias);
                    biasM += bias;
                }
                rmseM /= R;
                biasM /= R;
                for (double b : biases) biasSS += (b - biasM) * (b - biasM);
                double se = std::sqrt(biasSS / (R - 1) / R);
                logN.push_back(std::log((double)spp));
                logErr.push_back(std::log(std::max(rmseM, 1e-300)));
                if (spp == 1024) {
                    finalBias = biasM;
                    finalBiasSE = se;
                    finalRMSE = rmseM;
                }
                printf("    %-20s %-10s spp=%4d  RMSE=%.5f  bias=%+.5f (+-%.5f)\n", e.def.name.c_str(),
                       samplerCase == 0 ? "random" : "strat", spp, rmseM, biasM, se);
            }
            double slope = lsqSlope(logN, logErr);
            if (samplerCase == 0) {  // acceptance applies to plain MC
                bool ok = slope > -0.72 && slope < -0.33;
                ok = ok && (finalRMSE < 0.08 * gtMean);
                ok = ok && (std::fabs(finalBias) <
                            std::max(4.0 * finalBiasSE, 0.002 * gtMean));
                printf("    %-20s fitted slope = %+.3f (theory -0.50)  RMSE@1024=%.5f  GT~%.4f\n",
                       "", slope, finalRMSE, gtMean);
                char buf[96];
                snprintf(buf, sizeof buf, "converge/%s/random-slope", e.def.name.c_str());
                g_summary.add(buf, ok);
            } else {
                printf("    %-20s [strat informational] slope=%+.3f RMSE@1024=%.5f bias=%+.5f\n",
                       "", slope, finalRMSE, finalBias);
            }
        }
    }
}

static void misSuite() {
    printf("== multiple importance sampling: variance & consistency ==\n");
    SceneDef def = buildMisScene();
    def.cam.width = def.cam.height = 40;
    const int SPP = 64, R = 24;
    RenderParams PL, PB, PM;
    PL.mode = IntegMode::LightOnly;
    PB.mode = IntegMode::BsdfOnly;
    PM.mode = IntegMode::MIS;

    std::vector<Image> imgsL, imgsB, imgsM;
    for (int r = 0; r < R; ++r) {
        uint64_t salt = 31000 + r;
        imgsL.push_back(renderAvg(def, PL, SamplerType::Random, SPP, salt));
        imgsB.push_back(renderAvg(def, PB, SamplerType::Random, SPP, salt));
        imgsM.push_back(renderAvg(def, PM, SamplerType::Random, SPP, salt));
    }
    double vL = pixelVariance(imgsL), vB = pixelVariance(imgsB), vM = pixelVariance(imgsM);
    Vec3 mL = pixelMean(imgsL), mB = pixelMean(imgsB), mM = pixelMean(imgsM);
    // per-rep means for consistency checks
    auto repMeans = [](std::vector<Image>& ims) {
        std::vector<double> out;
        for (auto& im : ims) {
            double s = 0;
            for (auto& v : im.px) s += (v.x + v.y + v.z) / 3.0;
            out.push_back(s / im.px.size());
        }
        return out;
    };
    auto mLr = repMeans(imgsL), mBr = repMeans(imgsB), mMr = repMeans(imgsM);
    auto meanOf = [](const std::vector<double>& v) {
        double s = 0;
        for (double x : v) s += x;
        return s / v.size();
    };
    auto sdOf = [&](const std::vector<double>& v) {
        double m = meanOf(v), s = 0;
        for (double x : v) s += (x - m) * (x - m);
        return std::sqrt(s / (v.size() - 1));
    };
    double sL = sdOf(mLr) / std::sqrt(R), sB = sdOf(mBr) / std::sqrt(R),
           sM = sdOf(mMr) / std::sqrt(R);

    printf("    variance:  light-only=%.5f  bsdf-only=%.5f  mis=%.5f\n", vL, vB, vM);
    printf("    ratio vs best single: mis/light=%.3f mis/bsdf=%.3f\n", vM / vL, vM / vB);
    printf("    mean radiance: light=%.4f(+-%.4f) bsdf=%.4f(+-%.4f) mis=%.4f(+-%.4f)\n", mL.x, sL,
           mB.x, sB, mM.x, sM);

    bool okVar = vM < 0.90 * std::min(vL, vB);
    g_summary.add("mis/mis-beats-both-single-strategies", okVar);

    bool okConsistent = true;
    auto checkPair = [&](Vec3 a, Vec3 b, double sa, double sb) {
        double d = a.x - b.x;
        double tol = 3.5 * std::sqrt(sa * sa + sb * sb) + 1e-3;
        if (std::fabs(d) > tol) okConsistent = false;
    };
    checkPair(mM, mL, sM, sL);
    checkPair(mM, mB, sM, sB);
    g_summary.add("mis/all-strategies-agree-on-mean", okConsistent);
}

static void vrSuite() {
    printf("== sampling-strategy variance reduction (matched spp) ==\n");
    struct Case {
        const char* label;
        SceneDef def;
        int res, spp;
    };
    Case cases[] = {
        {"sphere-light(smooth)", buildSphereLightScene(), 48, 64},
        {"cornell(harsh)", buildCornellScene(), 48, 64},
    };
    const int R = 12;
    for (auto& c : cases) {
        c.def.cam.width = c.def.cam.height = c.res;
        RenderParams P;
        std::vector<Image> ir, ist, iso;
        for (int r = 0; r < R; ++r) {
            uint64_t salt = 42000 + r;
            ir.push_back(renderAvg(c.def, P, SamplerType::Random, c.spp, salt));
            ist.push_back(renderAvg(c.def, P, SamplerType::Stratified, c.spp, salt));
            iso.push_back(renderAvg(c.def, P, SamplerType::Halton, c.spp, salt));
        }
        double vr = pixelVariance(ir), vst = pixelVariance(ist), vso = pixelVariance(iso);
        printf("    %-22s var rand=%.5f strat=%.5f (%.2fx) halton=%.5f (%.2fx)\n", c.label, vr, vst,
               vr / std::max(vst, 1e-300), vso, vr / std::max(vso, 1e-300));
        g_summary.add(std::string("vr/") + c.label + "/strat-beats-random",
                      vst < vr && vst < 0.98 * vr);
    }
}

static void referenceSuite() {
    printf("== cornell box: extended convergence vs high-sample reference ==\n");
    SceneDef def = buildCornellScene();
    const int RES = 96;
    def.cam.width = def.cam.height = RES;

    RenderParams P;
    auto t0 = nowSec();
    Image ref = renderAvg(def, P, SamplerType::Halton, 4096, 777001);
    double tRef = nowSec() - t0;
    ref.writePPM("results/cornell_ref.ppm");
    ref.writeBMP("results/cornell_ref.bmp");

    double imgMean = 0;
    for (auto& v : ref.px) imgMean += (v.x + v.y + v.z) / 3.0;
    imgMean /= ref.px.size();

    const int R = 5;
    std::vector<double> logN, logErr;
    double finalBias = 0, finalSE = 0, finalRMSE = 0;
    for (int spp : {128, 512, 2048}) {
        std::vector<double> rmses, biases;
        for (int r = 0; r < R; ++r) {
            Image img = renderAvg(def, P, SamplerType::Random, spp, 88000 + r);
            double se = 0, b = 0;
            for (size_t i = 0; i < ref.px.size(); ++i) {
                Vec3 e = img.px[i] - ref.px[i];
                se += dot(e, e) / 3.0;
                b += (e.x + e.y + e.z) / 3.0;
            }
            rmses.push_back(std::sqrt(se / ref.px.size()));
            biases.push_back(b / ref.px.size());
        }
        double rmseM = 0, biasM = 0, ss = 0;
        for (double v : rmses) rmseM += v;
        rmseM /= R;
        for (double v : biases) biasM += v;
        biasM /= R;
        for (double v : biases) ss += (v - biasM) * (v - biasM);
        double seB = std::sqrt(ss / (R - 1) / R);
        logN.push_back(std::log((double)spp));
        logErr.push_back(std::log(rmseM));
        if (spp == 2048) {
            finalBias = biasM;
            finalSE = seB;
            finalRMSE = rmseM;
        }
        printf("    spp=%4d  RMSE-vs-ref=%.5f  bias=%+.5f (+-%.5f)\n", spp, rmseM, biasM, seB);
    }
    double slope = lsqSlope(logN, logErr);
    printf("    reference: 96x96 @ 4096spp halton in %.1fs; mean radiance %.4f\n", tRef, imgMean);
    printf("    fitted slope=%+.3f (theory -0.50)  RMSE@2048=%.5f\n", slope, finalRMSE);

    bool ok = slope > -0.72 && slope < -0.33;
    ok = ok && (std::fabs(finalBias) < std::max(4.0 * finalSE, 0.004 * imgMean));
    g_summary.add("reference/cornell-unbiased-convergence", ok);
}

static void allSuite() {
    auto run = [](const char* name, void (*fn)()) {
        double t = nowSec();
        fn();
        printf("  (%s took %.1fs)\n\n", name, nowSec() - t);
    };
    run("selftest", selftestSuite);
    run("energy", energySuite);
    run("furnace", furnaceSuite);
    run("converge", convergeSuite);
    run("mis", misSuite);
    run("vr", vrSuite);
    run("reference", referenceSuite);

    int fails = 0;
    printf("================ SUMMARY ================\n");
    for (auto& kv : g_summary.results) {
        if (!kv.second) ++fails;
        printf("  [%s] %s\n", kv.second ? "PASS" : "FAIL", kv.first.c_str());
    }
    printf("peak RSS: %.1f MB\n", peakRSSMB());
    printf("%zu checks, %d failures\n", g_summary.results.size(), fails);
}

// ------------------------------------------------------------- rendering --

static SceneDef sceneByName(const std::string& name) {
    if (name == "sphere-light") return buildSphereLightScene();
    if (name == "rect-light") return buildRectLightScene();
    if (name == "env-diffuse") return buildEnvDiffuseScene();
    if (name == "cornell") return buildCornellScene();
    if (name == "mis") return buildMisScene();
    if (name.rfind("furnace-", 0) == 0) return buildFurnaceScene(name.substr(8));
    fprintf(stderr, "unknown scene '%s'\n", name.c_str());
    exit(2);
}

static int cmdRender(int argc, char** argv) {
    std::string sceneName = "cornell", out = "out.ppm";
    int spp = 256, depth = 6, rrStart = 3;
    int res = 256;
    std::string sampler = "halton", mode = "mis";
    uint64_t seed = 1;
    double gamma = 2.2;
    for (int i = 0; i < argc; ++i) {
        auto next = [&](const char* what) -> std::string {
            if (i + 1 >= argc) {
                fprintf(stderr, "missing value for %s\n", what);
                exit(2);
            }
            return argv[++i];
        };
        std::string a = argv[i];
        if (a == "--scene")
            sceneName = next("--scene");
        else if (a == "--out")
            out = next("--out");
        else if (a == "--spp")
            spp = std::atoi(next("--spp").c_str());
        else if (a == "--res")
            res = std::atoi(next("--res").c_str());
        else if (a == "--depth")
            depth = std::atoi(next("--depth").c_str());
        else if (a == "--rr-start")
            rrStart = std::atoi(next("--rr-start").c_str());
        else if (a == "--sampler")
            sampler = next("--sampler");
        else if (a == "--mode")
            mode = next("--mode");
        else if (a == "--seed")
            seed = std::strtoull(next("--seed").c_str(), nullptr, 10);
        else if (a == "--gamma")
            gamma = std::atof(next("--gamma").c_str());
        else if (a == "--threads")
            g_threads = std::atoi(next("--threads").c_str());
    }
    SceneDef def = sceneByName(sceneName);
    def.cam.width = def.cam.height = res;
    RenderParams P;
    P.maxDepth = depth;
    P.rrStartDepth = rrStart;
    P.mode = mode == "light" ? IntegMode::LightOnly
                             : (mode == "bsdf" ? IntegMode::BsdfOnly : IntegMode::MIS);
    SamplerType st = sampler == "rand" ? SamplerType::Random
                                       : (sampler == "strat" ? SamplerType::Stratified
                                                             : SamplerType::Halton);
    double t = nowSec();
    Image img = renderAvg(def, P, st, spp, seed * 2654435761ull + 17);
    double dt = nowSec() - t;
    bool ppm = out.size() > 4 && out.substr(out.size() - 4) == ".ppm";
    if (ppm)
        img.writePPM(out, gamma);
    else
        img.writeBMP(out, gamma);
    printf("rendered %s %dx%d spp=%d %s/%s in %.2fs -> %s\n", sceneName.c_str(), res, res, spp,
           sampler.c_str(), mode.c_str(), dt, out.c_str());
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr,
                "usage:\n"
                "  ptrace render --scene NAME [--res N] [--spp N] [--sampler rand|strat|halton]\n"
                "                [--mode mis|light|bsdf] [--depth D] [--seed S]\n"
                "                [--gamma G] [--threads T] --out FILE.ppm|.bmp\n"
                "  ptrace verify [selftest|energy|furnace|converge|mis|vr|reference|all]\n");
        return 2;
    }
    std::string cmd = argv[1];
    if (cmd == "render") return cmdRender(argc - 2, argv + 2);
    if (cmd == "verify") {
        std::string suite = argc >= 3 ? argv[2] : "all";
        if (suite == "selftest")
            selftestSuite();
        else if (suite == "energy")
            energySuite();
        else if (suite == "furnace")
            furnaceSuite();
        else if (suite == "converge")
            convergeSuite();
        else if (suite == "mis")
            misSuite();
        else if (suite == "vr")
            vrSuite();
        else if (suite == "reference")
            referenceSuite();
        else if (suite == "all")
            allSuite();
        else {
            fprintf(stderr, "unknown verify suite '%s'\n", suite.c_str());
            return 2;
        }
        int fails = 0;
        for (auto& kv : g_summary.results)
            if (!kv.second) ++fails;
        return fails == 0 ? 0 : 1;
    }
    fprintf(stderr, "unknown command '%s'\n", cmd.c_str());
    return 2;
}
