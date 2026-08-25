#pragma once
#include <cmath>

#include "halton.hpp"
#include "rng.hpp"

enum class SamplerType : uint8_t { Random, Stratified, Halton };

// Per-pixel sample stream, deterministic given (pixelId, salt): results are
// identical regardless of thread count or scheduling.
//
// Dimension layout per path sample: dims 0..1 = pixel jitter; then the
// integrator consumes 2D samples (one light-shape pair per NEE call, one
// BSDF-direction pair per bounce) and 1D samples (russian roulette) in a
// fixed order.
struct PixelStream {
    // Halton star discrepancy was MEASURED against uniform random over the
    // first ~1k points: dimensions using primes <= 47 stay clearly better
    // than random (ratio <= 0.67); higher-index bases degrade past parity.
    // Quasi-random sampling is therefore capped at 14 dimensions; deeper
    // dimensions (rare deep bounces) use PCG random.
    static constexpr int kMaxQmcDims = 14;
    SamplerType type = SamplerType::Random;
    int spp = 1;
    int sampleIdx = 0;  // advances once per path sample (0..spp-1)
    int cursor = 0;     // dimensions consumed within the current sample
    uint64_t pixelKey = 0;
    double shift[kMaxQmcDims] = {};
    PCG32 rng;
    bool overflowed = false;

    void start(uint64_t pixelId, uint64_t salt, SamplerType t, int spp_) {
        type = t;
        spp = spp_;
        sampleIdx = 0;
        cursor = 0;
        overflowed = false;
        pixelKey = hashCombine(hashCombine(0x1234567ull, pixelId), salt);
        rng.seed(pixelKey, 0xDA3E39CBull);
        for (int d = 0; d < kMaxQmcDims; ++d)
            shift[d] = splitmix64(pixelKey ^ (0x9E3779B97F4A7C15ull * (uint64_t)(d + 1))) *
                       (1.0 / 9007199254740992.0);
    }

    // Call at the top of each path sample: resets the dimension cursor.
    // The pair beginSample/endSample brackets one path; endSample advances
    // to the next point of the sequence.
    void beginSample() { cursor = 0; }
    void endSample() { ++sampleIdx; }

    inline double draw1() {
        int d = cursor++;
        if (type == SamplerType::Halton) {
            if (d < kMaxQmcDims) {
                double v = halton::radicalInverse(sampleIdx + 1, halton::prime(d));
                v += shift[d];
                return v - std::floor(v);
            }
            overflowed = true;
            return rng.uniform();
        }
        if (type == SamplerType::Stratified && d < 2 && spp > 1) {
            int g = (int)std::lround(std::sqrt((double)spp));
            while (g * g > spp) --g;
            if (g < 1) g = 1;
            int base = (d == 0) ? (sampleIdx % g) : ((sampleIdx / g) % g);
            return (base + rng.uniform()) / g;
        }
        return rng.uniform();
    }

    inline void draw2(double& a, double& b) {
        a = draw1();
        b = draw1();
    }
};
