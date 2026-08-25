#pragma once
#include <cstdint>

// splitmix64: used only for seeding / hashing, not as the main RNG.
inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

inline uint64_t hashCombine(uint64_t h, uint64_t v) { return splitmix64(h ^ splitmix64(v + 0x165667B19E3779F9ULL)); }

// PCG32 (O'Neill): small, fast, statistically solid uniform generator.
struct PCG32 {
    uint64_t state{0}, inc{0};
    void seed(uint64_t seq, uint64_t streamIdx) {
        state = 0;
        inc = (streamIdx << 1u) | 1u;
        next();
        next();
        state += seq;
        next();
    }
    inline uint32_t next() {
        uint64_t old = state;
        state = old * 6364136223846793005ULL + inc;
        uint32_t xorshifted = (uint32_t)(((old >> 18u) ^ old) >> 27u);
        uint32_t rot = (uint32_t)(old >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((~rot + 1u) & 31u));
    }
    inline double uniform() { return (next() >> 8) * (1.0 / 16777216.0); }  // [0,1)
    inline double uniform(double a, double b) { return a + (b - a) * uniform(); }
    inline uint32_t bounded(uint32_t n) {
        return (uint32_t)((((uint64_t)next()) * n) >> 32);
    }
};
