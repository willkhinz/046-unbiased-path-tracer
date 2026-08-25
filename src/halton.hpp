#pragma once
#include <cstdint>

#include "rng.hpp"

// Halton low-discrepancy sequence (radical inverse over distinct primes),
// decorrelated per pixel with Cranley-Patterson rotations. Chosen over Sobol
// deliberately: radical inverse is textbook-provable, whereas correct Sobol
// direction-number tables cannot be safely reconstructed from memory and a
// wrong recurrence silently destroys the net property. The equidistribution
// of Halton is verified structurally in the selftest.

namespace halton {

// First ~50 primes.
inline constexpr int kNumDims = 48;
inline uint32_t prime(int i) {
    static const uint32_t primes[kNumDims] = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
        73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
        157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223};
    return primes[i];
}

inline double radicalInverse(uint64_t n, uint32_t base) {
    double f = 1.0;
    double r = 0.0;
    while (n > 0) {
        f /= (double)base;
        r += f * (double)(n % base);
        n /= base;
    }
    return r;
}

}  // namespace halton
