#pragma once
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include "vec3.hpp"

struct Image {
    int w = 0, h = 0;
    std::vector<Vec3> px;
    Image() = default;
    Image(int W, int H) : w(W), h(H), px((size_t)W * H) {}
    Vec3& at(int x, int y) { return px[(size_t)y * w + x]; }
    const Vec3& at(int x, int y) const { return px[(size_t)y * w + x]; }

    bool writePPM(const std::string& path, double gamma = 1.0) const {
        FILE* f = fopen(path.c_str(), "wb");
        if (!f) return false;
        fprintf(f, "P6\n%d %d\n255\n", w, h);
        for (int y = 0; y < h; ++y)
            for (int x = 0; x < w; ++x) {
                Vec3 c = clamp01(at(x, y));
                unsigned char rgb[3];
                for (int k = 0; k < 3; ++k) {
                    double v = c.x;
                    if (k == 1) v = c.y;
                    if (k == 2) v = c.z;
                    if (gamma != 1.0 && v > 0) v = std::pow(v, 1.0 / gamma);
                    rgb[k] = (unsigned char)(v * 255.0 + 0.5);
                }
                fwrite(rgb, 1, 3, f);
            }
        fclose(f);
        return true;
    }

    bool writeBMP(const std::string& path, double gamma = 2.2) const {
        FILE* f = fopen(path.c_str(), "wb");
        if (!f) return false;
        int rowBytes = (w * 3 + 3) & ~3;
        int dataSize = rowBytes * h;
        unsigned char hdr[54] = {};
        uint32_t fSize = 54 + dataSize;
        memcpy(hdr, "BM", 2);
        auto put32 = [&](int off, uint32_t v) { memcpy(hdr + off, &v, 4); };
        auto put16 = [&](int off, uint16_t v) { memcpy(hdr + off, &v, 2); };
        put32(2, fSize); put32(10, 54); put32(14, 40); put32(18, (uint32_t)w);
        put32(22, (uint32_t)h); put16(26, 1); put16(28, 24); put32(34, (uint32_t)dataSize);
        fwrite(hdr, 1, 54, f);
        std::vector<unsigned char> row(rowBytes, 0);
        for (int y = h - 1; y >= 0; --y) {
            for (int x = 0; x < w; ++x) {
                Vec3 c = clamp01(at(x, y));
                double ch[3] = {c.x, c.y, c.z};
                for (int k = 0; k < 3; ++k) {
                    double v = ch[k];
                    if (gamma != 1.0 && v > 0) v = std::pow(v, 1.0 / gamma);
                    // BMP stores channels bottom-up as B,G,R
                    row[x * 3 + k] = (unsigned char)(v * 255.0 + 0.5);
                }
                std::swap(row[x * 3 + 0], row[x * 3 + 2]);
            }
            fwrite(row.data(), 1, rowBytes, f);
        }
        fclose(f);
        return true;
    }
};
