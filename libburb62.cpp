// Zero-dependency L1-cache-resident C++17 kernel for BurB62 (R=12A, c=6).
// Compile: g++ -O3 -march=native -shared -fPIC -std=c++17 libburb62.cpp -o libburb62.so
// Author: Andres Sebastian Pirolo (ORCID: 0009-0004-3899-1222)
// License: PolyForm Noncommercial License 1.0.0
#include <cmath>
#include <cstdint>

alignas(64) static int8_t B62_LUT[26][26];
static bool LUT_READY = false;

extern "C" void init_lut(int offset) {
    const char* AA = "ARNDCQEGHILKMFPSTWYV";
    static const int8_t RAW[20][20] = {
        { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
        {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
        {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
        {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
        { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
        {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
        {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
        { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
        {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
        {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
        {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
        {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
        {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
        {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
        {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
        { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
        { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
        {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
        {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
        { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4},
    };
    for (int i = 0; i < 26; ++i)
        for (int j = 0; j < 26; ++j) B62_LUT[i][j] = 0;
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j)
            B62_LUT[AA[i]-'A'][AA[j]-'A'] = static_cast<int8_t>(RAW[i][j] - offset);
    LUT_READY = true;
}

extern "C" void score_burb62(
    const float* __restrict__ cb_xyz, int n_res, float cutoff2,
    const int32_t* __restrict__ mut_pos,
    const uint8_t* __restrict__ mut_wt,
    const uint8_t* __restrict__ mut_mt,
    int n_mut, float* __restrict__ out_scores
) {
    if (!LUT_READY) init_lut(6);
    float wcn[2048];
    for (int i = 0; i < n_res; ++i) {
        float xi = cb_xyz[3*i], yi = cb_xyz[3*i+1], zi = cb_xyz[3*i+2];
        float acc = 0.0f;
        for (int j = 0; j < n_res; ++j) {
            if (i == j) continue;
            float dx = xi - cb_xyz[3*j], dy = yi - cb_xyz[3*j+1], dz = zi - cb_xyz[3*j+2];
            float d2 = dx*dx + dy*dy + dz*dz;
            if (d2 <= cutoff2) acc += 1.0f / d2;
        }
        wcn[i] = acc;
    }
    for (int k = 0; k < n_mut; ++k)
        out_scores[k] = wcn[mut_pos[k]] * static_cast<float>(B62_LUT[mut_wt[k]][mut_mt[k]]);
}
