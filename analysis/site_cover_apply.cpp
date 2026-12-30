// One unrounded backward step for finding Collatz test vectors.
// The directed enclosure and the independent integer replay do not call this.
#include <cstdint>

extern "C" int site_survival_step(const std::int32_t* edges, std::uint32_t n,
                                   const double* src, std::uint32_t size, double* dst,
                                   double closed, double opened) {
    // src[0] represents death, edge i indexes src[i+1].
    if (!n || !size || src[0] != 0.0) return 1;
    for (std::uint32_t i = 0; i < n; ++i) {
        const std::uint32_t left = std::uint32_t(edges[2*i])+1;
        const std::uint32_t right = std::uint32_t(edges[2*i+1])+1;
        if (left > size || right > size) return 2;
        dst[i] = closed*src[left]+opened*src[right];
    }
    return 0;
}
