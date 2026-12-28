// Fast folding of signed, clipped pulse contrasts on a uniformly spaced grid.
// Each cell carries its own exposure count. Missing values add zero to both.
#include <algorithm>
#include <cmath>
#include <vector>

struct Bin { float z, n; };

extern "C" void search(const Bin *input, int size, int first, int last, int min_count,
                       double *result) {
    std::vector<Bin> a(2 * (size + last)), b(a.size());
    for (int p = first; p < last; ++p) {
        int rows = 2;
        while (rows * p < size) rows *= 2;
        std::copy_n(input, size, a.data());
        std::fill(a.begin() + size, a.begin() + rows*p, Bin{0, 0});
        for (int step = 1; step < rows; step *= 2) {
            for (int start = 0; start < rows; start += 2*step) {
                for (int j = 0; j < 2*step; ++j) {
                    int shift = ((j + 1) / 2) % p;
                    const Bin *x = a.data() + (start + j/2)*p;
                    const Bin *y = x + step*p;
                    Bin *out = b.data() + (start + j)*p;
                    for (int i = 0; i < p - shift; ++i)
                        out[i] = {x[i].z+y[i+shift].z, x[i].n+y[i+shift].n};
                    for (int i = p - shift; i < p; ++i)
                        out[i] = {x[i].z+y[i+shift-p].z, x[i].n+y[i+shift-p].n};
                }
            }
            a.swap(b);
        }
        float best = 0;
        int loc = 0;
        for (int i = 0; i < rows*p; ++i) {
            const auto v = a[i];
            if (v.n >= min_count && v.z > 0 && v.z*v.z > best*v.n) {
                best = v.z*v.z / v.n;
                loc = i;
            }
        }
        double drift = double(loc/p)/(rows-1);
        result[0] = std::sqrt(best);
        result[1] = p / (1. - drift/p);
        result[2] = loc % p;
        result += 3;
    }
}
