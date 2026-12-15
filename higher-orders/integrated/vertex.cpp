// Symmetric high-pass pair vertex by subset dynamic programming.
// Sources, not Green functions, are cut to 0 <= r <= R. No wall reflection.
// C++17. Binary64 experiment, not an interval bound.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include <new>

namespace {
constexpr int lanes = 8;
constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double K = 0.75*pi;
constexpr double U = 3.5;
const double E = std::sqrt(U*U+16*std::pow(std::cos(K/2), 2));
const double a0 = -4*std::cos(K/2)/(U+E);

struct Pack {
    double x[lanes];
    double& operator[](int j) { return x[j]; }
    double operator[](int j) const { return x[j]; }
};

template<int n, bool ordered>
void compute(int count, int R, const double* q, double* out) {
    constexpr int full = (1 << n)-1;
    const int stride = R+1;
    std::vector<Pack> table((full+1)*stride), mult(n*stride), sums(full+1);
    for (int r=0; r<=R; ++r) {
        double v = std::pow(a0, r);
        for (int j=0; j<lanes; ++j) table[r][j] = v;
    }
    for (int start=0; start<count; start+=lanes) {
        const int size = std::min(lanes, count-start);
        for (int i=0; i<n; ++i) {
            Pack* m = &mult[i*stride];
            for (int j=0; j<lanes; ++j) {
                double qi = q[(start+j%size)*n+i];
                m[0][j] = 2;
                m[1][j] = 2*std::cos(qi/2);
            }
            for (int r=2; r<=R; ++r)
                for (int j=0; j<lanes; ++j)
                    m[r][j] = m[1][j]*m[r-1][j] - m[r-2][j];
        }
        for (int mask=1; mask<=full; ++mask) {
            int first = 0;
            if constexpr (ordered) {
                // Prefix masks only: remove the last transfer, not all last choices.
                if (mask & (mask+1)) continue;
                while ((2 << first) <= mask) ++first;
            } else {
                while (!(mask & (1 << first))) ++first;
            }
            Pack t, b, gain, denom;
            for (int j=0; j<lanes; ++j) {
                sums[mask][j] = sums[mask ^ (1<<first)][j] +
                                q[(start+j%size)*n+first];
                t[j] = 2*std::cos((K+sums[mask][j])/2);
                if (mask != full) {
                    double d = std::sqrt(E*E-4*t[j]*t[j]);
                    b[j] = -2*t[j]/(E+d);
                    gain[j] = 2/(E+d);
                    denom[j] = d-U;
                }
            }

            Pack* f = &table[mask*stride];
            int k = 0;
            for (int i=first; i<n; ++i) if (mask & (1 << i)) {
                const Pack* m = &mult[i*stride];
                const Pack* p = &table[(mask ^ (1 << i))*stride];
                if (k++ == 0) {
                    for (int r=0; r<=R; ++r)
                        for (int j=0; j<lanes; ++j)
                            f[r][j] = m[r][j]*p[r][j];
                } else {
                    for (int r=0; r<=R; ++r)
                        for (int j=0; j<lanes; ++j)
                            f[r][j] += m[r][j]*p[r][j];
                }
            }
            if (mask != full) {
                Pack h{};
                for (int r=R; r>=1; --r)
                    for (int j=0; j<lanes; ++j)
                        h[j] = f[r][j] = b[j]*h[j] + gain[j]*f[r][j];
                for (int j=0; j<lanes; ++j)
                    f[0][j] = (f[0][j]-2*t[j]*h[j])/denom[j];
                for (int r=1; r<=R; ++r)
                    for (int j=0; j<lanes; ++j)
                        f[r][j] += b[j]*f[r-1][j];
                // Divide once per insertion to average, not sum, permutations.
                const double inv = 1.0/k;
                for (int r=0; r<=R; ++r)
                    for (int j=0; j<lanes; ++j)
                        f[r][j] *= inv;
            } else {
                Pack last{}, wave{}, value{};
                for (int j=0; j<lanes; ++j) {
                    last[j] = 1;
                    wave[j] = (U-E)/(2*t[j]);
                    value[j] = f[0][j];
                }
                for (int r=1; r<=R; ++r)
                    for (int j=0; j<lanes; ++j) {
                        value[j] += 2*f[r][j]*wave[j];
                        double next = -(E/t[j])*wave[j] - last[j];
                        last[j] = wave[j];
                        wave[j] = next;
                    }
                for (int j=0; j<size; ++j) out[start+j] = value[j]/k;
            }
        }
    }
}
} // namespace

extern "C" int amplitudes(int n, int count, int R, int ordered, const double* q, double* out) {
    if (count < 0 || count > 100000000 || R < 1 || R > 4096) return 1;
    try {
        if (n == 3 && !ordered) compute<3, false>(count, R, q, out);
        else if (n == 7 && !ordered) compute<7, false>(count, R, q, out);
        else if (n == 3) compute<3, true>(count, R, q, out);
        else if (n == 7) compute<7, true>(count, R, q, out);
        else return 2;
    } catch (const std::bad_alloc&) { return 3; }
    return 0;
}
