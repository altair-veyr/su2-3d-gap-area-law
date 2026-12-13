#include <algorithm>
#include <cfenv>
#include <cstdlib>
#include <vector>

using Real = long double;

// Positive row transfer for the weighted number of gauge singlets.
extern "C" void electric_rows(int L, int k, const double* weight, double* rows,
                              int upward) {
    const int q = k + 1;
    const int count = L == 2 ? q*q : q*q*q;
    const int original = std::fegetround();
    if (upward && std::fesetround(FE_UPWARD)) std::abort();
    std::vector<Real> local(q*q*q*q);
    auto index = [q](int u, int v, int a, int b) {
        return ((u*q + v)*q + a)*q + b;
    };
    for (int u = 0; u < q; ++u)
        for (int v = 0; v < q; ++v)
            for (int a = 0; a < q; ++a)
                for (int b = 0; b < q; ++b) {
                    int top = std::min(u+v, a+b);
                    int bottom = std::max(std::abs(u-v), std::abs(a-b));
                    if ((u+v+a+b)%2 == 0 && top >= bottom)
                        local[index(u,v,a,b)] = (1+(top-bottom)/2)*Real(weight[b]);
                }
    #pragma omp parallel
    {
    const int worker_rounding = std::fegetround();
    if (upward && std::fesetround(FE_UPWARD)) std::abort();
    #pragma omp for schedule(static)
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < count; ++j) {
            Real vertical = Real(weight[j%q])*weight[j/q%q];
            auto r = &local[index(i%q,j%q,0,0)];
            auto s = &local[index(i/q%q,j/q%q,0,0)];
            Real sum = 0;
            if (L == 2) {
                for (int a = 0; a < q; ++a)
                    for (int b = 0; b < q; ++b)
                        sum += r[a*q+b]*s[b*q+a];
            } else {
                vertical *= weight[j/(q*q)];
                auto t = &local[index(i/(q*q),j/(q*q),0,0)];
                for (int a = 0; a < q; ++a)
                    for (int b = 0; b < q; ++b) {
                        Real product = r[a*q+b];
                        if (product == 0) continue;
                        for (int c = 0; c < q; ++c)
                            sum += product*s[b*q+c]*t[c*q+a];
                    }
            }
            rows[i*count+j] = double(vertical*sum);
        }
    }
    if (upward && std::fesetround(worker_rounding)) std::abort();
    }
    if (upward && std::fesetround(original)) std::abort();
}

extern "C" double electric_trace_upper(int L, int count, const double* rows) {
    std::vector<Real> by_row(count);
    #pragma omp parallel
    {
        const int original = std::fegetround();
        if (std::fesetround(FE_UPWARD)) std::abort();
        #pragma omp for schedule(static)
        for (int i = 0; i < count; ++i) {
            Real sum = 0;
            for (int j = 0; j < count; ++j) {
                const Real rij = rows[i*count+j];
                if (L == 2) {
                    sum += rij * rows[j*count+i];
                } else if (rij > 0) {
                    Real dot = 0;
                    for (int k = 0; k < count; ++k)
                        dot += Real(rows[j*count+k]) * rows[k*count+i];
                    sum += rij * dot;
                }
            }
            by_row[i] = sum;
        }
        if (std::fesetround(original)) std::abort();
    }
    const int original = std::fegetround();
    if (std::fesetround(FE_UPWARD)) std::abort();
    Real result = 0;
    for (Real row : by_row) result += row;
    volatile double upper = static_cast<double>(result);
    if (std::fesetround(original)) std::abort();
    return upper;
}
