// Independent GPU D3Q19, regularized nonequilibrium stress (Latt & Chopard).
// Lattice units, nominal density one. Store f_i - w_i to resolve small heads.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>
using namespace std;
using Point = array<int, 3>;
#define LINKS                                                                                                \
    {0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}, {1, 1, 0}, {-1, -1, 0},  \
        {1, -1, 0}, {-1, 1, 0}, {1, 0, 1}, {-1, 0, -1}, {1, 0, -1}, {-1, 0, 1}, {0, 1, 1}, {0, -1, -1},      \
        {0, 1, -1}, {                                                                                        \
        0, -1, 1                                                                                             \
    }
constexpr Point dirs[] = {LINKS};
__device__ __constant__ int c[19][3] = {LINKS};
__device__ float w(int i) {
    return i == 0 ? 1.f / 3 : i < 7 ? 1.f / 18 : 1.f / 36;
}
__device__ int opp(int i) {
    return i == 0 ? 0 : i % 2 ? i + 1 : i - 1;
}
static void check(cudaError_t error) {
    if (error != cudaSuccess) {
        fprintf(stderr, "%s\n", cudaGetErrorString(error));
        exit(3);
    }
}
struct Cut {
    int source;
    float weight;
};
__global__ void step(const float *a, float *b, const int *src, int n, float dr, float relax, float4 *fields,
                     const Cut *wall) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n)
        return;
    float r = 0, x = 0, y = 0, z = 0, xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
    // Pressure anti-bounce-back at each reservoir, halfway no slip at walls.
    float4 prev = fields[i];
#pragma unroll
    for (int d = 0; d < 19; d++) {
        int id = src[d * n + i];
        float X = c[d][0], Y = c[d][1], Z = c[d][2], g;
        if (id >= 0)
            g = a[id];
        else {
            g = a[opp(d) * n + i];
            if (id <= -4) {
                const Cut link = wall[-4 - id];
                if (link.source == -1)
                    g += 6.f * w(d) * X * dr * link.weight;
                else
                    g += link.weight * (a[link.source] - g);
            } else if (id < -1) {
                float dot = X * prev.x + Y * prev.y + Z * prev.z;
                float mag = prev.x * prev.x + prev.y * prev.y + prev.z * prev.z;
                float delta = id == -2 ? dr : 0;
                g = 2 * w(d) * (delta + (1 + delta) * (4.5f * dot * dot - 1.5f * mag)) - g;
            }
        }
        x += g * X;
        y += g * Y;
        z += g * Z;
        r += g;
        xx += g * X * X;
        yy += g * Y * Y;
        zz += g * Z * Z;
        xy += g * X * Y;
        xz += g * X * Z;
        yz += g * Y * Z;
    }
    float m = 1 + r;
    x /= m;
    y /= m;
    z /= m;
    fields[i] = make_float4(x, y, z, r);
    xx -= r / 3 + m * x * x;
    yy -= r / 3 + m * y * y;
    zz -= r / 3 + m * z * z;
    xy -= m * x * y;
    xz -= m * x * z;
    yz -= m * y * z;
    float mag = x * x + y * y + z * z;
#pragma unroll
    for (int d = 0; d < 19; d++) {
        float X = c[d][0], Y = c[d][1], Z = c[d][2];
        float u = X * x + Y * y + Z * z;
        float h = xx * X * X + yy * Y * Y + zz * Z * Z + 2 * (xy * X * Y + xz * X * Z + yz * Y * Z) -
                  (xx + yy + zz) / 3;
        b[d * n + i] = w(d) * (r + m * (3 * u + 4.5f * u * u - 1.5f * mag) + 4.5f * relax * h);
    }
}
struct Station {
    int bin = -1;
    double s = 0, nx = 0, ny = 0;
    int copies = 1;
};
struct Sample {
    double count = 0, s = 0, pressure = 0, u = 0, q = 0;
};
int main(int argc, char **argv) {
    const bool profile = argc == 10 && (!strcmp(argv[9], "profile") || !strcmp(argv[9], "fullprofile"));
    const bool mirror = argc == 10 && (!strcmp(argv[9], "mirror") || !strcmp(argv[9], "profile"));
    const bool curved = profile || mirror || (argc == 10 && strcmp(argv[9], "curved") == 0);
    if (argc != 9 && !curved) {
        fprintf(stderr, "asymmetric angle1 angle2 ratio1 ratio2 R drho_or_Umean nu steps "
                        "[curved|mirror|profile|fullprofile]\n");
        return 2;
    }
    double deg[] = {0., atof(argv[1]), atof(argv[2])}, rr[] = {1, atof(argv[3]), atof(argv[4])};
    double R = atof(argv[5]), dr = atof(argv[6]), nu = atof(argv[7]);
    int steps = atoi(argv[8]);
    if (!(R >= 6 && R <= 32 && dr > 0 && dr < (profile ? .05 : .02) && nu > .0001 && nu < .05 &&
          steps >= 400 && steps % 100 == 0))
        return 2;
    const double L = 10 * R;
    double nx[3] = {-1}, ny[3] = {0};
    for (int j : {1, 2}) {
        if (!(deg[j] >= 20 && deg[j] <= 90 && rr[j] >= .5 && rr[j] <= 1))
            return 2;
        nx[j] = cos(deg[j] * acos(-1.) / 180.);
        ny[j] = (j == 1 ? 1 : -1) * sin(deg[j] * acos(-1.) / 180.);
    }
    // Union of three cylinders with independent axes and diameters.
    auto locate = [&](const auto &p) {
        double best = 1.;
        int leg = -1;
        double dist = 0.;
        for (int j = 0; j < 3; j++) {
            double s = p[0] * nx[j] + p[1] * ny[j], y = p[0] * ny[j] - p[1] * nx[j];
            double q = (y * y + p[2] * p[2]) / (R * R * rr[j] * rr[j]);
            if (s >= 0 && q < best) {
                leg = j;
                best = q;
                dist = s;
            }
        }
        return pair<int, double>(leg, dist);
    };
    map<Point, int> ids;
    vector<Station> stations;
    int B = int(ceil(L + R));
    for (int z = mirror ? 0 : -int(R); z <= int(R); z++)
        for (int y = -B; y <= B; y++)
            for (int x = -B; x <= B; x++) {
                Point p{x, y, z};
                auto [j, s] = locate(p);
                if (j < 0 || s >= L)
                    continue;
                ids[p] = int(stations.size());
                int bin = s >= 3 * R && s < 8 * R ? 5 * j + int(s / R) - 3 : -1;
                stations.push_back({bin, s, j ? nx[j] : 1., ny[j], mirror && z ? 2 : 1});
            }
    int n = int(stations.size());
    vector<Cut> cuts;
    // For the planar Y geometry, optionally mirror populations across z=0.
    auto lookup = [&](Point p, int d) {
        if (mirror && p[2] < 0) {
            p[2] = -p[2];
            Point v = dirs[d];
            v[2] = -v[2];
            d = int(find(dirs, dirs + 19, v) - dirs);
        }
        auto it = ids.find(p);
        return it == ids.end() ? -1 : d * n + it->second;
    };
    vector<int> indices(n * 19);
    for (auto &[p, i] : ids)
        for (int d = 0; d < 19; d++) {
            Point q{p[0] - dirs[d][0], p[1] - dirs[d][1], p[2] - dirs[d][2]};
            int offset = lookup(q, d);
            int leg = locate(q).first;
            indices[d * n + i] = offset >= 0 ? offset : leg < 0 ? -1 : leg == 0 ? -2 : -3;
            // Impose a developed axial momentum profile at the inlet plane.
            // Evaluate it at the link midpoint to pair opposite diagonals.
            if (profile && offset < 0 && leg == 0) {
                double y = .5 * (p[1] + q[1]), z = .5 * (p[2] + q[2]);
                indices[d * n + i] = -4 - int(cuts.size());
                cuts.push_back({-1, float(2. * max(0., 1. - (y * y + z * z) / (R * R)))});
                continue;
            }
            if (!curved || leg >= 0)
                continue;
            // Linear Bouzidi interpolation at the cylinder union, retaining
            // halfway reflection where the second fluid site is unavailable.
            double lo = 0., hi = 1.;
            for (int k = 0; k < 26; ++k) {
                double t = .5 * (lo + hi);
                array<double, 3> z{};
                for (int l = 0; l < 3; ++l)
                    z[l] = p[l] - t * dirs[d][l];
                if (locate(z).first >= 0)
                    lo = t;
                else
                    hi = t;
            }
            int source = d * n + i;
            if (hi < .5) {
                source =
                    lookup(Point{2 * p[0] - q[0], 2 * p[1] - q[1], 2 * p[2] - q[2]}, d % 2 ? d + 1 : d - 1);
                if (source < 0)
                    continue;
            }
            indices[d * n + i] = -4 - int(cuts.size());
            cuts.push_back({source, float(hi < .5 ? 1. - 2. * hi : 1. - .5 / hi)});
        }
    Cut *wall = nullptr;
    if (!cuts.empty()) {
        check(cudaMalloc(&wall, cuts.size() * sizeof(Cut)));
        check(cudaMemcpy(wall, cuts.data(), cuts.size() * sizeof(Cut), cudaMemcpyHostToDevice));
    }
    int *src;
    float *a, *b;
    float4 *f;
    check(cudaMalloc(&src, indices.size() * sizeof(int)));
    check(cudaMemcpy(src, indices.data(), indices.size() * sizeof(int), cudaMemcpyHostToDevice));
    check(cudaMalloc(&a, n * 19 * sizeof(float)));
    check(cudaMalloc(&b, n * 19 * sizeof(float)));
    check(cudaMalloc(&f, n * sizeof(float4)));
    check(cudaMemset(f, 0, n * sizeof(float4)));
    check(cudaMemset(a, 0, n * 19 * sizeof(float)));
    vector<float4> h(n);
    for (int t = 1; t <= steps; t++) {
        step<<<(n + 127) / 128, 128>>>(a, b, src, n, float(dr * min(1., 10. * t / steps)),
                                       float(1. - 1. / (.5 + 3 * nu)), f, wall);
        swap(a, b);
        if (t % 1000 == 0)
            check(cudaDeviceSynchronize());
        if (t <= steps / 2 || t % (steps / 100))
            continue;
        check(cudaMemcpy(h.data(), f, n * sizeof(float4), cudaMemcpyDeviceToHost));
        Sample stats[15]{};
        double peak = 0;
        for (int i = 0; i < n; i++) {
            auto [j, s, x, y, copies] = stations[i];
            auto z = h[i];
            double ma = sqrt(3. * (z.x * z.x + z.y * z.y + z.z * z.z));
            if (!(ma < .35 && abs(z.w) < .1)) {
                fprintf(stderr, "unstable at %d\n", t);
                return 1;
            }
            peak = max(peak, ma);
            if (j < 0)
                continue;
            auto &m = stats[j];
            double u = x * z.x + y * z.y;
            m.count += copies;
            m.s += s * copies;
            m.u += u * copies;
            m.pressure += copies * z.w / 3.;
            m.q += copies * u * (1. + z.w);
        }
        for (int j = 0; j < 15; j++) {
            auto &m = stats[j];
            printf("%g,%g,%g,%g,%g,%.12g,%g,%d,%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g\n", deg[1], deg[2], rr[1],
                   rr[2], R, dr, nu, t, j / 5, j % 5, m.s / m.count, m.pressure / m.count, m.u / m.count,
                   m.q / R, peak);
        }
    }
    check(cudaFree(f));
    check(cudaFree(a));
    check(cudaFree(b));
    check(cudaFree(src));
    if (wall)
        check(cudaFree(wall));
}
