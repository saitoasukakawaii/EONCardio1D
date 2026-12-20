// Standalone steady D3Q19 BGK calculation in lattice units. No 1D solver inputs.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
using namespace std;
using Point = array<int, 3>;
using Pop = array<double, 19>;
constexpr Point c[] = {{0, 0, 0},  {1, 0, 0},   {-1, 0, 0},  {0, 1, 0},  {0, -1, 0}, {0, 0, 1},   {0, 0, -1},
                       {1, 1, 0},  {-1, -1, 0}, {1, -1, 0},  {-1, 1, 0}, {1, 0, 1},  {-1, 0, -1}, {1, 0, -1},
                       {-1, 0, 1}, {0, 1, 1},   {0, -1, -1}, {0, 1, -1}, {0, -1, 1}};
constexpr double w(int d) {
    return d == 0 ? 1. / 3 : d < 7 ? 1. / 18 : 1. / 36;
}
constexpr int opposite(int d) {
    return d == 0 ? 0 : (d % 2 ? d + 1 : d - 1);
}
struct Cell {
    array<int, 19> src;
    double nx, ny;
    int section = -1;
};
struct Section {
    double count = 0, dist = 0, p = 0, u = 0, flux = 0;
};
int main(int argc, char **argv) {
    if (argc != 6) {
        fprintf(stderr, "usage: y_branch angle_deg radius ratio drho steps\n");
        return 2;
    }
    double ang = atof(argv[1]), R = atof(argv[2]), ratio = atof(argv[3]), dr = atof(argv[4]);
    int steps = atoi(argv[5]);
    if (!(ang >= 30 && ang <= 90 && R >= 4 && R <= 32 && ratio >= .6 && ratio <= 1 && dr > 0 && dr < .04 &&
          steps >= 10))
        return 2;
    const double co = cos(ang * acos(-1.) / 180.), si = sin(ang * acos(-1.) / 180.), L = 9 * R;
    const double nu = .010, omega = 1. / (.5 + 3 * nu);
    auto ray = [&](Point p) {
        double x = p[0], y = p[1], z = p[2], s = x * co + abs(y) * si;
        if (x <= 0 && y * y + z * z < R * R)
            return 0;
        if (s >= 0 && pow(x * si - abs(y) * co, 2) + z * z < pow(ratio * R, 2))
            return y < 0 ? 1 : 2;
        return -1;
    };
    auto axial = [&](Point p, int leg) { return leg == 0 ? -p[0] : p[0] * co + abs(p[1]) * si; };
    map<Point, int> ids;
    vector<Cell> cells;
    array<Section, 15> base{};
    int bound = int(ceil(L + R));
    for (int x = -bound; x <= bound; x++)
        for (int y = -bound; y <= bound; y++)
            for (int z = -int(R); z <= int(R); z++) {
                Point p{x, y, z};
                int j = ray(p);
                double s = axial(p, j);
                if (j < 0 || s >= L)
                    continue;
                ids[p] = int(cells.size());
                Cell cell{};
                cell.nx = j ? co : 1;
                cell.ny = j == 1 ? -si : j == 2 ? si : 0.;
                if (s >= 3 * R && s < 8 * R) {
                    cell.section = j * 5 + int(s / R) - 3;
                    auto &b = base[cell.section];
                    b.count++;
                    b.dist += s;
                }
                cells.push_back(cell);
            }
    vector<Pop> a(cells.size()), b(a);
    for (auto &[p, i] : ids) {
        for (int d = 0; d < 19; d++) {
            Point q{p[0] - c[d][0], p[1] - c[d][1], p[2] - c[d][2]};
            auto k = ids.find(q);
            int j = ray(q);
            cells[i].src[d] = k != ids.end() ? k->second : j < 0 ? -1 : j == 0 ? -2 : -3;
            a[i][d] = w(d) * (1 + dr * .5);
        }
    }
    for (int t = 1; t <= steps; t++) {
        auto section = base;
        bool record = t == steps || t == steps * 9 / 10;
        double maxu2 = 0;
        for (size_t i = 0; i < cells.size(); i++) {
            const auto &k = cells[i];
            double rho = 0, x = 0, y = 0, z = 0;
            auto &f = b[i];
            // Halfway no slip; pressure anti-bounce-back with local velocity on open links.
            for (int d = 0; d < 19; d++) {
                int j = k.src[d];
                double g;
                if (j >= 0)
                    g = a[j][d];
                else if (j == -1)
                    g = a[i][opposite(d)];
                else {
                    double m = 0, u = 0, v = 0, h = 0;
                    for (int l = 0; l < 19; l++) {
                        auto r = a[i][l];
                        m += r;
                        u += r * c[l][0];
                        v += r * c[l][1];
                        h += r * c[l][2];
                    }
                    double dot = u * c[d][0] + v * c[d][1] + h * c[d][2];
                    g = 2 * w(d) * (j == -2 ? 1 + dr : 1) *
                            (1 + (4.5 * dot * dot - 1.5 * (u * u + v * v + h * h)) / (m * m)) -
                        a[i][opposite(d)];
                }
                f[d] = g;
                rho += g;
                x += c[d][0] * g;
                y += c[d][1] * g;
                z += c[d][2] * g;
            }
            x /= rho;
            y /= rho;
            z /= rho;
            double u2 = x * x + y * y + z * z;
            if (!(rho > .9 && rho < 1.1 && u2 < .02))
                return 1;
            if (record) {
                maxu2 = max(maxu2, u2);
                if (k.section >= 0) {
                    auto &h = section[k.section];
                    double u = x * k.nx + y * k.ny;
                    h.p += (rho - 1) / 3;
                    h.u += u;
                    h.flux += rho * u;
                }
            }
            for (int d = 0; d < 19; d++) {
                double v = x * c[d][0] + y * c[d][1] + z * c[d][2];
                f[d] += omega * (w(d) * rho * (1 + 3 * v + 4.5 * v * v - 1.5 * u2) - f[d]);
            }
        }
        a.swap(b);
        if (record)
            for (int j = 0; j < 15; j++) {
                auto &h = section[j];
                printf("%g,%g,%g,%g,%g,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g\n", ang, R, ratio, dr, nu, t,
                       j / 5, j % 5, h.dist / h.count, h.p / h.count, h.u / h.count, h.flux / R,
                       sqrt(3 * maxu2));
            }
    }
}
