#include "FciDavidson.h"
#include "libfci.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>

// Two orthogonal low-energy manifolds and a known reduced resolvent.
static bool crossing() {
  using namespace ensemble;
  const int n = 96;
  std::mt19937 rng(14);
  std::normal_distribution<double> normal;
  // Random plane rotations give a dense orthogonal basis without a QR
  // dependency.
  Mat u = Mat::identity(n);
  for (int j = 0; j < n; ++j)
    for (int k = 0; k < j; ++k) {
      double angle = normal(rng), c = std::cos(angle), s = std::sin(angle);
      for (int i = 0; i < n; ++i) {
        double x = u(i, j), y = u(i, k);
        u(i, j) = c * x - s * y;
        u(i, k) = s * x + c * y;
      }
    }
  Vec e(n), b(n);
  for (int i = 0; i < n; ++i) {
    e[i] = 4. * i / (n - 1);
    b[i] = -1. + 2. * i / (n - 1);
  }
  e[1] = 0;
  e[2] = 3e-7;
  Mat guess;
  for (int step = 0; step < 2; ++step) {
    // At the second field an orthogonal, formerly excited pair becomes lowest.
    if (step)
      for (int i = 0; i < 3; ++i)
        std::swap_ranges(u.col(i), u.col(i) + n, u.col(n - 3 + i));
    Mat h(n, n);
    Vec diagonal(n);
    for (int j = 0; j < n; ++j) {
      for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
          h(i, j) += u(i, k) * e[k] * u(j, k);
      diagonal[j] = h(j, j);
    }
    Field field{diagonal, [&](const Vec &v) { return multiply(h, v); }};
    Roots s = field.ground(1e-10, guess);
    if (s.count != 2 || s.e.size() < 4)
      return false;
    Mat l = s.u.first(2), g = u.first(2);
    double dp = norm(sum(product(g, g, 'N', 'T').values,
                         product(l, l, 'N', 'T').values, -1.));
    double dr = 0;
    for (int i = 0; i < s.u.cols; ++i) {
      Vec v = s.u.column(i);
      dr = std::max(dr, norm(sum(multiply(h, v), v, -s.e[i])));
    }
    Vec exact(n);
    for (int i = 2; i < n; ++i) {
      Vec v = u.column(i);
      add(exact, v, dot(v, b) / e[i]);
    }
    Vec actual = field.response(s, 0, b);
    double err = norm(sum(actual, exact, -1.)) / norm(exact);
    if (!(dr < 2e-13 && dp < 1e-6 && err < 1e-6))
      return false;
  }
  return true;
}

// Two-site Hubbard dimer with hopping -1/2, on-site repulsion 1 and
// a 0.25 orbital shift. The ground energy and bond order are analytic.
static bool dimer() {
  double eri[16] = {};
  eri[0] = eri[15] = 1.;
  const double h[] = {0.25, -0.5, -0.5, 0.25};
  const double bond = 2. / std::sqrt(5.);
  double p[] = {1., bond, bond, 1.};
  char error[512] = {};
  libfci_ensemble *ctx = nullptr;
  if (libfci_ensemble_create(&ctx, 2, 2, eri, 1e-10, error, sizeof error))
    return false;
  std::unique_ptr<libfci_ensemble, decltype(&libfci_ensemble_destroy)> owner(
      ctx, libfci_ensemble_destroy);
  for (int step = 0; step < 2; ++step) {
    double energy, residual, width, out[4];
    int verified, rank;
    const double *weights = nullptr;
    if (libfci_ensemble_step(ctx, h, p, -3., 1e-10, 1e-10, &energy, out,
                             &verified, &residual, &rank, &width, &weights,
                             error, sizeof error))
      return false;
    if (verified != step || rank != 1 || residual > 1e-12 ||
        std::abs(energy - (1. - std::sqrt(5.) / 2)) > 1e-12)
      return false;
    for (int i = 0; i < 4; ++i)
      if (std::abs(out[i] - p[i]) > 1e-12)
        return false;
  }
  return true;
}

// Three electrons, one doubly occupied site and a coherent mixture on
// the other two. Only the alpha density has fractional occupations.
static bool spinCrossing(bool restricted, bool near = false) {
  double eri[3 * 81] = {}, p[18] = {}, target[18] = {};
  p[0] = p[4] = p[9] = target[0] = target[9] = 1.;
  target[4] = .65;
  target[8] = .35;
  target[5] = target[7] = .20;
  // Start close in density, but outside the ground-state energy window.
  // Half the initial model slope keeps the first rebuilt field split.
  if (near) {
    std::copy_n(target, 18, p);
    p[4] += 3e-8;
    p[8] -= 3e-8;
  }
  if (restricted)
    eri[0] = .1;
  else {
    eri[81 + 4] = .08;
    eri[81 + 8] = .04;
  }
  char error[512] = {};
  libfci_ensemble *ctx = nullptr;
  if (libfci_ensemble_create_blocks(&ctx, 2, restricted, 3, 3, 1, eri, 1e-10,
                                    error, sizeof error))
    return false;
  std::unique_ptr<libfci_ensemble, decltype(&libfci_ensemble_destroy)> owner(
      ctx, libfci_ensemble_destroy);
  for (int step = 0; step < 16; ++step) {
    double h[18], out[18], energy, residual, width;
    for (int i = 0; i < 18; ++i)
      h[i] = (near ? .0175 : .035) * (p[i] - target[i]);
    h[0] -= 1.;
    h[9] -= 1.;
    h[4] -= eri[81 + 4];
    h[8] -= eri[81 + 8];
    int verified, rank;
    const double *weights = nullptr;
    if (libfci_ensemble_step(ctx, h, p, 0., 1e-8, 1e-7, &energy, out, &verified,
                             &residual, &rank, &width, &weights, error,
                             sizeof error))
      return false;
    if (near && step < 2) {
      if (verified || rank != 1 || weights || residual <= 1e-7)
        return false;
      for (int i = 0; i < 18; ++i)
        if (std::abs(out[i] - p[i]) > 1e-7)
          return false;
    }
    if (verified) {
      for (int i = 0; i < 18; ++i)
        if (std::abs(out[i] - target[i]) > 1e-7)
          return false;
      return rank == 2 && weights && std::abs(weights[0] - .25) < 1e-7 &&
             std::abs(weights[1] - .75) < 1e-7 && residual <= 1e-7 &&
             width <= 1e-10 && std::abs(energy + 2. - eri[0]) < 1e-8;
    }
    std::copy(out, out + 18, p);
  }
  return false;
}

// A large on-site repulsion leaves three singly occupied sites. A beta
// field on site 0 gives -1 at fixed Ms, but -2/3 in the doublet sector
// because the quartet accounts for 1/3 of the localized determinant.
static bool doublet() {
  double eri[81] = {}, h[18] = {}, p[18] = {};
  eri[0] = eri[40] = eri[80] = 10.;
  h[9] = -1.;
  p[9] = 2. / 3.;
  p[13] = p[17] = 1. / 6.;
  for (int i : {0, 4, 8})
    p[i] = 1. - p[9 + i];
  char error[512] = {};
  libfci_ensemble *ctx = nullptr;
  if (libfci_ensemble_create_blocks(&ctx, 2, 1, 3, 3, 1, eri, 1e-10, error,
                                    sizeof error))
    return false;
  std::unique_ptr<libfci_ensemble, decltype(&libfci_ensemble_destroy)> owner(
      ctx, libfci_ensemble_destroy);
  for (int step = 0; step < 2; ++step) {
    double energy, residual, width, out[18];
    int verified, rank;
    const double *weights = nullptr;
    if (libfci_ensemble_step(ctx, h, p, 0., 1e-9, 1e-9, &energy, out, &verified,
                             &residual, &rank, &width, &weights, error,
                             sizeof error) ||
        verified != step || rank != 1 || std::abs(energy + 2. / 3.) > 1e-11)
      return false;
    for (int i = 0; i < 18; ++i)
      if (std::abs(out[i] - p[i]) > 1e-10)
        return false;
  }
  return true;
}

int main() {
  if (!spinCrossing(false) || !spinCrossing(true) || !doublet() ||
      !spinCrossing(false, true) || !spinCrossing(true, true)) {
    std::fprintf(stderr,
                 "Incorrect spin-resolved ensemble or spin projection\n");
    return 1;
  }
  if (!crossing()) {
    std::fprintf(stderr, "Incorrect ground projector or response\n");
    return 1;
  }
  if (!dimer())
    return 1;
  // At self-consistency the lowest two orbitals are degenerate. The
  // off-diagonal density requires coherences in the canonical basis.
  double eri[81] = {}, p[9] = {2}, h[9], out[9];
  const double target[] = {1.24, 0.18, 0, 0.18, 0.76, 0, 0, 0, 0};
  char error[512] = {};
  libfci_ensemble *ctx = nullptr;
  if (!libfci_ensemble_create(&ctx, 3, 3, eri, 1e-10, error, sizeof error))
    return 1;
  // FCI(18,18) exceeds 32-bit determinant addressing.
  if (!libfci_ensemble_create(&ctx, 18, 18, eri, 1e-10, error, sizeof error))
    return 1;
  if (libfci_ensemble_create(&ctx, 3, 2, eri, 1e-10, error, sizeof error))
    return 1;
  std::unique_ptr<libfci_ensemble, decltype(&libfci_ensemble_destroy)> owner(
      ctx, libfci_ensemble_destroy);
  for (int step = 0; step < 16; ++step) {
    for (int i = 0; i < 9; ++i)
      h[i] = 0.035 * (p[i] - target[i]);
    h[8] += 0.7;
    double energy, residual, width;
    const double *weights = nullptr;
    int verified, rank;
    if (libfci_ensemble_step(ctx, h, p, 0., 1e-7, 1e-6, &energy, out, &verified,
                             &residual, &rank, &width, &weights, error,
                             sizeof error)) {
      std::fprintf(stderr, "%s\n", error);
      return 1;
    }
    if (verified) {
      if (!step || rank != 3 || !weights || width > 1e-10 || residual > 1e-6 ||
          std::abs(energy) > 1e-8)
        return 1;
      for (int i = 0; i < 9; ++i)
        if (std::abs(out[i] - target[i]) > 1e-7)
          return 1;
      for (int i = 0; i < 3; ++i)
        if (std::abs(weights[i] - (1. / 3. + 0.15 * (i - 1))) > 1e-7)
          return 1;
      return 0;
    }
    if (weights || std::abs(out[0] + out[4] + out[8] - 2) > 1e-10)
      return 1;
    std::copy(out, out + 9, p);
  }
  return 1;
}
