#include "FciDavidson.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ensemble {
Roots Field::davidson(int nroots, double tol, const Mat &guess) const {
  const int dim = diagonal.size();
  const int capacity = std::min(dim, std::max(40, 8 * nroots));
  Mat basis(dim, 0), products(dim, 0);
  basis.values.reserve(size_t(dim) * capacity);
  products.values.reserve(size_t(dim) * capacity);
  auto append = [&](Vec v) {
    if (basis.cols == capacity)
      return;
    for (int pass = 0; pass < 2; ++pass)
      projectOut(basis, v);
    const double length = norm(v);
    if (length > 1e-14)
      basis.append(scaled(std::move(v), 1. / length));
  };

  for (int i = 0; i < guess.cols; ++i)
    append(guess.column(i));
  std::vector<int> order(dim);
  std::iota(order.begin(), order.end(), 0);
  std::partial_sort(order.begin(), order.begin() + nroots, order.end(),
                    [&](int a, int b) { return diagonal[a] < diagonal[b]; });
  for (int i = 0; i < nroots; ++i) {
    Vec unit(dim);
    unit[order[i]] = 1.;
    append(std::move(unit));
  }

  // Do not stay in a previous symmetry sector at a level crossing. Seed
  // independent directions for all roots, including exact multiplicities.
  std::mt19937 rng(1729);
  std::uniform_real_distribution<double> sample(-1., 1.);
  for (int j = 0; j < nroots && basis.cols < dim; ++j) {
    Vec v(dim);
    for (int i = 0; i < dim; ++i)
      v[i] = sample(rng);
    append(v);
  }

  Roots r;
  int refreshes = 0;
  for (int it = 0; it < 512; ++it) {
    while (products.cols < basis.cols)
      products.append(apply(basis.column(products.cols)));
    Spectrum eig(product(basis, products, 'T'));
    Mat y = eig.u.first(nroots);
    r.e.assign(eig.e.begin(), eig.e.begin() + nroots);
    r.u = product(basis, y);
    Mat residual = product(products, y);
    Vec lengths(nroots);
    for (int i = 0; i < nroots; ++i) {
      for (int j = 0; j < dim; ++j)
        residual(j, i) -= r.e[i] * r.u(j, i);
      lengths[i] = norm(residual.column(i));
    }
    if (!finite(lengths))
      throw std::runtime_error("Nonfinite Davidson residual");
    if (refreshes && maxabs(lengths) <= tol) {
      // After a recovery, check the Ritz vectors against fresh H applications.
      for (int i = 0; i < nroots; ++i) {
        Vec v = r.u.column(i);
        Vec hv = apply(v);
        add(hv, v, -r.e[i]);
        residual.setColumn(i, hv);
        lengths[i] = norm(hv);
      }
      if (!finite(lengths))
        throw std::runtime_error("Nonfinite refreshed Davidson residual");
    }
    if (maxabs(lengths) <= tol)
      return r;
    if (basis.cols == dim)
      throw std::runtime_error("CI residual exceeds requested accuracy");

    if (basis.cols + nroots > capacity) {
      // Thick restart. Transform H*V with V rather than applying H again.
      Mat rotation = eig.u.first(std::min(basis.cols, 2 * nroots));
      basis = product(basis, rotation);
      products = product(products, rotation);
    }
    for (int i = 0; i < nroots; ++i) {
      if (lengths[i] <= tol)
        continue;
      const int old = basis.cols;
      Vec v = residual.column(i);
      for (int j = 0; j < dim; ++j)
        v[j] /= std::max(1e-4, diagonal[j] - r.e[i]);
      append(std::move(v));
      if (basis.cols == old)
        append(residual.column(i));
    }
    if (basis.cols != products.cols)
      continue;

    // Neither preconditioned nor raw residuals supplied a new direction.
    // Reorthogonalize the Ritz vectors and recompute H*V from scratch.
    if (refreshes == 2)
      throw std::runtime_error("CI Davidson subspace stagnated");
    ++refreshes;
    basis = Mat(dim, 0);
    products = Mat(dim, 0);
    for (int i = 0; i < nroots; ++i)
      append(r.u.column(i));
    if (basis.cols != nroots)
      throw std::runtime_error("Rank loss in Davidson refresh");
    Vec seed(dim);
    for (double &x : seed)
      x = sample(rng);
    append(std::move(seed));
  }
  throw std::runtime_error("CI Davidson did not converge");
}

Roots Field::ground(double gap, Mat &guess) const {
  const int dim = diagonal.size();
  const double tol = std::min(2e-13, gap * 0.01);
  int requested = std::min(dim, std::max(2, int(guess.cols)));
  for (;;) {
    Roots r = davidson(requested, tol, guess);
    r.count =
        std::upper_bound(r.e.begin(), r.e.end(), r.e[0] + gap) - r.e.begin();
    // Require a converged root beyond the window unless the entire
    // CI sector is included. Never truncate a ground-state cluster.
    // Include nearby *excited* Ritz vectors as a deflation space too.
    // This preconditioning threshold does not affect the ensemble rank.
    if (requested == dim || (r.count < requested &&
                             r.e[requested - 1] - r.e[r.count - 1] >= 1e-4)) {
      guess = r.u.first(std::min(dim, r.count + 1));
      return r;
    }
    guess = r.u;
    requested = std::min(dim, 2 * requested);
  }
}

// Solve Q(H-E_a)Q x = Q rhs by preconditioned CG. Remove the entire
// multiplet, not just root a. Resolve the known excited states explicitly
// so that near crossings do not spoil the conditioning of the CG solve.
Vec Field::response(const Roots &states, int root, const Vec &rhs) const {
  const double e = states.e[root];
  const Mat &low = states.u;
  Vec resolved(rhs.size());
  for (int j = states.count; j < low.cols; ++j) {
    Vec excited = low.column(j);
    add(resolved, excited, dot(excited, rhs) / (states.e[j] - e));
  }
  auto project = [&](Vec v) {
    projectOut(low, v);
    return v;
  };
  Vec inv = diagonal;
  for (double &x : inv)
    x = 1. / std::max(1e-4, x - e);
  const Vec b = project(rhs);
  Vec x(b.size()), r = b, direction;
  const double tol = 1e-11 * std::max(1., norm(b));
  double previous = 0;
  for (int it = 0; it < 1024; ++it) {
    if (norm(r) <= tol) {
      if (!it)
        return resolved;
      // Check the actual projected residual, not only the recurrence.
      r = project(sum(sum(b, apply(x), -1.), x, e));
      if (norm(r) <= tol)
        return sum(resolved, project(x));
      previous = 0;
    }
    Vec z = r;
    for (size_t j = 0; j < z.size(); ++j)
      z[j] *= inv[j];
    projectOut(low, z);
    double rz = dot(r, z);
    if (previous == 0)
      direction = z;
    else
      direction = sum(z, direction, rz / previous);
    Vec image = project(sum(apply(direction), direction, -e));
    double curvature = dot(direction, image);
    if (!(curvature > 0 && rz > 0))
      throw std::runtime_error("Indefinite projected CI response");
    add(x, direction, rz / curvature);
    add(r, image, -rz / curvature);
    previous = rz;
  }
  throw std::runtime_error("Projected CI response did not converge");
}
} // namespace ensemble
