#include "FciDavidson.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

namespace ensemble {
Roots Field::davidson(int nroots, double tol, const Mat &guess) const {
  const int dim = diagonal.size();
  const int capacity = std::min(dim, std::max(40, 8 * nroots));
  Mat basis(dim, capacity), products(dim, capacity);
  int used = 0, computed = 0;
  auto append = [&](Vec v) {
    if (used == capacity)
      return;
    auto b = basis.leftCols(used);
    for (int pass = 0; pass < 2; ++pass) {
      Vec overlaps = b.transpose() * v;
      v.noalias() -= b * overlaps;
    }
    const double norm = v.norm();
    if (norm > 1e-14)
      basis.col(used++) = v / norm;
  };

  for (int i = 0; i < guess.cols(); ++i)
    append(guess.col(i));
  std::vector<int> order(dim);
  std::iota(order.begin(), order.end(), 0);
  std::partial_sort(order.begin(), order.begin() + nroots, order.end(),
                    [&](int a, int b) { return diagonal[a] < diagonal[b]; });
  for (int i = 0; i < nroots; ++i)
    append(Vec::Unit(dim, order[i]));

  // Do not stay in a previous symmetry sector at a level crossing. Seed
  // independent directions for all roots, including exact multiplicities.
  std::mt19937 rng(1729);
  std::uniform_real_distribution<double> sample(-1., 1.);
  for (int j = 0; j < nroots && used < dim; ++j) {
    Vec v(dim);
    for (int i = 0; i < dim; ++i)
      v[i] = sample(rng);
    append(v);
  }

  Roots r;
  for (int it = 0; it < 512; ++it) {
    for (; computed < used; ++computed)
      products.col(computed) = apply(basis.col(computed));
    Mat small = basis.leftCols(used).transpose() * products.leftCols(used);
    Eigen::SelfAdjointEigenSolver<Mat> eig(small);
    if (eig.info() != Eigen::Success)
      throw std::runtime_error("Davidson subspace diagonalization failed");
    auto y = eig.eigenvectors().leftCols(nroots);
    r.e = eig.eigenvalues().head(nroots);
    r.u = basis.leftCols(used) * y;
    Mat hu = products.leftCols(used) * y;
    Mat residual = hu - r.u * r.e.asDiagonal();
    if (!residual.allFinite())
      throw std::runtime_error("Nonfinite Davidson residual");
    if (residual.colwise().norm().maxCoeff() <= tol)
      return r;
    if (used == dim)
      throw std::runtime_error("CI residual exceeds requested accuracy");

    if (used + nroots > capacity) {
      // Thick restart. Transform H*V with V rather than applying H again.
      const int keep = std::min(used, 2 * nroots);
      auto rotation = eig.eigenvectors().leftCols(keep);
      basis.leftCols(keep) = (basis.leftCols(used) * rotation).eval();
      products.leftCols(keep) = (products.leftCols(used) * rotation).eval();
      computed = used = keep;
    }
    for (int i = 0; i < nroots; ++i) {
      Vec v = residual.col(i);
      if (v.norm() <= tol)
        continue;
      const int old = used;
      append(v.array() / (diagonal.array() - r.e[i]).max(1e-4));
      if (used == old)
        append(v);
    }
    if (used == computed)
      throw std::runtime_error("CI Davidson subspace stagnated");
  }
  throw std::runtime_error("CI Davidson did not converge");
}

Roots Field::ground(double gap, Mat &guess) const {
  const int dim = diagonal.size();
  const double tol = std::min(2e-13, gap * 0.01);
  int requested = std::min(dim, std::max(2, int(guess.cols())));
  for (;;) {
    Roots r = davidson(requested, tol, guess);
    r.count = (r.e.array() <= r.e[0] + gap).count();
    // Require a converged root beyond the window unless the entire
    // CI sector is included. Never truncate a ground-state cluster.
    // Include nearby *excited* Ritz vectors as a deflation space too.
    // This preconditioning threshold does not affect the ensemble rank.
    if (requested == dim || (r.count < requested &&
                             r.e[requested - 1] - r.e[r.count - 1] >= 1e-4)) {
      guess = r.u.leftCols(std::min(dim, r.count + 1));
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
  Vec resolved = Vec::Zero(rhs.size());
  for (int j = states.count; j < low.cols(); ++j)
    resolved += low.col(j) * (low.col(j).dot(rhs) / (states.e[j] - e));
  auto project = [&](Vec v) -> Vec {
    Vec overlap = low.transpose() * v;
    v.noalias() -= low * overlap;
    return v;
  };
  const Vec inv = (diagonal.array() - e).max(1e-4).inverse();
  const Vec b = project(rhs);
  Vec x = Vec::Zero(b.size()), r = b, direction;
  const double tol = 1e-11 * std::max(1., b.norm());
  double previous = 0;
  for (int it = 0; it < 1024; ++it) {
    if (r.norm() <= tol) {
      if (!it)
        return resolved;
      // Check the actual projected residual, not only the recurrence.
      r = project(b - apply(x) + e * x);
      if (r.norm() <= tol)
        return resolved + project(x);
      previous = 0;
    }
    Vec z = project(inv.cwiseProduct(r));
    double rz = r.dot(z);
    if (previous == 0)
      direction = z;
    else
      direction = z + (rz / previous) * direction;
    Vec image = project(apply(direction) - e * direction);
    double curvature = direction.dot(image);
    if (!(curvature > 0 && rz > 0))
      throw std::runtime_error("Indefinite projected CI response");
    x += (rz / curvature) * direction;
    r -= (rz / curvature) * image;
    previous = rz;
  }
  throw std::runtime_error("Projected CI response did not converge");
}
} // namespace ensemble
