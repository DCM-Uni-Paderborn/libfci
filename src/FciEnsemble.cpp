// Spin-adapted, zero-temperature self-consistent ensembles.
#include "CxAlgebra.h"
#include "Fci.h"
#include "FciDavidson.h"
#include "libfci.h"
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace ensemble;
namespace {

void require(bool ok, const char *why) {
  if (!ok)
    throw std::runtime_error(why);
}

// All matrix products below use ordinary Frobenius coordinates. The sqrt(2)
// factor counts both off-diagonal entries of a real symmetric orbital matrix.
int pairIndex(int i, int j) {
  if (i < j)
    std::swap(i, j);
  return i * (i + 1) / 2 + j;
}
double factor(int i, int j) { return i == j ? 1.0 : std::sqrt(2.0); }

// Spin blocks are concatenated horizontally, in column-major order.
Vec pack(const Mat &a) {
  const int n = a.rows, pairs = n * (n + 1) / 2, spins = a.cols / n;
  Vec out(spins * pairs);
  for (int s = 0; s < spins; ++s)
    for (int i = 0; i < n; ++i)
      for (int j = 0; j <= i; ++j)
        out[s * pairs + pairIndex(i, j)] = factor(i, j) * a(i, s * n + j);
  return out;
}

Mat unpack(const Vec &v, int n) {
  const int pairs = n * (n + 1) / 2, spins = v.size() / pairs;
  Mat out(n, n * spins);
  for (int s = 0; s < spins; ++s)
    for (int i = 0; i < n; ++i)
      for (int j = 0; j <= i; ++j)
        out(i, s * n + j) = out(j, s * n + i) =
            v[s * pairs + pairIndex(i, j)] / factor(i, j);
  return out;
}

Vec simplex(const Vec &x, double total, double ceiling) {
  const auto bounds = std::minmax_element(x.begin(), x.end());
  double lo = -*bounds.second, hi = ceiling - *bounds.first;
  auto clipped = [&](double y) { return std::min(ceiling, std::max(0., y)); };
  for (int k = 0; k < 64; ++k) {
    double mid = (lo + hi) / 2, trace = 0;
    for (double v : x)
      trace += clipped(v + mid);
    if (trace < total)
      lo = mid;
    else
      hi = mid;
  }
  Vec out = x;
  for (double &v : out)
    v = clipped(v + (lo + hi) / 2);
  return out;
}

void symmetrize(Mat &a) {
  for (int i = 0; i < a.rows; ++i)
    for (int j = 0; j < i; ++j)
      a(i, j) = a(j, i) = 0.5 * (a(i, j) + a(j, i));
}

Mat project(Mat a, double total, double ceiling) {
  symmetrize(a);
  Spectrum s(std::move(a));
  Vec occ = simplex(s.e, total, ceiling);
  Mat scaled = s.u;
  for (int j = 0; j < scaled.cols; ++j)
    ct::Scale(scaled.col(j), occ[j], scaled.rows);
  return product(scaled, s.u, 'N', 'T');
}

// All orbital patterns with the same number of open shells share a single
// sparse CSF expansion. Only the determinant addresses vary between patterns.
struct SpinTransform {
  struct Entry {
    int det, csf;
    double value;
  };
  struct Sector {
    int nd, nc;
    std::vector<Entry> entries;
    std::vector<int> rows;
  };
  std::vector<Sector> sectors;
  int dim = 0;

  template <class F> void forEach(const F &f) const {
    if (sectors.empty()) {
      // UKS uses the determinant basis directly.
      for (int i = 0; i < dim; ++i)
        f(i, i, 1.);
      return;
    }
    int col = 0;
    for (const auto &s : sectors)
      for (size_t start = 0; start < s.rows.size(); start += s.nd) {
        for (const auto &e : s.entries)
          f(s.rows[start + e.det], col + e.csf, e.value);
        col += s.nc;
      }
  }

  void expand(const Vec &v, double *out, size_t n) const {
    if (sectors.empty()) {
      std::copy(v.begin(), v.end(), out);
      return;
    }
    std::fill_n(out, n, 0.);
    forEach([&](int i, int j, double c) { out[i] += c * v[j]; });
  }

  Vec reduce(const double *v) const {
    if (sectors.empty())
      return Vec(v, v + dim);
    Vec out(dim);
    forEach([&](int i, int j, double c) { out[j] += c * v[i]; });
    return out;
  }
};

// Assemble CSFs for S = Ms with the same determinant ordering and fermion
// phases as FFciVector::ProjectSpin. Closed shells need just one coefficient.
SpinTransform spinAdapted(const FFciVector &ci, FMemoryStack &mem) {
  const auto &adr = ci.AdrA;
  const uint ms2 = ci.nSpin();
  const int ns = adr.nStr();
  SpinTransform q;
  for (uint closed = 0; closed <= ci.nElecB; ++closed) {
    uint open = ci.nElec() - 2 * closed;
    if (open + closed > adr.nOrb())
      continue;
    void *base = mem.Alloc(0);
    uint nd = 1, nc = 1;
    double one = 1, *c = &one;
    FOrbPat empty = 0, *alpha = &empty;
    if (open)
      MakeCsfExpansion(c, alpha, nd, nc, ms2, ms2, open, true, mem);
    SpinTransform::Sector sector{int(nd), int(nc), {}, {}};
    for (uint j = 0; j < nc; ++j)
      for (uint k = 0; k < nd; ++k)
        if (c[k + nd * j] != 0)
          sector.entries.push_back({int(k), int(j), c[k + nd * j]});
    FOrbPat *ob, *oe, *cb, *ce;
    ListBitPatterns(ob, oe, open, adr.nOrb(), mem);
    ListBitPatterns(cb, ce, closed, adr.nOrb(), mem);
    for (auto o = ob; o != oe; ++o)
      for (auto b = cb; b != ce; ++b) {
        if (*o & *b)
          continue;
        for (uint k = 0; k < nd; ++k) {
          FOrbPat a = 0, bits = *o;
          for (uint i = 0; bits; ++i, bits &= bits - 1)
            if (alpha[k] & (FOrbPat(1) << i))
              a |= bits & -bits;
          int row = adr(*b | a) + ns * ci.AdrB(*b | (*o ^ a));
          sector.rows.push_back(row);
        }
        q.dim += nc;
      }
    q.sectors.push_back(std::move(sector));
    mem.Free(base);
  }
  return q;
}

struct Hamiltonian {
  int n, spins, pairs, d;
  bool unrestricted;
  Vec id, baseDiagonal;
  Mat occupation;
  SpinTransform q;
  FFciVector left, right;
  FMemoryStack2 mem;
  FInt2eData two[3];
  TArray<double> core[2];
  Mat guess;

  Hamiltonian(int n, int ne, int ms2, int spins, bool unrestricted,
              const double *eri)
      : n(n), spins(spins), pairs(n * (n + 1) / 2), d(spins * pairs),
        unrestricted(unrestricted), id(pack(Mat::identity(n))),
        left(ne, n, ms2, spins == 1), right(ne, n, ms2, spins == 1),
        mem(std::max<size_t>(64 * size_t(left.nData()),
                             size_t(omp_get_max_threads()) *
                                 ((1 << 20) + 32 * d * 1024))) {
    const int ns = left.nStrA;
    if (unrestricted) {
      q.dim = left.nData();
    } else {
      q = spinAdapted(left, mem);
      // Remove the higher-spin multiplets also present at Ms + 1.
      size_t dim = left.nData();
      if (left.nElecB > 0 && left.nElecA < left.nOrb)
        dim -= binomial_coefficient(n, left.nElecA + 1) *
               binomial_coefficient(n, left.nElecB - 1);
      require(dim > 0 && size_t(q.dim) == dim,
              "Inconsistent spin-adapted dimension");
    }
    PrepareEnsembleIntegrals(eri, unrestricted, left, two, core);
    baseDiagonal.resize(q.dim);
    occupation = Mat(q.dim, spins * n);
    q.forEach([&](int row, int j, double c) {
      FOrbPat a = left.AdrA.MakePattern(row % ns);
      FOrbPat b = left.AdrB.MakePattern(row / ns);
      double weight = c * c;
      baseDiagonal[j] += weight * left.pData[row];
      for (int i = 0; i < n; ++i) {
        occupation(j, i) += weight * ((a >> i) & 1);
        occupation(j, (spins - 1) * n + i) += weight * ((b >> i) & 1);
      }
    });
    require(finite(baseDiagonal), "Nonfinite two-electron diagonal");
  }

  int electrons(int spin) const {
    return spins == 1 ? left.nElec() : (spin ? left.nElecB : left.nElecA);
  }

  // Identity shifts are independent for the two fixed particle numbers.
  Vec centered(Vec v) const {
    for (int i = 0; i < spins; ++i) {
      double *block = v.data() + i * pairs;
      ct::Add(block, id.data(), -ct::Dot(id.data(), block, pairs) / n, pairs);
    }
    return v;
  }

  double shift(const Mat &h) const {
    double sum = 0;
    for (int i = 0; i < spins; ++i)
      for (int j = 0; j < n; ++j)
        sum += electrons(i) * h(j, i * n + j) / n;
    return sum;
  }

  Mat projectDensity(Mat p) const {
    for (int i = 0; i < spins; ++i) {
      double *block = p.col(i * n);
      Mat part = project(Mat(n, n, block), electrons(i), 2 / spins);
      std::copy(part.values.begin(), part.values.end(), block);
    }
    return p;
  }

  Mat uniform() const {
    Mat p(n, n * spins);
    for (int i = 0; i < spins; ++i)
      for (int j = 0; j < n; ++j)
        p(j, i * n + j) = double(electrons(i)) / n;
    return p;
  }

  void checkDensity(const Mat &p) const {
    require(finite(p.values), "Nonfinite ensemble density");
    for (int i = 0; i < spins; ++i) {
      Spectrum occ(Mat(n, n, p.col(i * n)));
      double trace = 0;
      for (int j = 0; j < n; ++j)
        trace += p(j, i * n + j);
      require(std::abs(trace - electrons(i)) < 1e-8 && occ.e.front() >= -1e-9 &&
                  occ.e.back() <= 2 / spins + 1e-9,
              "Invalid electron number or occupation in ensemble density");
    }
  }

  Vec apply(const Mat &one, const Vec &v, bool withTwo) {
    q.expand(v, left.pData, left.nData());
    right.Clear();
    if (withTwo) {
      // CG directions shrink with the residual. Absolute block screening
      // would make the operator nonlinear and can even change its sign.
      FHamiltonianTerm2e op(n, &two[0][0], unrestricted ? &two[2][0] : nullptr,
                            unrestricted ? &two[1][0] : nullptr);
      op.BlockThreshold = 0.;
      op.Contract(right, left, 1., mem);
    }
    FHamiltonianTerm1e(n, one.values.data(),
                       spins == 2 ? one.values.data() + n * n : nullptr)
        .Contract(right, left, 1., mem);
    return q.reduce(right.pData);
  }

  ensemble::Field field(const Vec &h) {
    Mat one = unpack(h, n);
    Vec diagonal = baseDiagonal, occField(spins * n);
    for (int i = 0; i < spins; ++i) {
      for (int j = 0; j < n; ++j)
        occField[i * n + j] = one(j, i * n + j);
      ct::Add(one.col(i * n), &core[unrestricted ? i : 0][0], 1., n * n);
    }
    add(diagonal, multiply(occupation, occField));
    return {diagonal,
            [this, one](const Vec &v) { return apply(one, v, true); }};
  }

  Vec transition(const Vec &a, const Vec &b) {
    q.expand(a, left.pData, left.nData());
    q.expand(b, right.pData, right.nData());
    Mat p(n, n * spins);
    Make1Rdms(p.values.data(), spins == 2 ? p.values.data() + n * n : nullptr,
              n, left, right, mem);
    for (int i = 0; i < spins; ++i)
      for (int j = 0; j < n; ++j)
        for (int k = 0; k < j; ++k) {
          double &x = p(j, i * n + k), &y = p(k, i * n + j);
          x = y = 0.5 * (x + y);
        }
    return pack(p);
  }

  Vec density(const Mat &u, const Mat &w) {
    Vec p(d);
    for (int i = 0; i < u.cols; ++i)
      add(p, transition(u.column(i), multiply(u, w.column(i))));
    return p;
  }
};

// Minimize the convex dual for the local field h + K (P' - P). A single
// lowest eigenvector provides a subgradient even at a crossing. BFGS only
// seeds the following constrained solve; it never certifies convergence.
Vec dual(Hamiltonian &ham, const Mat &kernel, const Vec &p, const Vec &h) {
  Mat L = kernel;
  FORTINT info;
  DPOTRF('L', L.rows, L.values.data(), L.rows, &info);
  require(!info, "Indefinite embedding kernel");
  for (int j = 0; j < L.cols; ++j)
    std::fill_n(L.col(j), j, 0.);
  Mat seed = ham.guess;
  auto objective = [&](const Vec &x, Vec &g) {
    Vec v = multiply(L, x);
    auto s = ham.field(sum(h, v)).davidson(std::min(2, ham.q.dim), 2e-12, seed);
    seed = s.u;
    Vec ground = s.u.column(0);
    Vec q = ham.transition(ground, ground);
    g = sum(x, multiply(L, sum(p, q, -1.), 'T'));
    return 0.5 * dot(x, x) + dot(p, v) - s.e[0];
  };
  Vec x(p.size()), g;
  Mat inv = Mat::identity(p.size());
  double value = objective(x, g);
  for (int it = 0; it < 100 && maxabs(g) > 1e-10; ++it) {
    Vec step = scaled(multiply(inv, g), -1.), g1;
    // The dual is 1-strongly convex: the negative lowest eigenvalue is
    // convex and the quadratic contributes ||step||^2/2. Skip trial fields
    // that cannot decrease the objective before calling Davidson.
    const double radius = 2. * norm(g);
    if (!finite(step))
      break;
    double next = 0;
    for (;;) {
      if (norm(step) <= radius) {
        next = objective(sum(x, step), g1);
        if (next <= value + 1e-4 * dot(g, step))
          break;
      }
      ct::Scale(step.data(), 0.5, step.size());
      if (maxabs(step) < 1.e-15)
        break;
    }
    if (maxabs(step) < 1e-15)
      break;
    Vec y = sum(g1, g, -1.), z = multiply(inv, y);
    double sy = dot(step, y);
    if (sy > 1e-16 * norm(step) * norm(y)) {
      double coeff = 1 + dot(y, z) / sy;
      for (int j = 0; j < inv.cols; ++j)
        for (int i = 0; i < inv.rows; ++i)
          inv(i, j) +=
              (coeff * step[i] * step[j] - step[i] * z[j] - z[i] * step[j]) /
              sy;
    }
    add(x, step);
    g = g1;
    value = next;
  }
  DTRTRS('L', 'T', 'N', L.rows, 1, L.values.data(), L.rows, x.data(), L.rows,
         &info);
  require(!info, "Singular embedding factor");
  return sum(p, ham.centered(x));
}

struct Proposal {
  Vec p;
  Mat basis, w;
};

// Newton system on the lowest face. The traceless transition densities
// impose a scalar projected Hamiltonian, with unobservable directions
// removed by SVD. The complementary states supply the density response.
Vec correct(Hamiltonian &ham, const ensemble::Field &field,
            const ensemble::Roots &s, const Vec &x, const Mat &kernel, Mat &w,
            double epsP = 0.) {
  const int d = ham.d, m = s.count;
  require(m <= std::numeric_limits<FORTINT>::max() / m,
          "Transition map exceeds LAPACK integer range");
  Mat low = s.u.first(m), map(d, m * m);
  Vec center(d);
  for (int a = 0; a < m; ++a) {
    for (int b = 0; b <= a; ++b) {
      Vec t = ham.transition(low.column(a), low.column(b));
      map.setColumn(a + m * b, t);
      if (a != b)
        map.setColumn(b + m * a, t);
      else
        add(center, t, 1. / m);
    }
  }
  for (int a = 0; a < m; ++a)
    ct::Add(map.col(a + m * a), center.data(), -1., d);
  Svd svd(std::move(map));
  int r = 0;
  while (r < int(svd.sigma.size()) &&
         svd.sigma[r] > 1e-11 * std::max(1., svd.sigma[0]))
    ++r;
  Mat b = svd.u.first(r);
  Vec coeff = multiply(b, sum(x, center, -1.), 'T');
  coeff.resize(svd.sigma.size());
  for (int i = 0; i < r; ++i)
    coeff[i] /= svd.sigma[i];
  Mat weights = Mat::identity(m, 1. / m);
  add(weights.values, multiply(svd.vt, coeff, 'T'));
  w = project(std::move(weights), 1., 1.);
  const Vec mismatch = sum(ham.density(low, w), x, -1.);
  if (epsP > 0 && maxabs(mismatch) > std::sqrt(epsP))
    return {};
  Mat response(d, d);
  Mat weighted = product(low, w);
  auto susceptibility = [&](const Vec &v) {
    Mat op = unpack(v, ham.n);
    Vec change(d);
    for (int a = 0; a < m; ++a) {
      Vec f = scaled(ham.apply(op, low.column(a), false), -1.);
      Vec du = field.response(s, a, f);
      add(change, ham.transition(du, weighted.column(a)), 2.);
    }
    return change;
  };
  if (epsP > 0) {
    // The projected resolvent includes the nearby excited roots already
    // resolved by Davidson. This approximation is only used to predict.
    for (int l = m; l < s.u.cols; ++l) {
      Vec excited = s.u.column(l);
      for (int a = 0; a < m; ++a) {
        Vec t = ham.transition(excited, low.column(a));
        Vec u = ham.transition(excited, weighted.column(a));
        for (int i = 0; i < d; ++i)
          ct::Add(response.col(i), u.data(), -2. * t[i] / (s.e[l] - s.e[a]), d);
      }
    }
  } else {
    for (int i = 0; i < d; ++i) {
      Vec unit(d);
      unit[i] = 1.;
      Vec t = susceptibility(unit);
      for (int j = 0; j < d; ++j)
        response(i, j) = t[j];
    }
  }
  auto solve = [&]() {
    // Coupled Newton equations for the density and the independent constraints.
    Mat lhs = Mat::identity(d + r);
    Mat rk = product(response, kernel), bk = product(b, kernel, 'T');
    Vec rhs = mismatch;
    rhs.resize(d + r);
    for (int j = 0; j < d; ++j) {
      ct::Add(lhs.col(j), rk.col(j), -1., d);
      for (int i = 0; i < r; ++i)
        lhs(d + i, j) = bk(i, j);
    }
    for (int i = 0; i < r; ++i) {
      lhs(d + i, d + i) = 0;
      ct::Add(lhs.col(d + i), b.col(i), -1., d);
      for (int a = 0; a < m; ++a)
        rhs[d + i] -= svd.vt(i, a + m * a) * (s.e[a] - s.e[0]) / svd.sigma[i];
    }
    std::vector<FORTINT> pivots(d + r);
    FORTINT info;
    DGESV(d + r, 1, lhs.values.data(), d + r, pivots.data(), rhs.data(), d + r,
          info);
    require(!info, "Singular ensemble Newton system");
    return rhs;
  };
  Vec rhs = solve();
  if (epsP > 0) {
    // Update the response only in directions needed by the coupled solve.
    // The projected resolvent is negative semidefinite. Each rank-one
    // update makes the response exact along another field direction.
    for (int k = 0; k < d; ++k) {
      Vec v = multiply(kernel, Vec(rhs.begin(), rhs.begin() + d));
      double scale = norm(v);
      if (scale == 0.)
        break;
      ct::Scale(v.data(), 1. / scale, d);
      Vec diff = sum(susceptibility(v), multiply(response, v), -1.);
      if (maxabs(diff) * scale < 0.05 * epsP)
        break;
      double curvature = dot(v, diff);
      if (!(curvature <
            -std::sqrt(std::numeric_limits<double>::epsilon()) * norm(diff)))
        return {};
      for (int i = 0; i < d; ++i)
        ct::Add(response.col(i), diff.data(), diff[i] / curvature, d);
      rhs = solve();
    }
    Vec delta(svd.sigma.size());
    for (int i = 0; i < r; ++i)
      delta[i] = rhs[d + i] / svd.sigma[i];
    add(w.values, multiply(svd.vt, delta, 'T'));
    w = project(std::move(w), 1., 1.);
  }
  rhs.resize(d);
  return rhs;
}

// Keep a nearly degenerate cluster together only for the Newton step.
// The next call still measures the ground space using the physical gap.
Proposal crossing(Hamiltonian &ham, const Mat &kernel, const Vec &p,
                  const ensemble::Field &field, ensemble::Roots s, double gap,
                  double epsP) {
  for (int m = std::max(2, s.count); m <= s.u.cols; ++m) {
    double width = s.e[m - 1] - s.e[0];
    if (m < s.u.cols) {
      double separation = s.e[m] - s.e[m - 1];
      if (separation <= gap || width * width > gap * separation)
        continue;
    } else if (m != ham.q.dim || width > gap)
      continue;
    s.count = m;
    Mat w;
    Vec dx = correct(ham, field, s, p, kernel, w, epsP);
    if (dx.empty() || !finite(dx) || maxabs(dx) > std::sqrt(epsP))
      continue;
    Mat low = s.u.first(m);
    if (maxabs(sum(ham.density(low, w), p, -1.)) > std::sqrt(epsP))
      continue;
    Vec next =
        pack(ham.projectDensity(unpack(sum(p, ham.centered(dx)), ham.n)));
    return {std::move(next), std::move(low), std::move(w)};
  }
  return {};
}

Proposal predict(Hamiltonian &ham, const Mat &kernel, const Vec &p,
                 const Vec &h, double gap) {
  Proposal trial;
  trial.p = pack(ham.projectDensity(unpack(dual(ham, kernel, p, h), ham.n)));
  Vec x = trial.p;
  for (int k = 0; k < 12; ++k) {
    auto field = ham.field(sum(h, multiply(kernel, sum(x, p, -1.))));
    auto s = field.ground(gap, ham.guess);
    int m = s.count;
    Mat w;
    Vec dx = correct(ham, field, s, x, kernel, w);
    if (!finite(dx) || maxabs(dx) > 0.1)
      break;
    if (maxabs(dx) < 1.e-13) {
      Mat low = s.u.first(m);
      if (maxabs(sum(ham.density(low, w), x, -1.)) < 1e-7) {
        trial.p = x;
        trial.basis = low;
        trial.w = w;
      }
      break;
    }
    add(x, ham.centered(dx));
  }
  return trial;
}

template <class F> int protect(char *error, int len, const F &f) {
  try {
    f();
    return 0;
  } catch (const std::exception &e) {
    if (error && len > 0)
      std::snprintf(error, len, "%s", e.what());
  } catch (...) {
    if (error && len > 0)
      std::snprintf(error, len, "Unknown ensemble embedding failure");
  }
  return 1;
}
} // namespace

struct libfci_ensemble {
  Hamiltonian ham;
  double gap, previous = 0;
  Mat kernel;
  Vec lastP, lastH, anchorP, anchorH, weights;
  Proposal trial;
  bool probe = false;
  double lastSmall = std::numeric_limits<double>::infinity();

  libfci_ensemble(int n, int ne, int ms2, int spins, bool unrestricted,
                  const double *eri, double gap)
      : ham(n, ne, ms2, spins, unrestricted, eri), gap(gap),
        kernel(Mat::identity(ham.d, 0.035)) {}

  void observe(const Vec &p, const Vec &h) {
    if (!lastP.empty()) {
      Vec x = sum(p, lastP, -1.), y = sum(h, lastH, -1.);
      double xy = dot(x, y);
      if (xy > 1e-4 * dot(x, x) && norm(x) > 1e-8) {
        Vec kx = multiply(kernel, x);
        double xkx = dot(x, kx);
        for (int j = 0; j < kernel.cols; ++j)
          for (int i = 0; i < kernel.rows; ++i)
            kernel(i, j) += y[i] * y[j] / xy - kx[i] * kx[j] / xkx;
      }
    }
    lastP = p;
    lastH = h;
  }

  // Polar transport changes the frame, never the statistical eigenvalues.
  bool measure(const ensemble::Roots &s, int m, Vec &density, double &energy) {
    Mat low = s.u.first(m);
    Mat w = Mat::identity(1);
    if (m > 1) {
      if (trial.basis.cols != m)
        return false;
      Svd overlap(product(low, trial.basis, 'T'));
      if (overlap.sigma.back() < 0.99999)
        return false;
      Mat rot = product(overlap.u, overlap.vt);
      w = product(product(rot, trial.w), rot, 'N', 'T');
    }
    energy = 0;
    for (int i = 0; i < m; ++i)
      energy += w(i, i) * s.e[i];
    density = ham.density(low, w);
    weights = Spectrum(w).e;
    return true;
  }

  Mat advance(const Mat &field, const Mat &input, double inactive, double epsE,
              double epsP, double &energy, int &verified, double &residual,
              int &rank, double &width) {
    const int n = ham.n;
    require(finite(field.values) && std::isfinite(inactive),
            "Nonfinite ensemble input");
    ham.checkDensity(input);
    Vec p = pack(input), h = ham.centered(pack(field));
    bool first = lastP.empty();
    observe(p, h);
    auto ci = ham.field(h);
    auto s = ci.ground(gap, ham.guess);
    rank = s.count;
    width = s.e[rank - 1] - s.e[0];
    energy = s.e[0];
    Vec raw;
    bool valid = measure(s, rank, raw, energy);
    energy += ham.shift(field);
    residual = valid ? maxabs(unpack(sum(raw, p, -1.), n).values) : -1;
    verified = valid && !probe && !first && residual <= epsP &&
               std::abs(energy + inactive - previous) <= epsE;
    previous = energy + inactive;
    if (verified) {
      Mat result = unpack(raw, n);
      ham.checkDensity(result);
      return result;
    }
    // When only the energy test is outstanding, retain both the density
    // and its predicted frame. A probe could split a converged multiplet
    // by more than eps_energy and prevent the next energy check forever.
    if (valid && !probe && residual <= epsP)
      return input;

    if (!probe) {
      trial = crossing(ham, kernel, p, ci, std::move(s), gap, epsP);
      if (trial.basis.cols) {
        Mat out = unpack(trial.p, n);
        ham.checkDensity(out);
        return out;
      }
    }
    // Probe calls update the field secant, then correct the undisplaced anchor.
    trial = predict(ham, kernel, probe ? anchorP : p, probe ? anchorH : h, gap);
    Mat out = unpack(trial.p, n);
    Mat diff = out;
    add(diff.values, input.values, -1.);
    // A small predicted step can still restore the much narrower energy
    // degeneracy. Try it without discarding its frame while it shrinks.
    // Only the independent raw-density test above can certify convergence.
    const double size = maxabs(diff.values);
    const bool small = size <= epsP;
    probe = small && size >= lastSmall;
    lastSmall =
        small && !probe ? size : std::numeric_limits<double>::infinity();
    if (probe) {
      anchorP = p;
      anchorH = h;
      trial = Proposal();
      Vec direction = ham.centered(pack(diff));
      if (maxabs(direction) < 1e-14)
        direction = scaled(ham.centered(p), -1.);
      if (maxabs(direction) < 1e-14)
        direction[1] = 1;
      Mat step = unpack(direction, n);
      out = input;
      add(out.values, step.values, 4 * epsP / maxabs(step.values));
      out = ham.projectDensity(std::move(out));
      if (maxabs(sum(out.values, input.values, -1.)) <= 2 * epsP) {
        Vec change = sum(ham.uniform().values, input.values, -1.);
        double size = maxabs(change);
        require(size > epsP, "Cannot resolve a density probe at this EPS_RDM");
        out = input;
        add(out.values, change, std::min(1., 4 * epsP / size));
      }
    }
    ham.checkDensity(out);
    return out;
  }
};

extern "C" int libfci_ensemble_create_blocks(libfci_ensemble **ctx, int nspins,
                                             int restricted, int norb,
                                             int nelec, int ms2,
                                             const double *eri, double gap,
                                             char *error, int len) {
  return protect(error, len, [&]() {
    require(ctx && eri && norb >= 2 && norb < int(8 * sizeof(FOrbPat)) &&
                nelec > 0 && nelec < 2 * norb && ms2 >= 0 && ms2 <= nelec &&
                (nelec + ms2) % 2 == 0 && nelec + ms2 <= 2 * norb && gap > 0 &&
                std::isfinite(gap),
            "Inconsistent active-space filling, spin or ensemble gap");
    require((nspins == 1 && restricted == 1 && ms2 == 0) ||
                (nspins == 2 && (!restricted || (restricted == 1 && ms2 > 0))),
            "Expected an RKS singlet, UKS sector or high-spin ROKS sector");
    const auto na = binomial_coefficient(norb, (nelec + ms2) / 2);
    const auto nb = binomial_coefficient(norb, (nelec - ms2) / 2);
    require(na > 0 && nb > 0 && na <= std::numeric_limits<int>::max() / nb,
            "Determinant addresses exceed 32 bits");
    *ctx = new libfci_ensemble(norb, nelec, ms2, nspins, !restricted, eri, gap);
  });
}

extern "C" int libfci_ensemble_create(libfci_ensemble **ctx, int norb,
                                      int nelec, const double *eri, double gap,
                                      char *error, int len) {
  return libfci_ensemble_create_blocks(ctx, 1, 1, norb, nelec, 0, eri, gap,
                                       error, len);
}

extern "C" int libfci_ensemble_step(libfci_ensemble *ctx, const double *h1,
                                    const double *input, double inactive,
                                    double eps_energy, double eps_rdm,
                                    double *energy, double *density,
                                    int *verified, double *residual, int *rank,
                                    double *width, const double **weights,
                                    char *error, int len) {
  return protect(error, len, [&]() {
    require(ctx && h1 && input && energy && density && verified && residual &&
                rank && width && weights && eps_rdm > 0 && eps_energy >= 0 &&
                std::isfinite(eps_energy) && std::isfinite(eps_rdm),
            "Invalid ensemble arguments");
    const int n = ctx->ham.n, cols = n * ctx->ham.spins;
    Mat out = ctx->advance(Mat(n, cols, h1), Mat(n, cols, input), inactive,
                           eps_energy, eps_rdm, *energy, *verified, *residual,
                           *rank, *width);
    std::copy(out.values.begin(), out.values.end(), density);
    *weights = *verified ? ctx->weights.data() : nullptr;
  });
}
extern "C" void libfci_ensemble_destroy(libfci_ensemble *ctx) { delete ctx; }
