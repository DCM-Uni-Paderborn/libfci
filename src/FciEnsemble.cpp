// Spin-adapted, zero-temperature self-consistent ensembles.
#include "Fci.h"
#include "FciDavidson.h"
#include "libfci.h"
#include <Eigen/Dense>
#include <Eigen/SparseCore>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

extern "C" void FORT_Extern(dsyevr, DSYEVR)(
    const char &, const char &, const char &, FINTARG, double *, FINTARG,
    FDBLARG, FDBLARG, FINTARG, FINTARG, FDBLARG, FORTINT &, double *, double *,
    FINTARG, FORTINT *, double *, FINTARG, FORTINT *, FINTARG, FORTINT &);

namespace {
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
using Sparse = Eigen::SparseMatrix<double>;
using Entry = Eigen::Triplet<double>;
using Input = Eigen::Map<const Mat>;

void require(bool ok, const char *why) {
  if (!ok)
    throw std::runtime_error(why);
}

template <class T> double maxabs(const T &a) { return a.cwiseAbs().maxCoeff(); }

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
  const int n = a.rows(), pairs = n * (n + 1) / 2, spins = a.cols() / n;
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

struct Spectrum {
  Vec e;
  Mat u;
  explicit Spectrum(Mat h) {
    const FORTINT n = h.rows(), count = n;
    e.resize(n);
    u.resize(n, count);
    std::vector<FORTINT> support(2 * count), iw(10 * n);
    Vec work(32 * n);
    FORTINT found = 0, info = 0;
    FORT_Extern(dsyevr, DSYEVR)('V', 'A', 'L', n, h.data(), n, 0., 0., 1, count,
                                0., found, e.data(), u.data(), n,
                                support.data(), work.data(), work.size(),
                                iw.data(), iw.size(), info);
    require(!info && found == count && e.head(found).allFinite(),
            "Ensemble diagonalization failed");
    e.conservativeResize(found);
  }
};

Vec simplex(const Vec &x, double total, double ceiling) {
  double lo = -x.maxCoeff(), hi = ceiling - x.minCoeff();
  for (int k = 0; k < 64; ++k) {
    double mid = (lo + hi) / 2;
    if ((x.array() + mid).max(0.).min(ceiling).sum() < total)
      lo = mid;
    else
      hi = mid;
  }
  return (x.array() + (lo + hi) / 2).max(0.).min(ceiling);
}

Mat project(const Mat &a, double total, double ceiling) {
  Spectrum s((a + a.transpose()) * 0.5);
  return s.u * simplex(s.e, total, ceiling).asDiagonal() * s.u.transpose();
}

// Assemble CSFs for S = Ms with the same determinant ordering and fermion
// phases as FFciVector::ProjectSpin. Closed shells need just one coefficient.
Sparse spinAdapted(const FFciVector &ci, FMemoryStack &mem) {
  const auto &adr = ci.AdrA;
  const uint ms2 = ci.nSpin();
  const int ns = adr.nStr();
  std::vector<Entry> entries;
  int col = 0;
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
          for (uint j = 0; j < nc; ++j)
            if (c[k + nd * j] != 0)
              entries.emplace_back(row, col + j, c[k + nd * j]);
        }
        col += nc;
      }
    mem.Free(base);
  }
  Sparse q(ci.nData(), col);
  q.setFromTriplets(entries.begin(), entries.end());
  return q;
}

struct Hamiltonian {
  int n, spins, pairs, d;
  bool unrestricted;
  Vec id, baseDiagonal;
  Mat occupation;
  Sparse q;
  FFciVector left, right;
  FMemoryStack2 mem;
  FInt2eData two[3];
  TArray<double> core[2];
  Mat guess;

  Hamiltonian(int n, int ne, int ms2, int spins, bool unrestricted,
              const double *eri)
      : n(n), spins(spins), pairs(n * (n + 1) / 2), d(spins * pairs),
        unrestricted(unrestricted), id(pack(Mat::Identity(n, n))),
        left(ne, n, ms2, spins == 1), right(ne, n, ms2, spins == 1),
        mem(std::max<size_t>(64 * size_t(left.nData()),
                             size_t(omp_get_max_threads()) *
                                 ((1 << 20) + 32 * d * 1024))) {
    const int ns = left.nStrA;
    if (unrestricted) {
      // UKS fixes N_alpha and N_beta but has no common spatial spin basis.
      q.resize(left.nData(), left.nData());
      q.setIdentity();
    } else {
      q = spinAdapted(left, mem);
      // Remove the higher-spin multiplets also present at Ms + 1.
      size_t dim = left.nData();
      if (left.nElecB > 0 && left.nElecA < left.nOrb)
        dim -= binomial_coefficient(n, left.nElecA + 1) *
               binomial_coefficient(n, left.nElecB - 1);
      require(dim > 0 && size_t(q.cols()) == dim,
              "Inconsistent spin-adapted dimension");
    }
    PrepareEnsembleIntegrals(eri, unrestricted, left, two, core);
    baseDiagonal = q.cwiseProduct(q).transpose() *
                   Eigen::Map<Vec>(left.pData, left.nData());
    require(baseDiagonal.allFinite(), "Nonfinite two-electron diagonal");

    // Spin-resolved occupations in the determinant diagonal preconditioner.
    occupation = Mat::Zero(q.cols(), spins * n);
    for (int j = 0; j < q.cols(); ++j)
      for (Sparse::InnerIterator it(q, j); it; ++it) {
        FOrbPat a = left.AdrA.MakePattern(it.row() % ns);
        FOrbPat b = left.AdrB.MakePattern(it.row() / ns);
        double weight = it.value() * it.value();
        for (int i = 0; i < n; ++i) {
          occupation(j, i) += weight * ((a >> i) & 1);
          occupation(j, (spins - 1) * n + i) += weight * ((b >> i) & 1);
        }
      }
  }

  int electrons(int spin) const {
    return spins == 1 ? left.nElec() : (spin ? left.nElecB : left.nElecA);
  }

  // Identity shifts are independent for the two fixed particle numbers.
  Vec centered(Vec v) const {
    for (int i = 0; i < spins; ++i) {
      auto block = v.segment(i * pairs, pairs);
      block -= id * (id.dot(block) / n);
    }
    return v;
  }

  double shift(const Mat &h) const {
    double sum = 0;
    for (int i = 0; i < spins; ++i)
      sum += electrons(i) * h.middleCols(i * n, n).trace() / n;
    return sum;
  }

  Mat projectDensity(Mat p) const {
    for (int i = 0; i < spins; ++i) {
      auto block = p.middleCols(i * n, n);
      block = project(block, electrons(i), 2 / spins);
    }
    return p;
  }

  Mat uniform() const {
    Mat p = Mat::Zero(n, spins * n);
    for (int i = 0; i < spins; ++i)
      p.middleCols(i * n, n).diagonal().setConstant(double(electrons(i)) / n);
    return p;
  }

  void checkDensity(const Mat &p) const {
    require(p.allFinite(), "Nonfinite ensemble density");
    for (int i = 0; i < spins; ++i) {
      auto block = p.middleCols(i * n, n);
      Spectrum occ(block);
      require(std::abs(block.trace() - electrons(i)) < 1e-8 &&
                  occ.e.minCoeff() >= -1e-9 &&
                  occ.e.maxCoeff() <= 2 / spins + 1e-9,
              "Invalid electron number or occupation in ensemble density");
    }
  }

  Vec apply(const Mat &one, const Vec &v, bool withTwo) {
    Eigen::Map<Vec>(left.pData, left.nData()) = q * v;
    right.Clear();
    if (withTwo) {
      // CG directions shrink with the residual. Absolute block screening
      // would make the operator nonlinear and can even change its sign.
      FHamiltonianTerm2e op(n, &two[0][0], unrestricted ? &two[2][0] : nullptr,
                            unrestricted ? &two[1][0] : nullptr);
      op.BlockThreshold = 0.;
      op.Contract(right, left, 1., mem);
    }
    FHamiltonianTerm1e(n, one.data(), spins == 2 ? one.data() + n * n : nullptr)
        .Contract(right, left, 1., mem);
    return q.transpose() * Eigen::Map<Vec>(right.pData, right.nData());
  }

  ensemble::Field field(const Vec &h) {
    Mat one = unpack(h, n);
    Vec diagonal = baseDiagonal;
    for (int i = 0; i < spins; ++i) {
      auto block = one.middleCols(i * n, n);
      diagonal.noalias() += occupation.middleCols(i * n, n) * block.diagonal();
      block += Input(&core[unrestricted ? i : 0][0], n, n);
    }
    return {diagonal,
            [this, one](const Vec &v) { return apply(one, v, true); }};
  }

  Vec transition(const Vec &a, const Vec &b) {
    Eigen::Map<Vec>(left.pData, left.nData()) = q * a;
    Eigen::Map<Vec>(right.pData, right.nData()) = q * b;
    Mat p(n, n * spins);
    Make1Rdms(p.data(), spins == 2 ? p.data() + n * n : nullptr, n, left, right,
              mem);
    for (int i = 0; i < spins; ++i) {
      auto block = p.middleCols(i * n, n);
      block = (0.5 * (block + block.transpose())).eval();
    }
    return pack(p);
  }

  Vec density(const Mat &u, const Mat &w) {
    Vec p = Vec::Zero(d);
    for (int i = 0; i < u.cols(); ++i)
      p += transition(u.col(i), u * w.col(i));
    return p;
  }
};

// Minimize the convex dual for the local field h + K (P' - P). A single
// lowest eigenvector provides a subgradient even at a crossing. BFGS only
// seeds the following constrained solve; it never certifies convergence.
Vec dual(Hamiltonian &ham, const Mat &kernel, const Vec &p, const Vec &h) {
  Eigen::LLT<Mat> chol(kernel);
  require(chol.info() == Eigen::Success, "Indefinite embedding kernel");
  Mat L = chol.matrixL();
  Mat seed = ham.guess;
  auto objective = [&](const Vec &x, Vec &g) {
    Vec v = L * x;
    auto s =
        ham.field(h + v).davidson(std::min<int>(2, ham.q.cols()), 2e-12, seed);
    seed = s.u;
    Vec q = ham.transition(s.u.col(0), s.u.col(0));
    g = x + L.transpose() * (p - q);
    return 0.5 * x.squaredNorm() + p.dot(v) - s.e[0];
  };
  Vec x = Vec::Zero(p.size()), g;
  Mat inv = Mat::Identity(p.size(), p.size());
  double value = objective(x, g);
  for (int it = 0; it < 100 && maxabs(g) > 1e-10; ++it) {
    Vec step = -inv * g, g1;
    double next = 0;
    for (;;) {
      next = objective(x + step, g1);
      if (next <= value + 1e-4 * g.dot(step))
        break;
      step *= 0.5;
      if (maxabs(step) < 1.e-15)
        break;
    }
    if (maxabs(step) < 1e-15)
      break;
    Vec y = g1 - g, z = inv * y;
    double sy = step.dot(y);
    if (sy > 1e-16 * step.norm() * y.norm())
      inv += ((1 + y.dot(z) / sy) * step * step.transpose() -
              step * z.transpose() - z * step.transpose()) /
             sy;
    x += step;
    g = g1;
    value = next;
  }
  return p + ham.centered(chol.matrixU().solve(x));
}

struct Proposal {
  Vec p;
  Mat basis, w;
};

// Newton system on the lowest face. The traceless transition densities
// impose a scalar projected Hamiltonian, with unobservable directions
// removed by SVD. The complementary states supply the density response.
Vec correct(Hamiltonian &ham, const ensemble::Field &field,
            const ensemble::Roots &s, const Vec &x, const Mat &kernel, Mat &w) {
  const int d = ham.d, m = s.count;
  const Eigen::Index entries = Eigen::Index(m) * m;
  Mat low = s.u.leftCols(m), map(d, entries);
  Vec center = Vec::Zero(d);
  for (int a = 0; a < m; ++a) {
    for (int b = 0; b <= a; ++b) {
      map.col(a + m * b) = ham.transition(low.col(a), low.col(b));
      if (a != b)
        map.col(b + m * a) = map.col(a + m * b);
    }
    center += map.col(a + m * a) / m;
  }
  for (int a = 0; a < m; ++a)
    map.col(a + m * a) -= center;
  Eigen::JacobiSVD<Mat> svd(map, Eigen::ComputeThinU | Eigen::ComputeThinV);
  Vec sigma = svd.singularValues();
  int r = (sigma.array() > 1e-11 * std::max(1., sigma[0])).count();
  Mat b = svd.matrixU().leftCols(r), v = svd.matrixV().leftCols(r);
  Vec coeff = (b.transpose() * (x - center)).array() / sigma.head(r).array();
  Vec delta = v * coeff;
  w = project(Mat::Identity(m, m) / m + Eigen::Map<Mat>(delta.data(), m, m), 1,
              1);
  // Sternheimer response. Only one right hand side is live at a time.
  Mat response = Mat::Zero(d, d);
  for (int i = 0; i < d; ++i) {
    Mat op = unpack(Vec::Unit(d, i), ham.n);
    for (int a = 0; a < m; ++a) {
      Vec rhs = -ham.apply(op, low.col(a), false);
      Vec du = field.response(s, a, rhs);
      response.row(i) += 2 * ham.transition(du, low * w.col(a)).transpose();
    }
  }
  Mat lhs = Mat::Zero(d + r, d + r);
  lhs.topLeftCorner(d, d) = Mat::Identity(d, d) - response * kernel;
  lhs.topRightCorner(d, r) = -b;
  lhs.bottomLeftCorner(r, d) = b.transpose() * kernel;
  Vec rhs(d + r);
  rhs.head(d) = ham.density(low, w) - x;
  Mat splitting = (s.e.head(m).array() - s.e[0]).matrix().asDiagonal();
  rhs.tail(r) =
      -(v.transpose() * Eigen::Map<Vec>(splitting.data(), entries)).array() /
      sigma.head(r).array();
  Vec result = lhs.partialPivLu().solve(rhs);
  return result.head(d);
}

Proposal predict(Hamiltonian &ham, const Mat &kernel, const Vec &p,
                 const Vec &h, double gap) {
  Proposal trial;
  trial.p = pack(ham.projectDensity(unpack(dual(ham, kernel, p, h), ham.n)));
  Vec x = trial.p;
  for (int k = 0; k < 12; ++k) {
    auto field = ham.field(h + kernel * (x - p));
    auto s = field.ground(gap, ham.guess);
    int m = s.count;
    Mat w;
    Vec dx = correct(ham, field, s, x, kernel, w);
    if (!dx.allFinite() || maxabs(dx) > 0.1)
      break;
    if (maxabs(dx) < 1.e-13) {
      Mat low = s.u.leftCols(m);
      if (maxabs(ham.density(low, w) - x) < 1e-7) {
        trial.p = x;
        trial.basis = low;
        trial.w = w;
      }
      break;
    }
    x += ham.centered(dx);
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

  libfci_ensemble(int n, int ne, int ms2, int spins, bool unrestricted,
                  const double *eri, double gap)
      : ham(n, ne, ms2, spins, unrestricted, eri), gap(gap),
        kernel(0.035 * Mat::Identity(ham.d, ham.d)) {}

  void observe(const Vec &p, const Vec &h) {
    if (lastP.size()) {
      Vec x = p - lastP, y = h - lastH;
      if (x.dot(y) > 1e-4 * x.squaredNorm() && x.norm() > 1e-8) {
        Vec kx = kernel * x;
        kernel +=
            y * y.transpose() / x.dot(y) - kx * kx.transpose() / x.dot(kx);
      }
    }
    lastP = p;
    lastH = h;
  }

  // Polar transport changes the frame, never the statistical eigenvalues.
  bool measure(const ensemble::Roots &s, int m, Vec &density, double &energy) {
    Mat low = s.u.leftCols(m);
    Mat w = Mat::Ones(1, 1);
    if (m > 1) {
      if (trial.basis.cols() != m)
        return false;
      Eigen::JacobiSVD<Mat> overlap(low.transpose() * trial.basis,
                                    Eigen::ComputeFullU | Eigen::ComputeFullV);
      if (overlap.singularValues().minCoeff() < 0.99999)
        return false;
      Mat rot = overlap.matrixU() * overlap.matrixV().transpose();
      w = rot * trial.w * rot.transpose();
    }
    energy = w.diagonal().dot(s.e.head(m));
    density = ham.density(low, w);
    weights = Spectrum(w).e;
    return true;
  }

  Mat advance(const Mat &field, const Mat &input, double inactive, double epsE,
              double epsP, double &energy, int &verified, double &residual,
              int &rank, double &width) {
    const int n = ham.n;
    require(field.allFinite() && std::isfinite(inactive),
            "Nonfinite ensemble input");
    ham.checkDensity(input);
    Vec p = pack(input), h = ham.centered(pack(field));
    bool first = lastP.size() == 0;
    observe(p, h);
    auto s = ham.field(h).ground(gap, ham.guess);
    rank = s.count;
    width = s.e[rank - 1] - s.e[0];
    energy = s.e[0];
    Vec raw;
    bool valid = measure(s, rank, raw, energy);
    energy += ham.shift(field);
    residual = valid ? maxabs(unpack(raw - p, n)) : -1;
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

    // Probe calls update the field secant, then correct the undisplaced anchor.
    trial = predict(ham, kernel, probe ? anchorP : p, probe ? anchorH : h, gap);
    Mat out = unpack(trial.p, n);
    probe = maxabs(out - input) <= epsP;
    if (probe) {
      anchorP = p;
      anchorH = h;
      trial = Proposal();
      Vec direction = ham.centered(pack(out - input));
      if (maxabs(direction) < 1e-14)
        direction = -ham.centered(p);
      if (maxabs(direction) < 1e-14)
        direction[1] = 1;
      Mat step = unpack(direction, n);
      out = ham.projectDensity(input + step * (4 * epsP / maxabs(step)));
      if (maxabs(out - input) <= 2 * epsP) {
        Mat uniform = ham.uniform();
        double size = maxabs(uniform - input);
        require(size > epsP, "Cannot resolve a density probe at this EPS_RDM");
        out = input + std::min(1., 4 * epsP / size) * (uniform - input);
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
    Eigen::Map<Mat>(density, n, cols) = ctx->advance(
        Input(h1, n, cols), Input(input, n, cols), inactive, eps_energy,
        eps_rdm, *energy, *verified, *residual, *rank, *width);
    *weights = *verified ? ctx->weights.data() : nullptr;
  });
}
extern "C" void libfci_ensemble_destroy(libfci_ensemble *ctx) { delete ctx; }
