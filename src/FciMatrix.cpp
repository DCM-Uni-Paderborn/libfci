#include "FciMatrix.h"
#include "CxAlgebra.h"
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

extern "C" void FORT_Extern(dgesvd, DGESVD)(const char &, const char &, FINTARG,
                                            FINTARG, double *, FINTARG,
                                            double *, double *, FINTARG,
                                            double *, FINTARG, double *,
                                            FINTARG, FORTINT &);

namespace ensemble {
void Mat::append(const Vec &v) {
  assert(int(v.size()) == rows);
  values.insert(values.end(), v.begin(), v.end());
  ++cols;
}

Mat Mat::identity(int n, double scale) {
  Mat a(n, n);
  for (int i = 0; i < n; ++i)
    a(i, i) = scale;
  return a;
}

double dot(const Vec &x, const Vec &y) {
  assert(x.size() == y.size());
  return ct::Dot(x.data(), y.data(), x.size());
}

double norm(const Vec &x) { return std::sqrt(dot(x, x)); }

double maxabs(const Vec &x) {
  double result = 0;
  for (double v : x)
    result = std::max(result, std::abs(v));
  return result;
}

bool finite(const Vec &x) {
  return std::all_of(x.begin(), x.end(),
                     [](double v) { return std::isfinite(v); });
}

void add(Vec &y, const Vec &x, double scale) {
  assert(x.size() == y.size());
  ct::Add(y.data(), x.data(), scale, x.size());
}

Vec sum(Vec x, const Vec &y, double scale) {
  add(x, y, scale);
  return x;
}

Vec scaled(Vec x, double scale) {
  ct::Scale(x.data(), scale, x.size());
  return x;
}

Mat product(const Mat &a, const Mat &b, char ta, char tb) {
  int k = ta == 'N' ? a.cols : a.rows;
  assert(k == (tb == 'N' ? b.rows : b.cols));
  Mat out(ta == 'N' ? a.rows : a.cols, tb == 'N' ? b.cols : b.rows);
  if (k && out.rows && out.cols)
    DGEMM(ta, tb, out.rows, out.cols, k, 1., a.values.data(), a.rows,
          b.values.data(), b.rows, 0., out.values.data(), out.rows);
  return out;
}

Vec multiply(const Mat &a, const Vec &x, char trans) {
  assert(int(x.size()) == (trans == 'N' ? a.cols : a.rows));
  Vec y(trans == 'N' ? a.rows : a.cols);
  if (a.rows && a.cols)
    DGEMV(trans, a.rows, a.cols, 1., a.values.data(), a.rows, x.data(), 1, 0.,
          y.data(), 1);
  return y;
}

void projectOut(const Mat &basis, Vec &v) {
  if (!basis.cols)
    return;
  Vec overlaps = multiply(basis, v, 'T');
  DGEMV('N', basis.rows, basis.cols, -1., basis.values.data(), basis.rows,
        overlaps.data(), 1, 1., v.data(), 1);
}

Spectrum::Spectrum(Mat h) : e(h.rows), u(std::move(h)) {
  assert(u.rows == u.cols && u.rows > 0);
  ct::Diagonalize(e.data(), u.values.data(), u.rows, u.rows);
  if (!finite(e))
    throw std::runtime_error("Nonfinite ensemble eigenvalues");
}

// Economy SVD. The transition map may be either tall or wide.
Svd::Svd(Mat a)
    : sigma(std::min(a.rows, a.cols)), u(a.rows, sigma.size()),
      vt(sigma.size(), a.cols) {
  FORTINT info = 0;
  auto compute = [&](double *work, FORTINT size) {
    FORT_Extern(dgesvd, DGESVD)('S', 'S', a.rows, a.cols, a.values.data(),
                                a.rows, sigma.data(), u.values.data(), u.rows,
                                vt.values.data(), vt.rows, work, size, info);
    if (info)
      throw std::runtime_error("Ensemble SVD failed");
  };
  double size = 0;
  compute(&size, -1);
  if (!(size >= 1 && size <= std::numeric_limits<FORTINT>::max()))
    throw std::runtime_error("Invalid SVD workspace size");
  Vec work(static_cast<size_t>(size));
  compute(work.data(), work.size());
}
} // namespace ensemble
