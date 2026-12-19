#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

namespace ensemble {
using Vec = std::vector<double>;

// Contiguous columns match the BLAS layout and the public density buffers.
struct Mat {
  int rows = 0, cols = 0;
  Vec values;

  Mat() = default;
  Mat(int m, int n) : rows(m), cols(n), values(size_t(m) * n) {}
  Mat(int m, int n, const double *data)
      : rows(m), cols(n), values(data, data + size_t(m) * n) {}
  double *col(int j) { return values.data() + size_t(j) * rows; }
  const double *col(int j) const { return values.data() + size_t(j) * rows; }
  double &operator()(int i, int j) { return col(j)[i]; }
  double operator()(int i, int j) const { return col(j)[i]; }
  Vec column(int j) const { return Vec(col(j), col(j) + rows); }
  Mat first(int n) const { return Mat(rows, n, values.data()); }
  void setColumn(int j, const Vec &v) { std::copy(v.begin(), v.end(), col(j)); }
  void append(const Vec &v);
  static Mat identity(int n, double scale = 1.);
};

double dot(const Vec &x, const Vec &y);
double norm(const Vec &x);
double maxabs(const Vec &x);
bool finite(const Vec &x);
void add(Vec &y, const Vec &x, double scale = 1.);
Vec sum(Vec x, const Vec &y, double scale = 1.);
Vec scaled(Vec x, double scale);
Mat product(const Mat &a, const Mat &b, char ta = 'N', char tb = 'N');
Vec multiply(const Mat &a, const Vec &x, char trans = 'N');
void projectOut(const Mat &basis, Vec &v);

struct Spectrum {
  Vec e;
  Mat u;
  explicit Spectrum(Mat h);
};

struct Svd {
  Vec sigma;
  Mat u, vt;
  explicit Svd(Mat a);
};
} // namespace ensemble
