#pragma once

#include <Eigen/Core>
#include <functional>

namespace ensemble {
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;

struct Roots {
  Vec e;
  Mat u;
  int count = 0;
};

// A fixed field in orthonormal CI coordinates. The diagonal is only
// a preconditioner; the matrix-vector product contains the complete operator.
struct Field {
  Vec diagonal;
  std::function<Vec(const Vec &)> apply;

  Roots davidson(int nroots, double tol, const Mat &guess) const;
  Roots ground(double gap, Mat &guess) const;
  Vec response(const Roots &states, int root, const Vec &rhs) const;
};
} // namespace ensemble
