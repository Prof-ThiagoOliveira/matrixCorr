#ifndef MATRIXCORR_CAR1_H
#define MATRIXCORR_CAR1_H

#include <RcppArmadillo.h>
#include <cmath>

namespace matrixCorr_detail {
namespace car1 {

// A zero gap starts a new independent series. Callers validate all other
// gaps once, when forming the sorted blocks.
inline double whiten(arma::mat& values, const arma::vec& gaps, double decay) {
  double logdet = 0.0;
  for (arma::uword j = values.n_rows; j > 1; --j) {
    const arma::uword i = j - 1;
    if (gaps[i] == 0.0) continue;
    const double lag = decay * gaps[i];
    const double innovation = -std::expm1(-2.0 * lag);
    if (!(innovation > 0.0)) return arma::datum::nan;
    if (lag < 0.5) {
      values.row(i) = ((values.row(i) - values.row(i - 1)) -
                       std::expm1(-lag) * values.row(i - 1)) / std::sqrt(innovation);
    } else {
      values.row(i) = (values.row(i) - std::exp(-lag) * values.row(i - 1)) /
        std::sqrt(innovation);
    }
    logdet += std::log(innovation);
  }
  return logdet;
}

} // namespace car1
} // namespace matrixCorr_detail

#endif
