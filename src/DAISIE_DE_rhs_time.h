//  Time-dependent (island ontogeny / sea level) versions of the DAISIE_DE
//  intervals in DAISIE_DE_rhs.h. C++ analogs of interval2_NE_time_dep(),
//  interval2_ES_time_dep(), interval2_EC_time_dep(), interval3_ES_time_dep(),
//  interval3_NE_time_dep() and interval4_time_dep() in
//  R/DAISIE_DE_intervals_time.R.
//
//  The equations are those of the constant-rate intervals; the difference is
//  that the rates depend on the island area A(t) and are recomputed at every
//  call of the right-hand side:
//    lambda_c = lambda_c0 * A^d          (K = Inf)
//    mu_E     = min(mu_E0  * A^-x, 1e6)
//    mu_NE    = min(mu_NE0 * A^-x, 1e6)
//    gamma    = gamma0                   (K = Inf)
//    lambda_a = lambda_a0
//  Time t is the age (time before the present); the area functions take the
//  time since the island emerged, total_time - t.

#pragma once
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#include "DAISIE_time_rates.h"   // NOLINT [build/include_subdir]

namespace loglik_time {

// R's max(0, v, na.rm = TRUE)
inline double pmax0(double v) {
  return std::isnan(v) ? 0.0 : std::max(0.0, v);
}

// Parameter vector (as in DAISIE_DE_loglik_CS_time_dep()):
//  1 lambda_c0, 2 mu_E0, 3 mu_NE0, 4 gamma0, 5 lambda_a0, 6 d, 7 x,
//  8-14 area_pars, 15 island_ontogeny, 16 sea_level, 17 total_time, 18 peak
//  (19 kk and 20 ddep are not used)
struct interval_time {
  double lc0_, mu_E0_, mu_NE0_, g0_, la0_, d_, x_;
  daisie_time::pars_t area_;

  explicit interval_time(const std::vector<double>& p)
    : lc0_(p.at(0)), mu_E0_(p.at(1)), mu_NE0_(p.at(2)), g0_(p.at(3)),
      la0_(p.at(4)), d_(p.at(5)), x_(p.at(6)),
      area_(make_area_pars(p)) {
  }

  // the area parameters in the layout daisie_time::pars_t expects
  static daisie_time::pars_t make_area_pars(const std::vector<double>& p) {
    if (p.size() < 18) {
      throw std::invalid_argument("DAISIE_DE time dependence needs at least 18 parameters");
    }
    std::vector<double> q(p.begin(), p.begin() + 18);
    q.push_back(0.0);   // dd_recolonization, not used here
    return daisie_time::pars_t(q.begin());
  }

  // island_area_vector() of R/DAISIE_loglik_CS_time.R: area 1 without
  // island ontogeny
  double area(double t) const {
    return daisie_time::island_area_vector(area_.total_time - t, area_);
  }

  struct rates_t {
    double lc, mu_E, mu_NE, g, la;
  };

  // Maximum number of right-hand-side evaluations for one branch. A normal
  // branch needs about 1e4; without a limit an explicit solver can get stuck
  // when the island area is close to 0 (extinction rate up to 1e6) and the
  // tolerances are very small.
  static constexpr long max_steps = 1000000;
  mutable long steps_ = 0;

  rates_t rates(double t) const {
    if (++steps_ > max_steps) {
      throw std::runtime_error("DAISIE_DE time dependence: too many steps");
    }
    const double A = area(t);
    rates_t r;
    r.lc = pmax0(lc0_ * std::pow(A, d_));
    r.mu_E = std::min(pmax0(mu_E0_ * std::pow(A, -x_)), 1000000.0);
    r.mu_NE = std::min(pmax0(mu_NE0_ * std::pow(A, -x_)), 1000000.0);
    r.g = pmax0(g0_);
    r.la = la0_;
    return r;
  }
};

struct interval2_NE_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 2; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DM2 = x[0];
    auto E   = x[1];
    // DM2
    dxdt[0] = -(r.lc + r.mu_NE + r.g + r.la) * DM2;
    // E
    dxdt[1] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
  }
};

struct interval2_ES_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 5; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DE  = x[0];
    auto DM2 = x[1];
    auto DM3 = x[2];
    auto E   = x[3];
    auto DA3 = x[4];
    // DE
    dxdt[0] = -(r.lc + r.mu_E) * DE + 2 * r.lc * DE * E;
    // DM2
    dxdt[1] = -(r.lc + r.mu_NE + r.g + r.la) * DM2 +
      (r.la * DE + 2 * r.lc * DE * E) * DA3;
    // DM3
    dxdt[2] = -(r.lc + r.mu_NE + r.la) * DM3 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA3;
    // E
    dxdt[3] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
    // DA3
    dxdt[4] = -r.g * DA3 + r.g * DM3;
  }
};

struct interval2_EC_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 4; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DE  = x[0];
    auto DM3 = x[1];
    auto E   = x[2];
    auto DA3 = x[3];
    // DE
    dxdt[0] = -(r.lc + r.mu_E) * DE + 2 * r.lc * DE * E;
    // DM3
    dxdt[1] = -(r.lc + r.mu_NE + r.la) * DM3 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA3;
    // E
    dxdt[2] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
    // DA3
    dxdt[3] = -r.g * DA3 + r.g * DM3;
  }
};

struct interval3_ES_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 7; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DE  = x[0];
    auto DM1 = x[1];
    auto DM2 = x[2];
    auto DM3 = x[3];
    auto E   = x[4];
    auto DA2 = x[5];
    auto DA3 = x[6];
    // DE
    dxdt[0] = -(r.lc + r.mu_E) * DE + 2 * r.lc * DE * E;
    // DM1
    dxdt[1] = -(r.lc + r.mu_NE + r.la + r.g) * DM1 + r.g * DM2 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA2;
    // DM2
    dxdt[2] = -(r.lc + r.mu_NE + r.la) * DM2 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA2 +
      (r.la * DE + 2 * r.lc * DE * E) * DA3;
    // DM3
    dxdt[3] = -(r.lc + r.mu_NE + r.la) * DM3 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA3;
    // E
    dxdt[4] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
    // DA2
    dxdt[5] = -r.g * DA2 + r.g * DM2;
    // DA3
    dxdt[6] = -r.g * DA3 + r.g * DM3;
  }
};

struct interval3_NE_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 4; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DM1 = x[0];
    auto DM2 = x[1];
    auto E   = x[2];
    auto DA2 = x[3];
    // DM1
    dxdt[0] = -(r.lc + r.mu_NE + r.la + r.g) * DM1 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA2 + r.g * DM2;
    // DM2
    dxdt[1] = -(r.lc + r.mu_NE + r.la) * DM2 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA2;
    // E
    dxdt[2] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
    // DA2
    dxdt[3] = -r.g * DA2 + r.g * DM2;
  }
};

struct interval4_time_dep : public interval_time {
  using interval_time::interval_time;

  size_t size() const noexcept { return 3; }

  void operator()(const std::vector<double>& x,
                  std::vector<double>& dxdt,
                  const double t) const {
    const auto r = rates(t);
    auto DA1 = x[0];
    auto DM1 = x[1];
    auto E   = x[2];
    // DA1
    dxdt[0] = -r.g * DA1 + r.g * DM1;
    // DM1
    dxdt[1] = -(r.lc + r.mu_NE + r.la) * DM1 +
      (r.mu_NE + r.la * E + r.lc * E * E) * DA1;
    // E
    dxdt[2] = r.mu_E - (r.mu_E + r.lc) * E + r.lc * E * E;
  }
};

}   // namespace loglik_time
