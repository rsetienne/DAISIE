// Integrator of the systems of ordinary differential equations of the
// DAISIE_A likelihood (R/DAISIE_A_loglik_DE.R and R/DAISIE_A_loglik_Q.R).
//
// The right-hand side is a sum of terms
//   dy[target] += coef * y[f_1] * ... * y[f_m]    (m >= 0)
// given as templates that are applied at offsets: a template index >= 0 is
// relative to the offset of the instance, an index < 0 is the absolute index
// -(index + 1). In this way the equations of the observed branches, which
// all have the same form, are given once.

#include "config.h"  // NOLINT [build/include_subdir]
#include <Rcpp.h>
#include <boost/numeric/odeint.hpp>
#include <vector>
#include <string>
#include <stdexcept>

namespace {

using state_t = std::vector<double>;

struct Template {
  std::vector<int> tgt;
  std::vector<double> coef;
  std::vector<int> fs;   // factor start per term (size: terms + 1)
  std::vector<int> fi;   // factor indices
  // linear templates: every term has exactly one local factor (loc); the
  // product of the coefficient and the global factors is the same for all
  // instances and is computed once per evaluation (in g)
  bool linear = false;
  std::vector<int> loc;
  mutable std::vector<double> g;
  void classify() {
    linear = !tgt.empty();
    loc.assign(tgt.size(), -1);
    for (size_t q = 0; q < tgt.size() && linear; ++q) {
      int nloc = 0;
      for (int p = fs[q]; p < fs[q + 1]; ++p) {
        if (fi[p] >= 0) {
          ++nloc;
          loc[q] = fi[p];
        }
      }
      if (nloc != 1) linear = false;
    }
    g.assign(tgt.size(), 0.0);
  }
};

struct Instance {
  int tpl;
  int off;
};

struct TermRhs {
  const std::vector<Template>* tpl;
  const std::vector<Instance>* inst;
  long long* n_eval;

  void operator()(const state_t& y, state_t& dy, double /* t */) const {
    std::fill(dy.begin(), dy.end(), 0.0);
    for (const Template& T : *tpl) {
      if (!T.linear) continue;
      for (size_t q = 0; q < T.tgt.size(); ++q) {
        double v = T.coef[q];
        for (int p = T.fs[q]; p < T.fs[q + 1]; ++p) {
          const int f = T.fi[p];
          if (f < 0) v *= y[-f - 1];
        }
        T.g[q] = v;
      }
    }
    for (const Instance& in : *inst) {
      const Template& T = (*tpl)[in.tpl];
      const int off = in.off;
      const size_t nt = T.tgt.size();
      if (T.linear) {
        const double* yo = y.data() + off;
        for (size_t q = 0; q < nt; ++q) {
          const double v = T.g[q] * yo[T.loc[q]];
          const int t = T.tgt[q];
          dy[t >= 0 ? off + t : -t - 1] += v;
        }
        continue;
      }
      for (size_t q = 0; q < nt; ++q) {
        double v = T.coef[q];
        for (int p = T.fs[q]; p < T.fs[q + 1]; ++p) {
          const int f = T.fi[p];
          v *= y[f >= 0 ? off + f : -f - 1];
        }
        const int t = T.tgt[q];
        dy[t >= 0 ? off + t : -t - 1] += v;
      }
    }
    ++(*n_eval);
  }
};

struct StepLimit {
  long long max_steps;
  long long* steps;
  void operator()(const state_t& /* y */, double /* t */) const {
    if (++(*steps) > max_steps) {
      throw std::runtime_error("DAISIE_A likelihood: maximum number of "
                               "integration steps reached");
    }
  }
};

std::vector<Template> read_templates(SEXP x) {
  Rcpp::List L(x);
  std::vector<Template> out(L.size());
  for (R_xlen_t a = 0; a < L.size(); ++a) {
    Rcpp::List t = L[a];
    Template& T = out[a];
    T.tgt = Rcpp::as<std::vector<int>>(t["target"]);
    T.coef = Rcpp::as<std::vector<double>>(t["coef"]);
    T.fs = Rcpp::as<std::vector<int>>(t["fstart"]);
    T.fi = Rcpp::as<std::vector<int>>(t["fidx"]);
    if (T.coef.size() != T.tgt.size() || T.fs.size() != T.tgt.size() + 1) {
      throw std::invalid_argument("inconsistent template");
    }
    T.classify();
  }
  return out;
}

}  // namespace

extern "C" SEXP DAISIE_A_terms_integrate_cpp(SEXP y0SEXP, SEXP timesSEXP,
                                             SEXP tplSEXP, SEXP instSEXP,
                                             SEXP ctrlSEXP) {
  BEGIN_RCPP
  using namespace boost::numeric::odeint;
  state_t y = Rcpp::as<state_t>(y0SEXP);
  Rcpp::NumericVector times(timesSEXP);
  std::vector<Template> tpl = read_templates(tplSEXP);
  Rcpp::IntegerMatrix im(instSEXP);
  std::vector<Instance> inst(im.nrow());
  for (int r = 0; r < im.nrow(); ++r) {
    inst[r] = Instance{im(r, 0), im(r, 1)};
    if (inst[r].tpl < 0 || inst[r].tpl >= static_cast<int>(tpl.size())) {
      throw std::invalid_argument("unknown template");
    }
  }
  // check the indices once
  const int ny = static_cast<int>(y.size());
  for (const Instance& in : inst) {
    const Template& T = tpl[in.tpl];
    for (int t : T.tgt) {
      const int a = t >= 0 ? in.off + t : -t - 1;
      if (a < 0 || a >= ny) throw std::invalid_argument("target out of range");
    }
    for (int f : T.fi) {
      const int a = f >= 0 ? in.off + f : -f - 1;
      if (a < 0 || a >= ny) throw std::invalid_argument("factor out of range");
    }
  }
  Rcpp::List ctrl(ctrlSEXP);
  const double atol = Rcpp::as<double>(ctrl["atol"]);
  const double rtol = Rcpp::as<double>(ctrl["rtol"]);
  const std::string method = Rcpp::as<std::string>(ctrl["method"]);
  const long long max_steps =
    static_cast<long long>(Rcpp::as<double>(ctrl["max_steps"]));
  long long n_eval = 0;
  long long steps = 0;
  TermRhs rhs{&tpl, &inst, &n_eval};
  StepLimit obs{max_steps, &steps};
  for (R_xlen_t k = 1; k < times.size(); ++k) {
    const double t0 = times[k - 1];
    const double t1 = times[k];
    if (!(t1 > t0)) continue;
    const double dt = 0.01 * (t1 - t0);
    if (method == "dopri5") {
      integrate_adaptive(make_controlled<runge_kutta_dopri5<state_t>>(atol, rtol),
                         rhs, y, t0, t1, dt, obs);
    } else if (method == "cash_karp54") {
      integrate_adaptive(make_controlled<runge_kutta_cash_karp54<state_t>>(atol, rtol),
                         rhs, y, t0, t1, dt, obs);
    } else if (method == "fehlberg78") {
      integrate_adaptive(make_controlled<runge_kutta_fehlberg78<state_t>>(atol, rtol),
                         rhs, y, t0, t1, dt, obs);
    } else {
      throw std::invalid_argument("unknown integration method: " + method);
    }
  }
  Rcpp::NumericVector out(y.begin(), y.end());
  out.attr("n_eval") = static_cast<double>(n_eval);
  out.attr("n_steps") = static_cast<double>(steps);
  return out;
  END_RCPP
}

// the right-hand side at y (for tests)
extern "C" SEXP DAISIE_A_terms_rhs_cpp(SEXP ySEXP, SEXP tplSEXP,
                                       SEXP instSEXP) {
  BEGIN_RCPP
  state_t y = Rcpp::as<state_t>(ySEXP);
  std::vector<Template> tpl = read_templates(tplSEXP);
  Rcpp::IntegerMatrix im(instSEXP);
  std::vector<Instance> inst(im.nrow());
  for (int r = 0; r < im.nrow(); ++r) inst[r] = Instance{im(r, 0), im(r, 1)};
  long long n_eval = 0;
  TermRhs rhs{&tpl, &inst, &n_eval};
  state_t dy(y.size());
  rhs(y, dy, 0.0);
  return Rcpp::NumericVector(dy.begin(), dy.end());
  END_RCPP
}
