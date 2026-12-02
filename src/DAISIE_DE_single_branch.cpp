//
//  Copyright (c) 2025 Thijs Janzen
//
//  Distributed under the Boost Software License, Version 1.0. (See
//  accompanying file LICENSE_1_0.txt or copy at
//  http://www.boost.org/LICENSE_1_0.txt)

#include <cstdlib>    // std::getenv, std::atoi
#include <vector>
#include <chrono>
#include <string>
#include <utility>
#include <algorithm>
#include <memory>
#include "config.h"    // NOLINT [build/include_subdir]
#include <Rcpp.h>
#include "DAISIE_DE_rhs.h"   // NOLINT [build/include_subdir]
#include "DAISIE_DE_rhs_time.h"   // NOLINT [build/include_subdir]
#include "DAISIE_DE_odeint.h"    // NOLINT [build/include_subdir]

template <typename ODE>
std::vector<double> solve_branch(std::unique_ptr<ODE> od,
                                 const std::vector<double>& states,
                                 const std::array<double, 2>& forTime,
                                 const std::string& method,
                                 double atol,
                                 double rtol) {
  auto t0 = std::min(forTime[0], forTime[1]);
  auto t1 = std::max(forTime[0], forTime[1]);

  auto states_out = std::vector<double>(states.begin(), states.end());

  auto workhorse = Integrator<ODE, odeintcpp::no_normalization>(std::move(od), method, atol, rtol);

  workhorse(states_out, t0, t1);

  return states_out;
}

template <typename ODE>
std::vector<std::vector<double>> solve_branch_times(std::unique_ptr<ODE> od,
                                                    const std::vector<double>& states,
                                                    const std::vector<double>& forTime,
                                                    const std::string& method,
                                                    double atol,
                                                    double rtol) {
  std::vector< std::vector<double > > states_out;
  std::vector<double> times(forTime.begin(), forTime.end());

  auto workhorse = Integrator<ODE, odeintcpp::no_normalization>(std::move(od), method, atol, rtol);

  std::vector<double> states_in(states.begin(), states.end());

  workhorse(states_in, times, &states_out);

  return states_out;
}

template <typename ODE>
Rcpp::List calc_ll_single_branch(std::unique_ptr<ODE> od,
                                 const Rcpp::NumericVector& states,
                                 const Rcpp::NumericVector& forTime,
                                 const std::string& method,
                                 double atol,
                                 double rtol) {
    if (forTime.size() == 2) {
      auto states_out = solve_branch(std::move(od), std::vector<double>(states.begin(), states.end()), {forTime[0], forTime[1]}, method, atol, rtol);
      return Rcpp::List::create(Rcpp::Named("states") = states_out);
    } else if (forTime.size() < 2) {
      throw std::invalid_argument("forTime should have at least 2 entries");
    }

    // and if forTime is a vector:
    auto states_out = solve_branch_times(std::move(od), std::vector<double>(states.begin(), states.end()), std::vector<double>(forTime.begin(), forTime.end()), method, atol, rtol);

    return Rcpp::List::create(Rcpp::Named("states") = states_out);

}

enum class string_code {
  interval2_NE,
  interval2_ES,
  interval2_EC,
  interval3_ES,
  interval3_NE,
  interval4
};

string_code hash_string(const std::string& s) {
  if (s == "interval2_NE") return string_code::interval2_NE;
  if (s == "interval2_ES") return string_code::interval2_ES;
  if (s == "interval2_EC") return string_code::interval2_EC;
  if (s == "interval3_ES") return string_code::interval3_ES;
  if (s == "interval3_NE") return string_code::interval3_NE;
  if (s == "interval4")    return string_code::interval4;

  return string_code::interval4;
}


Rcpp::List DAISIE_DE_cpp_solve_local(const double& lambda_c,
                               const double& lambda_a,
                               const double& mu_E,
                               const double& mu_NE,
                               const double& gamma,
                               const std::string& chosen_interval,
                               const std::string& inte_method,
                               const Rcpp::NumericVector& init_states,
                               const Rcpp::NumericVector& time,
                               double atol,
                               double rtol) {

  switch( hash_string(chosen_interval)) {
    case string_code::interval2_NE:
      return calc_ll_single_branch(std::make_unique<loglik::interval2_NE>(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
    case string_code::interval2_ES:
      return calc_ll_single_branch(std::make_unique<loglik::interval2_ES>(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
    case string_code::interval2_EC:
      return calc_ll_single_branch(std::make_unique<loglik::interval2_EC>(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
    case string_code::interval3_ES:
      return calc_ll_single_branch(std::make_unique<loglik::interval3_ES>(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
    case string_code::interval3_NE:
      return calc_ll_single_branch(std::make_unique<loglik::interval3_NE>(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
    case string_code::interval4:
      return calc_ll_single_branch(std::make_unique<loglik::interval4   >(lambda_c, lambda_a, mu_E, mu_NE, gamma), init_states, time, inte_method, atol, rtol);
  }
  return NA_REAL;
}


//' Wrapper for the DAISIE_DE integrator
//'
//' @description This is the rcpp function to do single branch DAISIE_DE calculations
//' @name DAISIE_DE_cpp_solve
//' @export DAISIE_DE_cpp_solve
//' @return list
RcppExport SEXP DAISIE_DE_cpp_solve(SEXP lambda_cSEXP, SEXP lambda_aSEXP, SEXP mu_ESEXP, SEXP mu_NESEXP, SEXP gammaSEXP,
                                    SEXP chosen_intervalSEXP, SEXP inte_methodSEXP,
                                    SEXP init_statesSEXP, SEXP timeSEXP,
                                    SEXP atolSEXP, SEXP rtolSEXP) {
  BEGIN_RCPP
  Rcpp::RObject rcpp_result_gen;
  Rcpp::RNGScope rcpp_rngScope_gen;
  Rcpp::traits::input_parameter< double >::type lambda_c(lambda_cSEXP);
  Rcpp::traits::input_parameter< double >::type lambda_a(lambda_aSEXP);
  Rcpp::traits::input_parameter< double >::type mu_E(mu_ESEXP);
  Rcpp::traits::input_parameter< double >::type mu_NE(mu_NESEXP);
  Rcpp::traits::input_parameter< double >::type gamma(gammaSEXP);

  Rcpp::traits::input_parameter< std::string >::type chosen_interval(chosen_intervalSEXP);
  Rcpp::traits::input_parameter< std::string >::type inte_method(inte_methodSEXP);

  Rcpp::traits::input_parameter< Rcpp::NumericVector >::type init_states(init_statesSEXP);
  Rcpp::traits::input_parameter< Rcpp::NumericVector >::type time(timeSEXP);

  Rcpp::traits::input_parameter< double >::type atol(atolSEXP);
  Rcpp::traits::input_parameter< double >::type rtol(rtolSEXP);

  rcpp_result_gen = Rcpp::wrap(DAISIE_DE_cpp_solve_local(lambda_c, lambda_a, mu_E, mu_NE, gamma, chosen_interval, inte_method, init_states, time, atol, rtol));
  return rcpp_result_gen;
  END_RCPP
}


// Time-dependent version (island ontogeny / sea level), see DAISIE_DE_rhs_time.h
Rcpp::List DAISIE_DE_cpp_solve_time_dep_local(const std::vector<double>& pars,
                                              const std::string& chosen_interval,
                                              const std::string& inte_method,
                                              const Rcpp::NumericVector& init_states,
                                              const Rcpp::NumericVector& time,
                                              double atol,
                                              double rtol) {
  using namespace loglik_time;
  if (chosen_interval == "interval2_NE_time_dep")
    return calc_ll_single_branch(std::make_unique<interval2_NE_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  if (chosen_interval == "interval2_ES_time_dep")
    return calc_ll_single_branch(std::make_unique<interval2_ES_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  if (chosen_interval == "interval2_EC_time_dep")
    return calc_ll_single_branch(std::make_unique<interval2_EC_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  if (chosen_interval == "interval3_ES_time_dep")
    return calc_ll_single_branch(std::make_unique<interval3_ES_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  if (chosen_interval == "interval3_NE_time_dep")
    return calc_ll_single_branch(std::make_unique<interval3_NE_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  if (chosen_interval == "interval4_time_dep")
    return calc_ll_single_branch(std::make_unique<interval4_time_dep>(pars), init_states, time, inte_method, atol, rtol);
  throw std::invalid_argument("DAISIE_DE_cpp_solve_time_dep: unknown interval '" + chosen_interval + "'");
}


//' Wrapper for the time-dependent DAISIE_DE integrator
//'
//' @description Single branch DAISIE_DE calculations with rates that depend
//' on island area (island ontogeny / sea level)
//' @name DAISIE_DE_cpp_solve_time_dep
//' @export DAISIE_DE_cpp_solve_time_dep
//' @return list
RcppExport SEXP DAISIE_DE_cpp_solve_time_dep(SEXP parsSEXP,
                                             SEXP chosen_intervalSEXP, SEXP inte_methodSEXP,
                                             SEXP init_statesSEXP, SEXP timeSEXP,
                                             SEXP atolSEXP, SEXP rtolSEXP) {
  BEGIN_RCPP
  Rcpp::RObject rcpp_result_gen;
  Rcpp::RNGScope rcpp_rngScope_gen;
  Rcpp::traits::input_parameter< std::vector<double> >::type pars(parsSEXP);
  Rcpp::traits::input_parameter< std::string >::type chosen_interval(chosen_intervalSEXP);
  Rcpp::traits::input_parameter< std::string >::type inte_method(inte_methodSEXP);
  Rcpp::traits::input_parameter< Rcpp::NumericVector >::type init_states(init_statesSEXP);
  Rcpp::traits::input_parameter< Rcpp::NumericVector >::type time(timeSEXP);
  Rcpp::traits::input_parameter< double >::type atol(atolSEXP);
  Rcpp::traits::input_parameter< double >::type rtol(rtolSEXP);

  rcpp_result_gen = Rcpp::wrap(DAISIE_DE_cpp_solve_time_dep_local(pars, chosen_interval, inte_method, init_states, time, atol, rtol));
  return rcpp_result_gen;
  END_RCPP
}
