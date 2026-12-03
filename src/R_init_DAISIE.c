//
//  Copyright (c) 2023, Hanno Hildenbrandt
//
//  Distributed under the Boost Software License, Version 1.0. (See
//  accompanying file LICENSE_1_0.txt or copy at
//  http://www.boost.org/LICENSE_1_0.txt)
//

// [[Rcpp::plugins(cpp14)]]

#include"config.h"
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* .Fortran calls */
extern void F77_NAME(daisie_fill1d)(double *vec, int *DIMP, double *parms, int *II);
extern void F77_NAME(daisie_initmod)(void (*steadyparms)(int *, double *));
extern void F77_NAME(daisie_initmod3)(void (*steadyparms)(int *, double *));
extern void F77_NAME(daisie_runmod)(int *neq, double *t, double *Conc, double *dConc, double *yout, int *ip);
extern void F77_NAME(daisie_runmod1)(int *neq, double *t, double *Conc, double *dConc, double *yout, int *ip);
extern void F77_NAME(daisie_runmod2)(int *neq, double *t, double *Conc, double *dConc, double *yout, int *ip);
extern void F77_NAME(daisie_runmod3)(int *neq, double *t, double *Conc, double *dConc, double *yout, int *ip);

static const R_FortranMethodDef FortranEntries[] = {
  {"daisie_fill1d", (DL_FUNC) &F77_NAME(daisie_fill1d),  4},
  {"daisie_initmod", (DL_FUNC) &F77_NAME(daisie_initmod),  1},
  {"daisie_initmod3", (DL_FUNC) &F77_NAME(daisie_initmod3),  1},
  {"daisie_runmod", (DL_FUNC) &F77_NAME(daisie_runmod),  6},
  {"daisie_runmod1", (DL_FUNC) &F77_NAME(daisie_runmod1),  6},
  {"daisie_runmod2", (DL_FUNC) &F77_NAME(daisie_runmod2),  6},
  {"daisie_runmod3", (DL_FUNC) &F77_NAME(daisie_runmod3),  6},
  {NULL, NULL, 0}
};


/* C bindings */
extern SEXP daisie_odeint_iw_num_threads(SEXP);
extern SEXP daisie_odeint_cs_max_steps(SEXP);
extern SEXP daisie_odeint_iw(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_odeint_iw_direct(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_iw_rhs_eval(SEXP, SEXP);
extern SEXP daisie_iw_rhs_eval_direct(SEXP, SEXP);
extern SEXP daisie_iw_state_index(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_iw_state_index_tri(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_iw_layout(SEXP, SEXP, SEXP);
extern SEXP daisie_iw_event(SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_iw_normalize(SEXP);
extern SEXP daisie_odeint_cs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_odeint_cs_time(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_sim_rcpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP daisie_sim_engine(SEXP);
extern SEXP DAISIE_DE_cpp_solve(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP DAISIE_DE_cpp_solve_complex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP DAISIE_A_sim_cpp(SEXP);
extern SEXP DAISIE_A_sim_batch_cpp(SEXP, SEXP);
extern SEXP DAISIE_A_terms_integrate_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP DAISIE_A_terms_rhs_cpp(SEXP, SEXP, SEXP);
extern SEXP DAISIE_DE_cpp_solve_series(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

extern SEXP TRAISIE_calc_ll_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP TRAISIE_branch_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP TRAISIE_calc_ll_cpp_complex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP TRAISIE_branch_cpp_complex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);


extern SEXP TRAISIE_series_cpp(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef CallEntries[] = {
  {"daisie_odeint_iw_num_threads", (DL_FUNC) &daisie_odeint_iw_num_threads, 1},
  {"daisie_odeint_cs_max_steps", (DL_FUNC) &daisie_odeint_cs_max_steps, 1},
  {"daisie_odeint_iw", (DL_FUNC) &daisie_odeint_iw, 6},
  {"daisie_odeint_iw_direct", (DL_FUNC) &daisie_odeint_iw_direct, 6},
  {"daisie_iw_rhs_eval", (DL_FUNC) &daisie_iw_rhs_eval, 2},
  {"daisie_iw_rhs_eval_direct", (DL_FUNC) &daisie_iw_rhs_eval_direct, 2},
  {"daisie_iw_state_index", (DL_FUNC) &daisie_iw_state_index, 5},
  {"daisie_iw_state_index_tri", (DL_FUNC) &daisie_iw_state_index_tri, 6},
  {"daisie_iw_layout", (DL_FUNC) &daisie_iw_layout, 3},
  {"daisie_iw_event", (DL_FUNC) &daisie_iw_event, 4},
  {"daisie_iw_normalize", (DL_FUNC) &daisie_iw_normalize, 1},
  {"daisie_odeint_cs", (DL_FUNC) &daisie_odeint_cs, 9},
  {"daisie_odeint_cs_time", (DL_FUNC) &daisie_odeint_cs_time, 9},

  {"daisie_sim_rcpp", (DL_FUNC) &daisie_sim_rcpp, 8},
  {"daisie_sim_engine", (DL_FUNC) &daisie_sim_engine, 1},

  {"DAISIE_DE_cpp_solve", (DL_FUNC) &DAISIE_DE_cpp_solve, 11},
  {"DAISIE_DE_cpp_solve_complex", (DL_FUNC) &DAISIE_DE_cpp_solve_complex, 11},
  {"DAISIE_A_sim_cpp", (DL_FUNC) &DAISIE_A_sim_cpp, 1},
  {"DAISIE_A_sim_batch_cpp", (DL_FUNC) &DAISIE_A_sim_batch_cpp, 2},
  {"DAISIE_A_terms_integrate_cpp", (DL_FUNC) &DAISIE_A_terms_integrate_cpp, 5},
  {"DAISIE_A_terms_rhs_cpp", (DL_FUNC) &DAISIE_A_terms_rhs_cpp, 3},
  {"DAISIE_DE_cpp_solve_series", (DL_FUNC) &DAISIE_DE_cpp_solve_series, 12},
  {"TRAISIE_calc_ll_cpp", (DL_FUNC) &TRAISIE_calc_ll_cpp, 15},
  {"TRAISIE_branch_cpp", (DL_FUNC) &TRAISIE_branch_cpp, 13},
  {"TRAISIE_calc_ll_cpp_complex", (DL_FUNC) &TRAISIE_calc_ll_cpp_complex, 15},
  {"TRAISIE_branch_cpp_complex", (DL_FUNC) &TRAISIE_branch_cpp_complex, 13},

  {"TRAISIE_series_cpp", (DL_FUNC) &TRAISIE_series_cpp, 8},

  {NULL, NULL, 0}
};


void R_init_DAISIE(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, CallEntries, FortranEntries, NULL);
  R_useDynamicSymbols(dll, TRUE);
}
