#include <Rcpp.h>
#include <R_ext/Rdynload.h>
#include <algorithm>
#include <numeric>
#include <vector>
#include "ctm.h"

using namespace Rcpp;

// Derivatives for the ABM model
//
// The model is in rates_core(), which has two entry points:
// 1) rates_derivs(): compiled function called directly by deSolve::lsoda() (func = 'rates_derivs', dllname = 'ABM'),
//    used by abm_regular() and abm_variable() through runLsoda(). Parameters are set once per lsoda() call
//    with rates_set_pars(), so no R code runs during integration.
// 2) rates_cpp(): R-callable version returning list(derivatives, out), for testing and debugging
//    (runLsoda(..., compiled = FALSE) uses it as an R function in lsoda()).
//
// Notes on speed: rates_core() is called very many times (~100 000 times for a 10 year simulation)
// so it avoids 1) calls back to R, 2) allocation of R vectors, and 3) name lookups in the parameter list
// (parameters are accessed by position through p_idx, see pars_indices.R).
// Time-variable inputs are interpolated here from tables made by makeInterpTab().

// Inhibition factor (Weibull dose-response): 1 up to c0, 0.5 at IC50, n sets the steepness
static inline double weibull_inhib(double c, double c0, double IC50, double n) {
  if (c <= c0) return 1.0;
  return std::exp(-0.6931471805599453 * std::pow((c - c0) / (IC50 - c0), n));
}

// Interpolation equivalent to stats::approxfun(x, y, method, rule = 2, f = 0)
// method 0 = linear, 1 = constant (f = 0, i.e., value of left knot)
// x must be sorted and without duplicates (ensured by makeInterpTab())
static inline double interp1(double xout, const double *x, const double *y, int n, int method) {
  if (n == 1 || xout <= x[0]) return y[0];
  if (xout >= x[n - 1]) return y[n - 1];
  // First knot > xout
  int j = std::upper_bound(x, x + n, xout) - x;
  int i = j - 1;
  if (method == 1) return y[i];
  return y[i] + (y[j] - y[i]) * (xout - x[i]) / (x[j] - x[i]);
}

// Interpolate column `col` of a table created by makeInterpTab() in R:
// list(time = numeric, y = numeric matrix (n time x k columns), method = integer)
static inline double interpTab(SEXP tab, double xout, int col = 0) {
  SEXP x = VECTOR_ELT(tab, 0);
  SEXP y = VECTOR_ELT(tab, 1);
  int method = Rf_asInteger(VECTOR_ELT(tab, 2));
  int n = Rf_length(x);
  // Matrix is column-major, so column col starts at col * n
  return interp1(xout, REAL(x), REAL(y) + (R_xlen_t)col * n, n, method);
}

static inline int interpTabNcol(SEXP tab) {
  return Rf_ncols(VECTOR_ELT(tab, 1));
}

// pH from sulfate concentration for acidified pig slurry (same as H2SO4_titrat(), class_anim = "pig")
static double pH_from_SO4_pig(double conc_SO4) {
  static const double cSO4[14] = {0, 0.237188238, 0.474376476, 0.711564714, 0.948752952,
                                  1.18594119, 1.423129427, 1.660317665, 1.897505903,
                                  2.134694141, 2.371882379, 2.609070617, 2.846258855,
                                  3.083447093};
  static const double pHv[14] = {7, 6.6375, 6.435, 6.2925, 6.1475, 5.9975, 5.845,
                                 5.67, 5.495, 5.325, 5.1575, 5, 4.875, 4.755};
  return interp1(conc_SO4, cSO4, pHv, 14, 0);
}

// Number of derivatives and other output values
static void rates_dims(SEXP parms, const double *p_idx, int &nn, int &n_out) {
  int n_mic = Rf_asInteger(VECTOR_ELT(parms, (R_xlen_t)p_idx[2]));
  int n_cf = interpTabNcol(VECTOR_ELT(parms, (R_xlen_t)p_idx[61]));
  nn = n_mic + 45;
  n_out = 9 + n_cf + 4 + 11 * n_mic + 1 + 3;
}

// Model: writes derivatives (length nn) and other output (length n_out, see rates_dims())
// parms: parameter list (prepared by prepRatesPars()), p_idx: positions of parameters in parms
static void rates_core(double t, const double *y_in, int ny, SEXP parms, const double *p_idx,
                       double *derivatives, double *out) {

  // Parameter access by position (see pars_indices.R)
  auto P = [&](int i) -> SEXP { return VECTOR_ELT(parms, (R_xlen_t)p_idx[i]); };
  auto D = [&](int i) -> double { return Rf_asReal(P(i)); };
  // Pointer to numeric vector (all vector parameters are REALSXP, checked in R)
  auto V = [&](int i) -> const double* { return REAL(P(i)); };

  int n_mic = Rf_asInteger(P(2));

  // Local copy of state variables, with negative or zero values set to a small positive value
  std::vector<double> y(y_in, y_in + ny);
  for (int i = 0; i < ny; ++i) {
    if (y[i] < 1E-10) y[i] = 1E-10;
  }

  double slurry_prod_rate = D(0);
  double t_run = D(1);

  // Extract state variable values from y argument
  const double *xa = &y[0];
  double slurry_mass = y[n_mic];
  double xa_dead = y[n_mic+1];
  double RFd = y[n_mic+2];
  double VSd = y[n_mic+5];
  double starch = y[n_mic+6];
  double CPs = y[n_mic+7];
  double CPf = y[n_mic+8];
  double Cfat = y[n_mic+9];
  double VFA = y[n_mic+10];
  double urea = y[n_mic+11];
  double TAN = y[n_mic+12];
  double sulfate = y[n_mic+13];
  double sulfide = y[n_mic+14];
  // n_mic+15 to n_mic+38 and n_mic+40 to n_mic+41 are cumulative variables, see derivatives below
  double VFA_C = y[n_mic+39];
  // H2 pool (g COD), used only if some methanogen group consumes H2 (sub_H2 = 1), see below
  double H2_pool = y[n_mic+42];

  // Substrate of each microbial group: 1 = H2 pool (hydrogenotrophic), 0 = VFA pool (acetate etc.)
  // Without any H2 consumer, fermentation H2 goes to the VFA pool (lumped acetate + H2, as in earlier versions)
  const double *sub_H2 = REAL(P(65));
  bool H2_split = false;
  for (int i = 0; i < n_mic; ++i) if (sub_H2[i] > 0.5) H2_split = true;

  double time_sum = t + t_run; // Time since start of complete simulation

  // Adjust slurry_prod_rate if grazing
  double t_max_graze = D(57);
  if (t_max_graze != 0.0){
    double t_year = time_sum - floor(time_sum/365) * 365;
    double t_min_graze = D(56);
    double slurry_graze_reduc = D(58);
    if(t_year >= t_min_graze && t_year <= t_max_graze){
      slurry_prod_rate *= slurry_graze_reduc;
    }
  }

  // pH and temperature from interpolation tables (constant input = table with 1 row)
  double pH = interpTab(P(60), time_sum);
  // pH = -1 is code for calculation from sulfate concentration (pH = 'calc')
  if (pH == -1.0) {
    pH = pH_from_SO4_pig(sulfate / slurry_mass);
  }

  double temp_C = interpTab(P(59), time_sum);
  if (temp_C <= 0.0) temp_C = 0.00001;
  double temp_K = temp_C + 273.15;
  double temp_standard = D(3);

  // Arrhenius parms for hydrolysis
  const double *A = V(4);
  const double *E = V(5);
  int n_alpha = Rf_length(P(4));
  const double *scale = V(6);
  double scale_ks_coefficient = scale[0];
  double scale_qhat_opt = scale[1];
  double scale_xa_fresh = scale[2];
  double scale_yield = scale[3];
  double scale_alpha_opt = scale[4];

  double R = D(7);
  double alpha_opt_scale_type = D(8);

  // Hydrolysis rates with Arrhenius function
  // Order: xa_dead, starch, Cfat, CPs, CPf, RFd, VSd, urea
  std::vector<double> alpha(n_alpha);
  for (int i = 0; i < n_alpha; ++i) {
    alpha[i] = A[i] * exp(-E[i] / (R * temp_K));
  }
  for (int i = 0; i <= 6; ++i) alpha[i] = alpha[i] * scale_alpha_opt * alpha_opt_scale_type;

  double alpha_xa_dead = alpha[0];
  double alpha_starch = alpha[1];
  double alpha_Cfat = alpha[2];
  double alpha_CPs = alpha[3];
  double alpha_CPf = alpha[4];
  double alpha_RFd = alpha[5];
  double alpha_VSd = alpha[6];
  double alpha_urea = alpha[7];

  const double *T_opt = V(9);
  const double *T_min = V(10);
  const double *T_max = V(11);
  const double *qhat_opt = V(12);
  const double *T_tail = V(68);
  const double *tail_Q10 = V(69);

  // Microbial substrate utilization rate
  std::vector<double> qhat(n_mic);
  for (int i = 0; i < n_mic; ++i) {
    qhat[i] = scale_qhat_opt * ctm_tail(temp_K, T_opt[i], T_min[i], T_max[i], qhat_opt[i], T_tail[i], tail_Q10[i]);
  }

  // Decay of microorganisms: group-specific rate (decay_rate) at 313 K, faster decay at higher temp up until 313 K, 
  // above which decay is constant at decay_rate
  // Below 313 K: CTM (T_min 273 K, zero decay at 0 deg C) if decay_Q10 = 0 (default), otherwise Q10 function
  const double *decay_rate_opt = V(13);
  const double *decay_Q10 = V(70);
  std::vector<double> decay_rate(n_mic);
  for (int i = 0; i < n_mic; ++i) {
    decay_rate[i] = (temp_K > 313) ? decay_rate_opt[i] :
      (decay_Q10[i] > 0 ? decay_rate_opt[i] * std::pow(decay_Q10[i], (temp_K - 313) / 10.0) :
                          ctm1(temp_K, 313, 273, 325, decay_rate_opt[i]));
  }

  double g_NH4 = D(14);
  bool pH_inhib_overrule = Rf_asLogical(P(15));
  double pH_floor = D(16);
  const double *pH_LL = V(17);
  const double *pH_UL = V(18);
  // Inhibition: threshold c0 and IC50 per group (g/kg; free NH3-N, NH4+-N, free acetic acid, free H2S-S)
  const double *ki_NH3_c0 = V(19);
  const double *ki_NH3_IC50 = V(20);
  const double *ki_NH4_c0 = V(21);
  const double *ki_NH4_IC50 = V(22);
  const double *ki_HAC_c0 = V(23);
  const double *ki_HAC_IC50 = V(24);
  const double *ki_H2S_c0 = V(25);
  const double *ki_H2S_IC50 = V(26);
  // Weibull exponents, order NH3, NH4, HAC, H2S (ensured by prepRatesPars())
  const double *ki_n = V(27);
  double area = D(28);
  double floor_area = D(29);
  bool resp = Rf_asLogical(P(30));
  const double *kl = V(31);
  const double *i_meth = V(32);
  int n_meth = Rf_length(P(32));
  const double *i_sr = V(33);
  int n_sr = Rf_length(P(33));
  const double *ks_coefficient = V(34);
  double ks_SO4 = D(35);
  double km_urea = D(36);

  double log_HAC = -4.8288 + 21.42/temp_K;
  double log_NH3 = - 0.09046 - 2729.31/temp_K;
  double log_H2S = - 3448.7/temp_K + 47.479 - 7.5227* log(temp_K);

  // Compute the fractions
  double HAC_frac = 1 - (1 / (1 + std::pow(10, -log_HAC - pH)));
  double NH3_frac = 1 / (1 + std::pow(10, -log_NH3 + std::log10(g_NH4) - pH));
  // pH at the pit surface for NH3 emission: pH_surf if given (not NA), otherwise bulk pH + pH_surf_offset
  double pH_surf_fix = D(71);
  double pH_surf = ISNAN(pH_surf_fix) ? pH + D(72) : pH_surf_fix;
  // temperature at the emitting surfaces (pit surface and floor) for NH3 emission: slurry temperature + temp_surf_offset (default 0)
  double temp_K_surf = temp_K + D(82);
  double log_NH3_surf = - 0.09046 - 2729.31/temp_K_surf;
  double NH3_frac_surf = 1 / (1 + std::pow(10, -log_NH3_surf + std::log10(g_NH4) - pH_surf));
  double NH3_frac_floor = 1 / (1 + std::pow(10, -log_NH3_surf + std::log10(g_NH4) - pH_floor));   // floor: surface temperature
  // Floor NH3 emission removed from the pit slurry TAN (TRUE, < 2.0.47) or external (FALSE, default)
  bool NH3_floor_pit = Rf_asLogical(P(73));
  double H2S_frac = 1 - (1 / (1 + std::pow(10, -log_H2S - pH)));

  // Inhibition (all 0 if pH_inhib_overrule, except cum_inhib)
  std::vector<double> NH3_inhib(n_mic), NH4_inhib(n_mic), HAC_inhib(n_mic), H2S_inhib(n_mic), cum_inhib(n_mic);

  if (pH_inhib_overrule) {
    // Compute pH inhibition and set cumulative inhibition = pH_inhib
    for (int i = 0; i < n_mic; ++i) {
      cum_inhib[i] = (1 + 2 * pow(10, 0.5 * (pH_LL[i] - pH_UL[i]))) /
        (1 + pow(10, pH - pH_UL[i]) + pow(10, pH_LL[i] - pH));
    }
  } else {
    double NH3_conc = NH3_frac * TAN / slurry_mass;
    double NH4_conc = (1 - NH3_frac) * TAN / slurry_mass;
    double HAC_conc = HAC_frac * VFA / slurry_mass;
    double H2S_conc = H2S_frac * sulfide / slurry_mass;

    for (int i = 0; i < n_mic; ++i) {
      NH3_inhib[i] = weibull_inhib(NH3_conc, ki_NH3_c0[i], ki_NH3_IC50[i], ki_n[0]);
      NH4_inhib[i] = weibull_inhib(NH4_conc, ki_NH4_c0[i], ki_NH4_IC50[i], ki_n[1]);
      HAC_inhib[i] = weibull_inhib(HAC_conc, ki_HAC_c0[i], ki_HAC_IC50[i], ki_n[2]);
      H2S_inhib[i] = weibull_inhib(H2S_conc, ki_H2S_c0[i], ki_H2S_IC50[i], ki_n[3]);

      // Compute cumulative inhibition
      cum_inhib[i] = HAC_inhib[i] * NH3_inhib[i] * NH4_inhib[i] * H2S_inhib[i];
    }
  }

  // Hydrolysis factors (substrates, not dead biomass or urea; see abm()):
  // (A) inhibition by free acetic acid (Weibull), (B) methanogen biomass X / (K_hyd_X + X) (Contois-type proxy)
  double hyd_HAC_inhib = 1.0;
  {
    double ic50_h = D(75);
    if (std::isfinite(ic50_h)) hyd_HAC_inhib = weibull_inhib(HAC_frac * VFA / slurry_mass, D(74), ic50_h, D(76));
  }
  double hyd_X_factor = 1.0;
  double K_hyd_X = D(77);
  if (K_hyd_X > 0.0) {
    int hyd_X_sub = (int) D(78);
    const double *i_meth_h = V(32);
    int n_meth_h = Rf_length(P(32));
    const double *sub_H2_h = REAL(P(65));
    double X = 0.0;
    for (int i = 0; i < n_meth_h; ++i) {
      int idx = (int) i_meth_h[i];
      bool h2 = sub_H2_h[idx] > 0.5;
      if (hyd_X_sub == 0 || (hyd_X_sub == 1 && !h2) || (hyd_X_sub == 2 && h2)) X += y[idx];
    }
    X /= slurry_mass;
    hyd_X_factor = X / (K_hyd_X + X);
  }
  double hyd_NH4_inhib = 1.0;
  {
    double ic50_n = D(80);
    if (std::isfinite(ic50_n)) hyd_NH4_inhib = weibull_inhib((1 - NH3_frac) * TAN / slurry_mass, D(79), ic50_n, D(81));
  }
  // (D) free H2S (Weibull), as the H2S inhibition of the microbial groups
  double hyd_H2S_inhib = 1.0;
  {
    double ic50_s = D(84);
    if (std::isfinite(ic50_s)) hyd_H2S_inhib = weibull_inhib(H2S_frac * sulfide / slurry_mass, D(83), ic50_s, D(85));
  }
  double hyd_f = hyd_HAC_inhib * hyd_X_factor * hyd_NH4_inhib * hyd_H2S_inhib;
  alpha_starch *= hyd_f; alpha_Cfat *= hyd_f; alpha_CPs *= hyd_f; alpha_CPf *= hyd_f; alpha_RFd *= hyd_f; alpha_VSd *= hyd_f;

  // Henry's constant for NH3
  double H_NH3_surf = 1431 * pow(1.053, (293 - temp_K_surf));   // pit surface and floor (temp_surf_offset)

  // Henry's constant for oxygen
  double kH_oxygen = 0.0013 * exp(1700 * ((1 / temp_K) - (1 / temp_standard))) * 32 * 1000;

  // Mass transfer coefficients (order NH3, NH3_floor, H2S)
  double kl_NH3 = kl[0];
  double kl_NH3_floor = kl[1];
  double kl_H2S = kl[2];

  // Surface fluxes (evaporation, NH3, H2S and N2O emission) fade out as storage empties (half rate at 0.01 kg/m2),
  // because they are calculated from concentrations and would otherwise continue from an empty storage
  double f_empty = slurry_mass / (slurry_mass + 0.01 * area);

  // NH3 emission rates
  double NH3_emis_rate_floor = f_empty * kl_NH3_floor * floor_area * ((NH3_frac_floor * TAN) / slurry_mass) * 1000 / H_NH3_surf;
  double NH3_emis_rate_pit = f_empty * kl_NH3 * area * ((NH3_frac_surf * TAN) / slurry_mass) * 1000 / H_NH3_surf;

  // H2S emission rate
  double H2S_emis_rate = f_empty * kl_H2S * area * ((H2S_frac * sulfide) / slurry_mass) * 1000;

  // Respiration
  double respiration = 0.0;
  double sub_resp = Cfat + CPs + CPf + RFd + starch + VSd;

  if (resp && (slurry_mass / area >= 1)) {
    double kl_oxygen = exp(0.6158816 + 0.09205127 * temp_C);
    respiration = kl_oxygen * area * (kH_oxygen * 0.208) * (sub_resp / slurry_mass) / 100;
  }

  // ks is temp dependent
  std::vector<double> ks(n_mic);
  for (int i = 0; i < n_mic; ++i) {
    ks[i] = ks_coefficient[i] * (0.8157 * exp(-0.063 * temp_C));
  }

  // VFA consumption rates (g/d)
  std::vector<double> rut(n_mic, 0.0);

  // By sulfate reducers, affected by inhibition terms
  for (int i = 0; i < n_sr; ++i) {
    int idx_sr = (int) i_sr[i];
    rut[idx_sr] = ((qhat[idx_sr] * VFA / slurry_mass * xa[idx_sr] / slurry_mass / (scale_ks_coefficient * ks[idx_sr] + VFA / slurry_mass)) * slurry_mass *
      (sulfate / slurry_mass) / (ks_SO4 + sulfate / slurry_mass)) * cum_inhib[idx_sr];
  }

  // By methanogens, affected by inhibition terms
  // Substrate is the H2 pool for hydrogenotrophic groups (sub_H2 = 1), otherwise the VFA pool
  for(int i = 0; i < n_meth; ++i) {
    int idx = (int) i_meth[i];
    double S = (H2_split && sub_H2[idx] > 0.5) ? H2_pool : VFA;
    rut[idx] = ((qhat[idx] * S / (slurry_mass) * xa[idx] / (slurry_mass)) / (scale_ks_coefficient * ks[idx] + S / (slurry_mass)) *
      (slurry_mass)) * cum_inhib[idx];
  }
  // Uptake from the H2 pool and from the VFA pool (sulfate reducers always use the VFA pool)
  double sum_rut_H2 = 0.0;
  if (H2_split) {
    for(int i = 0; i < n_meth; ++i) {
      int idx = (int) i_meth[i];
      if (sub_H2[idx] > 0.5) sum_rut_H2 += rut[idx];
    }
  }

  // Stop if any rut are below 0
  for (int i = 0; i < n_mic; ++i) {
    if (rut[i] < 0) Rcpp::stop("In rates() function rut < 0 or otherwise strange. Check qhat parameters (92gg7)");
  }

  // Urea hydrolysis by Michaelis Menten
  double rut_urea = (alpha_urea * urea) / (km_urea + urea/slurry_mass);

  // Fresh slurry composition, from interpolation table (constant input = table with 1 row)
  // Column order is fixed in R (see conc_fresh_names in internal_helpers.R)
  SEXP cf_tab = P(61);
  int n_cf = interpTabNcol(cf_tab);
  double conc_fresh[15];
  for (int i = 0; i < 15; ++i) conc_fresh[i] = interpTab(cf_tab, time_sum, i);

  double conc_fresh_sulfide = conc_fresh[0];
  double conc_fresh_urea = conc_fresh[1];
  double conc_fresh_sulfate = conc_fresh[2];
  double conc_fresh_TAN = conc_fresh[3];
  double conc_fresh_starch = conc_fresh[4];
  double conc_fresh_VFA = conc_fresh[5];
  double conc_fresh_xa_dead = conc_fresh[6];
  double conc_fresh_Cfat = conc_fresh[7];
  double conc_fresh_CPs = conc_fresh[8];
  double conc_fresh_CPf = conc_fresh[9];
  double conc_fresh_RFd = conc_fresh[10];
  double conc_fresh_iNDF = conc_fresh[11];
  double conc_fresh_VSd = conc_fresh[12];
  double conc_fresh_ash = conc_fresh[13];
  double conc_fresh_VFA_C = conc_fresh[14]; // g C/kg

  // Fermentation stoichiometry
  // Substrate COD (g COD/mol), order carb, pro, lip, OM (see hard_pars())
  const double *mol_COD = V(64);
  double mol_carb = (alpha_RFd * RFd + alpha_starch * starch) / mol_COD[0];
  double mol_pro = (alpha_CPf * CPf + alpha_CPs * CPs) / mol_COD[1];
  double mol_lip = alpha_Cfat * Cfat / mol_COD[2];
  double mol_OM = alpha_VSd * VSd / mol_COD[3];

  const double *carb = V(38);
  int n_carb = Rf_length(P(38));
  const double *pro = V(39);
  const double *lip = V(40);
  const double *OM = V(54);
  // V(41) to V(44) (ace, hyd, ace_sr, hyd_sr): no longer used, CO2 from methanogenesis and sulfate reduction
  // is calculated from VFA pool carbon; slots kept so indices stay fixed

  std::vector<double> ferm(n_carb);
  for(int i = 0; i < n_carb; ++i) {
    ferm[i] = mol_carb * carb[i] + mol_pro * pro[i] + mol_lip * lip[i] + mol_OM * OM[i];
  }

  double C2H4O2 = ferm[6];
  double H2 = ferm[7];

  double VFA_H2_ferm = C2H4O2 * 64 + H2 * 16;
  // COD from fermentation to the H2 pool and the VFA pool
  double H2_ferm = H2_split ? H2 * 16 : 0.0;
  double VFA_ferm = VFA_H2_ferm - H2_ferm;  double TAN_min_ferm = ferm[3] * 14.007;

  double CO2_ferm = ferm[8] * 44.01;

  // Respiration
  double mol_carb_resp = respiration * (RFd + starch)/sub_resp / mol_COD[0];
  double mol_pro_resp = respiration * (CPs + CPf)/sub_resp / mol_COD[1];
  double mol_lip_resp = respiration * Cfat/sub_resp / mol_COD[2];
  double mol_OM_resp = respiration * VSd/sub_resp / mol_COD[3];

  const double *carb_resp = V(45);
  int n_carb_resp = Rf_length(P(45));
  const double *pro_resp = V(46);
  const double *lip_resp = V(47);
  const double *OM_resp = V(55);

  std::vector<double> respir(n_carb_resp);
  for(int i = 0; i < n_carb_resp; ++i) {
    respir[i] = mol_carb_resp * carb_resp[i] + mol_pro_resp * pro_resp[i] + mol_lip_resp * lip_resp[i] + mol_OM_resp * OM_resp[i];
  }

  double TAN_min_resp = respir[3] * 14.007;
  double CO2_resp = (respir[8] + respir[4]) * 44.01;

  // COD and C conversion factors (order: see COD_conv_names in internal_helpers.R)
  const double *COD_conv = V(48);
  double COD_conv_S = COD_conv[8];
  double COD_conv_CH4 = COD_conv[0];
  double COD_conv_CO2_ureo = COD_conv[12];
  double COD_conv_CP_N = COD_conv[13];
  double COD_conv_C_RFd = COD_conv[15];
  double COD_conv_C_iNDF = COD_conv[16];
  double COD_conv_C_starch = COD_conv[17];
  double COD_conv_C_VFA = COD_conv[20];
  double COD_conv_C_xa = COD_conv[14];
  double COD_conv_C_Cfat = COD_conv[18];
  double COD_conv_C_CP = COD_conv[19];
  double COD_conv_C_VSd = COD_conv[21];
  double COD_conv_C_N_urea = COD_conv[22];

  double sum_rut = std::accumulate(rut.begin(), rut.end(), 0.0);
  double sum_rut_VFA = sum_rut - sum_rut_H2;
  // Catabolic part of methanogen VFA uptake (COD to CH4): the yield fraction goes to biomass
  const double *yield = V(50);
  double sum_catmeth = 0.0;
  for(int i = 0; i < n_meth; ++i) {
    int idx = (int) i_meth[i];
    sum_catmeth += (1.0 - scale_yield * yield[idx]) * rut[idx];
  }
  // Catabolic part of sulfate reducer VFA uptake (COD to sulfide): the yield fraction goes to biomass
  double sum_catsr = 0.0;
  for(int i = 0; i < n_sr; ++i) {
    int idx = (int) i_sr[i];
    sum_catsr += (1.0 - scale_yield * yield[idx]) * rut[idx];
  }

  // Carbon in VFA pool (acetate + H2, so C content per g COD varies)
  const double C_CH4 = 12.011 / 16.043;
  const double C_CO2 = 12.011 / 44.01;
  // C per g COD in pool
  double VFA_fC = (VFA > 0.0) ? VFA_C / VFA : 0.0;
  // C added to pool: acetate from fermentation, hydrolysis of dead biomass, fresh slurry
  double h_xa_dead = alpha_xa_dead * xa_dead;
  double C_ace_ferm = C2H4O2 * 2 * 12.011;
  double C_VFA_xa_dead = h_xa_dead / COD_conv_C_xa;
  double C_VFA_fresh = slurry_prod_rate * conc_fresh_VFA_C;

  // VFA C taken up by methanogens and sulfate reducers goes to biomass, CH4 (methanogens), and CO2 (remainder)
  // CO2 can be negative if pool is rich in H2 (hydrogenotrophic methanogenesis consumes CO2)
  // H2 pool has no C: hydrogenotrophic CH4 and biomass C come from CO2 (negative CO2_meth contribution)
  double C_upt_meth = 0.0, C_growth_meth = 0.0;
  for(int i = 0; i < n_meth; ++i) {
    int idx = (int) i_meth[i];
    if (!(H2_split && sub_H2[idx] > 0.5)) C_upt_meth += rut[idx] * VFA_fC;
    C_growth_meth += scale_yield * yield[idx] * rut[idx] / COD_conv_C_xa;
  }
  double C_upt_sr = 0.0, C_growth_sr = 0.0;
  for(int i = 0; i < n_sr; ++i) {
    int idx = (int) i_sr[i];
    C_upt_sr += rut[idx] * VFA_fC;
    C_growth_sr += scale_yield * yield[idx] * rut[idx] / COD_conv_C_xa;
  }
  double CO2_meth = (C_upt_meth - sum_catmeth / COD_conv_CH4 * C_CH4 - C_growth_meth) / C_CO2;
  double CO2_sr = (C_upt_sr - C_growth_sr) / C_CO2;

  // CO2 produced from combined fermentation, methanogenesis and sulfate reduction
  double CO2_ferm_meth_sr = CO2_ferm + CO2_meth + CO2_sr;

  // Microbial biomass in fresh slurry, from interpolation table (columns in order of microbial groups)
  SEXP xaf_tab = P(62);
  std::vector<double> xa_fresh(n_mic);
  for (int i = 0; i < n_mic; ++i) xa_fresh[i] = interpTab(xaf_tab, time_sum, i);
  double sum_xa_fresh = std::accumulate(xa_fresh.begin(), xa_fresh.end(), 0.0);
  double sum_decay = 0.0;
  for (int i = 0; i < n_mic; ++i) sum_decay += decay_rate[i] * xa[i];

  double rain = D(51);
  // Evaporation fades out as storage empties (see f_empty above), so slurry mass cannot become negative
  double evap = D(52) * f_empty;
  // N2O emission (area * EF_N2O, g N/d) fades out as storage empties like the other surface fluxes, and is limited by TAN
  // (half rate at 1 g TAN in storage), so it cannot take N from an empty storage and make TAN negative
  double TAN_pos = std::max(TAN, 0.0);
  double N2O_emis_rate = D(53) * f_empty * TAN_pos / (TAN_pos + 1.0);

  // Mass balance diagnostics: element consumed - element produced by each process (g/d)
  // Positive = element destroyed by process stoichiometry, negative = created
  // Computed from process rates (not from derivatives) so the balance also checks the derivatives
  double h_RFd = alpha_RFd * RFd;
  double h_starch = alpha_starch * starch;
  double h_CP = alpha_CPs * CPs + alpha_CPf * CPf;
  double h_Cfat = alpha_Cfat * Cfat;
  double h_VSd = alpha_VSd * VSd;
  double sum_growth = 0.0;
  for (int i = 0; i < n_mic; ++i) sum_growth += scale_yield * yield[i] * rut[i];
  double sum_growth_C = sum_growth / COD_conv_C_xa;

  // Hydrolysis + fermentation: substrate -> VFA (acetate C, H2 has no C) + CO2 + TAN
  double COD_gap_ferm = h_RFd + h_starch + h_CP + h_Cfat + h_VSd - VFA_H2_ferm;
  double C_gap_ferm = h_RFd / COD_conv_C_RFd + h_starch / COD_conv_C_starch + h_CP / COD_conv_C_CP +
    h_Cfat / COD_conv_C_Cfat + h_VSd / COD_conv_C_VSd - C_ace_ferm - CO2_ferm * C_CO2;
  // N in VSd (g N/g COD) from formula (1 mol N per mol, mol_COD[3] g COD/mol)
  double N_VSd = 14.007 / mol_COD[3];
  double N_gap_ferm = h_CP / COD_conv_CP_N + h_VSd * N_VSd - TAN_min_ferm;
  // Microbial uptake of VFA: VFA -> CH4 + CO2 + sulfide (COD) + biomass
  // COD: uptake - catabolism (CH4, sulfide) - growth (biomass), 0 if every group is a methanogen or sulfate reducer
  double COD_gap_growth = sum_rut - sum_catmeth - sum_catsr - sum_growth;
  double C_gap_uptake = sum_rut_VFA * VFA_fC - sum_catmeth / COD_conv_CH4 * C_CH4 -
    (CO2_meth + CO2_sr) * C_CO2 - sum_growth_C;
  // Hydrolysis of dead biomass: xa_dead -> VFA
  double C_gap_xa_dead = h_xa_dead / COD_conv_C_xa - C_VFA_xa_dead;
  // Respiration: substrate -> CO2 + TAN (COD is tracked as COD_conv_cum_respir)
  double C_gap_respir = 0.0;
  double N_gap_respir = 0.0;
  if (respiration > 0.0) {
    C_gap_respir = respiration / sub_resp * (RFd / COD_conv_C_RFd + starch / COD_conv_C_starch + (CPs + CPf) / COD_conv_C_CP +
      Cfat / COD_conv_C_Cfat + VSd / COD_conv_C_VSd) - CO2_resp * C_CO2;
    N_gap_respir = respiration / sub_resp * ((CPs + CPf) / COD_conv_CP_N + VSd * N_VSd) - TAN_min_resp;
  }
  // Urea hydrolysis: urea -> TAN + CO2
  double C_gap_urea = rut_urea / COD_conv_C_N_urea - rut_urea / COD_conv_CO2_ureo * C_CO2;

  // Derivatives
  int nn = n_mic + 45;
  std::fill(derivatives, derivatives + nn, 0.0);

  for (int i = 0; i < n_mic; i++) {
    derivatives[i] = scale_yield * yield[i] * rut[i] + scale_xa_fresh * xa_fresh[i] * slurry_prod_rate - decay_rate[i] * xa[i];
  }

  derivatives[n_mic] = slurry_prod_rate + (rain - evap) * area;
  derivatives[n_mic+1] = slurry_prod_rate * conc_fresh_xa_dead - alpha_xa_dead * xa_dead + sum_decay;
  derivatives[n_mic+2] = slurry_prod_rate * conc_fresh_RFd - alpha_RFd * RFd - respiration * RFd / sub_resp;
  derivatives[n_mic+3] = slurry_prod_rate * conc_fresh_iNDF;
  derivatives[n_mic+4] = slurry_prod_rate * conc_fresh_ash;
  derivatives[n_mic+5] = slurry_prod_rate * conc_fresh_VSd - alpha_VSd * VSd - respiration * VSd / sub_resp;
  derivatives[n_mic+6] = slurry_prod_rate * conc_fresh_starch - alpha_starch * starch - respiration * starch / sub_resp;
  derivatives[n_mic+7] = slurry_prod_rate * conc_fresh_CPs - alpha_CPs * CPs - respiration * CPs / sub_resp;
  derivatives[n_mic+8] = slurry_prod_rate * conc_fresh_CPf - alpha_CPf * CPf - respiration * CPf / sub_resp;
  derivatives[n_mic+9] = slurry_prod_rate * conc_fresh_Cfat - alpha_Cfat * Cfat - respiration * Cfat / sub_resp;
  derivatives[n_mic+10] = alpha_xa_dead * xa_dead + VFA_ferm - sum_rut_VFA + slurry_prod_rate * conc_fresh_VFA;
  derivatives[n_mic+11] = slurry_prod_rate * conc_fresh_urea - rut_urea;
  derivatives[n_mic+12] = slurry_prod_rate * conc_fresh_TAN + rut_urea + TAN_min_ferm + TAN_min_resp - NH3_emis_rate_pit - (NH3_floor_pit ? NH3_emis_rate_floor : 0.0) - N2O_emis_rate;
  derivatives[n_mic+13] = slurry_prod_rate * conc_fresh_sulfate - sum_catsr / COD_conv_S;
  derivatives[n_mic+14] = slurry_prod_rate * conc_fresh_sulfide + sum_catsr / COD_conv_S - H2S_emis_rate;
  derivatives[n_mic+15] = NH3_emis_rate_pit + NH3_emis_rate_floor;
  derivatives[n_mic+16] = N2O_emis_rate;
  derivatives[n_mic+17] = sum_catmeth / COD_conv_CH4;
  derivatives[n_mic+18] = CO2_ferm_meth_sr + CO2_resp + rut_urea / COD_conv_CO2_ureo;
  derivatives[n_mic+19] = sum_rut + respiration;
  derivatives[n_mic+20] = sum_catmeth;
  derivatives[n_mic+21] = respiration;
  derivatives[n_mic+22] = sum_catsr;
  derivatives[n_mic+23] = slurry_prod_rate * (conc_fresh_starch + conc_fresh_VFA + conc_fresh_xa_dead + conc_fresh_Cfat + conc_fresh_CPs + conc_fresh_CPf + conc_fresh_RFd + conc_fresh_iNDF + conc_fresh_VSd + (sum_xa_fresh * scale_xa_fresh));
  derivatives[n_mic+24] = slurry_prod_rate * (conc_fresh_starch/COD_conv_C_starch + conc_fresh_RFd/COD_conv_C_RFd + conc_fresh_iNDF/COD_conv_C_iNDF + conc_fresh_VFA_C + conc_fresh_xa_dead/COD_conv_C_xa +
    conc_fresh_Cfat/COD_conv_C_Cfat + (conc_fresh_CPs + conc_fresh_CPf)/COD_conv_C_CP +
    conc_fresh_VSd/COD_conv_C_VSd + conc_fresh_urea/COD_conv_C_N_urea + (sum_xa_fresh * scale_xa_fresh)/(COD_conv_C_xa));
  derivatives[n_mic+25] =  slurry_prod_rate * ((conc_fresh_CPs + conc_fresh_CPf)/COD_conv_CP_N + conc_fresh_VSd * N_VSd + conc_fresh_TAN + conc_fresh_urea);
  derivatives[n_mic+26] = slurry_prod_rate;
  // Mass balance: n_mic+27 to n_mic+29 are COD_eff_cum, C_eff_cum, N_eff_cum (changed only at emptying, derivative 0)
  derivatives[n_mic+30] = COD_gap_ferm;
  derivatives[n_mic+31] = COD_gap_growth;
  derivatives[n_mic+32] = C_gap_ferm;
  derivatives[n_mic+33] = C_gap_xa_dead;
  derivatives[n_mic+34] = C_gap_uptake;
  derivatives[n_mic+35] = C_gap_respir;
  derivatives[n_mic+36] = C_gap_urea;
  derivatives[n_mic+37] = N_gap_ferm;
  derivatives[n_mic+38] = N_gap_respir;
  // Carbon in VFA pool
  derivatives[n_mic+39] = C_ace_ferm + C_VFA_xa_dead + C_VFA_fresh - sum_rut_VFA * VFA_fC;
  // Cumulative load of non-degradable COD (iNDF) and inorganic N (TAN + urea)
  // Degradable COD and organic N loads are obtained in R by difference from COD_load_cum and N_load_cum
  derivatives[n_mic+40] = slurry_prod_rate * conc_fresh_iNDF;
  derivatives[n_mic+41] = slurry_prod_rate * (conc_fresh_TAN + conc_fresh_urea);
  // H2 pool (g COD): H2 from fermentation, uptake by hydrogenotrophic methanogens (0 without H2 consumers),
  // and loss to the gas phase above saturation (H2_sat, g COD/kg; first order with k_H2_emis, 1/d)
  double H2_emis_rate = H2_split ? D(67) * std::max(0.0, H2_pool - D(66) * slurry_mass) : 0.0;
  derivatives[n_mic+42] = H2_ferm - sum_rut_H2 - H2_emis_rate;
  // Cumulative H2 emission (g COD)
  derivatives[n_mic+43] = H2_emis_rate;
  // Floor NH3 emission not taken from the pit (external loss in the N balance)
  derivatives[n_mic+44] = NH3_floor_pit ? 0.0 : NH3_emis_rate_floor;

  // Other output, as a single flat vector (much faster for deSolve to unlist() than a nested list)
  // Names are created once in R (see outNames.R) and must match the order here
  int k = 0;
  out[k++] = derivatives[n_mic + 23];  // COD_load_rate
  out[k++] = derivatives[n_mic + 24];  // C_load_rate
  out[k++] = derivatives[n_mic + 25];  // N_load_rate
  out[k++] = derivatives[n_mic + 17];  // CH4_emis_rate
  out[k++] = derivatives[n_mic + 18];  // CO2_emis_rate
  out[k++] = H2S_emis_rate;
  out[k++] = NH3_emis_rate_pit;
  out[k++] = NH3_emis_rate_floor;
  out[k++] = N2O_emis_rate;
  for (int i = 0; i < n_cf; ++i) out[k++] = interpTab(cf_tab, time_sum, i);
  for (int i = 0; i < n_mic; ++i) out[k++] = xa_fresh[i] * scale_xa_fresh;
  out[k++] = slurry_prod_rate;
  out[k++] = rain;
  out[k++] = evap;
  out[k++] = sum_rut;
  for (int i = 0; i < n_mic; ++i) out[k++] = rut[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = xa[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = qhat[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = qhat_opt[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = cum_inhib[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = HAC_inhib[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = NH3_inhib[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = NH4_inhib[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = H2S_inhib[i];
  for (int i = 0; i < n_mic; ++i) out[k++] = ((H2_split && sub_H2[i] > 0.5) ? H2_pool : VFA) / slurry_mass / ks[i];  // sat_index
  out[k++] = (VFA_H2_ferm + alpha_xa_dead * xa_dead) / sum_rut;  // VFA_supply_VFA_demand
  out[k++] = hyd_HAC_inhib;
  out[k++] = hyd_X_factor;
  out[k++] = hyd_NH4_inhib;
}

// R-callable version, returns list(derivatives, out) as required by deSolve for an R function
// rng = false: no need to save/restore R's random number state (this is slow for many calls)
// [[Rcpp::export(rng = false)]]
List rates_cpp(double t, NumericVector y_in, List parms) {
  NumericVector p_idx = parms["p_idx"];
  int nn, n_out;
  rates_dims(parms, p_idx.begin(), nn, n_out);
  if (y_in.size() != nn) stop("Length of y (%d) does not match number of state variables (%d)", (int) y_in.size(), nn);
  NumericVector derivatives(nn), out(n_out);
  rates_core(t, y_in.begin(), nn, parms, p_idx.begin(), derivatives.begin(), out.begin());
  SEXP out_names = VECTOR_ELT(parms, (R_xlen_t)p_idx[63]);
  if (Rf_length(out_names) == n_out) out.attr("names") = out_names;
  return List::create(derivatives, out);
}

// Compiled interface for deSolve
// Parameter list for rates_derivs(), set by rates_set_pars() before each lsoda() call (protected from garbage collection)
static SEXP g_parms = NULL;
static std::vector<double> g_p_idx;
static int g_nn = 0, g_n_out = 0;

// Set parameters for rates_derivs(), returns c(number of state variables, number of other output values)
// [[Rcpp::export(rng = false)]]
IntegerVector rates_set_pars(List parms) {
  NumericVector p_idx = parms["p_idx"];
  int nn, n_out;
  rates_dims(parms, p_idx.begin(), nn, n_out);
  SEXP old = g_parms;
  R_PreserveObject(parms);
  g_parms = parms;
  if (old != NULL) R_ReleaseObject(old);
  g_p_idx.assign(p_idx.begin(), p_idx.end());
  g_nn = nn;
  g_n_out = n_out;
  return IntegerVector::create(nn, n_out);
}

// Derivative function in deSolve's compiled code format
// neq: number of state variables, yout: other output (nout values, see rates_dims()), ip: integer parameters (unused)
extern "C" void rates_derivs(int *neq, double *t, double *y, double *ydot, double *yout, int *ip) {
  (void) ip;
  if (g_parms == NULL || *neq != g_nn) Rf_error("rates_derivs(): parameters not set or wrong number of state variables, call rates_set_pars() first");
  rates_core(*t, y, *neq, g_parms, g_p_idx.data(), ydot, yout);
}

// Register rates_derivs() so deSolve can find it with dllname = 'ABM'
// (called from R_init_ABM() in RcppExports.cpp, generated by Rcpp::compileAttributes())
// [[Rcpp::init]]
void rates_register_c(DllInfo *dll) {
  static const R_CMethodDef c_methods[] = {
    {"rates_derivs", (DL_FUNC) &rates_derivs, 6},
    {NULL, NULL, 0}
  };
  R_registerRoutines(dll, c_methods, NULL, NULL, NULL);
}
