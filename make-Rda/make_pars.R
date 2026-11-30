# Creates parameter objects

# best fit grp_pars2.0 based on multiple datasets using CP, RFd, starch and Cfat as inputs
grp_pars2.0 <- list(grps = c('m0', 'm1', 'm2','sr1'),
                 yield = c(default = 0.05, sr1 = 0.065),
                 xa_fresh = c(m0 = 0.0628, m1 = 0.0628, m2 = 0.0628, sr1 = 0.0628),
                 xa_init = c(all = 0.0628),
                 decay_rate = c(all = 0.02),
                 ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                 qhat_opt = c(m0 = 0.693, m1 = 0.407, m2 = 1.65, m3 = 7.2, m4 = 8, m5 = 8, sr1 = 8.95),
                 T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                 T_min = c(m0 = 0, m1 = 6.41, m2 = 6.41, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                 T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                 ki_NH3_min = c(all = 0.015),
                 ki_NH3_max = c(all = 0.3),
                 ki_NH4_min = c(all = 2.7),
                 ki_NH4_max = c(all = 7),
                 ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                 ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                 ki_H2S_min = c(default = 0.08),
                 IC50_low = c(default = 0.20854, sr1 = 0.2772),
                 ki_HAC = c(default = 0.31),
                 pH_UL = c(default = 8.0),
                 pH_LL = c(default = 6.5, sr1 = 5.5))

mic_pars2.0 <- list(ks_SO4 = 0.00694, 
                    km_urea = 0.913,
                    decay_rate_xa = 0.02)

man_pars2.0 <- list(conc_fresh = list(sulfide = 0.01, urea = 3.17, sulfate = 0.2, TAN = 0.0, starch = 5.25, 
                                  VFA = 1.7, xa_dead = 0, Cfat = 27.6, CPs = 21.1 * 0.55, CPf =  21.1 * 0.45,
                                  RFd = 25.4, iNDF = 11.3, VSd = 0, ash = 15), 
                    pH = 7, dens = 1000)

# Default rain is 0 (in-house storage); set rain for outdoor storage
wthr_pars2.0 <- list(temp_air_C = 20, RH = 90, rain = 0, pres_kpa = 101, rs = 10)

arrh_pars2.0 <- list(A = c(xa_dead= 3.61383 * 10^12, starch = 5.86*10^18, Cfat = 0, CPs = 1.763612 * 10^12, CPf = 4.10669 * 10^11, RFd = 1.499476 * 10^12, VSd = 3.61383 * 10^12, urea = 4.38*10^15), 
                     E = c(xa_dead= 81557, starch = 109400, Cfat = 0, CPs = 87515.5450, CPf = 69361.3, RFd = 81052, VSd = 81557, urea = 81559),  
                     R = 8.314,
                     VS_CH4 = 6.67,
                     scale_alpha_opt = list(VSd = 1, notVSd = 1, CP = 1),
                     kl = c(NH3 = 64*8, NH3_floor = 36*8, H2S = 0.02),
                     scale_EF_NH3 = 1)

save(grp_pars2.0, file = '../data/grp_pars2.0.rda')
save(mic_pars2.0, file = '../data/mic_pars2.0.rda')
save(man_pars2.0, file = '../data/man_pars2.0.rda')
save(wthr_pars2.0, file = '../data/wthr_pars2.0.rda')
save(arrh_pars2.0, file = '../data/arrh_pars2.0.rda')

# best fit grp_pars for Dalby et al. 2023, EST using VSd as input
grp_pars1.0 <- list(grps = c('m0','m1','m2', 'sr1'),
                               yield = c(default = 0.05, sr1 = 0.065),
                               xa_fresh = c(m0 = 0.0628, m1 = 0.0628, m2 = 0.0628, sr1 = 0.0628),
                               xa_init = c(all = 0.0628),
                               decay_rate = c(all = 0.02),
                               ks_coefficient = c(default = 1.17071975112963, sr1 = 0.4682879),
                               qhat_opt = c(m0 = 0.4742862, m1 = 1.138287, m2 = 1.770668 , m3 = 7.2, m4 = 8, m5 = 8, sr1 = 2.529526),
                               T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                               T_min = c(m0 = 0, m1 = 10, m2 = 10, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                               T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                               ki_NH3_min = c(all = 0.015),
                               ki_NH3_max = c(all = 0.13),
                               ki_NH4_min = c(all = 2.7),
                               ki_NH4_max = c(all = 4.8),
                               ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                               ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                               ki_H2S_min = c(default = 0.08),
                               IC50_low = c(default = 0.20854, sr1 = 0.2772),
                               ki_HAC = c(default = 0.31),
                               pH_UL = c(default = 8.0),
                               pH_LL = c(default = 6.5, sr1 = 5.5))

man_pars1.0 <- list(conc_fresh = list(sulfide = 0.01, urea = 3.17, sulfate = 0.2, TAN = 0.0, starch = 0, 
                                      VFA = 2, xa_dead = 0, Cfat = 0, CPs = 0, CPf = 0, RFd = 0, iNDF = 0, VSd = 75, 
                                      ash = 15), pH = 7, dens = 1000)

save(grp_pars1.0, file = '../data/grp_pars1.0.rda')
save(man_pars1.0, file = '../data/man_pars1.0.rda')

## set in progress 2.0

grp_pars_VS_pig3.0 <-   list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                                         yield = c(default = 0.05, sr1 = 0.065),
                                         xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                                         xa_init = c(all = 0.06),
                                         decay_rate = c(all = 0.02),
                                         ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                                         qhat_opt = c(m0 = 0.445368, m1 = 0.7123819, m2 = 1.02222, m3 = 2.6719, m4 = 4.4541, m5 = 7.1264, sr1 = 7.9728),
                                         T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                                         T_min = c(m0 = 0, m1 = 9.48, m2 = 9.48, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                                         T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                                         ki_NH3_min = c(all = 0.015),
                                         ki_NH3_max = c(all = 5.37),
                                         ki_NH4_min = c(all = 2.7),
                                         ki_NH4_max = c(all = 6.0157),
                                         ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                                         ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                                         ki_H2S_min = c(default = 0.08),
                                         IC50_low = c(default = 0.20854, sr1 = 0.2772),
                                         ki_HAC = c(default = 0.31),
                                         pH_UL = c(default = 8.0),
                                         pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_pig3.0 <-  list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                         yield = c(default = 0.05, sr1 = 0.065),
                         xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                         xa_init = c(all = 0.06),
                         decay_rate = c(all = 0.02),
                         ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                         qhat_opt =  c(m0 = 0.46289, m1 = 0.74568, m2 = 0.9006605, m3 = 2.79672, m4 = 4.66012, m5 = 7.4601, sr1 = 8.3451),
                         T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                         T_min = c(m0 = 0, m1 = 9.67, m2 = 9.67, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                         T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                         ki_NH3_min = c(all = 0.015),
                         ki_NH3_max = c(all = 5.37),
                         ki_NH4_min = c(all = 2.7),
                         ki_NH4_max = c(all = 6.8492),
                         ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                         ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                         ki_H2S_min = c(default = 0.08),
                         IC50_low = c(default = 0.20854, sr1 = 0.2772),
                         ki_HAC = c(default = 0.31),
                         pH_UL = c(default = 8.0),
                         pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_VS_cattle3.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                              yield = c(default = 0.05, sr1 = 0.065),
                              xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                              xa_init = c(all = 0.06),
                              decay_rate = c(all = 0.02),
                              ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                              qhat_opt = c(m0 = 0.1344858, m1 = 0.2152, m2 = 0.5564483, 
                                           m3 = 0.611466, m4 = 1.34557, m5 = 2.152997, sr1 = 2.40849),
                              T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                              T_min = c(m0 = 0, m1 = 1.1545, m2 = 1.1545, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                              T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                              ki_NH3_min = c(all = 0.015),
                              ki_NH3_max = c(all = 1.528),
                              ki_NH4_min = c(all = 2.7),
                              ki_NH4_max = c(all = 7.06),
                              ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                              ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                              ki_H2S_min = c(default = 0.08),
                              IC50_low = c(default = 0.20854, sr1 = 0.2772),
                              ki_HAC = c(default = 0.31),
                              pH_UL = c(default = 8.0),
                              pH_LL = c(default = 6.5, sr1 = 5.5))


grp_pars_cattle3.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                           yield = c(default = 0.05, sr1 = 0.065),
                           xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                           xa_init = c(all = 0.06),
                           decay_rate = c(all = 0.02),
                           ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                           qhat_opt =  c(m0 = 0.30069, m1 = 0.484367, m2 = 0.7781104, m3 = 1.8166, m4 = 3.02705, m5 = 4.84546, sr1 = 5.4206),
                           T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                           T_min = c(m0 = 0, m1 = 7.4587, m2 = 7.4587, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                           T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                           ki_NH3_min = c(all = 0.015),
                           ki_NH3_max = c(all = 0.465),
                           ki_NH4_min = c(all = 2.7),
                           ki_NH4_max = c(all = 4.7838),
                           ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                           ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                           ki_H2S_min = c(default = 0.08),
                           IC50_low = c(default = 0.20854, sr1 = 0.2772),
                           ki_HAC = c(default = 0.31),
                           pH_UL = c(default = 8.0),
                           pH_LL = c(default = 6.5, sr1 = 5.5))


grp_pars_VS_digestate3.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                                 yield = c(default = 0.05, sr1 = 0.065),
                                 xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                                 xa_init = c(all = 0.06),
                                 decay_rate = c(all = 0.02),
                                 ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                                 qhat_opt = c(m0 = 1.0254, m1 = 1.6418, m2 = 2.839102, m3 = 6.1537, m4 = 10.262, m5 = 16.419, sr1 = 18.369),
                                 T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                                 T_min = c(m0 = 0, m1 = 2.44, m2 = 2.44, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                                 T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                                 ki_NH3_min = c(all = 0.015),
                                 ki_NH3_max = c(all = 1.528),
                                 ki_NH4_min = c(all = 2.7),
                                 ki_NH4_max = c(all = 6.98),
                                 ki_H2S_slope = c(default = -0.10623, sr1 = -0.1495),
                                 ki_H2S_int = c(default = 1.02, sr1 = 1.42),
                                 ki_H2S_min = c(default = 0.08),
                                 IC50_low = c(default = 0.20854, sr1 = 0.2772),
                                 ki_HAC = c(default = 0.31),
                                 pH_UL = c(default = 8.0),
                                 pH_LL = c(default = 6.5, sr1 = 5.5))

man_pars_pig3.0 <- list(conc_fresh = list(sulfide = 0.01, urea = 3.17, sulfate = 0.01, TAN = 0.0, starch = 5.25, 
                                      VFA = 1.7, xa_dead = 0, Cfat = 27.6, CPs = 21.1 * 0.55, CPf = 21.1 * 0.45, RFd = 25.4, iNDF = 11.3, VSd = 0, 
                                      ash = 15), pH = 7, dens = 1000)

man_pars_cattle3.0 <- list(conc_fresh = list(sulfide = 0.01, urea = 2.116, sulfate = 0.01, TAN = 0.0, starch = 1.4864, 
                                          VFA = 2.54, xa_dead = 0, Cfat = 16.04, CPs = 30*0.55, CPf = 30*0.45, RFd = 44.4, iNDF = 21.465, VSd = 0, 
                                          ash = 15), pH = 7, dens = 1000)

man_pars_digestate3.0 <- list(conc_fresh = list(sulfide = 0, urea = 0, sulfate = 0, TAN = 3, starch = 0.29, 
                                             VFA = 0.5, xa_dead = 0, Cfat = 3.18, CPs = 5.95, CPf = 0, RFd = 8.8, iNDF = 21.47, VSd = 0, 
                                             ash = 15), pH = 8, dens = 1000)

man_pars_VS_pig3.0 <- man_pars_pig3.0
man_pars_VS_cattle3.0 <- man_pars_cattle3.0
man_pars_VS_digestate3.0 <- man_pars_digestate3.0

# pig
man_pars_VS_pig3.0$conc_fresh['VSd'] <- (man_pars_VS_pig3.0$conc_fresh[['starch']] + man_pars_VS_pig3.0$conc_fresh[['xa_dead']] +
man_pars_VS_pig3.0$conc_fresh[['Cfat']] + man_pars_VS_pig3.0$conc_fresh[['RFd']] + man_pars_VS_pig3.0$conc_fresh[['CPs']] + 
man_pars_VS_pig3.0$conc_fresh[['CPf']] +
man_pars_VS_pig3.0$conc_fresh[['iNDF']]) * 0.7

for (i in c('starch', 'xa_dead','Cfat','RFd','CPs', 'CPf', 'iNDF')){
  man_pars_VS_pig3.0$conc_fresh[i] <- 0
}

# cattle
man_pars_VS_cattle3.0$conc_fresh['VSd'] <- (man_pars_VS_cattle3.0$conc_fresh[['starch']] + man_pars_VS_cattle3.0$conc_fresh[['xa_dead']] +
man_pars_VS_cattle3.0$conc_fresh[['Cfat']] + man_pars_VS_cattle3.0$conc_fresh[['RFd']] + man_pars_VS_cattle3.0$conc_fresh[['CPs']] + 
man_pars_VS_cattle3.0$conc_fresh[['CPf']] +  
man_pars_VS_cattle3.0$conc_fresh[['iNDF']]) * 0.42

for (i in c('starch', 'xa_dead','Cfat','RFd','CPs', 'CPf', 'iNDF')){
  man_pars_VS_cattle3.0$conc_fresh[i] <- 0
}

# digestate
man_pars_VS_digestate3.0$conc_fresh['VSd'] <- (man_pars_VS_digestate3.0$conc_fresh[['starch']] + man_pars_VS_digestate3.0$conc_fresh[['xa_dead']] +
                                              man_pars_VS_digestate3.0$conc_fresh[['Cfat']] + man_pars_VS_digestate3.0$conc_fresh[['RFd']] + man_pars_VS_digestate3.0$conc_fresh[['CPs']] +
                                              man_pars_VS_digestate3.0$conc_fresh[['CPf']])
                                              
for (i in c('starch', 'xa_dead','Cfat','RFd','CPs', 'CPf', 'iNDF')){
  man_pars_VS_digestate3.0$conc_fresh[i] <- 0
}


# Default rain is 0 (in-house storage); set rain for outdoor storage
wthr_pars2.0 <- list(temp_air_C = 20, RH = 90, rain = 0, pres_kpa = 101, rs = 10)
# CH4 and S: 8 e- eq (64 g COD) per mol, CH4 + 2 O2 -> CO2 + 2 H2O and H2S + 2 O2 -> H2SO4 (sulfide and sulfate in g S)
chem_pars2.0 <- list(COD_conv = c(CH4 = 64 / 16.043, xa = 1/0.7069561, RFd = 1/0.8444792, iNDF = 1/0.8444792, starch = 1/0.8444792, 
                                  Cfat = 1/0.3117844, CP = 1/0.6541602, VFA = 1/0.9383125, S = 64 / 32.06, VS = 1/0.69, CO2_aer = 1/0.436, CO2_sr = 1/1.2, CO2_ureo = (2 * 14.007) / 44.01,  # g urea N/g CO2
                                  # C (and N) factors, g COD/g C (g COD/g N for CP_N), exact for the formulas used in fermentation stoichiometry (hard_pars()):
                                  # g COD/mol / (g C/mol), COD/mol = 8 * (4 C + H - 2 O - 3 N), see vignette 'stoichiometry'
                                  # C6H10O5 (RFd, starch, iNDF), C4H6.1O1.2N (CP, also CP_N), C51H98O6 (Cfat), C15.89H26.3O9.2N (VSd),
                                  # C5H7O2N (microbial biomass), C2H4O2 (VFA, as acetate), CO(NH2)2 (urea, g C/g N)
                                  CP_N = 133.6 / 14.007, C_xa = 160 / (5 * 12.011), C_RFd = 192 / (6 * 12.011), C_iNDF = 192 / (6 * 12.011),
                                  C_starch = 192 / (6 * 12.011), C_Cfat = 2320 / (51 * 12.011), C_CP = 133.6 / (4 * 12.011), C_VFA = 64 / (2 * 12.011),
                                  C_VSd = 547.68 / (15.89 * 12.011), C_N_urea = (2 * 14.007) / 12.011,
                                  C_xa_aer = 160 / (5 * 12.011), C_xa_bac = 160 / (5 * 12.011), C_xa_dead = 160 / (5 * 12.011)))

arrh_pars_pig3.0 <- list(lnA =  29.96298,
                         E_CH4 = 81000, 
                         A = c(xa_dead= 3.61383 * 10^12, starch = 5 * 3.61383 * 10^12, Cfat = 0.1 * 3.61383 * 10^12, CPs = 3.61383 * 10^12, CPf = 3.61383 * 10^12, RFd = 3.61383 * 10^12, VSd = 3.61383 * 10^12, urea = 4.38*10^15), 
                         E = c(xa_dead= 81557, starch = 81557, Cfat = 81557, CPs = 81557, CPf = 81557, RFd = 81557, VSd = 81557, urea = 81559),  
                         R = 8.314,  
                         VS_CH4 = 6.67,
                         scale_alpha_opt = list(VSd = 0.46056, notVSd = 0.556886, CP = 2.065),
                         kl = c(NH3 = 336, NH3_floor = 0.36*337, H2S = 0.02),
                         scale_EF_NH3 = 0.0000048)

arrh_pars_cattle3.0 <- list(lnA = 29.67188,
                            E_CH4 = 81000, 
                            A = c(xa_dead= 22497134.8, starch = 5.86*10^18, Cfat = 0, CPs = 1.763612 * 10^12, CPf = 4.10669 * 10^11, RFd = 2.567944 * 10^8, VSd = 22497134.8, urea = 4.38*10^15), 
                            E = c(xa_dead= 55609, starch = 109400, Cfat = 0, CPs = 87515.5450, CPf = 69361.3, RFd = 57867, VSd = 55609, urea = 81559),  # CP is for GRA treatment in MILK project
                            R = 8.314,  
                            VS_CH4 = 6.67,
                            scale_alpha_opt = list(VSd = 0.5766709, notVSd = 0.2002144, CP = 0.79077),
                            kl = c(NH3 = 1000, NH3_floor = 0.36*1000, H2S = 0.02),
                            scale_EF_NH3 = 0.0000048)

arrh_pars_digestate3.0 <- list(lnA = 30.33312,
                               E_CH4 = 81000, 
                               A = c(xa_dead= 22497134.8, starch = 5.86*10^18, Cfat = 0, CPs = 1.763612 * 10^12, CPf = 4.10669 * 10^11, RFd = 2.567944 * 10^8, VSd = 22497134.8, urea = 4.38*10^15), 
                               E = c(xa_dead= 55609, starch = 109400, Cfat = 0, CPs = 87515.5450, CPf = 69361.3, RFd = 57867, VSd = 55609, urea = 81559),  # CP is for GRA treatment in MILK project
                               R = 8.314,  
                               VS_CH4 = 6.67,
                               scale_alpha_opt = list(VSd = 2.2829985, notVSd = 0.23923, CP = 1.0255),
                               kl = c(NH3 = 1000, NH3_floor = 0.36*1000, H2S = 0.02),
                               scale_EF_NH3 = 0.0000048)

pig_pars3.0 <- c(grp_pars_pig3.0, arrh_pars_pig3.0, man_pars_pig3.0)
cattle_pars3.0 <- c(grp_pars_cattle3.0, arrh_pars_cattle3.0, man_pars_cattle3.0)
pig_parsVS3.0 <- c(grp_pars_VS_pig3.0, arrh_pars_pig3.0, man_pars_VS_pig3.0)
cattle_parsVS3.0 <- c(grp_pars_VS_cattle3.0, arrh_pars_cattle3.0, man_pars_VS_cattle3.0)
digestate_parsVS3.0 <- c(grp_pars_VS_digestate3.0, arrh_pars_digestate3.0, man_pars_VS_digestate3.0)

save(grp_pars_pig3.0, file = '../data/grp_pars_pig3.0.rda')
save(grp_pars_cattle3.0, file = '../data/grp_pars_cattle3.0.rda')
save(grp_pars_VS_pig3.0, file = '../data/grp_pars_VS_pig3.0.rda')
save(grp_pars_VS_cattle3.0, file = '../data/grp_pars_VS_cattle3.0.rda')
save(grp_pars_VS_digestate3.0, file = '../data/grp_pars_VS_digestate3.0.rda')
save(arrh_pars_pig3.0, file = '../data/arrh_pars_pig3.0.rda')
save(arrh_pars_cattle3.0, file = '../data/arrh_pars_cattle3.0.rda')
save(arrh_pars_digestate3.0, file = '../data/arrh_pars_digestate3.0.rda')

save(mic_pars2.0, file = '../data/mic_pars2.0.rda')
save(man_pars_pig3.0, file = '../data/man_pars_pig3.0.rda')
save(man_pars_VS_pig3.0, file = '../data/man_pars_VS_pig3.0.rda')
save(man_pars_cattle3.0, file = '../data/man_pars_cattle3.0.rda')
save(man_pars_VS_cattle3.0, file = '../data/man_pars_VS_cattle3.0.rda')
save(man_pars_VS_digestate3.0, file = '../data/man_pars_VS_digestate3.0.rda')

save(wthr_pars2.0, file = '../data/wthr_pars2.0.rda')
save(chem_pars2.0, file = '../data/chem_pars2.0.rda')
save(pig_pars3.0, file = '../data/pig_pars3.0.rda')
save(pig_parsVS3.0, file = '../data/pig_parsVS3.0.rda')
save(cattle_pars3.0, file = '../data/cattle_pars3.0.rda')
save(cattle_parsVS3.0, file = '../data/cattle_parsVS3.0.rda')
save(digestate_parsVS3.0, file = '../data/digestate_parsVS3.0.rda')

# ---------------------------------------------------------------------------------------------------------------------
# Parameter set 4.0 (2026-11-30): build for the coming paper, used by ABM_fit. ABM >= 2.0.46 (unified inhibition).
# Values from ABM_fit (functions/setInitPars.R, 2026-11-30): as 3.0 except cattle VSd (scale_alpha_opt.VSd 0.5766791,
# qhat_opt.m3 0.81) and digestate (lnA 30.52167, NH4 inhibition from ki_NH4_max 6.989).
# Inhibition (Weibull, see ?abm): ki_<X>_c0 = threshold, ki_<X>_IC50 = 50 % inhibition, exponents in mic_pars4.0 ki_n.
# Converted from the earlier forms: NH3/NH4 c0 = min, IC50 = (min + max)/2 (identical curve); HAC c0 = 0.05, IC50 =
# where the earlier form (ki_HAC 0.31) was 0.5; H2S c0 = 0, IC50 = earlier pH-dependent IC50 (slope * pH + int) at pH 7.
# Hydrolysis (arrh_pars_pig4.0, arrh_pars_cattle4.0): joint per-component lab fits, see the comments there; digestate unchanged.
# scale_alpha_opt has no CP element (ABM >= 2.0.46: the CP scale factor is removed, it was not identifiable).
# Parameter sets 1.0-3.0 above use the earlier inhibition parameters and do not run with ABM >= 2.0.46.
# ---------------------------------------------------------------------------------------------------------------------

grp_pars_pig4.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                        yield = c(default = 0.05, sr1 = 0.065),
                        xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                        xa_init = c(default = 0.06),
                        decay_rate = c(all = 0.02),
                        ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                        qhat_opt =  c(m0 = 0.46289, m1 = 0.74568, m2 = 0.9006605, m3 = 2.79672, m4 = 4.66012, m5 = 7.4601, sr1 = 8.3451),
                        T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                        T_min = c(m0 = 0, m1 = 9.67, m2 = 9.67, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                        T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                        ki_NH3_c0 = c(all = 0.015),
                        ki_NH3_IC50 = c(all = 2.6925),
                        ki_NH4_c0 = c(all = 2.7),
                        ki_NH4_IC50 = c(all = 4.7746),
                        ki_HAC_c0 = c(default = 0.05),
                        ki_HAC_IC50 = c(default = 0.3961),
                        ki_H2S_c0 = c(all = 0),
                        ki_H2S_IC50 = c(default = 0.2764, sr1 = 0.3735),
                        pH_UL = c(default = 8.0),
                        pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_VS_pig4.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                           yield = c(default = 0.05, sr1 = 0.065),
                           xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                           xa_init = c(default = 0.06),
                           decay_rate = c(all = 0.02),
                           ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                           qhat_opt = c(m0 = 0.445368, m1 = 0.7123819, m2 = 1.02222, m3 = 2.6719, m4 = 4.4541, m5 = 7.1264, sr1 = 7.9728),
                           T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                           T_min = c(m0 = 0, m1 = 9.48, m2 = 9.48, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                           T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                           ki_NH3_c0 = c(all = 0.015),
                           ki_NH3_IC50 = c(all = 2.6925),
                           ki_NH4_c0 = c(all = 2.7),
                           ki_NH4_IC50 = c(all = 4.35785),
                           ki_HAC_c0 = c(default = 0.05),
                           ki_HAC_IC50 = c(default = 0.3961),
                           ki_H2S_c0 = c(all = 0),
                           ki_H2S_IC50 = c(default = 0.2764, sr1 = 0.3735),
                           pH_UL = c(default = 8.0),
                           pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_cattle4.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                           yield = c(default = 0.05, sr1 = 0.065),
                           xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                           xa_init = c(default = 0.06),
                           decay_rate = c(all = 0.02),
                           ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                           qhat_opt =  c(m0 = 0.30069, m1 = 0.484367, m2 = 0.7781104, m3 = 1.8166, m4 = 3.02705, m5 = 4.84546, sr1 = 5.4206),
                           T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                           T_min = c(m0 = 0, m1 = 7.4587, m2 = 7.4587, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                           T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                           ki_NH3_c0 = c(all = 0.015),
                           ki_NH3_IC50 = c(all = 0.24),
                           ki_NH4_c0 = c(all = 2.7),
                           ki_NH4_IC50 = c(all = 3.7419),
                           ki_HAC_c0 = c(default = 0.05),
                           ki_HAC_IC50 = c(default = 0.3961),
                           ki_H2S_c0 = c(all = 0),
                           ki_H2S_IC50 = c(default = 0.2764, sr1 = 0.3735),
                           pH_UL = c(default = 8.0),
                           pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_VS_cattle4.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                              yield = c(default = 0.05, sr1 = 0.065),
                              xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                              xa_init = c(default = 0.06),
                              decay_rate = c(all = 0.02),
                              ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                              qhat_opt = c(m0 = 0.1344858, m1 = 0.2152, m2 = 0.5564483,
                              m3 = 0.81, m4 = 1.34557, m5 = 2.152997, sr1 = 2.40849),
                              T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                              T_min = c(m0 = 0, m1 = 1.1545, m2 = 1.1545, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                              T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                              ki_NH3_c0 = c(all = 0.015),
                              ki_NH3_IC50 = c(all = 0.7715),
                              ki_NH4_c0 = c(all = 2.7),
                              ki_NH4_IC50 = c(all = 4.88),
                              ki_HAC_c0 = c(default = 0.05),
                              ki_HAC_IC50 = c(default = 0.3961),
                              ki_H2S_c0 = c(all = 0),
                              ki_H2S_IC50 = c(default = 0.2764, sr1 = 0.3735),
                              pH_UL = c(default = 8.0),
                              pH_LL = c(default = 6.5, sr1 = 5.5))

grp_pars_VS_digestate4.0 <- list(grps = c('m0', 'm1', 'm2','m3','m4','m5','sr1'),
                                 yield = c(default = 0.05, sr1 = 0.065),
                                 xa_fresh = c(m0 = 0.06, m1 = 0.06, m2 = 0.06, m3 = 0.06, m4 = 0.06, m5 = 0.06, sr1 = 0.06),
                                 xa_init = c(default = 0.06),
                                 decay_rate = c(all = 0.02),
                                 ks_coefficient = c(default = 1.153337, sr1 = 0.461335),
                                 qhat_opt = c(m0 = 1.0254, m1 = 1.6418, m2 = 2.839102, m3 = 6.1537, m4 = 10.262, m5 = 16.419, sr1 = 18.369),
                                 T_opt = c(m0 = 18, m1 = 18, m2 = 28, m3 = 36, m4 = 43.75, m5 = 55, sr1 = 43.75),
                                 T_min = c(m0 = 0, m1 = 2.44, m2 = 2.44, m3 = 15, m4 = 26.25, m5 = 30, sr1 = 0),
                                 T_max = c(m0 = 25, m1 = 25, m2 = 38, m3 = 45, m4 = 51.25, m5 = 60, sr1 = 51.25),
                                 ki_NH3_c0 = c(all = 0.015),
                                 ki_NH3_IC50 = c(all = 0.7715),
                                 ki_NH4_c0 = c(all = 2.7),
                                 ki_NH4_IC50 = c(all = 4.8445),
                                 ki_HAC_c0 = c(default = 0.05),
                                 ki_HAC_IC50 = c(default = 0.3961),
                                 ki_H2S_c0 = c(all = 0),
                                 ki_H2S_IC50 = c(default = 0.2764, sr1 = 0.3735),
                                 pH_UL = c(default = 8.0),
                                 pH_LL = c(default = 6.5, sr1 = 5.5))

arrh_pars_pig4.0 <- list(lnA =  29.96298,
                         E_CH4 = 81000,
                         # hydrolysis: joint lab fits (Dalby-2026-hydrolysis-kinetics, pig: Dalby2023 + Wang2026, 2026-11-30):
                         # Cfat = lipids, CPf/CPs = three-pool N fit (urea with ABM kinetics, one CPs rate), RFd = degradable
                         # NDF, VSd = degradable VS; A = exp(lnA). xa_dead, starch (no pig data) and urea unchanged
                         A = c(xa_dead= 3.61383 * 10^12, starch = 5 * 3.61383 * 10^12, Cfat = exp(40.9001), CPs = exp(15.6261), CPf = exp(37.7788), RFd = exp(28.9743), VSd = exp(34.1810), urea = 4.38*10^15),
                         E = c(xa_dead= 81557, starch = 81557, Cfat = 111181, CPs = 50706, CPf = 93992, RFd = 78593, VSd = 91668, urea = 81559),
                         R = 8.314,
                         VS_CH4 = 6.67,
                         scale_alpha_opt = list(VSd = 1, notVSd = 1),   # lab rates as they are (refit in ABM_fit)
                         kl = c(NH3 = 336, NH3_floor = 0.36*337, H2S = 0.02),
                         scale_EF_NH3 = 0.0000048)

arrh_pars_cattle4.0 <- list(lnA = 29.67188,
                            E_CH4 = 81000,
                            # hydrolysis: joint lab fits (Dalby-2026-hydrolysis-kinetics, cattle: MILK + NLife, 2026-11-30):
                            # CPf/CPs = three-pool N fit (urea with ABM kinetics, one CPs rate), VSd = degradable VS (MILK + NLife);
                            # RFd = degradable NDF, Cfat = lipids, starch (MILK only; Cfat and starch with E fixed at the mean
                            # E of VS and NDF, 98878 J/mol, not identifiable). A = exp(lnA). xa_dead and urea unchanged
                            A = c(xa_dead= 22497134.8, starch = exp(38.7374), Cfat = exp(36.4898), CPs = exp(35.2742), CPf = exp(34.5543), RFd = exp(36.7355), VSd = exp(37.5667), urea = 4.38*10^15),
                            E = c(xa_dead= 55609, starch = 98878, Cfat = 98878, CPs = 98669, CPf = 84383, RFd = 98273, VSd = 99483, urea = 81559),
                            R = 8.314,
                            VS_CH4 = 6.67,
                            scale_alpha_opt = list(VSd = 1, notVSd = 1),   # lab rates as they are (refit in ABM_fit)
                            kl = c(NH3 = 1000, NH3_floor = 0.36*1000, H2S = 0.02),
                            scale_EF_NH3 = 0.0000048)

arrh_pars_digestate4.0 <- list(lnA = 30.52167,
                               E_CH4 = 81000,
                               # CPs and CPf: A x 1.0255 = the earlier scale_alpha_opt CP factor (removed from ABM, not identifiable)
                               A = c(xa_dead= 22497134.8, starch = 5.86*10^18, Cfat = 0, CPs = 1.0255 * 1.763612 * 10^12, CPf = 1.0255 * 4.10669 * 10^11, RFd = 2.567944 * 10^8, VSd = 22497134.8, urea = 4.38*10^15),
                               E = c(xa_dead= 55609, starch = 109400, Cfat = 0, CPs = 87515.5450, CPf = 69361.3, RFd = 57867, VSd = 55609, urea = 81559),  # CP is for GRA treatment in MILK project
                               R = 8.314,
                               VS_CH4 = 6.67,
                               scale_alpha_opt = list(VSd = 2.2829985, notVSd = 0.23923),
                               kl = c(NH3 = 1000, NH3_floor = 0.36*1000, H2S = 0.02),
                               scale_EF_NH3 = 0.0000048)

man_pars_pig4.0 <- man_pars_pig3.0
man_pars_VS_pig4.0 <- man_pars_VS_pig3.0
man_pars_cattle4.0 <- man_pars_cattle3.0
man_pars_VS_cattle4.0 <- man_pars_VS_cattle3.0
man_pars_VS_digestate4.0 <- man_pars_VS_digestate3.0

mic_pars4.0 <- list(ks_SO4 = 0.00694,
                    km_urea = 0.913,
                    decay_rate_xa = 0.02,
                    ki_n = c(NH3 = 2, NH4 = 2, HAC = 0.65, H2S = 2))  # Weibull exponents of the inhibition functions

pig_pars4.0 <- c(grp_pars_pig4.0, arrh_pars_pig4.0, man_pars_pig4.0)
pig_parsVS4.0 <- c(grp_pars_VS_pig4.0, arrh_pars_pig4.0, man_pars_VS_pig4.0)
cattle_pars4.0 <- c(grp_pars_cattle4.0, arrh_pars_cattle4.0, man_pars_cattle4.0)
cattle_parsVS4.0 <- c(grp_pars_VS_cattle4.0, arrh_pars_cattle4.0, man_pars_VS_cattle4.0)
digestate_parsVS4.0 <- c(grp_pars_VS_digestate4.0, arrh_pars_digestate4.0, man_pars_VS_digestate4.0)

for (nm in c('grp_pars_pig4.0', 'grp_pars_VS_pig4.0', 'grp_pars_cattle4.0', 'grp_pars_VS_cattle4.0', 'grp_pars_VS_digestate4.0',
             'arrh_pars_pig4.0', 'arrh_pars_cattle4.0', 'arrh_pars_digestate4.0',
             'man_pars_pig4.0', 'man_pars_VS_pig4.0', 'man_pars_cattle4.0', 'man_pars_VS_cattle4.0', 'man_pars_VS_digestate4.0',
             'mic_pars4.0', 'pig_pars4.0', 'pig_parsVS4.0', 'cattle_pars4.0', 'cattle_parsVS4.0', 'digestate_parsVS4.0')) {
  save(list = nm, file = paste0('../data/', nm, '.rda'))
}
