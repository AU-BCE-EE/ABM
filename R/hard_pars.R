hard_pars <- function(pars){
  
  pars$g_NH4 <- 0.7
  pars$temp_standard <- 298
  pars$temp_zero <- 273
  pars$pH_floor <- 7
  pars$i_meth <- grep('^[mp]', names(pars$qhat_opt))-1 # -1 for match with CPP indexing
  pars$i_sr <- grep('^sr', names(pars$qhat_opt))-1 # -1 for match with CPP indexing
  pars$n_mic <- length(pars$qhat_opt)

  if(any(pars$conc_fresh$VSd <= 10E-9)){
    pars$alpha_opt_scale_type <- pars$scale_alpha_opt[['notVSd']]
  } else if(any(pars$conc_fresh$VSd > 10E-9)){
    pars$alpha_opt_scale_type  <- pars$scale_alpha_opt[['VSd']]
  }
  
  pars$pH_inhib  <- 0 * pars$pH_LL + 1 
  pars$NH3_inhib <- 0 * pars$pH_LL + 1
  pars$NH4_inhib <- 0 * pars$pH_LL + 1
  pars$HAC_inhib <- 0 * pars$pH_LL + 1
  pars$H2S_inhib <- 0 * pars$pH_LL + 1
  
  pars$kl[['NH3']] <- pars$kl[['NH3']] * pars$EF_NH3 

  # Maximum N2O emission g(N) pr day (faded out in rates_cpp() when storage is empty or TAN is ~0)
  pars$N2O_emis_rate <- as.numeric(pars$area * pars$EF_N2O)
  
  # calculations moved from stoich to here to speed up model
  # Fermentation stoichiometry, mol per mol substrate (positions are used in rates_cpp(), names are only labels)
  # Each reaction must be balanced for C, H, O, N, and COD with substrate COD in mol_COD below (checked in test_abm.R)
  # Substrate COD (g COD/mol, N as NH3), used in rates_cpp() to convert hydrolyzed COD (g) to mol substrate
  pars$mol_COD <- c(carb = 192,      # C6H10O5
                    pro = 133.6,     # C4H6.1O1.2N
                    lip = 2320,      # C51H98O6
                    OM = 547.68)     # C15.89H26.3O9.2N (VSd)
  # Fermentation without cell synthesis, as predFerm(<substrate>, acefrac, fs = 0):
  # the fraction acefrac of the substrate COD goes to acetate and 1 - acefrac to H2, for all substrates
  # (parameter acefrac, default 2/3 set in abm(); 2/3 = the earlier fixed stoichiometry, the maximum-H2 case)
  # With d = e- eq per mol substrate (= mol_COD / 8): acetate = acefrac * d / 8, H2 = (1 - acefrac) * d / 2,
  # CO2 = C - 2 * acetate, H2O from the O balance (O in substrate + H2O = O in acetate and CO2), NH3 = N
  # Substrate formulas: carb C6H10O5 (d = 24), pro C4H6.1O1.2N (d = 16.7), lip C51H98O6 (d = 290),
  # VSd C15.89H26.3O9.2N (d = 68.46)
  acefrac <- if (is.null(pars$acefrac)) 2/3 else pars$acefrac
  if (length(acefrac) != 1 || !is.finite(acefrac) || acefrac <= 0 || acefrac > 1) stop('acefrac must be a single value > 0 and <= 1, not ', paste(acefrac, collapse = ', '))
  ferm_stoich <- function(sub, d, C, O, N) {
    ace <- acefrac * d / 8
    co2 <- C - 2 * ace
    c(C6H10O5 = -(sub == 'carb'), C51H98O6 = -(sub == 'lip'), C4H6.1O1.2N = -(sub == 'pro'),
      NH3 = N, H2O = -(2 * ace + 2 * co2 - O), C5H7O2N = 0,
      C2H4O2 = ace, H2 = (1 - acefrac) * d / 2, CO2 = co2)
  }
  pars$carb <- ferm_stoich('carb', 24, 6, 5, 0)
  pars$pro <- ferm_stoich('pro', 16.7, 4, 1.2, 1)
  pars$lip <- ferm_stoich('lip', 290, 51, 6, 0)
  pars$OM <- ferm_stoich('OM', 68.46, 15.89, 9.2, 1)
  # Old cell synthesis versions (not used):
  #pars$carb <- c(C6H10O5 = -1, C51H98O2 = 0, C4H6.1O1.2N = 0, 
  #               NH3 = -0.1400892, H2O = -2.3396911, C5H7O2N = 0.1400892,
  #               C2H4O2 = 1.7509058, H2 = 3.5198056, CO2 = 1.7603468)
  #pars$pro <- c(C6H10O5 = 0, C51H98O2 = 0, C4H6.1O1.2N = -1, 
  #              NH3 = 0.9098195, H2O = -2.91011939, C5H7O2N = 0.09091805,
  #              C2H4O2 = 1.32238963, H2 = 1.24392800, CO2 = 0.53512875)
  #pars$lip <- c(C6H10O5 = 0, C51H98O2 = -1, C4H6.1O1.2N = 0, 
  #              NH3 = -0.9111515, H2O = -41.2980881, C5H7O2N = 0.9111515,
  #              C2H4O2 = 23.7180355, H2 = 40.9726177, CO2 = 1.4659059)
  
  # with cell synthesis
  #carb_resp <- c(C6H12O6 = -1, C51H98O2 = 0, C4H6.1O1.2N = 0, 
  #                    NH4 = -0.78, HCO3 = -0.78, O2 =  -2.1, H2O = 5.22, C5H7O2N = 0.78,
  #                    CO2 = 2.88) # 
  # Respiration stoichiometry, mol per mol substrate (same substrates and mol_COD as fermentation)
  # Positions are used in rates_cpp(), names are only labels (NH4 is released as TAN, i.e., NH3 in balance)
  # Only CO2 (and HCO3) and NH4 affect results, O2 consumption (COD) is tracked as respiration rate
  carb_resp <- c(C6H10O5 = -1, C51H98O6 = 0, C4H6.1O1.2N = 0,
                      NH4 = 0, HCO3 = 0, O2 = -6, H2O = 5, C5H7O2N = 0,
                      CO2 = 6) #

  pro_resp <- c(C6H10O5 = 0, C51H98O6 = 0, C4H6.1O1.2N = -1,
                     NH4 = 1, HCO3 = 0, O2 = -4.175, H2O = 1.55, C5H7O2N = 0,
                     CO2 = 4) #

  lip_resp <- c(C6H10O5 = 0, C51H98O6 = -1, C4H6.1O1.2N = 0,
                     NH4 = 0, HCO3 = 0, O2 = -72.5, H2O = 49, C5H7O2N = 0,
                     CO2 = 51) #
  # VSd (C15.89H26.3O9.2N), substrate in position 2
  OM_resp <- c(C6H10O5 = 0, C15.89H26.3O9.2N = -1, C4H6.1O1.2N = 0,
                NH4 = 1, HCO3 = 0, O2 = -17.115, H2O = 11.65, C5H7O2N = 0,
                CO2 = 15.89) #

  pars$carb_resp <- carb_resp # 
  pars$pro_resp <- pro_resp # 
  pars$lip_resp <- lip_resp #
  pars$OM_resp <- OM_resp # 
  
  # Methanogenesis and sulfate reduction (mol per mol acetate or H2, without biomass growth)
  # Not used by rates_cpp(), which calculates these processes in COD and C units (see vignette 'stoichiometry')
  # Kept for reference and because rates_cpp() accesses parameters by position (see pars_indices.R)
  pars$ace <- c(H2 = 0, C2H4O2 = -1, CO2 = 1, CH4 = 1, H2O = 0)
  pars$hyd <- c(H2 = -1, C2H4O2 = 0, CO2 = -1/4, CH4 = 1/4, H2O = 2/4)
  pars$ace_sr <- c(H2 = 0, C2H4O2 = -1, H2SO4 = -1, CO2 = 2, H2O = 2, H2S = 1) 
  pars$hyd_sr <- c(H2 = -1, C2H4O2 = 0, H2SO4 = -1/4, CO2 = 0, H2O = 1, H2S = 1/4) 

  pars$t_min_graze <- min(pars$graze_int)
  pars$t_max_graze <- max(pars$graze_int)
  pars$slurry_graze_reduc <- 1 - as.numeric(pars$graze[['hours_day']])/ 24

  return(pars)
}