#abm
abm <- function(
  days = 365,                                # Number of days to run
  delta_t = 1,                               # Time step for output
  times = NULL,
  wthr_pars = ABM::wthr_pars2.0,
  evap_pars = list(evap = 0.5 * et(temp_C = ABM::wthr_pars2.0$temp_air_C, pres_kpa = ABM::wthr_pars2.0$pres_kpa, rs = ABM::wthr_pars2.0$rs)),         # mm/d
  mng_pars = list(slurry_prod_rate = 5700,   # kg/d
                  slurry_mass = 39000,       # Initial slurry mass (kg) NTS: convert to depth??
                  storage_depth = 0.6,       # Storge structure depth, assued to be maximum slurry depth (m)
                  resid_depth = 0.05,        # Residual slurry depth after emptying (m)
                  floor_area = 650,          # Currently for NH3 loss from barn floor (nothing to do with pit/tank floor)
                  area = 715,                # Area (assume vertical sides, but slurry also underneath the walking path) (m2)
                  empty_int = 42,            # (days, every 6th week)
                  temp_C = 20,
                  wash_water = 75000,            
                  wash_int = NA,
                  rest_d = 5,
                  cover = 'none',
                  resid_enrich = c(OM = 0.9, mic = 0.9),
                  graze = c(start = 'May', duration = 0, hours_day = 0),
                  scale = c(ks_coefficient = 1, qhat_opt = 1, xa_fresh = 1, yield = 1, alpha_opt = 1)),
  man_pars = ABM::man_pars_pig4.0,
  init_pars = list(conc_init = man_pars$conc_fresh),
  grp_pars = ABM::grp_pars_pig4.0,
  mic_pars = ABM::mic_pars4.0,
  chem_pars = ABM::chem_pars2.0,
  arrh_pars = ABM::arrh_pars_pig4.0,
  anim_pars = NULL,
  resp = TRUE,
  pH_inhib_overrule = FALSE, 
  add_pars = NULL,
  pars = NULL,
  startup = 0, # Now number of times complete simulation should be run before returning results
  startup_empty = FALSE, # TRUE: each later startup/final run starts from the end state emptied (and washed) to its initial slurry mass, see below
  starting = NULL,
  approx_method = c(temp = 'linear', pH = 'linear', slurry_mass = 'early', conc_fresh = 'constant'), 
  par_key = '\\.',
  value = 'ts',   # Type of output
  rates_calc = 'instant',# Type of rate output (instantaneuous or average)
  warn = TRUE) {

  # Was init_pars given by the user? If not, conc_fresh given in add_pars is also used as starting concentration (see below)
  init_missing <- missing(init_pars)

  # Substrate of each microbial group (grp_pars element sub_H2): 1 = H2 pool (hydrogenotrophic methanogens),
  # 0 = VFA pool (acetate etc.). If no group has sub_H2 = 1, fermentation H2 goes to the VFA pool (lumped
  # acetate + H2 pool as in earlier versions) and the H2 pool stays empty. Default 0 for parameter sets without it
  if (is.null(grp_pars$sub_H2)) grp_pars$sub_H2 <- c(all = 0)
  if (!is.null(anim_pars) && is.null(anim_pars$sub_H2)) anim_pars$sub_H2 <- c(all = 0)
  if (!is.null(pars) && is.null(pars$sub_H2)) pars$sub_H2 <- c(all = 0)

  # Low-temperature tail of the CTM temperature response (grp_pars elements T_tail and tail_Q10, see ctm.h):
  # below T_tail, qhat leaves the CTM and declines to zero at 0 deg C with a Q10 (exponential) shape, shifted to reach zero
  # there (see ctm.h), instead of the CTM reaching zero at T_min. Default T_tail = -Inf (no tail, plain CTM)
  for (nm in c('T_tail', 'tail_Q10', 'decay_Q10')) {
    def <- c(T_tail = -Inf, tail_Q10 = 3, decay_Q10 = 0)[[nm]]
    if (is.null(grp_pars[[nm]])) grp_pars[[nm]] <- c(all = def)
    if (!is.null(anim_pars) && is.null(anim_pars[[nm]])) anim_pars[[nm]] <- c(all = def)
    if (!is.null(pars) && is.null(pars[[nm]])) pars[[nm]] <- c(all = def)
  }

  # If startup repetitions are requested, repeat some number of times before returning results
  if (startup > 0) {

    cat('\nStartup run ')

    # Check for conc_init pars in add_pars--this is not compatible with startup
    if (any(grepl('conc_init', names(add_pars)))) {
      stop('Simulation has a startup period (startup > 0) and initial concentrations in add_pars.\n  These two options do not work together--see issue #57')
    }

    value.orig <- value
    value <- 'ts'

    # xa_init in add_pars (also as xa_init.<group>) is only used in the first run: later runs start from the
    # microbial biomass at the end of the previous run (startup state has priority)
    xa_init_add <- length(add_pars) > 0 && any(grepl(paste0('^xa_init(', par_key, '|$)'), names(add_pars)))
    if (xa_init_add) {
      message('xa_init in add_pars is used in the first startup run only; later runs start from the end of the previous run.')
    }

    for (i in 1:(startup + 1)) {
      if (i > startup) {
        cat('and final run')
        cat('\n')
      } else {
        cat(paste0(i, 'x -> '))
      }

      if (i > startup) {
        value <- value.orig
      }

      # Call abm() with arguments given in outside call except for startup and value
      args_i <- list(days = days, delta_t = delta_t, times = times, wthr_pars = wthr_pars, evap_pars = evap_pars,
                     mng_pars = mng_pars, man_pars = man_pars, init_pars = init_pars,
                     grp_pars = grp_pars, mic_pars = mic_pars, chem_pars = chem_pars, arrh_pars = arrh_pars,
                     add_pars = add_pars, pars = pars, anim_pars = anim_pars,
                     startup = 0,
                     resp = resp,
                     pH_inhib_overrule = pH_inhib_overrule,
                     starting = starting,
                     approx_method = approx_method,
                     par_key = par_key, value = value, rates_calc = rates_calc, warn = warn)
      # First run: leave init_pars out if the user did not give it, so starting concentrations are set as without startup
      # (later runs start from the end of the previous run)
      if (i == 1 && init_missing) args_i['init_pars'] <- NULL
      # Later runs: drop xa_init from add_pars so the startup state (in grp_pars, anim_pars, or pars) is used
      if (i > 1 && xa_init_add) {
        args_i$add_pars <- add_pars[!grepl(paste0('^xa_init(', par_key, '|$)'), names(add_pars))]
      }
      out <- do.call(abm, args_i)
 
      if (i <= startup) {
        # Pull starting *concentrations* (inlcuding xa) from previous sim
        tso <- out

        # Names need to deal with possible data frame for conc_fresh
        cf <- if (!is.null(anim_pars)) anim_pars$conc_fresh else if (!is.null(pars)) pars$conc_fresh else man_pars$conc_fresh
        cf_names <- names(cf)[names(cf) != 'time']

        init_pars$conc_init <- unlist(tso[nrow(tso), paste0(cf_names, '_conc')])
        names(init_pars$conc_init) <- cf_names
        # H2 pool (not in conc_fresh)
        init_pars$conc_init['H2'] <- tso[nrow(tso), 'H2_conc']

        # Microbial groups (could be changed in add_pars)
        # add_pars can be a list or a named vector (e.g. parameter estimates from optim()), so no $ here
        grps <- if ('grps' %in% names(add_pars)) add_pars[['grps']] else if (!is.null(anim_pars)) anim_pars$grps else if (!is.null(pars)) pars$grps else grp_pars$grps
        xa_init <- unlist(tso[nrow(tso), paste0(grps, '_conc')])
        names(xa_init) <- grps

        # startup_empty = TRUE (ABM_fit 2026-12-17): the next run starts at its own initial slurry mass, which is usually
        # the level after an emptying (and wash). Without this, it started with the pit-mean concentrations at the end of
        # the run (e.g. TAN of a full pit in a just-washed pit). Here the end state is emptied to the initial mass as in
        # emptyStore() (residual enrichment of organic matter and microbes), then, if the series has washes and the initial
        # mass is a post-wash level (<= 1.25 x the largest level at a wash row), washed with the median wash_water and
        # emptied again to the initial mass (as abm_variable() does at a wash). Concentrations only: the removed slurry
        # is outside the final run and its balances.
        pu <- attr(tso, 'pars_used')
        if (startup_empty && !is.null(pu) && is.data.frame(pu$slurry_mass)) {
          m_end <- tso[nrow(tso), 'slurry_mass']; m0 <- pu$slurry_mass$slurry_mass[1]
          re <- pu$resid_enrich
          if (length(re) == 1 && is.null(names(re))) re <- c(OM = re[[1]], mic = re[[1]])
          k_wash <- if ('mic_wash' %in% names(re)) re[['mic_wash']] else re[['mic']]
          om <- c('RFd', 'CPs', 'iNDF', 'VSd', 'Cfat', 'starch', 'ash')
          is_om <- names(init_pars$conc_init) %in% om
          is_mic <- grepl('^xa', names(init_pars$conc_init))
          # residual / pit-mean concentration ratio for an emptying from mass m1 to m0 (emptyStore)
          fac <- function(m1, k) { f <- m0 / m1; logistic(logit(f) + k) / f }
          if (m0 > 0 && m_end > m0) {
            init_pars$conc_init[is_om] <- init_pars$conc_init[is_om] * fac(m_end, re[['OM']])
            init_pars$conc_init[is_mic] <- init_pars$conc_init[is_mic] * fac(m_end, re[['mic']])
            xa_init <- xa_init * fac(m_end, re[['mic']])
            ww <- if ('wash_water' %in% names(pu$slurry_mass)) pu$slurry_mass$wash_water else 0
            iw <- which(!is.na(ww) & ww > 0)
            if (length(iw) > 0 && m0 <= 1.25 * max(pu$slurry_mass$slurry_mass[iw])) {
              W <- stats::median(ww[iw]); dil <- m0 / (m0 + W)
              init_pars$conc_init <- init_pars$conc_init * dil
              init_pars$conc_init[is_om] <- init_pars$conc_init[is_om] * fac(m0 + W, re[['OM']])
              init_pars$conc_init[is_mic] <- init_pars$conc_init[is_mic] * fac(m0 + W, k_wash)
              xa_init <- xa_init * dil * fac(m0 + W, k_wash)
            }
          }
        }
        if (is.null(anim_pars)) {
          grp_pars$xa_init <- xa_init
        } else {
          anim_pars$xa_init <- xa_init
        }
        # With a complete pars list, init_pars and grp_pars are not used, so the startup state goes into pars
        if (!is.null(pars)) {
          pars$conc_init <- init_pars$conc_init
          pars$xa_init <- xa_init
        }
      }
 
    }

    # Return only final values; the output of the last startup run (same period, one cycle earlier, value = 'ts') is
    # kept as attribute 'prev_cycle', e.g. to check that the simulation has settled (steady cycle)
    if (startup > 0) attr(out, 'prev_cycle') <- tso
    return(out)
  } 
  
  # If anim_pars are used, initial concentrations are taken from fresh slurry in anim_pars (unless init_pars is given)
  if (!is.null(anim_pars) && missing(init_pars)) {
    init_pars <- list(conc_init = anim_pars$conc_fresh)
  }

  # Starting conditions from a previous simulation (see below for state variables)
  if (!is.null(starting)) {
    if (!is.data.frame(starting)) stop('`starting` must be a data frame (output from an earlier abm() call).')
    message('Using starting conditions from `starting` argument')
    # Initial slurry mass for fixed slurry production
    if (!is.data.frame(mng_pars$slurry_mass)) {
      mng_pars$slurry_mass <- starting[nrow(starting), 'slurry_mass']
    }
  }
  
  # Slurry temperature is mng_pars$temp_C (air temperature is wthr_pars$temp_air_C): temp_C in wthr_pars is never used,
  # so it can never override mng_pars$temp_C when the lists are combined below
  wthr_pars <- wthr_pars[names(wthr_pars) != 'temp_C']

  # Combine pars to make extraction and pass to rates() easier
  if (is.null(pars)) {
    pars <- c(wthr_pars, evap_pars, mng_pars, man_pars, init_pars, grp_pars, mic_pars, chem_pars, arrh_pars, list(days = days), resp = resp, pH_inhib_overrule = pH_inhib_overrule)
  }
  
  if (!is.null(anim_pars)) {
    pars <- c(wthr_pars, evap_pars, mng_pars, init_pars, chem_pars, mic_pars, anim_pars, list(days = days), resp = resp, pH_inhib_overrule = pH_inhib_overrule)
    warning('Using anim_pars instead of grp_pars, arrh_pars and man_pars')
  } 
  
  # A parameter name that occurs more than once (e.g., in a pars list made with c()) is ambiguous: only the first one is used
  dup <- unique(names(pars)[duplicated(names(pars)) & names(pars) != ''])
  if (warn && length(dup) > 0) {
    warning('Parameter(s) given more than once: ', paste(dup, collapse = ', '), '. Only the first one is used.')
  }

  # Inhibition parameters of ABM < 2.0.46 (parameter sets 1.0-3.0) are no longer used (Weibull form with c0 and IC50, see ?abm)
  old_inhib <- intersect(names(pars), c('ki_NH3_min', 'ki_NH3_max', 'ki_NH4_min', 'ki_NH4_max', 'ki_HAC', 'ki_H2S_slope',
                                        'ki_H2S_int', 'ki_H2S_min', 'IC50_low'))
  if (length(old_inhib) > 0) {
    stop('Old inhibition parameter(s) ', paste(old_inhib, collapse = ', '), ' given (parameter sets 1.0-3.0). Use parameter ',
         'set 4.0 (e.g. grp_pars_pig4.0 and mic_pars4.0), or ki_<X>_c0 and ki_<X>_IC50 (X = NH3, NH4, HAC, H2S), ',
         'e.g. ki_NH4_IC50 = (ki_NH4_min + ki_NH4_max) / 2.')
  }

  # H2 loss to the gas phase (only with a separate H2 pool): above H2_sat (g COD/kg; default = solubility at 1 atm H2,
  # ~0.78 mmol/L at 20 deg. C = 0.0125 g COD/kg) the excess is emitted with first order rate k_H2_emis (1/d)
  if (is.null(pars$H2_sat)) pars$H2_sat <- 0.0125
  if (is.null(pars$k_H2_emis)) pars$k_H2_emis <- 10
  # Fermentation: fraction of the fermented COD that goes to acetate, the rest to H2 (stoichiometry in hard_pars());
  # default 2/3 (maximum-H2 case, the earlier fixed value). Lower H2 shares (acefrac > 2/3) represent e.g. propionate
  # and butyrate formation and H2 partial pressure limitation, lumped into the acetate (VFA) pool
  if (is.null(pars$acefrac)) pars$acefrac <- 2/3
  # Hydrolysis (all substrates except dead biomass and urea) can be slowed by
  # (A) free (undissociated) acetic acid: Weibull factor with ki_hyd_HAC_c0, ki_hyd_HAC_IC50 (g/kg, as ki_HAC_*) and
  #     exponent ki_hyd_HAC_n; default IC50 = Inf (off)
  # (B) methanogen biomass (Contois-type proxy for the hydrolytic/fermentative community): factor X / (K_hyd_X + X),
  #     X = methanogen biomass (g COD/kg) of all methanogens (hyd_X_sub = 0), acetoclasts only (1, sub_H2 = 0) or
  #     hydrogenotrophs only (2, sub_H2 = 1); default K_hyd_X = 0 (off). The factor is < 1, so scale_alpha_opt must be refitted
  if (is.null(pars$ki_hyd_HAC_c0)) pars$ki_hyd_HAC_c0 <- 0
  if (is.null(pars$ki_hyd_HAC_IC50)) pars$ki_hyd_HAC_IC50 <- Inf
  if (is.null(pars$ki_hyd_HAC_n)) pars$ki_hyd_HAC_n <- 1
  if (is.null(pars$K_hyd_X)) pars$K_hyd_X <- 0
  if (is.null(pars$hyd_X_sub)) pars$hyd_X_sub <- 0
  # (C) ammonium (NH4+-N, g/kg): Weibull factor with ki_hyd_NH4_c0, ki_hyd_NH4_IC50, ki_hyd_NH4_n; default IC50 = Inf (off)
  if (is.null(pars$ki_hyd_NH4_c0)) pars$ki_hyd_NH4_c0 <- 0
  if (is.null(pars$ki_hyd_NH4_IC50)) pars$ki_hyd_NH4_IC50 <- Inf
  if (is.null(pars$ki_hyd_NH4_n)) pars$ki_hyd_NH4_n <- 1
  # (D) free H2S (H2S-S, g/kg, as ki_H2S_*): Weibull factor with ki_hyd_H2S_c0, ki_hyd_H2S_IC50, ki_hyd_H2S_n; default IC50 = Inf (off)
  if (is.null(pars$ki_hyd_H2S_c0)) pars$ki_hyd_H2S_c0 <- 0
  if (is.null(pars$ki_hyd_H2S_IC50)) pars$ki_hyd_H2S_IC50 <- Inf
  if (is.null(pars$ki_hyd_H2S_n)) pars$ki_hyd_H2S_n <- 1
  # NH3 emission from the pit surface: pH at the surface = pH_surf if given (not NA), otherwise bulk slurry pH +
  # pH_surf_offset (default: bulk pH). Only used for the pit NH3 emission (inhibition uses the bulk pH)
  if (is.null(pars$pH_surf)) pars$pH_surf <- NA_real_
  if (is.null(pars$pH_surf_offset)) pars$pH_surf_offset <- 0
  # Temperature of the NH3-emitting surfaces (pit surface and floor; NH3 fraction and Henry's constant): slurry
  # temperature (temp_C) + temp_surf_offset (degC, default 0). E.g. cooled pits, where temp_C is measured at the cooled
  # bottom and the surface is warmer. Microbes and the other equilibria use temp_C
  if (is.null(pars$temp_surf_offset)) pars$temp_surf_offset <- 0
  # NH3 emission from the floor (floor_area, pH_floor, kl NH3_floor): if NH3_floor_pit = FALSE (default) it is not
  # removed from the pit slurry (conc_fresh is the slurry entering the pit, after losses on the floor), it is reported
  # in NH3_emis_cum and kept as external loss in NH3_emis_floor_ext_cum (N balance); TRUE = removed from pit TAN (< 2.0.47)
  if (is.null(pars$NH3_floor_pit)) pars$NH3_floor_pit <- FALSE

  # if variable conc fresh, we need to modify the conc_init a little
  # Only when conc_init is itself the conc_fresh data frame (default): a startup state (named vector of the components
  # + H2, the same length as conc_fresh with its time column) was replaced by the first fresh row before
  # (fixed 2026-12-17, ABM_fit: barns with time-variable conc_fresh restarted every run from fresh manure)
  if (is.data.frame(pars$conc_fresh) && is.data.frame(pars$conc_init)) {
    pars$conc_init <- pars$conc_fresh[1, -which(names(pars$conc_fresh) == "time")]
  } 
  
  
  # Combine pars to make extraction and pass to rates() easier
  # Sort out parameter inputs
  # Note: pe.pars = add_pars that use par.element approach, these are converted to normal (simple) add_par elements here
  # Note: sa.pars = normal (simple) add_pars that do not need to be converted
  # Note: Use of [] vs. [[]] affect how code works--needs to work for both lists and vector pars
  # Note: par.element approach is only designed to work for vector elements
  if (!is.null(add_pars) && length(add_pars) > 0 && any(ii <- grepl(par_key, names(add_pars)))) {
    pe.pars <- add_pars[ii]
    sa.pars <- add_pars[!ii]
    apnames <- names(pe.pars)
    pe.pars <- as.numeric(pe.pars)
    split.pars <- strsplit(apnames, par_key)
    pnames <- sapply(split.pars, '[[', 1)
    enames <- sapply(split.pars, '[[', 2)
    names(pe.pars) <- enames
    pe.pars <- split(pe.pars, pnames)
    add_pars <- c(sa.pars, pe.pars)
  }
  
  # If any additional parameters were added (or modified) using add_pars, update them in pars list here
  # Needs to work in a case where default is all but e.g., m1 is given in add_pars (see def stuff below)
  grp_par_nms <- names(grp_pars)
  grp_par_nms <- grp_par_nms[grp_par_nms != 'grps']
  if (!is.null(add_pars) && length(add_pars) > 0) {
    if (any(bad.names <- !names(add_pars) %in% names(pars))) {
      stop ('Some `add_pars` names not recognized as valid parameters: ', names(add_pars)[bad.names]) 
    }
    # Add in pars (or replace existing elements unless it is time series data added)
    for (i in names(add_pars)) {
      # grps replaces the whole vector, see below
      if (i == 'grps') next
      # Fixed value for a time-variable (data frame) parameter: goes into the data frame, time column is kept
      if (is.data.frame(pars[[i]]) && !is.data.frame(add_pars[[i]])) {
        pars[[i]] <- fixedIntoDF(pars[[i]], add_pars[[i]], i, grp = i %in% grp_par_nms, warn = warn)
        next
      }
      if (!is.data.frame(add_pars[[i]]) && length(pars[[i]]) > 1) {
        ap_nms <- names(add_pars[[i]])
        if (is.null(ap_nms) || all(ap_nms == '')) {
          # Unnamed value(s) for a parameter with several elements:
          # a single value sets all elements, same length replaces by position
          if (length(add_pars[[i]]) == 1) {
            pars[[i]][] <- add_pars[[i]]
          } else if (length(add_pars[[i]]) == length(pars[[i]])) {
            pars[[i]][] <- add_pars[[i]]
          } else {
            stop('`add_pars` element ', i, ' is unnamed and has length ', length(add_pars[[i]]),
                 ', but the parameter has ', length(pars[[i]]), ' elements (', paste(names(pars[[i]]), collapse = ', '),
                 '). Give a single value, one value per element, or named values.')
          }
        } else if (any(ap_nms == '')) {
          stop('`add_pars` element ', i, ' has some unnamed values. Name all values or none.')
        } else {
          pars[[i]][ap_nms] <- add_pars[[i]]
        }
      } else {
        # Replace the whole parameter (also when both are data frames: add_pars has priority)
        # For vector grp_pars, the old 'all' or 'default' value stays as default for groups not given in add_pars
        # (not for time series, i.e. data frames)
        def <- NULL
        if (i %in% grp_par_nms && !is.data.frame(pars[[i]])) {
          if ('all' %in% names(pars[[i]])) def <- pars[[i]]['all'] else if ('default' %in% names(pars[[i]])) def <- pars[[i]]['default']
        }
        pars[[i]] <- add_pars[[i]]
        if (i %in% grp_par_nms && !is.data.frame(pars[[i]])) {
          # A single unnamed value sets all groups (as for parameters with several elements above)
          if (is.null(names(pars[[i]])) && length(pars[[i]]) == 1) {
            pars[[i]] <- c(default = unname(pars[[i]]))
          } else if (!is.null(def) && !any(names(pars[[i]]) %in% c('all', 'default'))) {
            pars[[i]]['default'] <- def
          }
        }
      }
    }

    # conc_fresh given in add_pars is also the starting concentration, unless init_pars (or conc_init in add_pars)
    # is given explicitly (for time-variable conc_fresh: the first row)
    if (init_missing && 'conc_fresh' %in% names(add_pars) && !'conc_init' %in% names(add_pars)) {
      cf <- pars$conc_fresh
      if (is.data.frame(cf)) cf <- as.list(cf[1, names(cf) != 'time', drop = FALSE])
      pars$conc_init <- cf
    }
  }
  
  # Unlike others, grps in add_pars *will* override default vector (i.e., can be used to remove groups)
  if ('grps' %in% names(add_pars)) {
    pars$grps <- add_pars$grps
  }

  # The CP scale factor of the hydrolysis rates (scale_alpha_opt CP) is removed in ABM 2.0.46 (not identifiable)
  if ('CP' %in% names(pars$scale_alpha_opt)) {
    stop('scale_alpha_opt has a CP element, which is no longer used (removed in ABM 2.0.46). Use parameter set 4.0, ',
         'or put the factor into A of CPs and CPf in arrh_pars.')
  }
  
  # NTS: Add comment on this (FD?)
  
  # Below code is used only when we have variable concentration of methanogens in the fresh slurry.
  # In that case xa_fresh['time'] will need to be defined in a data.frame, but the block starting below this one 
  # will remove xa_fresh["time"], so we save it as xa_fresh_time before this happens. xa_fresh_time is used in L189 
  
  if(is.data.frame(pars$xa_fresh)) xa_fresh_time <- pars$xa_fresh["time"]
  
  # Fill in default values for grp_pars if keyword name `default` or `all` is used
  # Note: Microbial groups are defined by grps element
  # Note: `default` is used for groups without their own value; `all` sets every group (overriding group values)
  grp_nms <- pars$grps
  for (i in grp_par_nms) {
    ppo <- pars[[i]]
    p_nms <- names(pars[[i]])
    if (warn && any(p_nms == 'all') && any(!p_nms %in% c('all', 'default', ''))) {
      warning('grp_pars element ', i, ' has both an "all" value and group-specific values (',
              paste(setdiff(p_nms, c('all', 'default', '')), collapse = ', '), '). "all" sets every group, so the group-specific ',
              'values are ignored.\n  Use "default" instead of "all" to give a value for the groups without their own value.')
    }
    if (any(p_nms == 'default')) {
      pars[[i]][grp_nms] <- pars[[i]]['default']
      if (any(p_nms != 'default')) {
        pars[[i]][p_nms[p_nms != 'default']] <- ppo[p_nms[p_nms != 'default']]
      }
    }
    if (any(p_nms == 'all')) {
      pars[[i]][grp_nms] <- pars[[i]]['all']
    }
    # Fix order, drop default element if present, drop unused names
    pars[[i]] <- pars[[i]][grp_nms]
    # Check for missing values
    if (any(is.na(pars[[i]]))) stop('Missing grp_pars elements in ', i, '.')
  }
  
  # Check grp arguments, including order of element names in some pars
  # After above block, this should be redundant
  checkGrpNames(pars, grp_par_nms)
  
  # Convert temperature constants to K if needed
  pars <- tempsC2K(pars, ll = 200)
  
  # Fill in any missing approx_method elements with defaults
  approx_def <- c(temp = 'linear', pH = 'linear', slurry_mass = 'early', conc_fresh = 'constant')
  approx_method <- c(approx_method, approx_def[!names(approx_def) %in% names(approx_method)])

  # Some vector parameters are accessed by position in rates_cpp(), so make sure order is correct
  pars$scale <- orderElements(pars$scale, c('ks_coefficient', 'qhat_opt', 'xa_fresh', 'yield', 'alpha_opt'), 'scale')
  pars$kl <- orderElements(pars$kl, c('NH3', 'NH3_floor', 'H2S'), 'kl')
  pars$A <- orderElements(pars$A, hydrol_names, 'A')
  pars$E <- orderElements(pars$E, hydrol_names, 'E')
  pars$COD_conv <- orderElements(pars$COD_conv, COD_conv_names, 'COD_conv')

  # Create time-variable functions (used for output only)
  # Note that pars$x must be numeric constant or df with time (col 1) and var (2)
  temp_C_fun <- makeTimeFunc(pars$temp_C, approx_method = approx_method[['temp']])
  pH_fun <- makeTimeFunc(pars$pH, approx_method = approx_method[['pH']])

  # Interpolation tables for time-variable inputs, used directly in rates_cpp()
  pars$temp_C_tab <- makeInterpTab(timeDF(pars$temp_C), approx_method = approx_method[['temp']])
  if (identical(pars$pH, 'calc')) {
    # -1 is code for calculation of pH from sulfate in rates_cpp()
    pars$pH_tab <- makeInterpTab(-1)
  } else {
    pars$pH_tab <- makeInterpTab(timeDF(pars$pH), approx_method = approx_method[['pH']])
  }
  # Carbon in fresh VFA (g C/kg) is optional, default is VFA as acetate
  # (VFA from upstream ABM runs holds acetate and H2, so it has less C per g COD and VFA_C can be given)
  if (!'VFA_C' %in% names(pars$conc_fresh)) {
    pars$conc_fresh[['VFA_C']] <- pars$conc_fresh[['VFA']] / pars$COD_conv[['C_VFA']]
  }
  pars$conc_fresh_tab <- makeInterpTab(pars$conc_fresh, cols = conc_fresh_names, approx_method = approx_method[['conc_fresh']])
  if (is.data.frame(pars$xa_fresh)) {
    pars$xa_fresh_tab <- makeInterpTab(data.frame(time = xa_fresh_time[[1]], pars$xa_fresh), cols = grp_nms, approx_method = 'linear')
  } else {
    pars$xa_fresh_tab <- makeInterpTab(pars$xa_fresh, cols = grp_nms)
  }

  # Convert some supplied parameters
  # Maximum slurry mass in kg
  pars$max_slurry_mass <- pars$storage_depth * pars$area * pars$dens
  pars$resid_mass <- pars$resid_depth / pars$storage_depth * pars$max_slurry_mass
  
  # Cover effect on NH3 emission rate and N2O
  # reduction from cover 
  
  pars$EF_NH3 <- coverfun(pars$cover, pars$scale_EF_NH3)
  pars$EF_N2O <- ifelse(pars$cover == 'none', 0, ifelse(pars$cover == 'tent', 0.05093388, 0.2546694)) # from D. S. Chianese, C. A. Rotz, T. L. Richard, 2009
  
  # calculate grazing interval of year if needed
  
  if(pars$graze[['duration']] > 0){
    pars$graze_int <- c(doy(pars$graze[['start']])$day, doy(pars$graze[['start']])$day + as.numeric(pars$graze[['duration']]))
  } else {
    pars$graze_int <- 0
  }
  
  if(is.data.frame(pars$slurry_mass)){
    # If missing slurry mass at time 0, set to earliest slurry mass value
    if (pars$slurry_mass[1, 'time'] > 0) {
      first <- pars$slurry_mass[1, ]
      first$time <- 0
      if ('wash_water' %in% names(first)) first$wash_water <- 0
      pars$slurry_mass <- rbind(first, pars$slurry_mass)
    }
    slurry_mass_init <- pars$slurry_mass[1, 'slurry_mass']
  } else {
    slurry_mass_init <- pars$slurry_mass
  }
  
  if (slurry_mass_init == 0) {
    slurry_mass_init <- 1E-10
  }
  
  y <- c(xa = pars$xa_init * slurry_mass_init,
         slurry_mass = slurry_mass_init, 
         xa_dead = pars$conc_init[['xa_dead']] * slurry_mass_init, 
         RFd = pars$conc_init[['RFd']] * slurry_mass_init,
         iNDF = pars$conc_init[['iNDF']] * slurry_mass_init,
         ash = pars$conc_init[['ash']] * slurry_mass_init,
         VSd = pars$conc_init[['VSd']] * slurry_mass_init,
         starch = pars$conc_init[['starch']] * slurry_mass_init,
         CPs = pars$conc_init[['CPs']] * slurry_mass_init,
         CPf = pars$conc_init[['CPf']] * slurry_mass_init,
         Cfat = pars$conc_init[['Cfat']] * slurry_mass_init,
         VFA = pars$conc_init[['VFA']] * slurry_mass_init, 
         urea = pars$conc_init[['urea']] * slurry_mass_init, 
         TAN = pars$conc_init[['TAN']] * slurry_mass_init, 
         sulfate = pars$conc_init[['sulfate']] * slurry_mass_init, 
         sulfide = pars$conc_init[['sulfide']] * slurry_mass_init, 
         NH3_emis_cum = 0, 
         N2O_emis_cum = 0, 
         CH4_emis_cum = 0, 
         CO2_emis_cum = 0, 
         COD_conv_cum = 0, 
         COD_conv_cum_meth = 0, 
         COD_conv_cum_respir = 0, 
         COD_conv_cum_sr = 0,
         COD_load_cum = 0,
         C_load_cum = 0,
         N_load_cum = 0,
         slurry_load_cum = 0,
         # Mass balance: removal in effluent (updated at emptying) and net loss by process stoichiometry
         # Order must match rates_cpp()
         COD_eff_cum = 0,
         C_eff_cum = 0,
         N_eff_cum = 0,
         COD_gap_ferm_cum = 0,
         COD_gap_growth_cum = 0,
         C_gap_ferm_cum = 0,
         C_gap_xa_dead_cum = 0,
         C_gap_uptake_cum = 0,
         C_gap_respir_cum = 0,
         C_gap_urea_cum = 0,
         N_gap_ferm_cum = 0,
         N_gap_respir_cum = 0,
         # Carbon in VFA pool (g C), VFA pool holds acetate and H2 so C content per g COD varies
         VFA_C = slurry_mass_init * if ('VFA_C' %in% names(pars$conc_init)) pars$conc_init[['VFA_C']] else pars$conc_init[['VFA']] / pars$COD_conv[['C_VFA']],
         # Cumulative load of non-degradable COD and inorganic N, for dCOD/ndCOD and Ninorg/Norg loads
         ndCOD_load_cum = 0,
         Ninorg_load_cum = 0,
         # H2 pool (g COD), only used if a microbial group has sub_H2 = 1 (not in conc_fresh, 0 unless given in conc_init)
         H2 = slurry_mass_init * if ('H2' %in% names(pars$conc_init)) pars$conc_init[['H2']] else 0,
         # Cumulative H2 emission (g COD), loss of H2 above saturation (H2_sat, k_H2_emis)
         H2_emis_cum = 0,
         # Cumulative floor NH3 emission not taken from the pit slurry (NH3_floor_pit = FALSE), external loss in the N balance
         NH3_emis_floor_ext_cum = 0)

  if (!is.null(starting)) {
    start.vars <- c('slurry_mass', 'xa_dead', 'iNDF', 'ash', 'RFd', 'VSd', 'starch', 'CPs', 'CPf', 'Cfat', 'VFA', 'urea', 'TAN', 'sulfate', 'sulfide')
    if (any(miss <- !c(start.vars, pars$grps) %in% names(starting))) {
      stop('Columns missing in `starting`: ', paste(c(start.vars, pars$grps)[miss], collapse = ', '))
    }
    y[start.vars] <- unlist(starting[nrow(starting), start.vars])
    # VFA carbon, from VFA if not available (output from older versions)
    if ('VFA_C' %in% names(starting)) {
      y['VFA_C'] <- starting[nrow(starting), 'VFA_C']
    } else {
      y['VFA_C'] <- y['VFA'] / pars$COD_conv[['C_VFA']]
    }
    if ('H2' %in% names(starting)) y['H2'] <- starting[nrow(starting), 'H2']
    # Microbial biomass (g)
    y[1:length(pars$grps)] <- unlist(starting[nrow(starting), pars$grps])
  }

  if (any(pars$conc_fresh[['VSd']] > 2e-10) & any(pars$conc_fresh[names(pars$conc_fresh) %in% names(pars$A)[!names(pars$A) %in% c('VSd','urea')]] > 2)) {
    stop('Cannot have both VSd and other organic matter components being above 0')
  }
  
  # hard wired parameters, that will not change during a rates call
  # and was moved from rates to here to speed up model. These parameters are added in the hard_pars().
  pars <- hard_pars(pars)

  if (is.numeric(pars$slurry_mass)) {
    # Option 1: Fixed slurry production rate, regular emptying schedule
    dat <- abm_regular(days = days, delta_t = delta_t, times_regular = times, y = y, pars = pars, starting = starting)
  } else if (is.data.frame(pars$slurry_mass)) {
    # Option 2: Everything based on given slurry mass vs. time
    dat <- abm_variable(days = days, delta_t = delta_t, times = times, y = y, pars = pars, warn = warn, 
                        slurry_mass_approx = approx_method[['slurry_mass']])
  } else {
    stop('slurry_mass must be numeric or a data frame.')
  }

  colnames(dat) <- gsub("conc_fresh.","conc_fresh_", colnames(dat))
 
  # Calculate concentrations where relevant
  #conc.names <- names(dat)[!grepl('conc|time|slurry_mass|inhib|qhat|CH4_emis_cum', names(dat))]
  mic_names <- pars$grps
  eff_names <- names(dat[grepl("_eff$", names(dat))])
  eff_conc_names <- eff_names[eff_names != "slurry_mass_eff"]
  conc_names <-  c('TAN', 'xa_dead', 'urea', 'RFd', 'iNDF', 'ash', 'VSd', 'starch', 'Cfat', 'CPs', 'CPf', 'VFA', 'VFA_C', 'H2', 'sulfide', 'sulfate', mic_names)
  dat_conc <- dat[, conc_names]/(dat$slurry_mass)
  dat_eff_conc <- dat[, eff_conc_names]/(dat$slurry_mass_eff)
  names(dat_conc) <- paste0(names(dat_conc), '_conc')
  names(dat_eff_conc) <- paste0(names(dat_eff_conc), '_conc')
  dat <- cbind(dat, dat_conc, dat_eff_conc)

  # Add temperature and pH
  dat$temp_C <- temp_C_fun(dat$time)
  if (is.numeric(pars$pH) | is.data.frame(pars$pH)) {
    dat$pH <- pH_fun(dat$time)
  } else if (pars$pH == 'calc'){
    dat$pH <- H2SO4_titrat(dat$sulfate_conc, class_anim = "pig")$pH
  } else {
    stop('Problem with pH input (bee721)')
  }
  
  # Calculate rates etc. for output, from state variables
  # Units: masses in g (slurry in kg), rates in g/d (slurry in kg/d), concentrations in g/kg

  dat$NH3_emis_rate <- dat$NH3_emis_rate_pit + dat$NH3_emis_rate_floor
  
  if (rates_calc != 'instant') {
    # Average rates from change in cumulative emission
    dat$rNH3 <- dat$NH3_emis_rate <- avgRate(dat$NH3_emis_cum, dat$time)
    dat$rN2O <- dat$N2O_emis_rate <- avgRate(dat$N2O_emis_cum, dat$time)
    dat$rCH4 <- dat$CH4_emis_rate <- avgRate(dat$CH4_emis_cum, dat$time)
    dat$rCO2 <- dat$CO2_emis_rate <- avgRate(dat$CO2_emis_cum, dat$time)
  }
  # H2 emission (g COD/d), always from the cumulative value (no instantaneous output)
  if ('H2_emis_cum' %in% names(dat)) dat$H2_emis_rate <- avgRate(dat$H2_emis_cum, dat$time)
  
  # Emission per kg slurry in storage (g/kg/d) and per m2 surface (g/m2/d)
  dat$NH3_emis_rate_slurry <- dat$NH3_emis_rate / dat$slurry_mass
  dat$NH3_flux <- dat$NH3_emis_rate / pars$area
  dat$N2O_emis_rate_slurry <- dat$N2O_emis_rate / dat$slurry_mass
  dat$N2O_flux <- dat$N2O_emis_rate / pars$area
  dat$CH4_emis_rate_slurry <- dat$CH4_emis_rate / dat$slurry_mass
  dat$CH4_flux <- dat$CH4_emis_rate / pars$area
  dat$CO2_emis_rate_slurry <- dat$CO2_emis_rate / dat$slurry_mass
  dat$CO2_flux <- dat$CO2_emis_rate / pars$area
  dat$area <- pars$area
  ## NTS: Add others, e.g., mu
  # Calculate COD/VS flows
  # First concentrations in g/kg

  # Total microbial biomass in fresh slurry (columns xa_fresh1, xa_fresh2, ... or xa_fresh for 1 group)
  xa_fresh_tot <- rowSums(dat[, grepl('^xa_fresh', colnames(dat)), drop = FALSE])
  dat$dCOD_conc_fresh <- dat$conc_fresh_VFA + dat$conc_fresh_xa_dead + dat$conc_fresh_RFd + dat$conc_fresh_starch + dat$conc_fresh_CPs + dat$conc_fresh_CPf + dat$conc_fresh_Cfat + dat$conc_fresh_VSd + xa_fresh_tot
  dat$COD_conc_fresh <- dat$conc_fresh_VFA + dat$conc_fresh_xa_dead + dat$conc_fresh_RFd + dat$conc_fresh_starch + dat$conc_fresh_CPs + dat$conc_fresh_CPf + dat$conc_fresh_Cfat + dat$conc_fresh_VSd + xa_fresh_tot + dat$conc_fresh_iNDF
  dat$ndCOD_conc_fresh <- dat$COD_conc_fresh - dat$dCOD_conc_fresh
  dat$C_conc_fresh <- dat$conc_fresh_VFA_C + dat$conc_fresh_xa_dead / pars$COD_conv[['C_xa']] + dat$conc_fresh_RFd / pars$COD_conv[["C_RFd"]] +
                      dat$conc_fresh_starch / pars$COD_conv[['C_starch']] + dat$conc_fresh_CPs / pars$COD_conv[['C_CP']] + dat$conc_fresh_CPf / pars$COD_conv[['C_CP']] + dat$conc_fresh_Cfat / pars$COD_conv[['C_Cfat']] +
                      dat$conc_fresh_VSd / pars$COD_conv[['C_VSd']] + dat$conc_fresh_iNDF / pars$COD_conv[['C_iNDF']] + xa_fresh_tot / pars$COD_conv[['C_xa']] +
                      dat$conc_fresh_urea / pars$COD_conv[['C_N_urea']]
  
  # Storage and effluent COD, C, and N concentrations (g/kg), from the same element content used in massBalance()
  # (microbial biomass and xa_dead contain COD and C but no N)
  N_VSd <- NVSd(pars)
  el <- elementContent(dat, pars$COD_conv, mic_names, N_VSd)
  dat$COD_conc <- el$COD / dat$slurry_mass
  dat$ndCOD_conc <- dat$iNDF_conc
  dat$dCOD_conc <- dat$COD_conc - dat$ndCOD_conc
  dat$VS_conc <- dat$COD_conc / pars$COD_conv[['VS']]
  dat$C_conc <- el$C / dat$slurry_mass
  dat$Ninorg_conc <- dat$urea_conc + dat$TAN_conc
  dat$Norg_conc <- (dat$CPs_conc + dat$CPf_conc) / pars$COD_conv[['CP_N']] + dat$VSd_conc * N_VSd
  dat$N_conc <- el$N / dat$slurry_mass

  # Effluent: state variable columns with _eff suffix (microbial biomass columns are those that are not other state variables)
  eff_x <- dat[, eff_conc_names, drop = FALSE]
  names(eff_x) <- sub('_eff$', '', names(eff_x))
  mic_eff_names <- setdiff(names(eff_x), c('xa_dead', 'RFd', 'iNDF', 'ash', 'VSd', 'starch', 'CPs', 'CPf', 'Cfat', 'VFA', 'VFA_C', 'H2', 'urea', 'TAN', 'sulfate', 'sulfide'))
  el_eff <- elementContent(eff_x, pars$COD_conv, mic_eff_names, N_VSd)
  dat$C_eff_conc <- el_eff$C / dat$slurry_mass_eff
  dat$Ninorg_eff_conc <- dat$urea_eff_conc + dat$TAN_eff_conc
  dat$N_eff_conc <- el_eff$N / dat$slurry_mass_eff

  # Fresh slurry, consistent with load rates in rates_cpp()
  dat$Ninorg_conc_fresh <- dat$conc_fresh_urea + dat$conc_fresh_TAN
  dat$Norg_conc_fresh <- (dat$conc_fresh_CPs + dat$conc_fresh_CPf) / pars$COD_conv[['CP_N']] + dat$conc_fresh_VSd * N_VSd
  dat$N_conc_fresh <- dat$Ninorg_conc_fresh + dat$Norg_conc_fresh
  
  # And flows in g/d (COD as g COD, N as g N)
  dat$dCOD_load_rate <- dat$dCOD_conc_fresh * dat$slurry_prod_rate
  dat$ndCOD_load_rate <- dat$ndCOD_conc_fresh * dat$slurry_prod_rate
  dat$VS_load_rate <- dat$COD_load_rate / pars$COD_conv[['VS']]
  dat$slurry_load_rate <- dat$slurry_prod_rate # kg/d
  dat$Ninorg_load_rate <- dat$Ninorg_conc_fresh * dat$slurry_prod_rate
  dat$Norg_load_rate <- dat$Norg_conc_fresh * dat$slurry_prod_rate

  # Cumulative loads (g), from lsoda() output (COD_load_cum, ndCOD_load_cum, N_load_cum, Ninorg_load_cum)
  dat$dCOD_load_cum <- dat$COD_load_cum - dat$ndCOD_load_cum
  dat$VS_load_cum <- dat$COD_load_cum / pars$COD_conv[['VS']]
  dat$Norg_load_cum <- dat$N_load_cum - dat$Ninorg_load_cum

  # And relative emission
  # g CH4/g COD in
  
  dat$CH4_emis_rate_COD <- dat$CH4_emis_rate / dat$COD_load_rate
  #dat$CH4_emis_rate_dCOD <- dat$CH4_emis_rate / dat$dCOD_load_rate
  #dat$CH4_emis_rate_VS <- dat$CH4_emis_rate / dat$VS_load_rate
  dat$CH4_emis_rate_C <- dat$CH4_emis_rate / dat$C_load_rate
  dat$CH4_emis_cum_COD <- dat$CH4_emis_cum / dat$COD_load_cum
  dat$CH4_emis_cum_dCOD <- dat$CH4_emis_cum / dat$dCOD_load_cum
  dat$CH4_emis_cum_VS <- dat$CH4_emis_cum / dat$VS_load_cum
  dat$CH4_emis_cum_C <- dat$CH4_emis_cum / dat$C_load_cum
  # Cumulative emission per kg slurry loaded (g/kg), same basis as *_emis_slurry in summary
  dat$CH4_emis_cum_slurry <- dat$CH4_emis_cum / dat$slurry_load_cum
  
  # g NH3 N/g N
  dat$NH3_emis_rate_Ninorg <- dat$NH3_emis_rate / dat$Ninorg_load_rate
  dat$NH3_emis_rate_Norg <- dat$NH3_emis_rate / dat$Norg_load_rate
  dat$NH3_emis_rate_N <- dat$NH3_emis_rate / dat$N_load_rate
  dat$NH3_emis_cum_Ninorg <- dat$NH3_emis_cum / dat$Ninorg_load_cum
  dat$NH3_emis_cum_Norg <- dat$NH3_emis_cum / dat$Norg_load_cum
  dat$NH3_emis_cum_N <- dat$NH3_emis_cum / dat$N_load_cum
  dat$NH3_emis_cum_slurry <- dat$NH3_emis_cum / dat$slurry_load_cum # g NH3 N/kg slurry
  
  # g N2O N/g N
  dat$N2O_emis_rate_Ninorg <- dat$N2O_emis_rate / dat$Ninorg_load_rate
  dat$N2O_emis_rate_Norg <- dat$N2O_emis_rate / dat$Norg_load_rate
  dat$N2O_emis_rate_N <- dat$N2O_emis_rate / dat$N_load_rate
  dat$N2O_emis_cum_Ninorg <- dat$N2O_emis_cum / dat$Ninorg_load_cum
  dat$N2O_emis_cum_Norg <- dat$N2O_emis_cum / dat$Norg_load_cum
  dat$N2O_emis_cum_N <- dat$N2O_emis_cum / dat$N_load_cum
  dat$N2O_emis_cum_slurry <- dat$N2O_emis_cum / dat$slurry_load_cum # g N2O N/kg slurry
  
  # Same for CO2
  dat$CO2_emis_rate_COD <- dat$CO2_emis_rate / dat$COD_load_rate
  dat$CO2_emis_rate_dCOD <- dat$CO2_emis_rate / dat$dCOD_load_rate
  dat$CO2_emis_rate_VS <- dat$CO2_emis_rate / dat$VS_load_rate
  dat$CO2_emis_rate_C <- dat$CO2_emis_rate / dat$C_load_rate
  dat$CO2_emis_cum_COD <- dat$CO2_emis_cum / dat$COD_load_cum
  dat$CO2_emis_cum_dCOD <- dat$CO2_emis_cum / dat$dCOD_load_cum
  dat$CO2_emis_cum_VS <- dat$CO2_emis_cum / dat$VS_load_cum
  dat$CO2_emis_cum_C <- dat$CO2_emis_cum / dat$C_load_cum
  dat$CO2_emis_cum_slurry <- dat$CO2_emis_cum / dat$slurry_load_cum
  
  # Apparent COD conversion fraction
  #dat$f_COD_CH4_rate <-  dat$CH4_emis_rate * pars$COD_conv[['CH4']] / dat$COD_load_rate
  dat$f_COD_CH4_cum <-  dat$COD_conv_cum_meth / dat$COD_load_cum
  dat$f_COD_respir_cum <-  dat$COD_conv_cum_respir / dat$COD_load_cum
  dat$f_COD_sr_cum <-  dat$COD_conv_cum_sr / dat$COD_load_cum
  
  # Replace . in names with _
  names(dat) <- gsub('\\.', '_', names(dat))

  # COD, C, and N mass balance
  bal <- massBalance(dat, pars)
  dat <- cbind(dat, bal)
  n_dat <- nrow(dat)
  bal_summ <- c(COD_bal_rel_resid = bal$COD_bal_rel_resid[n_dat], C_bal_rel_resid = bal$C_bal_rel_resid[n_dat],
                N_bal_rel_resid = bal$N_bal_rel_resid[n_dat],
                COD_bal_rel_gap = bal$COD_bal_gap[n_dat] / bal$COD_bal_in[n_dat],
                C_bal_rel_gap = bal$C_bal_gap[n_dat] / bal$C_bal_in[n_dat],
                N_bal_rel_gap = bal$N_bal_gap[n_dat] / bal$N_bal_in[n_dat])
  if (warn) {
    for (e in c('COD', 'C', 'N')) {
      relerr <- max(abs(bal[[paste0(e, '_bal_resid')]])) / max(bal[[paste0(e, '_bal_in')]])
      if (is.finite(relerr) && relerr > 1e-3) {
        warning(e, ' mass balance does not close (max. relative residual ', signif(relerr, 3),
                '). This is a bookkeeping error, please report it.')
      }
    }
  }

  Ninorg_load <- dat$Ninorg_load_cum[nrow(dat)]
  Norg_load <- dat$Norg_load_cum[nrow(dat)]
  N_load <- dat$N_load_cum[nrow(dat)]
  
  COD_load <- dat$COD_load_cum[nrow(dat)]
  dCOD_load <- dat$dCOD_load_cum[nrow(dat)]
  ndCOD_load <- dat$ndCOD_load_cum[nrow(dat)]
  VS_load <- dat$VS_load_cum[nrow(dat)]
  C_load <- dat$C_load_cum[nrow(dat)]
  slurry_load <- dat$slurry_load_cum[nrow(dat)]  # kg
  
  NH3_emis_cum <- dat$NH3_emis_cum[nrow(dat)]
  NH3_emis_rate <- NH3_emis_cum / (dat$time[nrow(dat)] - dat$time[1])
  NH3_emis_Ninorg <- NH3_emis_cum / Ninorg_load
  NH3_emis_Norg <- NH3_emis_cum / Norg_load
  NH3_emis_N <- NH3_emis_cum / N_load
  NH3_emis_slurry <- NH3_emis_cum / slurry_load  # g NH3 N/kg slurry
  
  N2O_emis_cum <- dat$N2O_emis_cum[nrow(dat)]
  N2O_emis_rate <- N2O_emis_cum / (dat$time[nrow(dat)] - dat$time[1])
  N2O_emis_Ninorg <- N2O_emis_cum / Ninorg_load
  N2O_emis_Norg <- N2O_emis_cum / Norg_load
  N2O_emis_N <- N2O_emis_cum / N_load
  N2O_emis_slurry <- N2O_emis_cum / slurry_load  # g N2O N/kg slurry
  
  CH4_emis_cum <- dat$CH4_emis_cum[nrow(dat)]
  CH4_emis_rate <- CH4_emis_cum / (dat$time[nrow(dat)] - dat$time[1])
  CH4_emis_COD <- CH4_emis_cum / COD_load
  CH4_emis_dCOD <- CH4_emis_cum / dCOD_load
  CH4_emis_VS <- CH4_emis_cum / VS_load
  CH4_emis_C <- CH4_emis_cum / C_load
  CH4_emis_slurry <- CH4_emis_cum / slurry_load  # g CH4/kg slurry
  
  CO2_emis_cum <- dat$CO2_emis_cum[nrow(dat)] - dat$CO2_emis_cum[1]
  CO2_emis_rate <- CO2_emis_cum / (dat$time[nrow(dat)] - dat$time[1])
  CO2_emis_COD <- CO2_emis_cum / COD_load
  CO2_emis_dCOD <- CO2_emis_cum / dCOD_load
  CO2_emis_VS <- CO2_emis_cum / VS_load
  CO2_emis_C <- CO2_emis_cum / C_load
  CO2_emis_slurry <- CO2_emis_cum / slurry_load  # g CO2/kg slurry
  
  COD_conv_meth <- dat$COD_conv_cum_meth[nrow(dat)] - dat$COD_conv_cum_meth[1]
  COD_conv_respir <- dat$COD_conv_cum_respir[nrow(dat)] - dat$COD_conv_cum_respir[1]
  COD_conv_sr <- dat$COD_conv_cum_sr[nrow(dat)] - dat$COD_conv_cum_sr[1]
  f_COD_CH4 <- COD_conv_meth / COD_load
  f_COD_respir <- COD_conv_respir / COD_load
  f_COD_sr <- COD_conv_sr / COD_load
  
  summ <- c(C_load = C_load, COD_load = COD_load, dCOD_load = dCOD_load, ndCOD_load = ndCOD_load, VS_load = VS_load, Ninorg_load = Ninorg_load, Norg_load = Norg_load, 
            N_load = N_load, NH3_emis_cum = NH3_emis_cum, NH3_emis_rate = NH3_emis_rate, NH3_emis_Ninorg = NH3_emis_Ninorg, NH3_emis_Norg = NH3_emis_Norg,
            NH3_emis_N = NH3_emis_N, NH3_emis_slurry = NH3_emis_slurry, N2O_emis_cum = N2O_emis_cum, N2O_emis_rate = N2O_emis_rate, N2O_emis_Ninorg = N2O_emis_Ninorg, N2O_emis_Norg = N2O_emis_Norg,
            N2O_emis_N = N2O_emis_N, N2O_emis_slurry = N2O_emis_slurry, CH4_emis_cum = CH4_emis_cum, CH4_emis_rate = CH4_emis_rate,
            CH4_emis_COD = CH4_emis_COD, CH4_emis_dCOD = CH4_emis_dCOD, CH4_emis_VS = CH4_emis_VS, CH4_emis_C = CH4_emis_C, CH4_emis_slurry = CH4_emis_slurry,
            CO2_emis_cum = CO2_emis_cum, CO2_emis_rate = CO2_emis_rate, CO2_emis_COD = CO2_emis_COD, CO2_emis_dCOD = CO2_emis_dCOD, CO2_emis_VS = CO2_emis_VS, CO2_emis_C = CO2_emis_C, CO2_emis_slurry = CO2_emis_slurry,
            COD_conv_meth = COD_conv_meth, COD_conv_respir = COD_conv_respir, COD_conv_sr = COD_conv_sr,
            f_COD_CH4 = f_COD_CH4, f_COD_respir = f_COD_respir, f_COD_sr = f_COD_sr, bal_summ)

  # Add slurry depth
  dat$slurry_depth <- dat$slurry_mass / pars$area / pars$dens

  # Get effluent-only lines
  eff <- dat[dat$slurry_mass_eff > 0, ]
  eff$slurry_mass_eff_cum <- cumsum(eff$slurry_mass_eff)

  # Check slurry mass, warn if needed
  if (any(dat$slurry_mass > pars$max_slurry_mass)) {
    warning('Maximum slurry mass exceeded.\nCheck output.')
  }
 
  # print message with inputs
  if(is.data.frame(pars$slurry_mass)){
    message('arguments overwritten by slurry_mass: slurry_prod_rate, empty_int, resid_depth, wash_water, wash_int, rest_d')
  }
  
  message(paste0('rain = ', pars$rain,' kg/m2/day'))
  message(paste0('evaporation = ', round(pars$evap,2),' kg/m2/day'))
  
  if (rates_calc != 'instant' & !is.null(times)) {
    warning(paste0('rates_calc is ', rates_calc,' but specifc output times are given. 
                   It is recommended to change rates_calc to instant'))
  }
  # Return results
  # Average only
  
  if (substring(value, 1, 3) == 'sum') return(summ)
  # ts = time series
  if (value == 'ts') {
    # parameters used, for a startup with startup_empty = TRUE (residual enrichment, slurry mass and wash series)
    attr(dat, 'pars_used') <- list(resid_enrich = pars$resid_enrich, slurry_mass = pars$slurry_mass)
    return(dat)
  }
  if (substring(value, 1, 3) == 'eff') return(eff)

  # NTS: create and return cumulative effluent here?
  # NTS: remove duplicate times from emptying (actually only emptying times should show up in effluent right?)
  # NTS: can include in everything below too
  # Or everything
  
  return(list(pars = pars, ts = dat, summ = summ))

}

