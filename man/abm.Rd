\name{abm}
\alias{abm}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  The ABM model
}
\description{
  An implementation of the ABM model for simulation of anaerobic biodegradation of organic substrates.
}
\usage{
abm(days = 365, 
    delta_t = 1,
    times = NULL,
    wthr_pars = ABM::wthr_pars2.0,
    evap_pars = list(evap = 0.5 * et(temp_C = ABM::wthr_pars2.0$temp_air_C, 
                                     pres_kpa = ABM::wthr_pars2.0$pres_kpa, 
                                     rs = ABM::wthr_pars2.0$rs)), 
    mng_pars = list(slurry_prod_rate = 5700, 
                    slurry_mass = 39000,     
                    storage_depth = 0.6,     
                    resid_depth = 0.05,      
                    floor_area = 650,        
                    area = 715,              
                    empty_int = 42,          
                    temp_C = 20,
                    wash_water = 75000,            
                    wash_int = NA,
                    rest_d = 5,
                    cover = 'none',
                    resid_enrich = c(OM = 0.9, mic = 0.9),
                    graze = c(start = 'May', duration = 0, hours_day = 0),
                    scale = c(ks_coefficient = 1, qhat_opt = 1, 
                              xa_fresh = 1, yield = 1, alpha_opt = 1)),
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
    startup = 0,
    starting = NULL,
    approx_method = c(temp = 'linear', pH = 'linear', 
                      slurry_mass = 'early', conc_fresh = 'constant'),
    par_key = '\\\\.',
    value = 'ts',
    rates_calc = 'instant',
    warn = TRUE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{days}{
    Total number of days in simulation.
}
  \item{delta_t}{
    Time step in output (d).
}
  \item{times}{
    Alternative to \code{delta_t}, use to return specific times only.
    Only available with variable slurry mass.
}
  \item{wthr_pars}{
    Weather inputs.
    List with elements `temp_air_C` in degree C, `RH` relative humidity in percent, `rain` is precipitation in kg/m2/day, `pres_kpa` is ambient pressure in kPa, `rs` is solar radiation in MJ/m2/d.
    Default \code{rain} is 0 (in-house storage), set it for outdoor storage.
    Slurry temperature is set in \code{mng_pars} (\code{temp_C}); a \code{temp_C} element in \code{wthr_pars} is ignored and never overrides it.
    With variable slurry mass, rain is reduced in intervals where the given slurry mass increases less than net rain - evaporation (with a warning), so simulated slurry mass follows the given values.
    See \code{\link{parameters}}.
}
  \item{evap_pars}{
    Evaporation inputs.
    Evaporation (kg/m2/day) fades out as storage empties (half rate at 0.01 kg/m2), so slurry mass cannot become negative. Output column \code{evap} is the actual rate.
    NH3 (pit and floor) and H2S emission fade out in the same way.
}
  \item{mng_pars}{
    List of management parameters including slurry production rate (kg/day) (\code{slurry_prod_rate}),
    initial slurry mass in the system (kg) (\code{slurry_mass}). If (\code{slurry_mass}) is a data.frame with column names "time", "slurry_mass", then (\code{slurry_prod_rate}), (\code{resid_depth}), (\code{empty_int}), (\code{wash_water}), (\code{wash_int}) are calculated from the (\code{slurry_mass}) data.frame.
    depth of slurry storage (m) (\code{storage_depth}),
    height of slurry in the system after being emptied (m) (\code{resid_depth}),
    surface area of the barn floor that is accesible by the animals (m^2) (\code{floor_area}),
    surface area of the slurry storage (m^2) (\code{area}),
    removal frequency of the slurry in the slurry storage (days), where a value of 0 = "never remove slurry" (\code{empty_int}),
    slurry temperature (deg. C) (\code{temp_C}). The model provides some datasets for outside slurry temperatures in Denmark \code{\link{temperatures}},
    wash water used per washing event (kg) (\code{wash_water}),
    time between washing events (days), where NA = "washing not applied" (\code{wash_int}),
    time that the animal section is empty after a batch of animals has been finished (days) (\code{rest_d}), argument for setting the type of cover on an outside   storage tank (\code{cover}). The type of cover only affects the ammonia emission factor, with emission factors and types of covers taken from Sommer et al. 2022, e.g. cover = \code{none} means no cover, cover = \code{tent} reduces ammonia emission by 80 percent, cover = \code{straw} reduces ammonia emission by 33 percent.
    Factors (on logit scale) that determine the degree of enrichment of organic matter components (\code{OM}) and microbes (\code{mic}) in the residual slurry after emptying, where 0 = no enrichment (\code{resid_enrich}),
    (\code{graze}) is a list with parameters to adjust the grazing activity outdoor, which affects the amount of slurry excreted in the barn. 
    \code{duration} is the number of days per year that the animals are allowed to graze and \code{hours_day} are the number of hours animals graze per day during the grazing period, the \code{start} argument is the month, where grazing starts, e.g. "May". When the (\code{graze}) arguments are not 0, then the model simulation is with time reference to 1. January 00:00:00. Effectively, if start = \code{May}, the model simulates grazing from time = 120. 
    Therefore, when combined with variable temperature, temperature should also be with time = 0 referencing to 1 January 00:00:00. 
    \code{scale} is a multiplier for adjusting some \code{grp_pars} parmeters for all microbes at the same time (\code{scale}).
    Each element may be a length-one vector or, in some cases, a list.
    See usage, examples, and vignette.
}
  \item{man_pars}{
    List of manure parameters. The default and alternative parameter values are detailed in \code{\link{parameters}}.
    Elements are:
    \code{conc_fresh}, the concentration of slurry components in fresh slurry
    \code{pH}, pH of the slurry entering the system and in the slurry in the system;
    optional \code{pH_surf} (default \code{NA}), pH at the pit surface used for the NH3 emission from the pit, and \code{pH_surf_offset} (default 0), added to the slurry pH to give the surface pH when \code{pH_surf} is \code{NA} (the default surface pH is the slurry pH; inhibition always uses the slurry pH);
    optional \code{NH3_floor_pit} (default \code{FALSE}): NH3 emission from the floor (\code{floor_area}, fixed floor pH 7, \code{kl} element \code{NH3_floor}) is included in \code{NH3_emis_cum} but not removed from the pit slurry (\code{conc_fresh} is taken as the slurry entering the pit, after losses on the floor; output \code{NH3_emis_floor_ext_cum}, an external loss in the N balance). \code{TRUE} removes it from the pit TAN (behaviour before version 2.0.47).
    These three can also be given in \code{add_pars}.
    The \code{conc_fresh} element is a list itself, with the following elements:
    \code{sulfide} (sulfide), \code{urea} (urea), \code{sulfate} (sulfate), \code{TAN} (ammonia nitrogen), \code{starch} (starch and sugars),
    \code{VFA} (volatile fatty acids), \code{xa_dead} (dead microbial populations), \code{Cfat} (crude fat),
    \code{CP} (crude protein), \code{RFd} (residual fiber that is degradable: defined as neutral detergent fiber - indigestible neutral detergent fiber), \code{iNDF} (indigestible neutral detergent fiber), \code{VSd} (degradable, volatile solids), \code{VSd_A} (degradable volatile solids for Arrhenius calculation), \code{VSnd_A} (non-degradable volatile solids for Arrhenius calcualtion), \code{ash} (ash content),
    and optionally \code{VFA_C} (carbon in VFA, g C/kg wet manure). If \code{VFA_C} is not given, VFA is assumed to be acetate (\code{VFA_C = VFA / COD_conv[['C_VFA']]}).
    Give \code{VFA_C} when fresh slurry comes from another ABM simulation (e.g., \code{VFA_C_eff_conc} from a barn simulation), because VFA from fermentation holds acetate and H2 and therefore less C per g COD.
    Concentrations are on an elemental basis (N/kg wet manure and S/kg wet manure) or else gCOD/kg wet manure (organic components). However, for VSd_A, VSnd_A and ash the unit is g/kg wet manure.
}
  \item{init_pars}{
    List with element \code{conc_init} that defines the initial concentrations of slurry components in the storage.
    The elements are similar to the \code{conc_fresh} elements in 'man_pars'.
    If \code{init_pars} is not given, initial concentrations are equal to fresh slurry concentrations (\code{conc_fresh}, first row if it is a data frame),
    also when \code{conc_fresh} is given in \code{add_pars}.
    See section 'Priority of parameter inputs'.
}

  \item{grp_pars}{
   List containing parameter values for the microbial groups included in the model. m designates methanogen and sr designates sulfate reducer. The default and alternative parameter values are detailed in \code{\link{parameters}}.
   Elements are:
   \code{yield}, Growth yield of microbial groups (g COD-biomass / g COD-substrate) ;
   \code{xa_fresh}, Concentration of microbial groups in the slurry entering the system (g COD-biomass/kg);
   \code{xa_init}, Initial concentration of microbial groups in the slurry (g COD-biomass/kg);
   \code{decay_rate}, Deacay rate of microbial groups at 313 K (1/day);
   \code{decay_Q10}, Optional (default 0) temperature response of decay below 313 K: 0 gives a cardinal temperature model with zero decay at 273 K, a positive value gives \code{decay_rate * decay_Q10^((T - 313)/10)};
   \code{ks_coefficient}, Coefficient used to tune the half saturation constant (g COD-substrate/kg);
   \code{qhat_opt}, Maximum specific substrate utilization rate of microbial groups at their optimum growth temperature (g COD-substrate/g COD-biomass/day);
   \code{T_opt}, Optimum growth temperature of microbial groups (K);
   \code{T_min}, Minimum viable growth temperature of microbial groups (K);
   \code{T_max}, Maximum vaible growth temperature of microbial groups (K);
   \code{T_tail}, Optional (default -Inf, no tail) temperature where a low-temperature tail leaves the cardinal temperature model (CTM): between 0 deg C and \code{T_tail}, qhat = CTM(\code{T_tail}) * (Q^((T - T_tail)/10) - Q^((T0 - T_tail)/10)) / (1 - Q^((T0 - T_tail)/10)) with Q = \code{tail_Q10} and T0 = 0 deg C, i.e. activity declines from the CTM at \code{T_tail} to zero at 0 deg C instead of reaching zero at \code{T_min} (requires \code{T_min < T_tail < T_opt}; K or deg C);
   \code{tail_Q10}, Optional (default 3) shape of the low-temperature tail (see \code{T_tail}): larger values give a more convex tail, values close to 1 a linear tail;
   \code{ki_NH3_c0}, \code{ki_NH3_IC50}, free NH3 concentration where inhibition starts and where it is 50 percent (g NH3-N/kg);
   \code{ki_NH4_c0}, \code{ki_NH4_IC50}, the same for NH4+ (g NH4-N/kg);
   \code{ki_HAC_c0}, \code{ki_HAC_IC50}, the same for free (undissociated) acetic acid (g/kg);
   \code{ki_H2S_c0}, \code{ki_H2S_IC50}, the same for free H2S (g H2S-S/kg).
   Each inhibition factor is 1 for c <= c0 and exp(-ln(2) ((c - c0)/(IC50 - c0))^n) above c0 (Weibull form), with the exponent n from \code{ki_n} in \code{mic_pars}. The product of the four factors multiplies the substrate uptake rate;

   Each of these elements is a vector with a named element for each group.
   Two keywords can be used as element names: \code{default} gives the value for all groups that do not have their own value
   (e.g., \code{xa_init = c(default = 0.06, m1 = 0.1)}), and \code{all} sets the value for every group, overriding group-specific values.
   A warning is given if \code{all} is combined with group-specific values, because these are then ignored.
   \code{xa_fresh} can also be a data frame with column \code{time} and one column per group (time-variable fresh slurry biomass).
   See usage, examples, and vignettes.
}
  \item{mic_pars}{
    List of other microbial parameters. The default and alternative parameter values are detailed in \code{\link{parameters}}.
    Elements are:
    \code{ks_SO4}, Half sulfate saturation constant for sulfate reducers (g sulfate-sulfur/kg);
    \code{km_urea}, half urea-N saturation constant for Michaelis-Menten urea hydrolysis (g urea-N/kg);
    \code{ki_n}, exponents n of the inhibition functions, named vector with elements \code{NH3}, \code{NH4}, \code{HAC}, \code{H2S} (2, 2, 0.65, 2 in \code{mic_pars4.0}; see \code{grp_pars});
    \code{acefrac}, optional (default 2/3) fraction of the fermented COD that goes to acetate (the VFA pool), the rest goes to H2; same for all substrates (carbohydrates, protein, lipids, VSd). 2/3 is the earlier fixed stoichiometry (maximum H2); larger values (lower H2 share) lump e.g. propionate and butyrate formation into the acetate pool. Only matters with a separate H2 pool (a group with \code{sub_H2 = 1}); can also be given in \code{add_pars}. Must be > 0 and <= 1.
}
  \item{chem_pars}{
    List of other chemical parameters. 
    The default parameter values are detailed in \code{\link{parameters}}.
    Elements are:
    \code{COD_conv}, conversion factors for using a COD mass basis with the following named elements:
    \code{CH4}, Methane productivity coefficient (g COD-substrate/g CH4) ;
    \code{xa_dead}, COD to g dry matter mass of dead microbial populations (g COD/g dry xa dead);
    \code{RFd}, COD to g RFd (g COD/g RFd);
    \code{iNDF}, COD to g iNDF (g COD/g iNDF);
    \code{starch}, COD to g starch (g COD/g starch);
    \code{Cfat}, COD to g Cfat (g COD/g Cfat);
    \code{CP}, COD to g CP (g COD/g CP);
    \code{VFA}, COD to g VFA (g COD/g VFA);
    \code{RFd}, COD to g RFd (g COD/g RFd);
    \code{S}, COD-substrate to sulfur (g sulfur/g COD-substrate) ;
    \code{VS}, COD to g volatile solids (g COD/g volatile solids);
    \code{CO2_ureo}, carbon dioxide productivity coefficient for urea hydrolysis (g CO2/g urea-N);
    \code{CP_N}, crude protein COD per g crude protein N (g CP-COD/g CP-N);
    \code{C_N_urea}, carbon to nitrogen (g C/g urea-N);
    Other conversion factors designated \code{C_} are carbon to COD of the named substrate (gC/gCOD) 
}

  \item{arrh_pars}{
    List of hydrolysis parameters that are related to Arrhenius kinetics. 
    The default parameter values are detailed in \code{\link{parameters}}.
    Elements are:
    \code{lnA}, frequency factor used in danish methane emission inventory calculations, only used for comparing to ABM model (g CH4/ (kgVS * hour));
    \code{E_CH4}, Activation energy used in danish methane emission inventory calculations, only used for comparing to ABM model (J/mol);
    \code{R}, universal gas constant (J/(K * mol));
    \code{VS_CH4}, volatile solids consumed per methane produced (g VS/g CH4); 
    \code{A}, Arrhenius factor for calculating the temperature sensitive hydrolysis rate constants of organic matter components (1/day);
    \code{E}, Activation energy for calculating the temperature sensitive hydrolysis rate constant of organic matter components (J/mol);
    \code{kl}, mass transfer coefficient of ammonia from the slurry pit (m/day) and from the barn floor (m/day) and mass transfer coefficient of H2S from the slurry (m/day).

}
 \item{resp}{
    Set to \code{TRUE} (default) to include surface respiration. 
    Can be \code{FALSE} for e.g. anaerobic digestion simulation.
}
    
 \item{pH_inhib_overrule}{
    Default is \code{FALSE}. 
    Can be \code{TRUE} if the inhibition should be governed by a pH inhibition function, rather than the default where inhibition is governed by concentrations of NH3, NH4, H2S and protonated VFA.
}
        
  \item{add_pars}{
    List (or named vector, e.g. parameter estimates from \code{optim()}) of parameters to be modified from the values in the other arguments.
    \code{add_pars} has the highest priority: its values replace those given in \code{man_pars}, \code{grp_pars}, \code{mng_pars} etc., \code{anim_pars}, and \code{pars}.
    Single elements of a vector or list parameter can be set with \code{par_key}, e.g. \code{add_pars = list(conc_fresh.VFA = 3, qhat_opt.m1 = 2)}.
    A data frame in \code{add_pars} replaces the parameter completely, also if a data frame was given elsewhere.
    A fixed value for a parameter given elsewhere as a data frame (e.g., time-variable \code{conc_fresh} or \code{xa_fresh}) goes into that data frame:
    the given columns become constant over time, and the time column and other columns are unchanged.
    See section 'Priority of parameter inputs' and vignette.
}
  \item{pars}{
    Combined parameters, as an alternative to all the `*_pars` arguments (a single list with all parameters).
    If given, \code{man_pars}, \code{grp_pars}, \code{init_pars}, \code{mng_pars}, \code{wthr_pars}, \code{evap_pars}, \code{mic_pars}, \code{chem_pars}, and \code{arrh_pars} are ignored.
    \code{add_pars} still has priority over \code{pars}, and if \code{anim_pars} is given, \code{pars} is ignored.
    See section 'Priority of parameter inputs'.
}
  \item{startup}{
    Number of startup times the simulation should be run before running a final time.
    Results from one simulation become starting conditions for next:
    each run starts from the slurry concentrations and microbial biomass at the end of the previous run.
    Used to spin up or stabilize microbial population and substrates so that initial conditions do not affect results.
    Initial values given by the user (\code{init_pars}, \code{xa_init}, or the defaults) are only used in the first run.
    \code{xa_init} given in \code{add_pars} is also only used in the first run (with a message);
    \code{conc_init} in \code{add_pars} cannot be combined with \code{startup} (error).
    Fresh slurry inputs (\code{conc_fresh}, \code{xa_fresh}) and all other parameters are the same in every run.
    Length-one integer vector.
    Optional.
    See section 'Priority of parameter inputs'.
}
  \item{starting}{
    Starting conditions.
    Output (\code{value = 'ts'}) from a previous \code{abm()} call.
    The last row sets the complete initial state: slurry mass, mass of all slurry components, and microbial biomass.
    This overrides all other initial values (\code{init_pars}, \code{xa_init} in \code{grp_pars}, \code{anim_pars}, or \code{add_pars},
    initial \code{slurry_mass} in \code{mng_pars}, including the first value of a \code{slurry_mass} data frame).
    Used to start one simulation where another ended.
    With \code{startup} > 0, every run starts from \code{starting}, so startup runs do not change the result.
    Optional.
}
  \item{approx_method}{
    Named character vector setting the type of interpolation for time-variable inputs.
    \code{temp} and \code{pH}: \code{'linear'} or \code{'constant'}, used when \code{temp_C} or \code{pH} is a data frame.
    \code{conc_fresh}: \code{'linear'} or \code{'constant'}, used when \code{conc_fresh} is a data frame.
    \code{slurry_mass}: \code{'early'}, \code{'late'}, or \code{'mid'}, sets the timing of slurry removal when \code{slurry_mass} is a data frame.
    Missing elements are set to the defaults.
    Interpolation is the same as \code{\link{approxfun}} with \code{rule = 2}.
    See vignette. Suggested temperature sets for outside slurry storage are provided in \code{\link{temperatures}}.
}
  \item{anim_pars}{
    Optional complete parameter set for an animal category (e.g., \code{pig_pars4.0} or \code{cattle_pars4.0}), used instead of \code{grp_pars}, \code{arrh_pars}, and \code{man_pars}.
}
  \item{rates_calc}{
    Type of emission rate output. 
    Default \code{'instant'} gives instantaneous rates. 
    Any other value (e.g., \code{'average'}) gives average rates over each output time step, calculated from cumulative emission.
}
  \item{par_key}{
    Special character used to set individual nested elements within some arguments.
    See vignette for examples.
}
  \item{value}{
    Sets the type of output.
    Default (\code{'ts'}) returns a data frame with the complete time series.
    For a summary, use \code{'summ'} (or \code{'sum'} or \code{'summary'}).
    \code{'all'} returns a list with parameters (\code{pars}), time series (\code{ts}), and summary (\code{summ}).
    \code{'eff'} will return only those rows where slurry was removed--this option is convenient for working with effluent slurry.
}
  \item{warn}{
    Set to \code{FALSE} to suppress some warnings about inputs and results (e.g., mass balance that does not close,
    \code{wash_water} that is not applied because it is not at a slurry removal, rain reduced to follow given slurry mass,
    \code{all} combined with group-specific values in \code{grp_pars}).
}
}

\details{
  The function simulates anaerobic biodegradation.
}

\section{Priority of parameter inputs}{
  The same parameter can be given in several arguments. The value used is taken from the first source in this list:
  \enumerate{
    \item \code{add_pars} (highest priority).
    \item \code{anim_pars} (replaces \code{grp_pars}, \code{man_pars}, and \code{arrh_pars}, with a warning; if \code{anim_pars} is given, \code{pars} is ignored).
    \item \code{pars} (if given, the separate \code{*_pars} arguments and \code{init_pars} are ignored).
    \item The separate arguments \code{wthr_pars}, \code{evap_pars}, \code{mng_pars}, \code{man_pars}, \code{init_pars}, \code{grp_pars}, \code{mic_pars}, \code{chem_pars}, \code{arrh_pars}.
          These are combined into one list in this order. If the same name occurs in two of them, the first one is used, with a warning.
          Exception: \code{temp_C} in \code{wthr_pars} is always ignored, so slurry temperature always comes from \code{mng_pars} (or \code{add_pars}).
  }
  How \code{add_pars} values are combined with the existing value:
  \itemize{
    \item A named vector or list (or \code{par_key} elements like \code{conc_fresh.VFA}) replaces only the named elements.
    \item A data frame (time series) replaces the parameter completely, also if another data frame was given.
    \item A fixed value (not a data frame) for a parameter that is a data frame (e.g., time-variable \code{conc_fresh} in \code{man_pars}
          or \code{xa_fresh} in \code{grp_pars}) is put into the data frame: the given columns become constant over time,
          the time column and all other columns are unchanged.
          Named values set those columns (e.g., \code{conc_fresh.VFA = 4} or \code{xa_fresh = c(m1 = 0.2)}).
          An unnamed value sets the column named like the parameter if there is one (e.g., \code{temp_C}, \code{pH}, \code{slurry_mass},
          so a \code{wash_water} column is kept), otherwise all columns (e.g., all groups in \code{xa_fresh}).
          For \code{xa_fresh}, \code{default} sets the groups without their own value and \code{all} sets every group.
    \item For microbial group parameters, a single value replaces the old value; groups without their own value keep the old \code{default} (or \code{all}) value.
          An unnamed single value sets all groups.
  }

  Initial state (storage contents at time 0), in order of priority:
  \enumerate{
    \item \code{starting}: the last row of an earlier simulation sets slurry mass, all slurry components, and microbial biomass. All other initial values are ignored.
    \item Concentrations: \code{init_pars} if given explicitly (\code{conc_init} in \code{add_pars} also works, but not together with \code{startup});
          otherwise fresh slurry concentrations \code{conc_fresh} (first row if a data frame), taken from \code{add_pars} if \code{conc_fresh} is given there,
          otherwise from \code{anim_pars}, \code{pars}, or \code{man_pars}.
    \item Microbial biomass: \code{xa_init} from \code{add_pars}, \code{anim_pars}, \code{pars}, or \code{grp_pars} (same priority as other parameters).
    \item Slurry mass: initial \code{slurry_mass} in \code{mng_pars} (first value if a data frame).
  }

  With \code{startup} > 0, the simulation is repeated and each run starts from the state at the end of the previous run
  (concentrations and microbial biomass; slurry mass follows the inputs). The initial values above are used in the first run only:
  \itemize{
    \item The startup state has priority over \code{xa_init} in \code{add_pars} (used in the first run only, with a message).
    \item \code{conc_init} in \code{add_pars} is not allowed with \code{startup} (error).
    \item With \code{pars}, the startup state is written into \code{pars}, so it is also used then.
    \item With \code{starting}, every run starts from \code{starting}, so startup runs have no effect.
  }
  All other parameters, including fresh slurry composition (\code{conc_fresh}, \code{xa_fresh}), are the same in every run, with the priorities described above.
}

\value{
  By default, a data frame with most input and all output variables in a time series.
  Each row is separated by the value set with \code{delta_t}.
  Typically the primary variable of interest is methane emission, which is returned as a total (g) and rate (g/d), overall or normalized to COD or VS loading.
  These columns all start with \code{CH4}.
  Microbial biomass (g) is given in columns with names that match those used for the names of the groups.
  For more details, see the Output section in the vignette.

  COD, C, and N mass balances (g) are given in columns \code{COD_bal_*}, \code{C_bal_*}, and \code{N_bal_*}:
  \code{in} (initial storage + cumulative load), \code{stored}, \code{removed} (cumulative effluent),
  \code{emitted} (COD: methanogenesis, respiration, sulfate reduction; C: CH4 and CO2; N: NH3 and N2O),
  \code{gap} (net loss due to process stoichiometry, positive = destroyed, negative = created),
  \code{resid} (\code{in - stored - removed - emitted - gap}, should be about 0), and \code{rel_resid} (\code{resid/in}).
  The gap is split by process in columns \code{*_gap_*_cum} (e.g., \code{COD_gap_ferm_cum} for hydrolysis and fermentation, \code{COD_gap_growth_cum} for microbial growth).
  Organic N is N in crude protein (\code{CP_N}) and in VSd (from the formula C15.89H26.3O9.2N).
  Microbial biomass is assumed to contain no N.
  The summary includes final relative residuals (\code{*_bal_rel_resid}) and gaps (\code{*_bal_rel_gap}).
  A warning is given if a residual exceeds 0.1\% of input.
}

\references{
Dalby, F.R., Hafner, S.D., Petersen, S.O., Vanderzaag, A., Habtewold, J., Dunfield, K., Chantigny, M.H., Sommer, S.G., 2021. A mechanistic model of methane emission from animal slurry with a focus on microbial groups. PLOS ONE 16, e0252881. \doi{10.1371/journal.pone.0252881}

Dalby, F.R., Hansen, M.J., Guldberg, L.B., Hafner, S.D., Feilberg, A., 2023. Simple Management Changes Drastically Reduce Pig House Methane Emission in Combined Experimental and Modeling Study. Environ. Sci. Technol. \doi{10.1021/acs.est.2c08891}

Dalby, F.R., Ambrose, H.W.,  Poulsen, J.S., Nielsen, J.L., Adamsen, A.P.S., 2023. Pig slurry organic matter transformation and methanogenesis at ambient storage temperatures. JEQ. \doi{10.1002/jeq2.20512}

Dalby, F.R., Hafner, S.D., Ambrose, H.W., Adamsen, A.P.S., 2024. Pig manure degradation and carbon emission: Measuring and modeling combined aerobic-anaerobic transformations. JEQ. \doi{10.1002/jeq2.20603}

Sommer, S.G, Hafner S.D., Laubach, J., van der Weerden, T.J., Pacholski, A., 2022. Model for calculating ammonia emission from stored animal liquid manure. 
Biosyst Eng \doi{10.1016/j.biosystemseng.2022.08.007}
} 

\author{
  Sasha D. Hafner and Frederik R. Dalby
}

\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}

\examples{
# Simulation 1~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Run model with default parameter values and input variables
out1 <- abm()

# Plot cumulative CH4 emission (g) and emission rate (g/d)
plot(CH4_emis_cum ~ time, data = out1, type = 'l')
plot(CH4_emis_rate ~ time, data = out1, type = 'l')

# Plot microbial biomass
matplot(out1$time, out1[, nn <- c('m0', 'm1', 'm2', 'sr1')],
        type = 'l', lty = 1, xlab = 'Time (d)', ylab = 'Microbial biomass (g)')
legend('topleft', nn, col = 1:4, lty = 1)
}

% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{misc}
