# Function for emptying storage struction
# Not exported, only called by abm_*

# Note: enrich_names could also be length 1 vector: '^xa|^RFd$|^iNDF$' etc.

# wash = TRUE: emptying after addition of wash water. Microbes then use resid_enrich['mic_wash'] if given
# (e.g., biomass in settled or attached solids that stays in the storage when the wash water is removed),
# otherwise resid_enrich['mic'] as at any emptying
emptyStore <- function(y, resid_mass, resid_enrich, wash = FALSE,
                       enrich_names_mic = c('^xa', '^m[0-9]', '^sr[0-9]'),
                       enrich_names_OM = c('^RFd$', '^CPs$', '^iNDF$', '^VSd$', '^Cfat$', '^starch$', '^ash$'),
                       ignore_names = c('_cum_', '_conv_', 'cum$')) {

  y <- unlist(y)
  slurry_mass <- y['slurry_mass']

  # A single (unnamed) enrichment factor is used for both organic matter and microbes (as in earlier versions)
  if (length(resid_enrich) == 1 && is.null(names(resid_enrich))) {
    resid_enrich <- c(OM = resid_enrich[[1]], mic = resid_enrich[[1]])
  }
  if (wash && 'mic_wash' %in% names(resid_enrich)) {
    resid_enrich[['mic']] <- resid_enrich[['mic_wash']]
  }

  which.ignore <- grepl(paste(ignore_names, collapse = '|'), names(y))

  if (slurry_mass > resid_mass) {
    # Masses before emptying
    y.before <- y
    # Calculate mass of each variable remaining in storage
    resid_frac <- resid_mass / slurry_mass
    
    resid_par_OM <- logistic(logit(resid_frac) + resid_enrich[['OM']])
    resid_par_mic <- logistic(logit(resid_frac) + resid_enrich[['mic']])
    
    which.enrich_OM <- grepl(paste(enrich_names_OM, collapse = '|'), names(y)) & !which.ignore
    y[which.enrich_OM] <- y[which.enrich_OM] * resid_par_OM
    which.enrich_mic <- grepl(paste(enrich_names_mic, collapse = '|'), names(y)) & !which.ignore & !which.enrich_OM
    y[which.enrich_mic] <- y[which.enrich_mic] * resid_par_mic
    
    which.other <- !which.enrich_mic & !which.enrich_OM & !which.ignore
    y[which.other] <- y[which.other] * resid_frac
    # Effluent
    y.eff <- y.before - y
    y.eff <- y.eff[!which.ignore]
    names(y.eff) <- paste0(names(y.eff), '_eff')
    y <- c(y, y.eff)
  } else {
    warning('Emptying skipped because of low slurry level.')
    y.eff <- 0 * y
    y.eff <- y.eff[!which.ignore]
    names(y.eff) <- paste0(names(y.eff), '_eff')
    y <- c(y, y.eff)
  }

  return(y)

}
