#' Temperature conversion to Kelvin
#'
#' Converts temperature in Celsius to Kelvin.
#' @param TCel The temperature in degrees Celsius.
#' @return The temperature in Kelvin.
#' @examples
#' temp_kelvin1 <- TCel_to_Kelv(0)
#' temp_kelvin2 <- TCel_to_Kelv(c(0, -273.15))
#' @export
TCel_to_Kelv <- function(TCel){
  TKelv <- TCel + 273.15
  return(TKelv)
}


#' Aragonite solubility constant
#' 
#' Calculates the aragonite solubility constant in mol/kg based Zeebe and Wolf-Gladrow 2001.
#' @param TCel The temperature in degrees Celsius.
#' @param Sal The salinity in UPS.
#' @return The aragonite solubility constant.
#' @examples
#' Ksp1 <- Ksp_arag(24, 38)
#' Ksp2 <- Ksp_arag(c(23, 25, 27), c(37, 37.5, 38))
#' @export
Ksp_arag <- function(TCel, Sal){
  Ksp <- 10^(-171.945 - 0.077993*(TCel + 273.15) + (2903.293/(TCel + 273.15)) + 71.595*log10((TCel + 273.15)) +
               ( - 0.068393 + 0.0017276*(TCel + 273.15) + 88.135/(TCel + 273.15)) * (Sal^0.5) - 0.10018*Sal + 0.0059415*Sal^1.5);
  return(Ksp)
}

#' Total boron concentration
#'
#' Calculates the total boron concentration in mmol/kg based on Zeebe and Wolf-Gladrow 2001.
#' @param Sal The salinity in UPS.
#' @return The total boron concentration.
#' @examples
#' Btot1 <- Btot(35)
#' Btot2 <- Btot(c(35, 38))
#' @export
Btot <- function(Sal){
  Btot <- 4.16*10^-4 * (Sal/35)*1000
  return(Btot)
}

#' 1st equilibrium constant of dissociation of carbonic acid in seawater 
#'
#' Calculates the 1st constant of dissociation of carbonic acid in seawater based on Zeebe and Wolf-Gladrow 2001, Mehrback et al. 1973 and Dickson and Millero 1987.
#' @param TCel The temperature in degrees Celsius.
#' @param Sal The salinity in UPS.
#' @return The 1st equilibrium constant of dissociation.
#' @examples
#' K1_1 <- K1_sw(25, 35)
#' K1_2 <- K1_sw(c(27, 28, 29), c(38.7, 38.6, 38.2))
#' @export
K1_sw <- function(TCel, Sal){
  K1 <- 10^-(3670.7/(TCel + 273.15) - 62.008 + 9.7944*log((TCel + 273.15)) - 0.0118*Sal + 0.000116*Sal^2)
  return(K1)
}

#' 2nd equilibrium constant of dissociation of carbonic acid in seawater
#' 
#' Calculated the 2nd constant of dissociation of carbonic acid in seawater based on Zeebe and Wolf-Gladrow 2001, Mehrback et al. 1973 and Dickson and Millero 1987.
#' @param TCel The temperature in degrees in Celsius.
#' @param Sal The salinity in UPS.
#' @return The 2nd equilibrium constant of dissociation.
#' @examples
#' K2_1 <- K2_sw(25, 35)
#' K2_2 <- K2_sw(c(27, 28, 29), c(38.7, 38.6, 38.2))
#' @export
K2_sw <- function(TCel, Sal){
  K2 <- 10^-(1394.7/(TCel + 273.15) + 4.777 - 0.0184*Sal + 0.000118*Sal^2)
  return(K2)
}

#' Constant of base dissociation of boron in seawater
#' 
#' Calculates the constant of base dissociation of boron in seawater based on Dickson et al. 1999, Zeebe and Wolf-Gladrow 2001.
#' @param Sal The salinity in UPS.
#' @param TCel The temperature in degrees Celsius.
#' @return The constant of base dissociation.
#' @examples
#' Kb_1 <- Kb_sw(25, 35)
#' Kb_2 <- Kb_sw(c(27, 28, 29), c(38.7, 38.6, 38.2))
#' @export
Kb_sw <- function(TCel, Sal){
  Kb <- 10^-(-log10(exp(((- 8966.9 - 2890.53*Sal^(1/2) - 77.942*Sal + 
                            1.728*Sal^(3/2) - 0.0996*Sal^(2))/(TCel + 273.15)) +
                          148.0248 + 137.1942*Sal^(1/2) + 1.62142*Sal - 
                          (24.4344 + 25.085*Sal^(1/2) + 0.2474*Sal)*log(TCel + 273.15) + 
                          0.053105*Sal^(1/2)*(TCel + 273.15))))
  return(Kb)
}

#' Calcifying fluid pH
#' 
#' Calculates the pHcf based on Holcomb et al. 2014.
#' @param TCel The temperature in degrees Celsius (used if Kb not provided).
#' @param Sal The salinity in PSU (used if Kb is not provided). 
#' @param Kb Optional constant of base dissociation. You can use the function Kb() to calculate it. If NULL, calculated internally via \code{Kb_sw(TCel, Sal)}.
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCUlloch 2017).
#' @param d11B The d11B of the coral in permil.
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2016).
#' @return A numeric vector of pHcf values.
#' @examples
#' # If Kb is provided
#' pHcf_1 <- pHcf(Kb = 2.6e-09, d11B = 24.43)
#' # If no Kb is provided (ideal for dplyr::mutate)
#' pHcf_2 <- pHcf(d11B = 24.43, TCel = 25, Sal = 35)
#' @export
pHcf <- function(TCel = NULL, Sal = NULL, Kb = NULL, d11B, d11Bsw = 39.5, alpha_klochko = 1.0272){
  if (is.null(Kb)) {
    if (is.null(TCel) || is.null(Sal)) {
      stop("Provide either 'Kb' or both 'TCel' and 'Sal'.")
    }
    Kb <- Kb_sw(TCel = TCel, Sal = Sal)
  }
  pHcf <- - log10(Kb) - log10((d11Bsw - d11B)/(alpha_klochko*d11B - d11Bsw + 1000*(alpha_klochko - 1)))
  return(pHcf)
}

#' Seawater pH reconstruction
#' 
#' Calculates the reconstructed pH of seawater using species-specific equations.
#' @param TCel The temperature in degree Celsius (used if pHcf is not provided)
#' @param Sal The salinity in PSU (used if pHcf is not provided).
#' @param d11B The d11B of the coral in permil (used if pHcf is not provided).
#' @param pHcf Optional pH of the calcifying fluid. You can use the function pHcf() to calculate it. If NULL, calculated internally via \code{pHcf()}.
#' @param species Choose a coral species from the list: 
#' "Porites cylindrica" (Hönisch et al. 2004), 
#' "Acropora nobilis" (Hönisch et al. 2004),
#' "Acropora sp." (Reynaud et al. 2004),
#' "Porites sp." (Krief et al. 2010),
#' "Stylophora pistillata" (Krief et al. 2010),
#' "Cladocora caespitosa" (Trotter et al. 2011) (Default).
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return A numeric vector of reconstructed pHsw values.
#' @examples
#' # If pHcf is provided
#' pHsw_Cladocora_1 <- pHsw_coral(pHcf = 8.51, species = "Cladocora caespitosa")
#' pHsw_default_1 <- pHsw_coral(pHcf = 8.51)
#' # If not pHcf is provided
#' pHsw_Cladocora_2 <- pHsw_coral(TCel = 25, Sal = 35, d11B = 24.43, species = "Cladocora caespitosa")
#' pHsw_default_2 <- pHsw_coral(TCel = 25, Sal = 35, d11B = 24.43)
#' @export
pHsw_coral <- function(TCel = NULL, Sal = NULL, d11B = NULL, pHcf = NULL, 
                       species = c("Cladocora caespitosa", 
                                   "Porites sp.", 
                                   "Porites cylindrica", 
                                   "Acropora nobilis", 
                                   "Acropora sp.", 
                                   "Stylophora pistillata"),
                       d11Bsw = 39.5, alpha_klochko = 1.0272) {
  
  # Automatically validates user input against the allowed options above.
  # Defaults to the first item ("Cladocora caespitosa") if omitted.
  species <- match.arg(species)
  
  # Calculate pHcf internally if not provided
  if (is.null(pHcf)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'pHcf' or 'TCel', 'Sal', and 'd11B'.")
    }
    pHcf <- pHcf(TCel = TCel, Sal = Sal, d11B = d11B, 
                 d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  # Assign parameters based on species
  if (species == "Cladocora caespitosa") {
    c_val <- -0.521
    d_val <- 4.7974
  } else if (species == "Porites sp.") {
    c_val <- -0.68
    d_val <- 5.96
  } else if (species == "Porites cylindrica") {
    c_val <- -0.53
    d_val <- 4.72
  } else if (species == "Acropora nobilis") {
    c_val <- -0.50
    d_val <- 4.40
  } else if (species == "Acropora sp.") {
    c_val <- -0.48
    d_val <- 4.28
  } else if (species == "Stylophora pistillata") {
    c_val <- -0.70
    d_val <- 6.06
  } 
  
  # --- 2. Generic formula ---
  pHsw <- (pHcf - d_val) / (1 + c_val)
  
  return(pHsw)
}

#' Hydrogen ions concentrations in the calcifying fluid
#' 
#' Calculates the concentration of hydrogen ions in calcifying fluid in mol/kg.
#' @param TCel The temperature in degree Celsius (used if pHcf is not provided)
#' @param Sal The salinity in PSU (used if pHcf is not provided).
#' @param d11B The d11B of the coral in permil (used if pHcf is not provided).
#' @param pHcf Optional pH of the calcifying fluid. You can use the function pHcf() to calculate it. If NULL, calculated internally via \code{pHcf()}.
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return The Hydrogen ions concentration.
#' @examples
#' # If pHcf is provided
#' H_1 <- protons_cf(pHcf = 8.51)
#' 
#' # If no pHcf is provided
#' H_2 <- protons_cf(TCel = 25, Sal = 35, d11B = 24.43)
#' #' @export
protons_cf <- function(TCel = NULL, Sal = NULL, d11B = NULL, pHcf = NULL,
                       d11Bsw = 39.5, alpha_klochko = 1.0272) {
  if (is.null(pHcf)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'pHcf' or 'TCel', 'Sal', and 'd11B'.")
    }
    pHcf <- pHcf(TCel = TCel, Sal = Sal, d11B = d11B, 
                 d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  protons <- 10^-(pHcf)
  return(protons)
}

#' Partition coefficient of B/Ca 
#' 
#' Calculates the partition coefficient of B/Ca in mol/kg (McCulloch et al. 2017).
#' @param TCel The temperature in degree Celsius (used if protons is not provided)
#' @param Sal The salinity in PSU (used if protons is not provided).
#' @param d11B The d11B of the coral in permil (used if protons is not provided).
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @param protons Optional concentration of hydrogen ions. If NULL, calculated internally via \code{protons_cf()}.
#' @return The partition coefficient of B/Ca.
#' @examples
#' # If protons is provided
#' Kd_1 <- Kd_BCa(protons = 3.04e-09)
#' # If no protons provided
#' Kd_2 <- Kd_BCa(TCel = 25, Sal = 35, d11B = 24.43)
#' @export
Kd_BCa <- function(TCel = NULL, Sal = NULL, d11B = NULL, protons = NULL,
                   d11Bsw = 39.5, alpha_klochko = 1.0272){
  if (is.null(protons)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'protons' or 'TCel', 'Sal', and 'd11B'.")
    }
    protons <- protons_cf(TCel = TCel, Sal = Sal, d11B = d11B, 
                          d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  Kd <- 0.00297 * exp(-(-0.0202) * protons) * 1000
  return(Kd)
}

#' Borate ion concentration in the calcifying fluid
#' 
#' Calculates the borate ion concentration in the calcifying fluid in umol/kg based on D'Olivo and McCulloch, 2017, Holcomb et al. 2014.
#' @param TCel The temperature in degrees Celsius (used if intermediate constants are not provided).
#' @param Sal The salinity in PSU (used if intermediate constants are not provided).
#' @param d11B The d11B of the coral in permil (used if protons is not provided).
#' @param Btot Optional total boron concentration in mmol/kg. If NULL, calculated internally via \code{Btot()}.
#' @param protons Optional concentration of hydrogen ions in mol/kg. If NULL, calculated internally via \code{protons_cf()}.
#' @param Kb Optional constant of base dissociation. If NULL, calculated internally via \code{Kb_sw()}.
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return A numeric vector of borate ion concentrations in umol/kg.
#' @examples
#' # If intermediate constants provided
#' BOH3_cf_1 <- borate_cf(Btot = 0.45, protons = 3.04e-09, Kb = 2.58e-09)
#' 
#' # If no intermediate constants provided
#' BOH3_cf_2 <- borate_cf(TCel = 25, Sal = 35, d11B = 24.43)
#' @export
borate_cf <- function(TCel = NULL, Sal = NULL, d11B = NULL,
                      Btot = NULL, protons = NULL, Kb = NULL,
                      d11Bsw = 39.5, alpha_klochko = 1.0272) {
  
  if (is.null(Btot)) {
    if (is.null(Sal)) stop("Provide either 'Btot' or 'Sal'.")
    Btot <- Btot(Sal = Sal)
  }
  
  if (is.null(Kb)) {
    if (is.null(TCel) || is.null(Sal)) stop("Provide either 'Kb' or both 'TCel' and 'Sal'.")
    Kb <- Kb_sw(TCel = TCel, Sal = Sal)
  }
  
  if (is.null(protons)) {
    if (is.null(d11B)) stop("Provide either 'protons' or 'd11B' (along with 'TCel' and 'Sal' or 'Kb').")
    pH_cf   <- pHcf(TCel = TCel, Sal = Sal, Kb = Kb, d11B = d11B, 
                    d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
    protons <- protons_cf(pHcf = pH_cf)
  }
  
  borate <- (Btot / (1 + (protons / Kb))) * 1000
  return(borate)
}

#' Carbonate ion concentration in the calcifying fluid
#' 
#' Calculates the concentration of carbonate ions in the calcifying fluid in umol/kg (based on McCulloch et al. 2017).
#' @param TCel The temperature in degrees Celsius (used if Kd or borate are not provided).
#' @param Sal The salinity in PSU (used if Kd or borate are not provided).
#' @param d11B The d11B of the coral in permil (used if Kd or borate are not provided).
#' @param BCa The B/Ca availability in the coral skeleton in mmol/mol.
#' @param Kd Optional partition coefficient of B/Ca. If NULL, calculated internally via \code{Kd_BCa()}.
#' @param borate Optional borate ion concentration in umol/kg. If NULL, calculated internally via \code{borate_cf()}.
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return A numeric vector of carbonate ion concentrations in umol/kg.
#' @examples
#' # Using pre-calculated variables
#' CO32_cf_1 <- carbonate_cf(BCa = 664.8, Kd = 2.97, borate = 208.3)
#' 
#' # If no intermediate variables are provided
#' CO32_cf_2 <- carbonate_cf(TCel = 25, Sal = 35, d11B = 24.43, BCa = 664.8)
#' @export
carbonate_cf <- function(TCel = NULL, Sal = NULL, d11B = NULL, BCa,
                         Kd = NULL, borate = NULL,
                         d11Bsw = 39.5, alpha_klochko = 1.0272) {
  
  if (is.null(Kd)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'Kd' or 'TCel', 'Sal', and 'd11B'.")
    }
    Kd <- Kd_BCa(TCel = TCel, Sal = Sal, d11B = d11B, 
                 d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  if (is.null(borate)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'borate' or 'TCel', 'Sal', and 'd11B'.")
    }
    borate <- borate_cf(TCel = TCel, Sal = Sal, d11B = d11B, 
                        d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  carbonate <- Kd * borate / (BCa / 1000)
  return(carbonate)
}

#' Dissolved inorganic carbon of the calcifying fluid
#'
#' Calculates the DIC of the calcifying fluid based on D'Olivo and McCulloch 2017.
#' @param TCel The temperature in degrees Celsius (used if intermediate constants are not provided).
#' @param Sal The salinity in PSU (used if intermediate constants are not provided).
#' @param d11B The d11B of the coral in permil (used if intermediate constants are not provided).
#' @param BCa The B/Ca ratio in the coral skeleton in mmol/mol (used if carbonate is not provided).
#' @param carbonate Optional concentration of carbonate ions in umol/kg. If NULL, calculated internally via \code{carbonate_cf()}.
#' @param protons Optional concentration of hydrogen ions in mol/kg. If NULL, calculated internally via \code{protons_cf()}.
#' @param K1 Optional first equilibrium constant of dissociation of carbonic acid in seawater. If NULL, calculated internally via \code{K1_sw()}.
#' @param K2 Optional second equilibrium constant of dissociation of carbonic acid in seawater. If NULL, calculated internally via \code{K2_sw()}.
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return A numeric vector of DICcf values.
#' @examples
#' # Using pre-calculated variables
#' DICcf_1 <- DICcf(carbonate = 930.5, protons = 3.04e-09, K1 = 1.47e-06, K2 = 1.16e-09)
#' 
#' # If no intermediate variables are provided
#' DICcf_2 <- DICcf(TCel = 25, Sal = 35, d11B = 24.43, BCa = 664.8)
#' @export
DICcf <- function(TCel = NULL, Sal = NULL, d11B = NULL, BCa = NULL,
                  carbonate = NULL, protons = NULL, K1 = NULL, K2 = NULL,
                  d11Bsw = 39.5, alpha_klochko = 1.0272) {
  
  if (is.null(carbonate)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B) || is.null(BCa)) {
      stop("Provide either 'carbonate' or 'TCel', 'Sal', 'd11B', and 'BCa'.")
    }
    carbonate <- carbonate_cf(TCel = TCel, Sal = Sal, d11B = d11B, BCa = BCa,
                              d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  if (is.null(protons)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B)) {
      stop("Provide either 'protons' or 'TCel', 'Sal', and 'd11B'.")
    }
    protons <- protons_cf(TCel = TCel, Sal = Sal, d11B = d11B, 
                          d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  if (is.null(K1)) {
    if (is.null(TCel) || is.null(Sal)) {
      stop("Provide either 'K1' or both 'TCel' and 'Sal'.")
    }
    K1 <- K1_sw(TCel = TCel, Sal = Sal)
  }
  
  if (is.null(K2)) {
    if (is.null(TCel) || is.null(Sal)) {
      stop("Provide either 'K2' or both 'TCel' and 'Sal'.")
    }
    K2 <- K2_sw(TCel = TCel, Sal = Sal)
  }
  
  DICcf <- carbonate * (1 + (protons / K2) + (protons / (K1 * K2)))
  return(DICcf)
}

#' Aragonite saturation state of the calcifying fluid
#'
#' Calculates the aragonite saturation state of the calcifying fluid using the formula from D'Olivo and McCUlloch 2017.
#' @param TCel The temperature in degrees Celsius (used if carbonate or Ksp are not provided).
#' @param Sal The salinity in PSU (used if carbonate or Ksp are not provided).
#' @param d11B The d11B of the coral in permil (used if carbonate is not provided).
#' @param BCa The B/Ca ratio in the coral skeleton in mmol/mol (used if carbonate is not provided).
#' @param carbonate Optional concentration of carbonate ions in umol/kg. If NULL, calculated internally via \code{carbonate_cf()}.
#' @param Ksp Optional solubility constant of aragonite in mol/kg. If NULL, calculated internally via \code{Ksp_arag()}.
#' @param ca_sw The concentration of Ca ions in mol/kg. Default is ca_sw = 0.0112 (value for the Mediterranean Sea, based on McCulloch et al. 2012).
#' @param d11Bsw The d11B of seawater in permil. Default is d11Bsw = 39.5 (Foster 2008); else d11Bsw = 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko The alpha value reported by Klochko: alpha = 1.0272 (Klochko et al. 2006).
#' @return A numeric vector of aragonite saturation state values in the calcifying fluid.
#' @examples
#' # Using pre-calculated intermediates
#' omega_cf_1 <- arg_sat_cf(carbonate = 930.5, Ksp = 7.25e-07, ca_sw = 0.0112)
#' 
#' # Using raw inputs (ideal for dplyr::mutate)
#' omega_cf_2 <- arg_sat_cf(TCel = 25, Sal = 35, d11B = 24.43, BCa = 664.8)
#' @export
arg_sat_cf <- function(TCel = NULL, Sal = NULL, d11B = NULL, BCa = NULL,
                       carbonate = NULL, Ksp = NULL, ca_sw = 0.0112,
                       d11Bsw = 39.5, alpha_klochko = 1.0272) {
  
  if (is.null(carbonate)) {
    if (is.null(TCel) || is.null(Sal) || is.null(d11B) || is.null(BCa)) {
      stop("Provide either 'carbonate' or 'TCel', 'Sal', 'd11B', and 'BCa'.")
    }
    carbonate <- carbonate_cf(TCel = TCel, Sal = Sal, d11B = d11B, BCa = BCa,
                              d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  }
  
  if (is.null(Ksp)) {
    if (is.null(TCel) || is.null(Sal)) {
      stop("Provide either 'Ksp' or both 'TCel' and 'Sal'.")
    }
    Ksp <- Ksp_arag(TCel = TCel, Sal = Sal)
  }
  
  arg_sat_cf <- ((carbonate / (10^6)) * ca_sw) / Ksp
  return(arg_sat_cf)
}

#' Master function that calculates all parameters of Coral Calcifying Fluid and Seawater Chemistry
#' 
#' Calculates the complete set of CF carbonate chemistry and seawater pH reconstruction from raw experimental and environmental data in a single step.
#' 
#' @param TCel Temperature in degrees Celsius.
#' @param Sal Salinity in PSU.
#' @param d11B The d11B of the coral skeleton (in permil).
#' @param BCa The B/Ca ratio of the coral skeleton (in mmol/mol).
#' @param d11Bsw Seawater d11B (in permil). Default is 39.5 (Foster 2008). Alternative is 39.61 (D'Olivo and McCulloch 2017).
#' @param alpha_klochko Isotopic fractionation factor alpha. Default is 1.0272 (Klochko et al. 2006).
#' @param species Coral species for pH reconstruction. Defaults to "Cladocora caespitosa".
#' @param ca_sw Concentration of Ca ions in seawater (mol/kg). Default is 0.0112 (McCulloch et al. 2012).
#' @param include_inputs Logical. If TRUE (default), includes the input columns (\code{TCel}, \code{Sal}, \code{d11B}, \code{BCa}) in the returned data frame. Set to FALSE when unpacking inside \code{dplyr::mutate()}.
#' 
#' @return A \code{data.frame} containing all calculated constants, pH values, ion concentrations, and saturation states.
#' @examples
#' # Calculate for single values
#' res_single <- coralCF(TCel = 25, Sal = 35, d11B = 24.43, BCa = 664.8)
#' 
#' # Vectorized calculation for multiple samples
#' df_results <- coralCF(
#'   TCel = c(25, 26), 
#'   Sal = c(35, 36), 
#'   d11B = c(24.43, 25.10), 
#'   BCa = c(664.8, 670.2)
#' )
#' @export
coralCF <- function(TCel, 
                    Sal, 
                    d11B, 
                    BCa, 
                    d11Bsw = 39.5, 
                    alpha_klochko = 1.0272, 
                    species = c("Cladocora caespitosa",
                                "Porites sp.", 
                                "Porites cylindrica", 
                                "Acropora nobilis", 
                                "Acropora sp.", 
                                "Stylophora pistillata"), 
                    ca_sw = 0.0112,
                    include_inputs = TRUE) {
  # Validate species selection
  species <- match.arg(species)
  
  # 1. Temperature & Constants
  TKelv <- TCel_to_Kelv(TCel)
  Ksp   <- Ksp_arag(TCel, Sal)
  B_tot <- Btot(Sal)
  K1    <- K1_sw(TCel, Sal)
  K2    <- K2_sw(TCel, Sal)
  Kb    <- Kb_sw(TCel, Sal)
  
  # 2. Calcifying Fluid pH & Seawater pH Reconstruction
  pH_cf <- pHcf(Kb = Kb, d11B = d11B, d11Bsw = d11Bsw, alpha_klochko = alpha_klochko)
  pH_sw <- pHsw_coral(pHcf = pH_cf, species = species)
  
  # 3. Ions & Speciation (using explicit named arguments)
  H_cf       <- protons_cf(pHcf = pH_cf)
  Kd         <- Kd_BCa(protons = H_cf)
  BOH3       <- borate_cf(Btot = B_tot, protons = H_cf, Kb = Kb)
  CO3        <- carbonate_cf(Kd = Kd, borate = BOH3, BCa = BCa)
  DIC_cf     <- DICcf(carbonate = CO3, protons = H_cf, K1 = K1, K2 = K2)
  Omega_arag <- arg_sat_cf(carbonate = CO3, Ksp = Ksp, ca_sw = ca_sw)
  
  # Return structured data frame
  calc_df <- data.frame(
    TKelv        = TKelv,
    Kb           = Kb,
    Ksp          = Ksp,
    Btot         = B_tot,
    K1           = K1,
    K2           = K2,
    pHcf         = pH_cf,
    pHsw         = pH_sw,
    protons_cf   = H_cf,
    Kd_BCa       = Kd,
    borate_cf    = BOH3,
    carbonate_cf = CO3,
    DICcf        = DIC_cf,
    arg_sat_cf   = Omega_arag
  )
  
  if (include_inputs) {
    inputs_df <- data.frame(
      TCel = TCel,
      Sal  = Sal,
      d11B = d11B,
      BCa  = BCa
    )
    return(cbind(inputs_df, calc_df))
  }
  
  return(calc_df)
}