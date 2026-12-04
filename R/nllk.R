#' Negative log likelihood of the HMM-SSF (estimated with forward algorithm)
#'
#' @param par Vector of working paramters (ssf_par, tpm_par)
#' @param ssf_MM model matrix based on SSF formula
#' @param tpm_MM model matrix based on transition probability formula
#' @param ID track ID from data
#' @param stratum stratum ID from data
#' @param n_states number of states in the HMM
#' @param sampling_densities dens of the controls for given sampling distribution
#' @param n_obs number of observed locations in the data
#'
#' @export

nllk <- function(par,
                 ssf_MM,
                 tpm_MM,
                 ID,
                 stratum,
                 n_states,
                 sampling_densities,
                 n_obs)
{
  inputs <- list(ssf_MM = ssf_MM, tpm_MM = tpm_MM, ID = ID, stratum = stratum,
                 n_states = n_states, sampling_densities = sampling_densities,
                 n_obs = n_obs)
  hmmssf_nllk(par, inputs)
}

# Supplying observed rows enables numerical checks for the multistart and gradient.
hmmssf_nllk <- function(par, inputs, observed_rows = NULL) {
  check <- !is.null(observed_rows)
  n_states <- inputs$n_states
  stratum <- inputs$stratum
  ID <- inputs$ID
  parameters <- format_par(par, n_states, colnames(inputs$ssf_MM),
                            colnames(inputs$tpm_MM))
  lp <- inputs$ssf_MM %*% parameters$ssf

  # Check for numerical failures before treating missing densities as neutral.
  if (check) {
    log_limit <- log(.Machine$double.xmax)
    weighted_lp <- lp - log(inputs$sampling_densities)
    if (any(is.infinite(lp)) || any(is.infinite(weighted_lp)) ||
        any(lp[is.finite(lp)] > log_limit) ||
        any(weighted_lp[is.finite(weighted_lp)] > log_limit))
      hmmssf_numerical_error("Numerical overflow in state-dependent densities")
  }
  densities <- state_dens_rcpp(lp, stratum, n_states, inputs$sampling_densities,
                              inputs$n_obs)
  if (check) {
    observed_lp <- lp[observed_rows, , drop = FALSE]
    if (any(is.finite(observed_lp) & (!is.finite(densities) | densities <= 0)))
      hmmssf_numerical_error("State-dependent density is non-positive or non-finite")
  }

  densities <- ifelse(is.na(densities), 1, densities)
  # get array of all time-dependent transition probability matrices
  Gamma <- moveHMM:::trMatrix_rcpp(nbStates = n_states,
                                  beta = parameters$tpm,
                                  covs = inputs$tpm_MM)

  # get delta from stationary distribution
  initial_matrix <- t(diag(n_states) - Gamma[,,1] + 1)
  if (check) {
    if (any(!is.finite(Gamma)))
      hmmssf_numerical_error("Non-finite transition probabilities")
    delta <- tryCatch(solve(initial_matrix, rep(1, n_states)), error = function(e) {
      hmmssf_numerical_error("Could not calculate the stationary distribution")
    })
    if (any(!is.finite(delta) | delta < 0))
      hmmssf_numerical_error("Invalid stationary probabilities")
  } else {
    delta <- solve(initial_matrix, rep(1, n_states))
  }

  ## Run forward algorithm looped over track ID
  llk <- 0
  obs_ID <- ID[c(1, which(stratum[-1] != stratum[-length(stratum)])+1)]
  unique_ID <- unique(ID)
  n_ID <- length(unique_ID)

  for(k in 1:n_ID) {
    ind <- which(obs_ID == unique_ID[k])

    # get initial density for this track
    v <- delta * densities[ind[1],]

    # Loop over observations for this track
    for(i in ind[-length(ind)]) {
      v <- v %*% Gamma[,,i] * densities[i+1,]
      llk <- llk + log(sum(v))
      v <- v/sum(v)
    }
  }

  return(-llk)

}

hmmssf_numerical_error <- function(message) {
  stop(structure(list(message = message, call = NULL),
                 class = c("hmmssf_numerical_error", "error", "condition")))
}
