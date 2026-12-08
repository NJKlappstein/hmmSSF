#' Fit the HMM-SSF
#'
#' @param ssf_formula Model formula for ssf
#' @param tpm_formula Formula for transition probabilities (default = ~1)
#' @param n_states Number of HMM states
#' @param data Data frame with named columns for ID, stratum, obs, and
#' covariates in ssf_formula
#' @param ssf_par0 Matrix of starting values for SSF parameters, with one row
#' for each covariate and one column for each HMM state.
#' @param tpm_par0 Matrix of starting values for transition probability
#' parameters, with one row for each covariate (including the first row for
#' intercepts) and one column for each off-diagonal transition probability.
#' @param method Optimisation method passed to \code{optim}, defaulting to
#'   \code{"Nelder-Mead"}. See \code{\link{hmmSSF_multistart}} for methods
#'   available with multiple starts.
#' @param optim_opts Additional options to be passed to optim, as a named list
#' (e.g., maxit, trace)
#' @param multistart Logical; use short-run/long-run multi-start optimisation?
#'   The default is \code{FALSE}, which retains the original single-start fit.
#' @param multistart_opts Named list of multi-start settings: \code{n_starts},
#'   \code{n_long}, \code{jitter_sd}, \code{seed}, \code{short_maxit}, and
#'   optionally \code{long_maxit}. See \code{\link{hmmSSF_multistart}}.
#'   Unless overridden, \code{optim_opts$maxit} sets the long-run budget.
#' @param diagnose Logical; calculate and return numerical diagnostics? The
#'   default is \code{FALSE}; calculating a numerical gradient can be slow.
#' @param diagnose_opts Named list of diagnostic settings: \code{gradient}
#'   and \code{eigen_tol}. See \code{\link{diagnose_hmmSSF}}.
#' @return An \code{hmmSSF} object. When requested, \code{multistart} contains
#'   the run history and \code{diagnostics} contains the diagnostic results.
#'   These diagnostics do not establish a global optimum or model validity.
#'
#' @importFrom stats optim
#'
#' @export
#'
#' @useDynLib hmmSSF

hmmSSF <- function(ssf_formula,
                   tpm_formula = ~1,
                   n_states,
                   data,
                   ssf_par0,
                   tpm_par0 = NULL,
                   optim_opts = list(trace = 0, maxit = 5e4),
                   method = "Nelder-Mead",
                   multistart = FALSE,
                   multistart_opts = list(),
                   diagnose = FALSE,
                   diagnose_opts = list()) {

  if (!is.logical(multistart) || length(multistart) != 1L || is.na(multistart))
    stop("'multistart' must be TRUE or FALSE")
  if (!is.logical(diagnose) || length(diagnose) != 1L || is.na(diagnose))
    stop("'diagnose' must be TRUE or FALSE")
  validate_options <- function(x, allowed, name, enabled) {
    if (!is.list(x) || (length(x) &&
        (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) ||
         anyDuplicated(names(x)) || any(!names(x) %in% allowed))))
      stop("'", name, "' must be a uniquely named list using supported options")
    if (!enabled && length(x)) stop("'", name, "' requires its feature to be enabled")
  }
  validate_options(multistart_opts,
                   c("n_starts", "n_long", "jitter_sd", "seed", "short_maxit", "long_maxit"),
                   "multistart_opts", multistart)
  validate_options(diagnose_opts, c("gradient", "eigen_tol"), "diagnose_opts", diagnose)

  if (multistart) {
    if (!is.list(optim_opts)) stop("'optim_opts' must be a named list")
    # maxit normally controls the only optimisation. With multiple starts it
    # controls the long runs, unless long_maxit is explicitly supplied.
    if (is.null(multistart_opts$long_maxit) && !is.null(optim_opts$maxit))
      multistart_opts$long_maxit <- optim_opts$maxit
    multi_control <- optim_opts
    multi_control$maxit <- NULL
    mod <- do.call(hmmSSF_multistart,
                   c(list(ssf_formula = ssf_formula, tpm_formula = tpm_formula,
                          n_states = n_states, data = data, ssf_par0 = ssf_par0,
                          tpm_par0 = tpm_par0, method = method,
                          optim_opts = multi_control), multistart_opts))
    if (diagnose)
      mod$diagnostics <- do.call(diagnose_hmmSSF, c(list(mod = mod), diagnose_opts))
    return(mod)
  }

  # Preserve the single-start setting used by subsequent predict_ssf() calls.
  options(na.action = "na.pass")
  inputs <- hmmssf_objective_inputs(ssf_formula, tpm_formula, data, n_states)
  ssf_cov <- colnames(inputs$ssf_MM)
  tpm_cov <- colnames(inputs$tpm_MM)

  # get vector of parameters
  if(is.null(tpm_par0)) {
    # if tpm_par0 not provided, default to -2 for intercept and 0 elsewhere
    tpm_par0 <- matrix(0, nrow = ncol(inputs$tpm_MM), ncol = n_states * (n_states - 1))
    tpm_par0[1,] <- - 2
  }
  par <- c(ssf_par0, tpm_par0)

  # optimise negative log likelihood
  fit <- optim(par = par,
               fn = hmmssf_nllk,
               inputs = inputs,
               control = optim_opts,
               hessian = TRUE,
               method = method)

  # unpack fitted parameters
  par <-  format_par(par = fit$par,
                     n_states = n_states,
                     ssf_cov = ssf_cov,
                     tpm_cov = tpm_cov)

  # save model formulation in model object
  args <- list(tpm_formula = tpm_formula,
               ssf_formula = ssf_formula,
               data = data,
               n_states = n_states,
               ssf_cov = ssf_cov,
               tpm_cov = tpm_cov)

  # returned object
  mod <- list(par = par,
              fit = fit,
              args = args)
  class(mod) <- append("hmmSSF", class(mod))

  if (diagnose)
    mod$diagnostics <- do.call(diagnose_hmmSSF, c(list(mod = mod), diagnose_opts))

  return(mod)
}

# Keep all choice-set rows for the SSF and only observed rows for transitions.
# Retain missing values so the matrices stay aligned with their input rows.
hmmssf_objective_inputs <- function(ssf_formula, tpm_formula, data, n_states) {
  obs <- subset(data, obs == 1)
  ssf_frame <- stats::model.frame(ssf_formula, data = data, na.action = stats::na.pass)
  tpm_frame <- stats::model.frame(tpm_formula, data = obs, na.action = stats::na.pass)
  ssf_MM <- model.matrix(ssf_formula, ssf_frame)
  ssf_MM <- ssf_MM[, colnames(ssf_MM) != "(Intercept)", drop = FALSE]
  tpm_MM <- model.matrix(tpm_formula, tpm_frame)
  list(ssf_MM = ssf_MM, tpm_MM = tpm_MM, ID = data$ID,
       stratum = data$stratum, n_states = n_states,
       sampling_densities = data$w, n_obs = nrow(obs))
}
