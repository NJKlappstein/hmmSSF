#' Diagnose a fitted HMM-SSF
#'
#' Recalculate a numerical gradient of the fitted negative log-likelihood and
#' inspect the Hessian stored in the fitted object. A small gradient and a
#' positive-definite Hessian are local numerical checks, not proof of a global
#' optimum, model adequacy, or identifiability. The gradient depends on the
#' parameterisation and numerical differentiation.
#'
#' @param mod A fitted object returned by \code{\link{hmmSSF}} or
#'   \code{\link{hmmSSF_multistart}}.
#' @param gradient Logical; calculate the numerical gradient? This may be slow.
#' @param eigen_tol Relative tolerance for classifying the Hessian. Eigenvalues
#'   no larger than \code{eigen_tol * max(abs(eigenvalues))} are treated as
#'   numerically non-positive.
#' @return A list containing the optimizer convergence code and message,
#'   objective value, gradient and its maximum absolute element, Hessian
#'   eigenvalues, a Hessian status, and any diagnostic messages. The Hessian
#'   condition number is returned only when the Hessian is positive definite.
#' @export
diagnose_hmmSSF <- function(mod, gradient = TRUE, eigen_tol = sqrt(.Machine$double.eps)) {
  if (!inherits(mod, "hmmSSF")) stop("'mod' must be a fitted hmmSSF object")
  if (!is.logical(gradient) || length(gradient) != 1L || is.na(gradient))
    stop("'gradient' must be TRUE or FALSE")
  if (length(eigen_tol) != 1L || !is.numeric(eigen_tol) ||
      !is.finite(eigen_tol) || eigen_tol < 0)
    stop("'eigen_tol' must be a finite, non-negative number")

  messages <- character()
  grad <- NULL
  if (gradient) {
    grad <- tryCatch({
      inputs <- hmmssf_objective_inputs(mod$args$ssf_formula, mod$args$tpm_formula,
                                        mod$args$data, mod$args$n_states)
      numDeriv::grad(func = hmmssf_nllk, x = mod$fit$par, inputs = inputs,
                     observed_rows = mod$args$data$obs == 1)
    }, error = function(e) {
      messages <<- c(messages, paste("Gradient unavailable:", conditionMessage(e)))
      NULL
    })
    if (!is.null(grad) && any(!is.finite(grad)))
      messages <- c(messages, "The numerical gradient contains non-finite values.")
  }
  max_grad <- if (!is.null(grad) && length(grad) > 0L && all(is.finite(grad)))
    max(abs(grad)) else NA_real_

  hessian <- mod$fit$hessian
  eigenvalues <- NULL
  condition <- NA_real_
  status <- "unavailable"
  n_par <- length(mod$fit$par)
  if (is.matrix(hessian) && identical(dim(hessian), c(n_par, n_par)) &&
      all(is.finite(hessian))) {
    eigenvalues <- tryCatch(eigen((hessian + t(hessian)) / 2,
                                  symmetric = TRUE, only.values = TRUE)$values,
                            error = function(e) NULL)
    if (!is.null(eigenvalues) && all(is.finite(eigenvalues))) {
      cutoff <- eigen_tol * max(abs(eigenvalues))
      status <- if (min(eigenvalues) > cutoff) "positive definite" else
        if (min(eigenvalues) < -cutoff) "has negative eigenvalues" else "singular or nearly singular"
      if (status == "positive definite") condition <- max(eigenvalues) / min(eigenvalues)
    }
  }
  if (status == "unavailable") messages <- c(messages, "Hessian diagnostics are unavailable.")
  list(convergence = mod$fit$convergence, optimizer_message = mod$fit$message,
       objective = mod$fit$value, gradient = grad, max_abs_gradient = max_grad,
       hessian_eigenvalues = eigenvalues, hessian_status = status,
       hessian_condition = condition, messages = messages)
}
