#' Modified CMA-ES (Covariance Matrix Adaptation Evolution Strategy) Algorithm  (Internal)
#' 
#' Modified CMA-ES function to calibrate the VSM and RINGS3 models based on user-defined parameter ranges.
#' The original CMA-ES function from the R package 'cmaes' by Olaf Mersmann was modified to export a number of optimal results.
#' 
#' FW added another convergence check criteria based on the range of search space
#' 
#' @param par Initial values for the parameters to be optimized over.
#' @param fn A function to be minimized (or maximized), with first argument the vector of 
#'  parameters over which minimization is to take place. It should return a scalar result. 
#' @param ... Further arguments to be passed to \code{fn}.
#' @param lower Numeric vector. Lower bounds on the variables.
#' @param upper Numeric vector. Upper bounds on the variables.
#' @param control A list of control parameters. See details in \code{\link[cmaes]{cma_es}}.
#' @param nbest Integer. The number of the "best" matches to return.
#' 
#' @return A list similar to the output of \code{\link[cmaes]{cma_es}.
#' 
#' @examples
#' result <- cmaes_mod(par, fn, ..., lower, upper, control=list())
#' 
#' @keywords internal

cmaes_mod <- function (par, fn, ..., lower, upper, control = list()) {
  norm <- function(x) drop(sqrt(crossprod(x)))
  
  controlParam <- function(name, default) {
    v <- control[[name]]
    if (is.null(v)) 
      return(default)
    else return(v)
  }
  
  ## Inital solution:
  xmean <- par
  N <- length(xmean)
  
  ## Box constraints:
  if (missing(lower)) {
    lower <- rep(-Inf, N)
  } else if (length(lower) == 1) {
    lower <- rep(lower, N)
  }
  
  if (missing(upper)) {
    upper <- rep(Inf, N)
  }else if (length(upper) == 1) {
    upper <- rep(upper, N)
  }
  
  ## Parameters
  #trace <- controlParam("trace", FALSE)
  fnscale <- controlParam("fnscale", 1)
  stopfitness <- controlParam("stopfitness", -Inf)
  maxiter <- controlParam("maxit", 100 * N^2)
  sigma <- controlParam("sigma", 0.5)
  stoprange <- controlParam("stoprange", 1e-12)
  #sc_tolx <- controlParam("stop.tolx", 1e-12)
  #sc_tolx <-  sc_tolx * sigma 
  #keep.best <- controlParam("keep.best", TRUE)
  vectorized <- controlParam("vectorized", FALSE)
  log.all <- controlParam("diag", FALSE)
  log.sigma <- controlParam("diag.sigma", log.all)
  log.eigen <- controlParam("diag.eigen", log.all)
  log.value <- controlParam("diag.value", log.all)
  log.pop <- controlParam("diag.pop", log.all)
  nbest <- controlParam("nbest", 100)

  ## Strategy parameter setting (defaults as recommended by Nicolas Hansen):
  lambda <- controlParam("lambda", 4 + floor(3 * log(N)))
  mu <- controlParam("mu", floor(lambda/2))
  weights <- controlParam("weights", log(mu + 1) - log(1:mu))
  weights <- weights/sum(weights)
  mueff <- controlParam("mueff", sum(weights)^2/sum(weights^2))
  cc <- controlParam("ccum", 4/(N + 4))
  cs <- controlParam("cs", (mueff + 2)/(N + mueff + 3))
  mucov <- controlParam("ccov.mu", mueff)
  ccov <- controlParam("ccov.1", (1/mucov) * 2/(N + 1.4)^2 + 
                         (1 - 1/mucov) * ((2 * mucov - 1)/((N + 2)^2 + 2 * mucov)))
  damps <- controlParam("damps", 1 + 2 * max(0, sqrt((mueff - 
                                                        1)/(N + 1)) - 1) + cs)
  ## Safety checks
  stopifnot(length(upper) == N)
  stopifnot(length(lower) == N)
  stopifnot(all(lower < upper))
  stopifnot(length(sigma) == 1)
  
  ## Bookkeeping variables for the best solution found so far:
  #best.fit <- Inf
  #best.par <- NULL
  
  # Modified by FW
  best.fit <- c()
  best.par <- matrix(nrow = N, ncol = 0)
  best.out <- list()
  
  # Preallocate logging structures:
  if (log.sigma) 
    sigma.log <- numeric(maxiter)
  if (log.eigen) 
    eigen.log <- matrix(0, nrow = maxiter, ncol = N)
  if (log.value) 
    value.log <- matrix(0, nrow = maxiter, ncol = mu)
  if (log.pop) 
    pop.log <- array(0, c(N, mu, maxiter))
  
  ## Initialize dynamic (internal) strategy parameters and constants
  pc <- rep(0, N)
  ps <- rep(0, N)
  B <- diag(N)
  D <- diag(N)
  BD <- B %*% D
  C <- BD %*% t(BD)
  
  chiN <- sqrt(N) * (1 - 1/(4 * N) + 1/(21 * N^2))
  
  iter <- 0L
  counteval <- 0L
  cviol <- 0L
  msg <- NULL
  nm <- names(par)
  
  ## Preallocate work arrays
  arx <- matrix(0, nrow = N, ncol = lambda)
  arfitness <- numeric(lambda)
  
  ## DP constraint count (add by V. V.)
  #n_notfeasible  <- 0

  conv_code <- 0L
  
  while (iter < maxiter) {
    iter <- iter + 1L
    #if (!keep.best) {
    #  best.fit <- Inf
    #  best.par <- NULL
    #}
    #if (log.sigma) 
    #  sigma.log[iter] <- sigma
    
    ## Generate new population
    arz <- matrix(rnorm(N * lambda), ncol = lambda)
    arx <- xmean + sigma * (BD %*% arz)
    
    ## Check box constraints
    vx <- ifelse(arx > lower, ifelse(arx < upper, arx, upper), lower)
    
    if (!is.null(nm)) 
      rownames(vx) <- nm
    
    pen <- 1 + colSums((arx - vx)^2)
    pen[!is.finite(pen)] <- .Machine$double.xmax/2
    cviol <- cviol + sum(pen > 1)
    
    #if (vectorized) {
    y_out <- fn(vx, ...) # This ensures that the VSM/RINGS3 output is also returned
    y <- y_out$metric_out * fnscale
    #}
    #else {
    #  y <- apply(vx, 2, function(x) fn(x, ...) * fnscale)
    #}

    counteval <- counteval + lambda
    arfitness <- y * pen
    valid <- pen <= 1

    #if (any(valid)) {
    #  wb <- which.min(y[valid])
    #  if (y[valid][wb] < best.fit) {
    #    best.fit <- y[valid][wb]
    #    best.par <- arx[, valid, drop = FALSE][, wb]
    #  }
    #}
    
    # Save one best each time, Added by FW
    if (any(valid)) {
      wb <- which.min(y[valid])
      #if (y[valid][wb] < best.fit) {
      best.fit <- c(best.fit, y[valid][wb])
      best.par <- cbind(best.par, arx[, valid, drop = FALSE][, wb])
      best.out <- append(best.out, list(y_out$sim[valid][[wb]]))
      #}
    }

    arindex <- order(arfitness)
    arfitness <- arfitness[arindex]
    aripop <- arindex[1:mu]
    selx <- arx[, aripop]
    xmean <- drop(selx %*% weights)
    selz <- arz[, aripop]
    zmean <- drop(selz %*% weights)
    
    if (log.pop) 
      pop.log[, , iter] <- selx
    if (log.value) 
      value.log[iter, ] <- arfitness[aripop]
    
    ps <- (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * (B %*% zmean)
    hsig <- drop((norm(ps)/sqrt(1 - (1 - cs)^(2 * counteval/lambda))/chiN) < 
                   (1.4 + 2/(N + 1)))
    pc <- (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * 
      drop(BD %*% zmean)
    BDz <- BD %*% selz
    
    C <- (1 - ccov) * C + ccov * (1/mucov) * (pc %o% pc + 
                                                (1 - hsig) * cc * (2 - cc) * C) + ccov * (1 - 1/mucov) * 
      BDz %*% diag(weights) %*% t(BDz)
    sigma <- sigma * exp((norm(ps)/chiN - 1) * cs/damps)
    e <- eigen(C, symmetric = TRUE)
    
    if (log.eigen) 
      eigen.log[iter, ] <- rev(sort(e$values))
    if (!all(e$values >= sqrt(.Machine$double.eps) * abs(e$values[1]))) {
      msg <- "Covariance matrix 'C' is numerically not positive definite."
      break
    }
    
    B <- e$vectors
    D <- diag(sqrt(e$values), length(e$values))
    BD <- B %*% D
    
    #### This algorithm is not called as stopfitness is set to be -Inf
    ## This is more like a constraint on the assessing metric like rmse
    #  to check the convergence if rmse is mall enough.
    ## However, without the knowledge it is hard to set a value.
    if (arfitness[1] <= stopfitness * fnscale) {
      msg <- "Stop fitness reached."
      break
    }

    #### We also tested the sensitivity of this method, but it is hard to understand what 
    ## does this sc_tolx mean because D and sigma is adaptive.
    #if (all(D < sc_tolx) && all(sigma * pc < sc_tolx)) {
    #  msg <- paste0("All standard deviations smaller than tolerance, algorithm converged with iter = ", iter, ".")
    #  conv_code <- 2L
    #  break
    #} else {
    #  msg <- "Tolerance not reached, algorithm not converged"
    #  conv_code <- 0L
    #}
    
    #### Here we added a convergence check, added by FW
    vx_range <- as.numeric(apply(vx, 1, max) - apply(vx, 1, min))
    if (all(vx_range < stoprange)) {
      msg <- paste0("All parameters within the defined range, algorithm converged with iter = ", iter, ".")
      conv_code <- 2L
      break
    } else {
      msg <- "Tolerance not reached, algorithm not converged"
      conv_code <- 0L
    }
    
    if (arfitness[1] == arfitness[min(1 + floor(lambda/2), 
                                      2 + ceiling(lambda/4))]) {
      sigma <- sigma * exp(0.2 + cs/damps)
      #if (trace) 
      #  message("Flat fitness function. Increasing sigma.")
    }
    
    #if (trace) 
    #  message(sprintf("Iteration %i of %i: current fitness %f", 
    #                  iter, maxiter, arfitness[1] * fnscale))
  }
  
  cnt <- c(`function` = as.integer(counteval), gradient = NA)
  log <- list()
  if (log.value) 
    log$value <- value.log[1:iter, ]
  if (log.sigma) 
    log$sigma <- sigma.log[1:iter]
  if (log.eigen) 
    log$eigen <- eigen.log[1:iter, ]
  if (log.pop) 
    log$pop <- pop.log[, , 1:iter]
  names(best.fit) <- NULL
  
  ## Keep N = nbest bests in output, by FW
  # Filter out penalty entries first
  nonpenalty.idx <- as.numeric(which(best.fit != 1e7))
  
  if (length(nonpenalty.idx) > 0) {
    best.fit <- best.fit[nonpenalty.idx]
    best.par <- best.par[, nonpenalty.idx, drop = FALSE]
    best.out <- best.out[nonpenalty.idx]
    
    # Keep the top nbest of valid output
    nout <- min(length(best.fit), nbest)
    best.fit.idx <- order(best.fit)[1:nout]
    
    best.fit <- best.fit[best.fit.idx]
    best.par <- best.par[, best.fit.idx, drop = FALSE]
    best.out <- best.out[best.fit.idx]
    
  } else {
    best.fit <- c()
    best.par <- matrix(nrow = N, ncol = 0)
    best.out <- list()
  }
  
  res <- list(par = best.par, value = best.fit/fnscale, model_out = best.out, counts = cnt, 
              convergence = ifelse(iter >= maxiter, 1L, conv_code), message = msg, 
              constr.violations = cviol)
  class(res) <- "cma_es.result"
  return(res)
}

#' Vectorized Modified CMA-ES Algorithm with Linear Scaling and Run Time (Internal)
#' 
#' Vectorized CMA-ES function to calibrate the VSM and RINGS3 models based on user-defined parameter ranges.
#' The original CMA-ES function from the R package 'cmaes' by Olaf Mersmann was modified to export a number of optimal results.
#' Linear scaling and run time were added to \code{cmaes_mod}.
#' 
#' @param obj_function An object function to be minimized (or maximized).
#' @param parameters A list of control parameters returned from \code{\link{build_parameter}} 
#'  using \code{calibration_method = "cmaes"}.
#' @param controls A list of control parameters including:
#'  \itemize{
#'     \item{\code{sigma}}{(default: \code{2}) Normal distribution parameter.}
#'     \item{\code{mu}}{(default: \code{NULL}) The best candidate for each iteration.}
#'     \item{\code{lambda}}{(default: \code{NULL}) Population size.}
#'     \item{\code{maxit}}{(default: \code{500}) Maximum number of iterations.}
#'     \item{\code{nbest}}{(default: \code{100}) Number of best parameter sets to return.}
#'     \item{\code{scale_factor}}{(default: \code{10}) Scaling factor for parameter normalization.}
#'   }
#' @param tr_obs Numeric vector. A vector of one standardized tree-ring chronology.
#' @param tr_ind Character. Type of tree-ring parameters to be used for CMA-ES calibration. 
#' @param ... Additional arguments passed to the objective function (e.g., Temp, Prec, phi, etc.).
#' 
#' @return A list similar to the output of \code{\link[cmaes]{cma_es} with runtime.
#' 
#' @keywords internal

cmaes_vectorized <- function(obj_function, parameters, controls = list(sigma=2, mu=NULL, lambda=NULL, maxit=500, nbest = 100, scale_factor = 10),
                             tr_obs, tr_ind, ...) {
  start_time <- Sys.time()
  
  if(is.null(controls$stoptol)) {
    stoprange <- NULL
  } else {
    stoprange <- controls$stoptol * controls$scale_factor
  }
  
  # Linear scaling
  param_init <- as.numeric(parameters$cali_ini)
  param_lb <- as.numeric(parameters$lower_bnd)
  param_ub <- as.numeric(parameters$upper_bnd)
  param_init_s <- linearscaling(param_init, param_lb, param_ub, 
                                controls$scale_factor)
  param_ub_s <- linearscaling(param_ub, param_lb, param_ub, 
                              controls$scale_factor)
  param_lb_s <- linearscaling(param_lb, param_lb, param_ub, 
                              controls$scale_factor)
  
  # The problem of unfeasible solutions, e.g., Tf1<= Tf2<=Tf3<=Tf4 in vsm, is resolved 
  # by re-ordering & re-assigning these parameters in the obj_function
  #require(cmaes)
  cma_output <- cmaes_mod(par=param_init_s, 
                          fn=obj_function, 
                          parameters = parameters,
                          scale_factor = controls$scale_factor,
                          lower=param_lb_s, 
                          upper=param_ub_s, 
                          tr_ind = tr_ind,
                          tr_obs = tr_obs,
                          ...,
                          control=list(sigma=controls$sigma, mu=controls$mu, lambda=controls$lambda, 
                                       maxit=controls$maxit, nbest = controls$nbest, 
                                       stoprange = stoprange))
  
  end_time <- Sys.time()
  return(c(cma_output, runtime=round(as.numeric(end_time - start_time, units="secs"),1)))
}
