#' @title Convert Extra Configurations for FORTRAN
#'
#' @description Internal function to set default values for optional
#'   computations (e.g., log-likelihood, score, info matrix) and convert
#'   these flags to integers for FORTRAN.
#'
#' @param extra.configs A list containing user-provided logical or integer
#'   flags (e.g., `llk`, `sco`, `info`, `extra`).
#'
#' @return A list with all flags set to their default or user-provided
#'   values, converted to integers.
#' @keywords internal
#' @noRd
.convert.extra.configs <- function(extra.configs) {
  # default values
  default <- .default.extra.configs

  # update the default values using user provided values
  for (key in names(default)) {
    if (!is.null(extra.configs[[key]])) {
      default[[key]] <- extra.configs[[key]]
    }
  }
  # convert to FORTRAN format
  default <- lapply(default, as.integer)
  return(default)
}

#' @title Convert error scale to FORTRAN integer code
#'
#' @description Internal function to check if the provided error scale
#'   is valid and convert it to the corresponding integer code required
#'   by FORTRAN subroutines.
#'
#' @param escale A numeric or integer value representing the error scale
#'   code to be checked and converted.
#'
#' @return An integer representing the validated error scale code.
#' @keywords internal
#' @noRd
.convert.escale <- function(escale) {
  check <- escale == .current.error.scale
  if (any(check)) {
    return(as.integer(escale))
  }
  .stop.with.message(.scale.message)
}

#' @title Initialize starting values for FORTRAN
#'
#' @description Internal function to initialize starting values for the
#'   time series (`y.start`), the variance/precision (`vt.start`),
#'   the error term (`e2.start`), and the regressors (`xreg.start`) to
#'   be passed to the FORTRAN subroutines.
#'
#' @param linkg A list containing the link functions.
#' @param data.start A list containing user-provided starting values.
#' @param nreg An integer vector indicating the number of regressors
#'   in each part of the model.
#'
#' @return A list containing the initialized starting values.
#' @keywords internal
#' @noRd
.convert.data.start <- function(linkg, data.start, nreg) {
  out <- c()

  # starting values are provided, uses this values
  # otherwise, the initial values are set as the default value
  out$y.start <- ifelse(
    is.null(data.start$y.start),
    .get.link.starting.values(linkg$g12),
    as.double(data.start$y.start)
  )
  out$vt.start <- ifelse(
    is.null(data.start$vt.start),
    .get.link.starting.values(linkg$g22),
    as.double(data.start$vt.start)
  )
  out$e2.start <- ifelse(
    is.null(data.start$e2.start),
    0.0,
    as.double(data.start$e2.start)
  )
  out$xreg.start <- matrix(0.0, nrow = 2, ncol = max(1, nreg))

  # update only if necessary
  if (nreg[1] > 0) {
    out$xreg.start[1, 1:nreg[1]] <- as.double(data.start$xreg.start$part1)
  }
  if (nreg[2] > 0) {
    out$xreg.start[2, 1:nreg[2]] <- as.double(data.start$xreg.start$part2)
  }

  return(out)
}

#' @title Convert regressor matrix for FORTRAN
#'
#' @description Internal function to check and convert the regressor
#'   matrix (`xreg`) of a specific model part into the format required
#'   by the FORTRAN subroutines.
#'
#' @param xreg A matrix or data frame of regressors.
#' @param n An integer specifying the expected number of observations.
#' @param part An integer or character indicating the model part.
#'
#' @return A list containing the formatted `xreg` matrix and `nreg`
#'   (the number of regressors).
#' @keywords internal
#' @noRd
.convert.xreg.part <- function(xreg, n, part) {
  if (is.null(xreg)) {
    #  nreg = 0
    xreg <- matrix(0.0, ncol = 1, nrow = max(1, n))
    nreg <- 0L
  } else {
    #  nreg > 0
    xreg <- as.matrix(xreg)
    storage.mode(xreg) <- "double"
    nreg <- ncol(xreg)
    if (nrow(xreg) != n) {
      .stop.with.message(
        paste0(
          " In part ", part, " of the model:",
          "\n xreg and y do not have the same number of observations"
        )
      )
    }
  }
  return(list(xreg = xreg, nreg = nreg))
}

#' @title Convert out-of-sample regressor matrix
#'
#' @description Internal function to check and convert the new regressor
#'   matrix (`xnew`) for out-of-sample forecasting into the format
#'   required by the FORTRAN subroutines.
#'
#' @param xnew A matrix or data frame of new regressors for forecasting.
#' @param nnew An integer specifying the number of out-of-sample steps.
#' @param nreg An integer specifying the number of regressors.
#' @param part An integer or character indicating the model part.
#' @param skip.forecast Logical; if `TRUE`, forecast is skipped.
#'
#' @return A list containing the formatted `xnew` matrix and `nnew`.
#' @keywords internal
#' @noRd
.convert.xnew.part <- function(xnew, nnew, nreg, part, skip.forecast) {
  nnew <- as.integer(max(0, nnew))

  # set default values if
  #  - if nnew = 0 => ncol = max(1, nreg)
  #  - forecast is not required (for simulation purposes) => ncol = 1
  if (skip.forecast) {
    xnew <- matrix(0.0, nrow = 1, ncol = max(1, nreg))
    nnew <- 0L
    return(list(xnew = xnew, nnew = nnew))
  }

  # no forecast required or nreg = 0
  #  - create a dummy variable
  if (nnew * nreg == 0) {
    xnew <- matrix(0.0, nrow = max(1, nnew), ncol = max(1, nreg))
    return(list(xnew = xnew, nnew = nnew))
  }

  # if forecast is required
  #  - if the code gets here nreg > 0
  if (is.null(xnew)) {
    .stop.with.message(" New values for `xreg` are missing with no default. ")
  } else {
    xnew <- as.matrix(xnew)
    storage.mode(xnew) <- "double"
    nnew <- min(nnew, nrow(xnew))
    if (nnew < nrow(xnew)) xnew <- xnew[1:nnew, ,drop = FALSE]

    # chec if xnew is compatible with xreg
    if (ncol(xnew) != nreg) {
      .stop.with.message(
        paste0(
          " In part ", part, " of the model:",
          "\n The number of columns in xnew and xreg are not the same"
        )
      )
    }
  }
  return(list(xnew = xnew, nnew = nnew))
}

#' @title Initialize regressors for FORTRAN
#'
#' @description Internal function to initialize and format both `xreg`
#'   and `xnew` matrices to pass to FORTRAN. It creates dummy matrices
#'   when the model does not have regressors or when forecasting is
#'   not required.
#'
#' @param model A character string specifying the model name.
#' @param xreg A list, matrix, or data frame of regressors.
#' @param xnew A list, matrix, or data frame of new regressors.
#' @param n An integer specifying the expected number of observations.
#' @param nnew An integer specifying the number of forecast steps.
#' @param skip.forecast Logical; if `TRUE`, skips forecast conversions.
#'
#' @return A list containing the initialized `xreg`, `xnew`, `nreg`,
#'   and `nnew` variables.
#' @keywords internal
#' @noRd
.convert.xreg <- function(model, xreg, xnew, n, nnew, skip.forecast) {
  # for iid samples, ignore the regressors
  if (.get.model.type(model) == "iid") xreg <- xnew <- NULL

  # set default values
  if (is.null(nnew)) nnew <- 0
  out <- list(
    nnew = as.integer(nnew),
    nreg <- c(0L, 0L)
  )

  # For compatibility with previous versions
  out$xreg <- .check.xreg.format(xreg)
  out$xnew <- .check.xreg.format(xnew)
  if (!endsWith(model, "V")) {
    out$xreg$part2 <- NULL
    out$xnew$part2 <- NULL
  }

  # convert xreg an xnew to FORTRAN format
  for (i in 1:length(.parts)) {
    key <- .parts[i]
    temp <- .convert.xreg.part(xreg = out$xreg[[key]], n = n, part = i)
    out$xreg[[key]] <- temp$xreg
    out$nreg[i] <- temp$nreg

    temp <- .convert.xnew.part(
      xnew = out$xnew[[key]], nnew = out$nnew, nreg = out$nreg[i],
      part = i, skip.forecast = skip.forecast
    )
    out$xnew[[key]] <- temp$xnew
    out$nnew <- temp$nnew
  }
  if (nrow(out$xnew$part1) > out$nnew) {
    out$xnew$part1 <- out$xnew$part1[1:out$nnew, ]
  }

  return(out)
}

#' @title Convert coefficients for simulation
#'
#' @description Internal function to update missing coefficient values
#'   (replacing `NULL` with zeros) and format them as required by the
#'   FORTRAN subroutines for simulation.
#'
#' @param coefs A list containing the coefficients for `part1` and `part2`.
#' @param keys A character vector of parameter names to update.
#' @param npars A matrix with the number of parameters.
#' @param npar.key A character vector with keys mapping to `npars`.
#' @param scalar A logical vector indicating if each parameter is a scalar.
#'
#' @return A list containing the formatted coefficients and the total
#'   number of parameters (`npar`).
#' @keywords internal
#' @noRd
.convert.coefs.sim <- function(coefs, keys, npars, npar.key, scalar) {
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # helper function
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # replaces NULL by zero
  .update.coefs.each <- function(par1, par2, npar, scalar) {
    if (scalar) {
      # par1 and par2 are scalar return a vector
      if (is.null(par1)) par1 <- 0
      if (is.null(par2)) par2 <- 0
      par <- c(par1, par2)
    } else {
      # par1 and par2 are vectors return a matrix
      par <- matrix(0, nrow = 2, ncol = max(1, npar))
      if (npar[1] > 0) par[1, 1:npar[1]] <- par1
      if (npar[2] > 0) par[2, 1:npar[2]] <- par2
    }
    return(par)
  }

  out <- list(npar = c(0, 0))
  # loop over the coefficients that need update
  for (i in 1:length(keys)) {
    # which parameter needs update
    key <- keys[i]
    if (scalar[i]) {
      npar <- c(length(coefs$part1[[key]]), length(coefs$part2[[key]]))
    } else {
      npar <- npars[, npar.key[i]]
    }
    #  convert to a vector with the values from part 1 and part 2
    out[[key]] <- .update.coefs.each(
      par1 = coefs$part1[[key]],
      par2 = coefs$part2[[key]],
      npar = npar,
      scalar = scalar[i]
    )
    out$npar <- out$npar + npar
  }
  out$npar <- as.integer(out$npar)

  return(out)
}

#' @title Initialize individual coefficient arrays
#'
#' @description Internal function to initialize fixed values and fixed lags
#'   for a specific parameter to pass to FORTRAN. It is used during
#'   model extraction and fitting.
#'
#' @param parname A character string with the parameter name (e.g., `"beta"`).
#' @param fvalues A numeric vector of fixed values.
#' @param flags An integer vector of fixed lags.
#' @param coefs A numeric vector of starting coefficients.
#' @param lags An integer vector of lags to be estimated.
#' @param npar An integer representing the total number of parameters.
#' @param part An integer or character indicating the model part.
#'
#' @return A list containing initialized configurations: `fvalues`, `flags`,
#'   `nfix`, `coefs`, and `coefsnames`.
#' @keywords internal
#' @noRd
.convert.coefs.each <- function(parname, fvalues, flags, coefs, lags, npar, part) {
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # helper functions
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # set fit and fixed values or only fit
  .set.fit <- function(nop, fvl, flg, nf, cf, lg, pname) {
    cfnames <- NULL

    # check the total number of parameters
    if (nop == 0) {
      cf <- NULL
      nf <- 0
    } else {
      # check if there exist any non-fixed parameter
      if (nf < nop) {
        if (!(pname %in% .par.scalar)) {
          cfnames <- paste(pname, "(", lg, ")", sep = "")
        } else {
          cfnames <- pname
        }
        if (is.null(cf)) cf <- rep(0, nop)
      }
    }

    # check fixed values and lags
    if (nf == 0) {
      fvl <- 0
      flg <- 0L
      nf <- 0L
    } else {
      if (is.null(fvl)) fvl <- rep(0, max(nf))
      if (nf == nop && is.null(flg)) flg <- 1:nop
    }

    return(list(
      fvalues = fvl,
      flags = as.integer(flg),
      nfix = as.integer(nf),
      coefs = setNames(cf, cfnames),
      coefsnames = cfnames
    ))
  }

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # helper function. Error message
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # print an error message to help debug
  .input.error <- function(msg, inpar = NULL,
                           pcoefs = FALSE, pnpar = FALSE,
                           plags = FALSE, pfvalues = FALSE, pflags = FALSE,
                           icoefs = NULL, ilc = NULL, ilags = NULL, ill = NULL,
                           ifvalues = NULL, ilfv = NULL, iflags = NULL, ilfl = NULL) {
    is.beta <- parname == "beta"
    paste0(
      " For parameter ", parname, " in part ", part, ":",
      "\n  - ", msg,
      "\n\n Based on the input:",
      if (pnpar && !is.beta) paste0("\n  - number of parameters: ", inpar),
      if (pnpar && is.beta) paste0("\n  - number of regressors: ", inpar),
      if (pcoefs) {
        paste0(
          "\n  - length(coefs) = ", ilc,
          ifelse(ilc > 0, ". Coefficients provided: ", ".")
        )
      },
      if (pcoefs && ilc > 0) paste0("\n    ", paste0(icoefs, collapse = ", ")),
      if (plags) {
        paste0(
          "\n  - length(lags) = ", ill,
          ifelse(ill > 0, ". Lags provided: ", ".")
        )
      },
      if (plags && ill > 0) paste0("\n    ", paste0(ilags, collapse = ", ")),
      if (pfvalues) {
        paste0(
          "\n  - length(fixed.values) = ", ilfv,
          ifelse(ilfv > 0, ". Fixed values provided: ", ".")
        )
      },
      if (pfvalues && ilfv > 0) paste0("\n    ", paste0(ifvalues, collapse = ", ")),
      if (pflags) {
        paste0(
          "\n  - length(fixed.lags) = ", ilfl,
          ifelse(ilfl > 0, ". Fixed lags provided: ", ".")
        )
      },
      if (pflags && ilfl > 0) paste0("\n    ", paste0(iflags, collapse = ", ")),
      "\n\n Please check if all fixed values/lags and",
      "\n all non-fixed values/lags were correctly informed.",
      if (is.beta) "\n Also check if the regressors have the correct dimension."
    )
  }

  # check inputs
  coefs.null <- is.null(coefs)
  lags.null <- is.null(lags)
  fvalues.null <- is.null(fvalues)
  flags.null <- is.null(flags)

  # SPECIAL CASE:
  # CASE 1: all variables are NULL
  #   Set all parameters as fixed and equal to zero.
  if (coefs.null && lags.null && fvalues.null && flags.null) {
    return(.set.fit(
      nop = npar, fvl = NULL, flg = NULL, nf = npar,
      cf = NULL, lg = NULL, pname = parname
    ))
  }

  lc <- length(coefs)
  ll <- length(lags)
  lfv <- length(fvalues)
  lfl <- length(flags)

  if (npar > 0) {
    # set number of fixed and non-fixed values
    nfit <- max(lc, ll)
    nfix <- max(lfv, lfl)
    if (nfit == npar && lags.null) lags <- 1:npar
    if (nfix == npar && flags.null) flags <- 1:npar
  }

  # Basic checks:
  # lags and fixed lags cannot have any intersection
  if (any(lags %in% flags)) {
    .stop.with.message(
      .input.error(
        msg = "lags and fixed.lags have non-empty intersection. ",
        plags = TRUE, pflags = TRUE, ilags = lags, ill = ll,
        iflags = flags, ilfl = lfl
      )
    )
  }

  # setting some default values
  # lags/flags missing
  if (npar == 1) {
    if (lags.null && !coefs.null) {
      lags <- 1
      ll <- 1
    }
    if (flags.null && !fvalues.null) {
      flags <- 1
      lfl <- 1
    }
  } else {
    # if lags are not provided, they must complement fixed lags
    if (lags.null && !flags.null && lfl < npar) {
      lags <- c(1:npar)[-flags]
      ll <- npar - lfl
      lags.null <- FALSE
    }
    # if flags are not provided, they must complement lags
    if (!lags.null && flags.null && ll < npar) {
      flags <- c(1:npar)[-lags]
      lfl <- npar - ll
      flags.null <- FALSE
    }
  }
  # coefs/fvalues missing
  if (coefs.null && !lags.null) {
    coefs <- rep(0, ll)
    lc <- ll
    coefs.null <- FALSE
  }
  if (fvalues.null && !flags.null) {
    fvalues <- rep(0, lfl)
    lfv <- lfl
    fvalues.null <- FALSE
  }

  # set number of fixed and non-fixed values
  nfit <- max(lc, ll)
  nfix <- max(lfv, lfl)

  # Basic check: size of the vectors
  if (nfit + nfix != npar) {
    msg <- "values provided are not compatible. "
    if (ll + lfl != npar) {
      msg <- paste0(
        msg, "\n  - unable to decide which lags must be fixed. "
      )
    }
    if (lc + lfv != npar) {
      ppname <- switch(parname,
        "beta" = "\n    'nreg' (the number of regressors).",
        "  `npar`. "
      )
      msg <- paste0(
        msg, "\n  - 'coefs' and 'fixed.values' size do not match",
        ppname
      )
    }
    .stop.with.message(
      .input.error(msg,
        pnpar = TRUE, plags = TRUE, pflags = TRUE,
        pcoefs = TRUE, pfvalues = TRUE, inpar = npar,
        ilags = lags, ill = ll, iflags = flags, ilfl = lfl,
        icoefs = coefs, ilc = lc, ifvalues = fvalues, ilfv = lfv
      )
    )
  }

  # Basic check: coefs + fvalues and lags and/or flags
  if (!coefs.null && !fvalues.null && lags.null && flags.null) {
    .stop.with.message(
      .input.error(
        paste0(
          "`lags` and `fixed.lags` are missing",
          "\n  - unable to decide which lags must be fixed"
        ),
        pcoefs = TRUE, pfvalues = TRUE, icoefs = coefs, ilc = lc,
        ifvalues = fvalues, ilfv = lfv
      )
    )
  }

  # if non-fixed values and lags are provided, they must have the same size
  if ((!coefs.null && !lags.null) && (lc != ll)) {
    .stop.with.message(
      .input.error("'coefs' and 'lags' are not compatible. ",
        plags = TRUE, pcoefs = TRUE, icoefs = coefs, ilc = lc,
        ilags = lags, ill = ll
      )
    )
  }

  # if fixed values and flags are provided, they must have the same size
  if ((!fvalues.null && !flags.null) && (lfv != lfl)) {
    .stop.with.message(
      .input.error("'fixed.values' and 'fixed.lags' are not compatible. ",
        pfvalues = TRUE, pflags = TRUE, ifvalues = fvalues, ilfv = lfv,
        iflags = flags, ilfl = lfl
      )
    )
  }

  # SPECIAL CASES:
  # CASE 2: all variables are fixed
  if (nfix == npar) {
    return(.set.fit(
      nop = npar, fvl = fvalues, flg = NULL, nf = npar,
      cf = NULL, lg = NULL, pname = parname
    ))
  }
  # CASE 3: all variables are non-fixed
  if (nfit == npar) {
    return(.set.fit(
      nop = npar, fvl = 0, flg = 0, nf = 0, cf = coefs, lg = lags, pname = parname
    ))
  }

  # fixed values
  if (is.null(fvalues)) fvalues <- rep(0, lfl)
  return(.set.fit(
    nop = npar, fvl = fvalues, flg = flags, nf = lfl, cf = coefs,
    lg = lags, pname = parname
  ))
}

#' @title Convert coefficients for a specific model part
#'
#' @description Internal function to initialize the variables with fixed
#'   values and fixed lags for a specific part of the model.
#'
#' @param model A character string specifying the model name.
#' @param coefs A list of starting coefficients.
#' @param lags A list of lags to be estimated.
#' @param fixed.values A list of fixed values for the coefficients.
#' @param fixed.lags A list of fixed lags.
#' @param order A named numeric vector or list with the number of parameters.
#' @param part An integer or character indicating the model part.
#'
#' @return A list containing the converted coefficients and their names.
#' @keywords internal
#' @noRd
.convert.coefs.part <- function(model, coefs, lags, fixed.values,
                                fixed.lags, order, part) {
  out <- c()   # list with all parameters
  par <- NULL  # parameter values
  nm <- NULL   # parameter names

  # get the name of the coefficients for the current model
  cf.names <- .names.coefs(type = model)

  # get the number of parameters in the model
  # 1 for scalar
  # p, q, nreg, ... for vectors
  order[["scalar"]] <- 1
  npar <- setNames(
    unname(order[.btsr.pars[cf.names, "degree"]]),
    cf.names
  )

  # create the entry for each coefficient with
  # information to pass to FORTRAN
  for (i in 1:length(cf.names)) {
    key <- cf.names[i]
    out[[key]] <- .convert.coefs.each(
      parname = key, fvalues = fixed.values[[key]],
      flags = fixed.lags[[key]], coefs = coefs[[key]],
      lags = lags[[key]], npar = npar[i], part = part
    )
    par <- c(par, out[[key]]$coefs)
    nm <- c(nm, out[[key]]$coefsname)
  }

  # add the name to the vector of parameters
  if (!is.null(par)) names(par) <- nm
  out$coefs <- par
  out$coefsnames <- nm

  # for chaotic models remove (1) from the name of theta
  # Guarded against an empty (NULL) part: `out$coefsnames` is NULL
  # whenever this part has no free coefficients (e.g. when "nu" is
  # fixed via `fixed.values`), avoiding turning `out$coefs` into a
  # character vector downstream.
  if (model %in% .current.models("chaotic") && !is.null(out$coefsnames)) {
    out$coefsnames[out$coefsnames == "theta(1)"] <- "theta"
    names(out$coefs) <- out$coefsnames
  }
  return(out)
}

#' @title Convert all coefficients for FORTRAN
#'
#' @description Internal function to initialize variables with fixed values
#'   and fixed lags to pass to FORTRAN. It merges the information from
#'   part 1 and part 2 of the model.
#'
#' @param model A character string specifying the model name.
#' @param coefs A list containing the starting coefficients.
#' @param lags A list containing the lags to be estimated.
#' @param fixed.values A list containing the fixed values.
#' @param fixed.lags A list containing the fixed lags.
#' @param order A matrix or data frame with the number of parameters.
#' @param is.sim Logical; if `TRUE`, only coefficients are required.
#'
#' @return A list containing the merged and formatted coefficients, fixed
#'   values, and flags to be passed to FORTRAN.
#' @keywords internal
#' @noRd
.convert.coefs <- function(model, coefs, lags, fixed.values, fixed.lags,
                           order, is.sim = FALSE) {
  # for simulation, only coefs are required. Ignore all other
  # for extraction and fitting a model, make a full conversion.

  if (is.sim) {
    # updating the coefficients values
    temp <- .need.update(model)
    return(.convert.coefs.sim(
      coefs = coefs, keys = temp$need.update, npars = order,
      npar.key = temp$npar.key, scalar = temp$scalar
    ))
  }

  # - extraction or fitting -
  # Converting each part to FORTRAN format
  parts <- c()
  nparts <- length(.parts)
  MODEL <- ifelse(model %in% .current.models("chaotic"), "BARC", "arfima")
  for (i in 1:nparts) {
    key <- .parts[i]
    parts[[key]] <- .convert.coefs.part(
      model = MODEL,
      coefs = coefs[[key]],
      lags = lags[[key]],
      fixed.values = fixed.values[[key]],
      fixed.lags = fixed.lags[[key]],
      order = order[i, ], part = i
    )
  }
  out <- list(npar = c(length(parts$part1$coefs), length(parts$part2$coefs)))

  # check if part 2 is ok
  onlymu <- .get.base.model(model) %in% .current.models("nonu")
  if (!onlymu && out$npar[2] == 0) {
    if (is.null(fixed.values$part2)) {
      msg <- ifelse(endsWith(model, "V"), " Parameters in part 2 are ", " 'nu' is ")
      .stop.with.message(paste0(msg, "missing with no default"))
    }
  }

  # for compatibility with previous versions
  if (!endsWith(model, "V")) {
    if (out$npar[2] > 1) {
      .stop.with.message(
        paste0(
          " Unknown parameters in part 2",
          "\n For model ", model, " part 2 must include only 'alpha'"
        )
      )
    }
    if (out$npar[2] == 1) parts$part2$coefsnames <- "nu"
  }

  if (model %in% .current.models("iid")) {
    if (out$npar[1] > 1) {
      .stop.with.message(
        paste0(
          " Unknown parameters in part 1",
          "\n For model ", model, "(iid sample) part 1 must include only `alpha`"
        )
      )
    }
  }

  if (endsWith(model, "V")) {
    for (i in 1:nparts) {
      if (out$npar[i] > 0) {
        key <- .parts[i]
        parts[[key]]$coefsnames <- paste0("P", i, ": ", parts[[key]]$coefsnames)
      }
    }
  }

  out$coefs <- NULL
  out$coefsnames <- NULL
  for (i in 1:nparts) {
    key <- .parts[i]
    out$coefs <- c(out$coefs, parts[[key]]$coefs)
    out$coefsnames <- c(out$coefsnames, parts[[key]]$coefsnames)
  }
  if (!is.null(out$coefs)) names(out$coefs) <- out$coefsnames
  cf.names <- .names.coefs(MODEL)

  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # helper function.
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Merges the outputs from part 1 and part 2 for each parameter
  .merge.coefs <- function(part1, part2) {
    out <- c()

    # number of fixed parameters
    out$nfix <- c(part1$nfix, part2$nfix)
    nfix <- c(max(1, out$nfix[1]), max(1, out$nfix[2]))

    # fixed lags
    out$flags <- matrix(0L, nrow = 2, ncol = max(nfix))
    out$flags[1, 1:nfix[1]] <- part1$flags
    out$flags[2, 1:nfix[2]] <- part2$flags

    # fixed values
    out$fvalues <- matrix(0, nrow = 2, ncol = max(nfix))
    out$fvalues[1, 1:nfix[1]] <- part1$fvalues
    out$fvalues[2, 1:nfix[2]] <- part2$fvalues

    return(out)
  }

  out$nfix <- NULL
  for (key in cf.names) {
    out[[key]] <- .merge.coefs(parts$part1[[key]], parts$part2[[key]])
    out$nfix <- cbind(out$nfix, out[[key]]$nfix)
  }
  colnames(out$nfix) <- cf.names

  return(out)
}

#' @title Convert bounds for a single parameter
#'
#' @description Internal function to check and format the lower and
#'   upper bounds for a single parameter into the integer codes
#'   required by the FORTRAN subroutines (0 = no bounds, 1 = lower
#'   only, 2 = both, 3 = upper only).
#'
#' @param npar An integer specifying the number of parameters.
#' @param lower A numeric vector of lower bounds.
#' @param upper A numeric vector of upper bounds.
#' @param parname A character with the parameter name
#'
#' @return A list containing `nbd` (bound codes), `lower`, and `upper`.
#' @keywords internal
#' @noRd
.convert.bounds.each <- function(npar, lower, upper, parname) {
  out <- c()

  if (is.null(lower)) {
    lower <- rep(-Inf, npar)
  } else if (length(lower) != npar) {
    .stop.with.message(
      paste0("the length of `lower` does not match the size of",
             "the coefficients vector `", parname, "`")
      )
  }
  if (is.null(upper)) {
    upper <- rep(Inf, npar)
  } else if (length(upper) != npar) {
    .stop.with.message(
      paste0("the length of `upper` does not match the size of",
             "the coefficients vector `", parname, "`")
    )
  }

  out$nbd <- rep(0L, npar)
  out$lower <- lower
  out$upper <- upper

  w1 <- (lower > -Inf) & (upper == Inf)
  w2 <- (lower > -Inf) & (upper < Inf)
  w3 <- (lower == -Inf) & (upper < Inf)

  # lower bound only
  if (sum(w1) > 0) out$nbd[w1] <- 1L

  # upper and lower bound
  if (sum(w2) > 0) out$nbd[w2] <- 2L

  # upper bound only
  if (sum(w3) > 0) out$nbd[w3] <- 3L

  invisible(out)
}

#' @title Convert bounds for a specific model part
#'
#' @description Internal function to format the bounds for all
#'   parameters within a specific part of the model.
#'
#' @param model A character string specifying the model name.
#' @param nfix A numeric vector containing the number of fixed values.
#' @param lower A list of lower bounds for the parameters.
#' @param upper A list of upper bounds for the parameters.
#' @param order A named numeric vector or list with parameter orders.
#'
#' @return A list containing formatted `lower`, `upper`, and `nbd`.
#' @keywords internal
#' @noRd
#' @importFrom stats setNames
.convert.bounds.part <- function(model, nfix, lower, upper, order) {
  #  setting the bounds
  lwr <- NULL  # lower bounds
  upr <- NULL  # upper bounds
  nbd <- NULL  # parameter name

  # d - not implemented for BARC models
    # get the name of the coefficients for the current model
  cf.names <- .names.coefs(type = model)

  # get the number of parameters
  # 1 for scalar
  # p, q, nreg, ... for vectors
  order[["scalar"]] <- 1
  nfix.comp <- setNames(
    unname(order[.btsr.pars[, "degree"]]),
    .btsr.pars[, "name"]
  )

  # find the names for the current model
  keys <- .names.coefs(type = model)
  pnames <- NULL

  # set bounds (if any)
  for (key in keys) {
    npar <- nfix.comp[key] - nfix[key]
    if (npar > 0) {
      cb <- .convert.bounds.each(
        npar = npar, lower = lower[[key]], upper = upper[[key]], parname = key
      )
      name <- key
      if (length(cb$lower) > 1) {
        name <- paste0(key, seq_along(cb$lower))
      }
      lwr <- c(lwr, setNames(cb$lower, name))
      upr <- c(upr, setNames(cb$upper, name))
      nbd <- c(nbd, setNames(cb$nbd, name))
    }
  }

  return(list(lower = lwr, upper = upr, nbd = nbd))
}

#' @title Convert all bounds for FORTRAN
#'
#' @description Internal function to prepare and format the lower and
#'   upper bounds for all parameters in both parts of the model to
#'   pass to the FORTRAN subroutines.
#'
#' @param model A character string specifying the model name.
#' @param nfix A matrix or data frame with the number of fixed values.
#' @param lower A list of lower bounds for the coefficients.
#' @param upper A list of upper bounds for the coefficients.
#' @param order A matrix or data frame with the number of parameters.
#' @param map An integer specifying the map parameter for BARC models.
#'
#' @return A list containing the complete `lower`, `upper`, and `nbd`.
#' @keywords internal
#' @noRd
.convert.bounds <- function(model, nfix, lower, upper, order, map) {
  # in case the lower and upper limits for nu are missing, use
  # default values for nu (merge with user provided values)
  lower <- .check.coefs.defaults(
    model = model, object = lower, type = "lower bounds"
  )
  upper <- .check.coefs.defaults(
    model = model, object = upper, type = "upper bounds"
  )
  if (!endsWith(model, "V")) {
    if (is.null(lower$part2$alpha)) lower$part2$alpha <- 0
    if (is.null(upper$part2$alpha)) upper$part2$alpha <- Inf
  }

  if (model %in% .current.models("chaotic")) {
    # fix the lower and upper values for u0 (if needed)
    lower$part1$u0 <- max(0, lower$part1$u0)
    upper$part1$u0 <- min(1, upper$part1$u0)
    if (lower$part1$u0 > upper$part1$u0) {
      .stop.with.message("Parameter u0: \n  - lower limit > upper limit")
    }

    # fix the lower and upper values for theta (if needed)
    lu.theta <- NULL
    if (order[1, "q"] > 0) {
      lu.theta <- .check.lu.theta(
        map = map, lower = lower$part1$theta, upper = upper$part1$theta
      )
    }
    lower$part1$theta <- lu.theta$lower
    upper$part1$theta <- lu.theta$upper
  }

  #  setting the bounds
  out <- list()
  for (i in 1:length(.parts)) {
   if(!(model %in% .current.models("chaotic")) && nfix[i, "lambda"] == 0){
    lower[[.parts[i]]]$lambda <- max(0, lower[[.parts[i]]]$lambda)
   }
    temp <- .convert.bounds.part(
      model = model,
      nfix = nfix[i, ], order = order[i, ],
      lower = lower[[.parts[i]]], upper = upper[[.parts[i]]]
    )
    out$lower <- c(out$lower, temp$lower)
    out$upper <- c(out$upper, temp$upper)
    out$nbd <- c(out$nbd, temp$nbd)
  }
  out$nbd <- as.integer(out$nbd)
  names(out$nbd) <- names(out$lower)

  return(out)
}

#' @title Convert link function names to integer codes
#'
#' @description Internal function to check if the provided link names
#'   are valid and convert them to the corresponding integer codes
#'   required by the FORTRAN subroutines.
#'
#' @param link A character string or vector of link names.
#'
#' @return A named integer vector of link codes.
#' @keywords internal
#' @noRd
.convert.link <- function(link) {
  lk <- .get.link.info(link, only.code = TRUE)$code
  if (any(is.na(lk))) {
    .stop.with.message(
      paste0(
        " Invalid link(s) passed to the function:",
        "\n  - ", paste0("'", link[is.na(lk)], "'", collapse = ", "),
        "\n Valid links are:",
        "\n  - ", paste0(.valid.links("names"), collapse = ", ")
      )
    )
  }
  return(structure(as.integer(lk), names = names(link)))
}
