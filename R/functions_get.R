#***********************************************************************
# Version 1.0.0:
#  - added this function
#***********************************************************************
#' @title
#' Retrieve Default Arguments for BTSR Package Functions
#'
#' @description
#' Extracts and displays the default argument values for any function in the
#' BTSR package, including both exported and non-exported functions.
#'
#' @param fun Character string specifying the function name to examine
#'   (case-sensitive).
#'
#' @return Invisibly returns a data frame with two columns:
#' \itemize{
#'   \item \code{Argument}: Name of the function parameter
#'   \item \code{Default}: Default value or `"(no default)"` string if no
#'   default exists
#' }
#'   The function primarily prints a formatted table of the results to the
#'   console.
#'
#' @examples
#' \dontrun{
#' # View defaults for BTSR.fit function
#' get.defaults("BARFIMA.fit")
#'
#' # Capture the results for later use
#' defaults <- get.defaults("BARFIMA.fit")
#' }
#'
#' @export
#' @importFrom utils getFromNamespace
get.defaults <- function(fun) {
  # Access the BTSR package namespace directly.
  # This lets us retrieve internal/non-exported functions too.
  ns <- getNamespace("BTSR")
  f <- try(get(fun, envir = ns), silent = TRUE)

  # Try to get the function object whose name is stored in `fun`
  # Example: fun = "BARFIMA.fit"
  if (inherits(f, "try-error")) {
    stop(fun, " is not a function in the BTSR package")
  }
  if (!is.function(f)) {
    stop(fun, " is not a function")
  }

  # Extract formal arguments and defaults
  # Returns a pairlist like formals(lm)
  args <- formals(f)

  # Detect whether this is one of the main methods:
  # *.sim, *.extract, *.fit
  check <- c(
    endsWith(fun, ".sim"),
    endsWith(fun, ".extract"),
    endsWith(fun, ".fit")
  )

  # If it is one of those methods AND not a chaotic model AND not btsr generic,
  # we may want to inherit defaults from BARFIMA equivalent.
  is.chaotic.fun <- any(startsWith(fun, .current.models("chaotic")))
  if (any(check) & !is.chaotic.fun & !startsWith(fun, "btsr")) {
    # Detect V versions: *V.sim, *V.extract, *V.fit
    check2 <- c(
      endsWith(fun, "V.sim"),
      endsWith(fun, "V.extract"),
      endsWith(fun, "V.fit")
    )

    # Logic:
    # If current function is not BARFIMA itself, OR it is BARFIMAV variant, then
    # use BARFIMA counterpart as reference template.
    if (!startsWith(fun, "BARFIMA") || any(check2)) {
      # Which suffix matched? (1=sim, 2=extract, 3=fit)
      w <- which(check)

      # Build BARFIMA equivalent function name
      # Example: GARTFIMA.fit -> BARFIMA.fit
      f2 <- paste0("BARFIMA", c(".sim", ".extract", ".fit")[w])

      # Retrieve template function
      f2 <- get(f2, envir = ns)

      # Get template formals
      args2 <- formals(f2)

      # Replace matching arguments with current function defaults
      # Keeps BARFIMA argument order/structure
      args2[names(args)] <- args
      args <- args2

      # For sim/extract remove "..."
      if (w %in% c(1, 2)) args <- args[names(args) != "..."]
    }
  }

  # Helper to convert each default value into readable text
  format_default <- function(x) {
    # Empty symbol means no default supplied
    if (is.name(x) && as.character(x) == "") {
      return("(no default)")
    }

    # Special formatting for list defaults
    if (is.list(x)) {
      # Empty list
      if (length(x) == 0) {
        return("list()")
      }

      # Format each list element
      elements <- character(length(x))
      for (i in seq_along(x)) {
        # Keep names if present
        nm <- if (is.null(names(x))) "" else paste0(names(x)[i], " = ")

        # Avoid recursive ugly printing for nested lists
        val <- if (is.list(x[[i]])) "(list)" else deparse(x[[i]])
        elements[i] <- paste0(nm, val)
      }
      return(paste0("list(", paste(elements, collapse = ", "), ")"))
    }

    # Default formatting for scalars/calls/expressions
    txt <- paste(deparse(x), collapse = " ")

    # Compress multiple spaces
    gsub("\\s+", " ", txt)
  }

  # Build table object returned invisibly
  arg_table <- data.frame(
    Argument = names(args),
    Default = sapply(args, format_default),
    stringsAsFactors = FALSE
  )

  # Calculate column widths
  # Compute width of first column dynamically
  # Width of second header label only
  arg_width <- max(nchar("Argument"), nchar(arg_table$Argument))
  def_width <- nchar("Default")

  # Print header with optimized underline length
  cat("\n")
  cat(format("Argument", width = arg_width), " ", "Default\n")

  # Underline separator
  cat(rep("-", arg_width), "  ", rep("-", def_width + 2), "\n", sep = "")

  # Print each argument
  for (i in seq_len(nrow(arg_table))) {
    arg <- format(arg_table$Argument[i], width = arg_width)
    def <- arg_table$Default[i]

    # Simple empty list case
    if (def == "list()") {
      cat(arg, " : list()\n", sep = "")
      next
    }

    # Multi-element list printed vertically
    if (grepl("^list\\(", def)) {
      elements <- strsplit(sub("^list\\((.*)\\)$", "\\1", def), ", ")[[1]]

      if (length(elements) == 1) {
        cat(arg, " : list(", elements[1], ")\n", sep = "")
      } else {
        # First line
        cat(arg, " : list(", elements[1], ",\n", sep = "")
        # Middle lines
        for (j in 2:(length(elements) - 1)) {
          cat(rep(" ", arg_width), "        ", elements[j], ",\n", sep = "")
        }
        # Last line
        cat(rep(" ", arg_width), "        ", elements[length(elements)], ")\n", sep = "")
      }
    } else {
      # Wrap long defaults to fit console width
      def_lines <- strwrap(def,
        width = getOption("width") - arg_width - 3,
        indent = 0, exdent = 0
      )

      # First line
      cat(arg, " : ", def_lines[1], "\n", sep = "")
      # Continuation lines
      if (length(def_lines) > 1) {
        for (line in def_lines[-1]) {
          cat(rep(" ", arg_width), " : ", line, "\n", sep = "")
        }
      }
    }
  }

  # Return data.frame invisibly
  invisible(arg_table)
}

#***********************************************************************
# Version 1.0.0:
#  - merged functions that process sim and fit outputs
#
# Version 1.1.0:
#  - added the tempered parameter
#***********************************************************************
#' @title Process and format FORTRAN output
#'
#' @description Internal function to process the raw output list returned by
#'   the FORTRAN subroutines. For simulations, it removes the burn-in period.
#'   For fitted models, it assigns the appropriate S3 classes, handles
#'   convergence errors, extracts residuals, formats the forecasts, and
#'   structures the log-likelihood, score, and information matrices.
#'
#' @param model A character string specifying the model name.
#' @param obj A list containing the raw output from the FORTRAN subroutine.
#' @param type A character string indicating the execution type, either
#'   `"sim"` for simulation or `"fit"` for model fitting.
#' @param configs A list of configurations used during the execution.
#' @param debug Logical; if `TRUE`, appends the raw FORTRAN output to the
#'   final returned object for debugging purposes.
#'
#' @return A structured list containing the processed model output.
#' @keywords internal
#' @noRd
.get.model.output <- function(model, obj, type, configs, debug) {
  # Flags for object type
  is.sim <- type == "sim" # simulation output
  is.fit <- type == "fit" # fitted model output
  is.barc <- model %in% .current.models("chaotic") # any chaotic model

  # Update selected configuration values using values returned by Fortran
  # lconfig = link configs
  # order   = model orders (not used for BARC)
  nm <- c("lconfig")
  if (!is.barc) nm <- c("order", nm)
  configs[nm] <- obj[nm]

  # Detect convergence / runtime problems from Fortran
  # For simulation/extract:
  #   conv > 0 means error
  # For fit:
  #   conv > 2 means error
  # If fit code = 1, object may still be usable.
  if ((!is.fit && obj$conv > 0) || (is.fit && obj$conv > 2)) {
    obj$model <- model

    # Translate numeric code to readable message
    obj$message <- .code.to.message(
      code = obj$conv, method = configs$control$method
    )

    # if type = "fit" and code = 1, do not break the code
    # Mark object as try-error but still return it
    class(obj) <- c("try-error", class(obj))
    return(invisible(obj))
  }

  # Define start and end for each time series based on the type of object
  # Simulations may include burn-in period
  ini <- ifelse(is.sim, configs$burn + 1, 1)
  end <- ifelse(is.sim, configs$burn + configs$n, configs$n)

  # Main observed/generated series
  yt <- obj$ts[ini:end, "yt"]

  # Fast return for simulation when complete = FALSE
  # Only return simulated series instead of full object
  if (is.sim && !configs$complete) {
    class(yt) <- c(class(yt), tolower(.get.base.model(model)))
    return(invisible(yt))
  }

  # Initialize output object
  out <- list(model = model)

  # Optional debug mode:
  # append raw Fortran output before returning
  debug <- ifelse(is.null(debug), FALSE, debug)
  if (debug) {
    on.exit(
      {
        out$out.Fortran <- obj
        return(out)
      },
      add = TRUE
    )
  }

  # Add model class
  class(out) <- c(class(out), tolower(.get.base.model(model)))

  # Extra classes for fitted objects
  if (is.fit) {
    class(out) <- c(class(out), "btsr")

    # Determine whether d is active/fixed
    if (is.barc) {
      d <- FALSE
      tempered <- FALSE
    } else {
      d <- !(configs$d$nfix == 1 & configs$d$fvalues == 0)
      tempered <- !(configs$lambda$nfix == 1 & configs$lambda$fvalues == 0)
    }

    # Save call-like structure used for print methods
    out$call <- .print.call(
      model = model,
      p = configs$order[, "p"],
      q = configs$order[, "q"],
      d = d,
      tempered = tempered,
      nreg = configs$order[, "nreg"]
    )
    out$n <- configs$n
  }

  if (is.sim || is.fit) out$yt <- yt

  if (is.sim && is.barc) {
    out$u0 <- ifelse(configs$burn == 0, obj$u0, obj$ts[configs$burn + 1, "Tt"])
  }

  nm <- .get.output.names(model = model)
  if (is.fit) {
    # g11(y) and g12(y)
    l1 <- c(obj$link["g11"], obj$lconfig["g11", ])
    l2 <- c(obj$link["g12"], obj$lconfig["g12", ])
    if (identical(unname(l1), unname(l2))) {
      nms <- "g11yt"
    } else {
      nms <- c("g11yt", "g12yt")
    }
    out$gyt <- obj$ts[, nms]

    # regressors
    if (sum(obj$order[, "nreg"] > 0)) {
      if (length(nm$xreg) == 1) {
        out$xreg <- obj$xreg1
      } else {
        w <- obj$order[, "nreg"] > 0
        out$xreg[.parts[w]] <- as.list(obj[nm$xreg[w]])
      }
    } else {
      configs$xreg <- NULL
    }

    out$control <- configs$control

    #  Convergence
    out$convergence <- obj$conv
    out$message <- .code.to.message(code = obj$conv, method = configs$control$method)
    out$counts <- obj$neval

    if (sum(configs$npar) > 0) {
      #  Coefficients: starting values
      out$start <- configs$coefs

      #  Coefficients: final values
      out$coefficients <- obj$coefs
    }
  }

  if (!is.sim) {
    # g21(g(nu)) and g22(g(nu))
    l1 <- c(obj$link["g21"], obj$lconfig["g21", ])
    l2 <- c(obj$link["g22"], obj$lconfig["g22", ])
    if (!identical(unname(l1), unname(l2))) {
      out$g22varthetat <- obj$ts[, "g22varthetat"]
    }
  }

  if (is.fit) {
    # returns a matrix with the time series
    out$fitted.values <- obj$ts[, nm$fitted]
  } else {
    # returns an entry for each time series
    out[nm$fitted] <- as.list(as.data.frame(obj$ts[ini:end, nm$fitted]))
  }
  out$etat <- obj$ts[ini:end, nm$eta]

  # error term
  out$error <- obj$ts[ini:end, nm$error]

  if (is.sim) {
    return(out)
  }

  if (is.fit) {
    # residuals
    if (obj$link["g13"] == 1) {
      out$residuals <- obj$ts[ini:end, "yt"] - obj$ts[ini:end, "mut"]
    } else {
      out$residuals <- obj$ts[ini:end, "error1"]
    }
  }

  # forecast
  if (obj$length[2] > 0) {
    out$forecast <- obj$forecast[, nm$forecast]
    if (sum(obj$order[, "nreg"] > 0)) {
      if (length(nm$xnew) == 1) {
        out$xnew <- obj$xnew1
      } else {
        w <- obj$order[, "nreg"] > 0
        out$xnew[.parts[w]] <- as.list(obj[nm$xnew[w]])
      }
    }
  }

  #  likelihood, information matrix and extra arguments
  out$sll <- NULL
  out$score <- NULL
  out$info.Matrix <- NULL
  if (obj$extras["llk"] == 1) out$sll <- obj$sll
  if (obj$extras["sco"] == 1) {
    out$score <- obj$U
    names(out$score) <- configs$coefsnames
  }
  if (obj$extras["info"] == 1) {
    out$info.Matrix <- as.matrix(obj$K)
    colnames(out$info.Matrix) <- configs$coefsnames
    rownames(out$info.Matrix) <- configs$coefsnames
  }
  if (obj$extras["extra"] == 1) {
    out[c("D", "T", "E", "h")] <- obj[c("D", "T", "E", "h")]
  }

  if (is.fit) {
    # information for printing summary
    out$link <- cbind(
      link = obj$link,
      ctt = obj$lconfig[, "ctt"],
      power = obj$lconfig[, "power"]
    )

    #  Extra information for prediction
    nms <- names(out)
    nmsc <- names(configs)
    nmse <- !(nmsc %in% nms)
    out$configs[nmsc[nmse]] <- configs[nmse]
    names(out)[names(out) == "yt"] <- "series"
  }

  return(out)
}

#' @title Extract configurations for prediction
#'
#' @description Internal function to extract and update the necessary
#'   arguments from a fitted model object to pass to the FORTRAN
#'   prediction subroutines.
#'
#' @param obj A list representing the fitted model object, containing
#'   configurations and time series data.
#' @param newdata A data frame or matrix containing new regressor data
#'   for out-of-sample prediction.
#' @param nnew An integer specifying the number of out-of-sample steps.
#'
#' @return An updated list with formatted variables and flags for FORTRAN.
#' @keywords internal
#' @noRd
.get.predict.configs <- function(obj, newdata, nnew) {
  # Update the object to get the variables to pass to FORTRAN
  nms <- names(obj)
  nms <- nms[nms != "configs"]
  temp <- obj$configs
  obj <- obj[nms]
  obj[names(temp)] <- temp

  is.barc <- obj$model %in% .current.models("chaotic")

  # update gy
  if (!is.matrix(obj$gyt)) {
    obj$gyt <- cbind(g11yt = obj$gyt, g12yt = obj$gyt)
  }

  if (!is.barc) {
    # update eta
    if (!is.matrix(obj$etat)) {
      obj$etat <- cbind(
        eta1t = obj$etat,
        eta2t = numeric(obj$n)
      )
    }

    # update fitted.values
    if (!is.matrix(obj$fitted.values)) {
      obj$fitted.values <- cbind(
        mut = obj$fitted.values,
        nut = numeric(obj$n),
        varthetat = numeric(obj$n)
      )
    }

    # update g(gnu)
    if (is.null(obj$g22varthetat)) {
      obj$g22varthetat <- obj$etat[, "eta2t"]
    }

    # error
    if (!is.matrix(obj$error)) {
      obj$error <- cbind(error1 = obj$error, error2 = numeric(obj$n))
    }
  }

  # convert nnew, if necessary
  temp <- .convert.xreg(
    model = obj$model, xreg = obj$xreg, xnew = newdata,
    n = obj$n, nnew = nnew, skip.forecast = FALSE
  )
  obj[c("nnew", "xreg", "xnew")] <- temp[c("nnew", "xreg", "xnew")]
  obj[c("llk", "sco", "info", "extra")] <- 0L
  names(obj)[names(obj) == "coefficients"] <- "coefs"

  return(obj)
}

#***********************************************************************
# Version 1.0.0:
#  - merged the functions that process sim and fit outputs
#***********************************************************************
#' @title Prepare model configurations for FORTRAN
#'
#' @description Internal function that acts as the main data preparation
#'   engine before calling FORTRAN. It orchestrates several steps, including
#'   retrieving model defaults, validating distribution parameters, checking
#'   the observed time series, formatting regressors, processing link
#'   functions, and computing starting values and parameter bounds.
#'
#' @param model A character string specifying the model name.
#' @param mc A list containing user-provided arguments and configurations.
#' @param type A character string indicating the execution type, either
#'   `"sim"` for simulation or `"fit"` for model fitting.
#'
#' @return A list containing the validated and formatted configurations.
#' @keywords internal
#' @noRd
#' @importFrom stats setNames
.get.model.configs <- function(model, mc, type) {
  is.sim <- type == "sim"
  is.fit <- type == "fit"
  is.barc <- model %in% .current.models("chaotic")

  # Get default values and codes to pass to FORTRAN
  #  - model code,
  #  - distribution parameters and limits (need update)
  #  - limits and constants for the links (need updae)
  out <- .get.model.settings(model = model)

  # extracts the arguments from the object constructed from "..."
  args <- .get.arguments(type = type)
  pdist <- .build.list(mc = mc, args = args$pdist)
  series <- .build.list(mc = mc, args = args$series)
  order.configs <- .build.list(mc = mc, args = args$order.configs)
  data.start <- .build.list(mc = mc, args = args$data.start)
  link.configs <- .build.list(mc = mc, args = args$link.configs)
  coefs.configs <- .build.list(mc = mc, args = args$coefs.configs)
  if (!is.sim) {
    extra.configs <- .build.list(mc = mc, args = args$extra.configs)
    control <- mc$control
  }

  # Updating the distribution related parameters
  out$pdist <- .check.dist.parameters(
    model = out$model, p.names = out$p.names,
    pdist = out$pdist, param.list = pdist
  )

  # update default map value for BARC models
  if (is.barc) {
    if (!is.null(mc$map)) out$map <- mc$map
    order.configs$q <- .barc.maps$r[.barc.maps$map == out$map]
  }

  # Process the observed time series (yt) and its configurations.
  # For fitting, this validates the data range against the theoretical
  # support of the chosen distribution and checks for missing values.
  if (is.sim) {
    # - final sample size and burn-in (must be integer)
    out$n <- ifelse(is.null(series$n), 1L, as.integer(series$n))
    out$burn <- ifelse(is.null(series$burn), 0L, as.integer(series$burn))
  } else {
    # - check if yt is provided
    if (is.null(series$yt)) .stop.with.message(" yt is missing! ")
    out$n <- length(series$yt)
    out$burn <- 0L

    # - checking if the data has NA's or any out-of-range value
    data.ok <- .check.data(
      yt = series$yt, openIC = c(TRUE, TRUE),
      lower = out$pdist[["y.lower"]], upper = out$pdist[["y.upper"]]
    )
  }
  N <- out$n + out$burn

  # Regressors.
  #  for simulation:
  #    - forecast is not required
  #    - xnew is not required
  #  for extract and fit:
  #    - xnew is needed by the FORTRAN subroutine
  #    - skip.forecast must be set as FALSE
  skip.forecast <- is.sim
  temp <- .convert.xreg(
    model = model, n = N, nnew = series$nnew,
    xreg = series$xreg, xnew = series$xnew,
    skip.forecast = skip.forecast
  )
  out[c("nnew", "xreg", "xnew")] <- temp[c("nnew", "xreg", "xnew")]
  order.configs$nreg <- temp$nreg

  # Parameters configuration
  ignore.coef <- FALSE

  if (is.fit) {
    # - check if starting values must be ignored
    if (is.null(coefs.configs$ignore.start)) {
      coefs.configs$ignore.start <- FALSE
    }

    # - in case starting values are provided and must be ignored, set
    #   the coefs list to NULL. Save starting values in the coefs list.
    if (coefs.configs$ignore.start) coefs.configs$start <- NULL
    coefs.configs$coefs <- coefs.configs$start
    ignore.coef <- is.null(coefs.configs$start)

    # - check if d = TRUE/FALSE is provided
    # - here out$fitd = FALSE for BARC models and TRUE otherwise
    if (is.null(order.configs$d)) order.configs$d <- out$fitd
    if (length(order.configs$d) == 1) {
      order.configs$d <- c(order.configs$d, order.configs$d)
    }

    # - for now, if missing, set tempered as TRUE
    if (is.null(order.configs$tempered)) order.configs$tempered <- TRUE
    if (length(order.configs$tempered) == 1) {
      order.configs$tempered <- c(order.configs$tempered, order.configs$tempered)
    }
  }

  # - set default values for some models (e.g. iid)
  # - the default is to check the coefs list, but when fitting a
  #   model, starting values are computed only after checking the
  #   format for other coefficient related lists
  # - identify the order of the model
  temp <- .check.coefs(
    model = model, coefs.configs = coefs.configs, order = order.configs,
    type = type, ignore.coef = ignore.coef
  )
  coefs.configs[names(temp)] <- temp

  # update d = TRUE/FALSE after checking user provided starting values
  # (in case they exist) and fixed values
  # udpate tempered accordingly
  out$fitd <- coefs.configs$fitd
  out$tempered <- order.configs$tempered & coefs.configs$fitd
  out$order <- coefs.configs$order
  xregar <- coefs.configs$xregar
  out$xregar <- as.integer(xregar)

  # check compatibility (only for simulation)
  if (is.sim) {
    betaok <- .check.size.beta(
      beta = lapply(
        coefs.configs$coefs[.parts], `[[`, "beta"
      ),
      nreg = out$order[, "nreg"]
    )
  }

  # Process Link configurations:
  #  - Validates user-provided links against the mathematical domain.
  #  - Sets default link functions for missing ones based on the model.
  #  - Converts link names into integer codes recognized by FORTRAN.
  # Last revision: September, 2026
  #  - for chaotic models, allow.any[1] is no longer unconditionally TRUE,
  #    and now uses the "pure BARC" criterion below (nreg = p = 0 AND
  #    alpha = 0): eta(t) = alpha + h(T^(t-1)(u0)). With alpha = 0, eta
  #    stays exactly in the (bounded) range of h(T^(t-1)(u0)), so an
  #    arbitrary link (e.g. the "linear" default) is fine, same reasoning
  #    as the iid case below. Unlike xreg/AR, a nonzero alpha does not
  #    make eta grow unboundedly - but since the chaotic transformation
  #    always keeps h(T(u0)) inside a fixed range, a nonzero alpha simply
  #    SHIFTS that whole range, and can push it entirely outside the
  #    distribution's domain: not a rare, easily-clipped edge case near
  #    the boundary, but every single observation permanently clipped -
  #    so it is treated the same as xreg/AR and the domain check is
  #    enforced whenever alpha != 0, same as for the non-chaotic models
  #    below. part 2 ("nu") is left as TRUE: it is never checked anyway,
  #    since chaotic models never have a "V" (time-varying nu) variant.
  if (model %in% .current.models("chaotic")) {
    alpha.val <- coefs.configs$fixed.values$part1$alpha
    if (is.null(alpha.val)) alpha.val <- coefs.configs$coefs$part1$alpha
    is.alpha.zero <- is.null(alpha.val) || isTRUE(all(alpha.val == 0))
    is.pure.barc <- is.alpha.zero && out$order[1, "nreg"] == 0 && out$order[1, "p"] == 0
    allow.any <- c(is.pure.barc, TRUE)
  } else {
    allow.any <- apply(
      cbind(out$order[, c("nreg", "p", "q")], as.integer(out$fitd)),
      1,
      function(x) sum(x) == 0
    )
  }

  # For BARC, the DEFAULT g11/g12 link (not a user-provided one) uses the
  # same "pure BARC" criterion (is.pure.barc) computed above:
  #  - pure (alpha = 0, nreg = 0, p = 0): keep the identity ("linear")
  #    default, matching BARC's historical default.
  #  - not pure (alpha != 0, or beta and/or phi present): switch default
  #    to "logit" (matching BARFIMA).
  # A link explicitly provided by the user is left untouched.
  if (model %in% .current.models("chaotic") && !is.pure.barc) {
    out$linkg[c("g11", "g12")] <- "logit"
  }

  temp <- .check.link(
    model = model,
    link = link.configs,
    lk.default = list(
      linkg = out$linkg,
      configs.linkg = list(
        ctt = as.list(out$lconfig[, "ctt"]),
        power = as.list(out$lconfig[, "power"])
      )
    ),
    allow.any = allow.any
  )
  linkg <- temp$link
  configs.linkg <- temp$configs
  configs.linkg$checked <- TRUE

  out$linkg <- c(
    g13 = .convert.escale(escale = linkg$g13),
    .convert.link(linkg[names(linkg) != "g13"])
  )

  out$lconfig[names(temp$configs$ctt), "ctt"] <- unlist(temp$configs$ctt)
  out$lconfig[names(temp$configs$power), "power"] <- unlist(temp$configs$power)

  # check if the bounds for mu and y need update
  if (!all(out$pdist[1:2] == out$lconfig["g11", 1:2])) {
    out$lconfig[c("g11", "g12"), 1] <- out$pdist[["y.lower"]]
    out$lconfig[c("g11", "g12"), 2] <- out$pdist[["y.upper"]]
  }

  # Setting and converting initial values
  data.start$xreg.start <-
    .check.xreg.start(
      xreg.start = data.start$xreg.start, p = out$order[, "p"],
      xregar = xregar, xreg = out$xreg, nreg = out$order[, "nreg"]
    )
  data.start <- .convert.data.start(
    linkg = linkg, data.start = data.start, nreg = out$order[, "nreg"]
  )
  out[names(data.start)] <- data.start

  if (is.fit && ignore.coef) {
    # checking if parameter initialization is required.
    # in case no starting values were not provided, uses the default values.
    # in case ignore.start = TRUE, starting values are ignored and recalculated.
    # partial starting values are not allowed.
    series$xreg <- setNames(vector("list", length(.parts)), .parts)
    for (i in 1:length(.parts)) {
      if (out$order[i, "nreg"] > 0) {
        series$xreg[[.parts[i]]] <- out$xreg[[.parts[i]]]
      }
    }

    coefs.configs$coefs <- coefs.start(
      model = model, xreg = series$xreg, yt = series$yt, y.start = out$y.start,
      y.lower = out$pdist[["y.lower"]], y.upper = out$pdist[["y.upper"]],
      p = out$order[, "p"], d = out$fitd, tempered = out$tempered,
      map = out$map, q = out$order[, "q"],
      linkg = linkg[.current.link.names], configs.linkg = configs.linkg,
      lags = coefs.configs$lags, fixed.values = coefs.configs$fixed.values,
      fixed.lags = coefs.configs$fixed.lags
    )
    # for compatibility with old version, the output of coefs.start depends
    #  on the model, so conversion might be necessary
    coefs.configs$coefs <- .check.coefs.defaults(
      model = model, object = coefs.configs$coefs,
      type = "coefs", is.coef = TRUE
    )
  }

  if (is.barc) {
    # get the value of theta
    if (is.sim) {
      theta <- coefs.configs$coefs$part1$theta
    } else {
      # check if theta is fixed or not
      if (out$order[1, "q"] > 0) {
        theta <- c(
          coefs.configs$fixed.values$part1$theta,
          coefs.configs$coefs$part1$theta
        )
      } else {
        theta <- NULL
      }
    }

    # check if theta and the map are compatible.
    # Converts the map to FORTRAN format
    cf <- .check.map(map = out$map, theta = theta)
    out$map <- cf$map

    # if r = 0 use dummy values to pass to FORTRAN
    if (cf$r == 0 && out$order[, "q"] > 0) {
      out$order[, "q"] == 0L
      if (is.sim) {
        out$theta <- c(0, 0)
      } else {
        for (part in .parts) {
          for (li in c("coefs", "lags", "fixed.lags", "fixed.values")) {
            coefs.configs[[li]][[part]]["theta"] <- NULL
          }
        }
      }
    }

    # if u0 was not provided use the default value
    if (is.null(c(
      coefs.configs$coefs$part1$u0, coefs.configs$fixed.values$part1$u0
    ))) {
      coefs.configs$coefs$part1$u0 <- pi / 4
    }
  }

  # final check to make sure that nu > 0.
  # if the model has nu and it is not time varying, alpha must be positive.
  if (is.fit){
    has.nu <- !(.get.base.model(model) %in% .current.models("nonu"))
    if(has.nu && !endsWith(model, "V")){
      nu <- c(coefs.configs$coefs$part2$alpha, coefs.configs$fixed.values$part2$alpha)
      if(!(any(nu > 0))) {
        .stop.with.message(" 'nu' is missing with no default")
      }
    }
  }


  # organizing the values to be passed to FORTRAN
  temp <- .convert.coefs(
    model = model, order = out$order, is.sim = is.sim,
    coefs = coefs.configs$coefs, lags = coefs.configs$lags,
    fixed.values = coefs.configs$fixed.values,
    fixed.lags = coefs.configs$fixed.lags
  )
  out[names(temp)] <- temp

  if (is.fit) {
    # Convert the bounds bound
    temp <- .convert.bounds(
      model = model, nfix = out$nfix, order = out$order,
      lower = coefs.configs$lower, upper = coefs.configs$upper,
      map = out$map
    )
    out[names(temp)] <- temp
  }

  # Other configurations
  if (!is.null(out$d)) {
    for (i in 1:2) {
      if (is.sim) {
        check <- abs(out$d[i]) > 0
      } else {
        check <- (out$d$nfix[i] == 0) || (abs(out$d$fvalues[i, 1]) > 0)
      }
      if (check && out$order[i, "inf"] < 100) {
        .warning.with.message(
          paste0(
            "\n Part ", i, ":",
            "\n d != 0 and inf = ", out$order[i, "inf"], ".",
            "\n Be carefull, this value of inf may be too small"
          )
        )
      }
    }
  }

  if (!is.sim) {
    # set defaults
    if (sum(out$npar) == 0) {
      extra.configs[c("sco", "info", "extra")] <- 0L
      out$coefs <- 0
      if (is.fit) {
        # dummy variables
        out$nbd <- 0L
        out$lower <- 0
        out$upper <- 0
      }
    }
    extra.configs <- .convert.extra.configs(extra.configs)
    out[names(extra.configs)] <- extra.configs
    if (is.fit) {
      out$control <- .update.control(control)
      if (out$control$method.code == 0L) out$sco <- 1L
    }
  }

  # remove unused from main list
  remove <- c("p.names", "error.scale")
  if (is.sim) remove <- c(remove, "xnew")
  out <- out[setdiff(names(out), remove)]
  invisible(out)
}

#' @title Find the base model name
#'
#' @description Internal function to check the input model name and find
#'   the base model.
#'
#' @param model A character string. The input can be any of the following:
#'   \itemize{
#'     \item \strong{tempered models:}
#'       `*ARTFIMAV`: General tempered model with time varying parameters.
#'       `*ARTFIMA`: Classical tempered models with nu fixed.
#'
#'     \item \strong{long-memory models:}
#'       `*ARFIMAV`: General long memory model with time varying parameters.
#'       `*ARFIMA`: Classical long memory models with nu fixed.
#'
#'     \item \strong{short-memory models:}
#'       `*ARMAV`: Short memory models (d = 0) with time varying parameters.
#'       `*ARMA`: Classical short memory models (d = 0) with nu fixed.
#'
#'     \item \strong{regression models:}
#'       `*REGV`: Classical regression model with time varying parameters.
#'       `*REG`: Classical regression model with nu fixed.
#'
#'     \item \strong{iid samples:}
#'       `BETA`, `GAMMA`, etc.: iid samples.
#'   }
#'
#' @return A character string. The base model is either `"BARC"` or one of
#'   the "long-memory" models in the `.btsr.models` object.
#' @keywords internal
#' @noRd
.get.base.model <- function(model) {
  # if model is a chaotic model (BARC) nothing to be done
  if (model %in% .current.models("chaotic")) {
    return(model)
  }

  # Available codes:
  #  - any ARMA, ARFIMA, ARTFIMA type
  #  - any regression type
  #  - any iid type
  #    we need to add IID at the end otherwise "UL" will match more than one option
  msl <- .current.models("arma")
  mreg <- .current.models("reg")
  miid <- paste0(.current.models("iid"), "IID")
  model <- paste0(model[1], "IID")

  # find which one matches the input
  MODEL <- startsWith(
    model,
    c(
      msl, # long and short memory models
      mreg, # regression models
      miid # iid samples
    )
  )

  # update the name of the base model
  MODEL <- rep(.current.models("base"), 3)[which(MODEL == TRUE)]

  return(MODEL)
}

#' @title Find the model type for printing
#'
#' @description Internal function to determine the general type of a
#'   model (e.g., `"ARMA"`, `"REG"`, or `"iid"`) for formatting and
#'   printing purposes.
#'
#' @param model A character string specifying the model name.
#'
#' @return A character string representing the model type: `"ARMA"` for
#'   time series models, `"REG"` for regression models, or `"iid"`.
#' @keywords internal
#' @noRd
.get.model.type <- function(model) {
  if (model %in% .current.models("chaotic")) {
    return("ARMA")
  }

  msl <- .current.models("arma")
  mreg <- .current.models("reg")
  miid <- paste0(.current.models("iid"), "IID")

  model <- paste0(model[1], "IID")
  MODEL <- startsWith(
    model,
    c(
      msl, # long and short memory models
      mreg, # regression models
      miid # iid samples
    )
  )

  # update the name of the base model
  MODEL <- c(
    rep("ARMA", length(msl)),
    rep("REG", length(mreg)),
    rep("iid", length(miid))
  )[which(MODEL == TRUE)]

  return(MODEL)
}

#' @title Find the distribution name for printing
#'
#' @description Internal function to extract the underlying distribution
#'   name associated with a given model for printing purposes.
#'
#' @param model A character string specifying the model name.
#'
#' @return A character string representing the base distribution
#'   (e.g., `"BETA"`).
#' @keywords internal
#' @noRd
.get.dist.name <- function(model) {
  if (model %in% .current.models("chaotic")) {
    return(.btsr.models[.btsr.models[, "Chaotic"] == model, "i.i.d."])
  }

  MODEL <- startsWith(
    model,
    c(
      .current.models("arma"), # long and short memory models
      .current.models("reg")
    )
  )
  # update the name of the base model
  MODEL <- rep(.current.models("iid"), 2)[which(MODEL == TRUE)]

  return(MODEL)
}

#' @title Get model configurations for FORTRAN
#'
#' @description Internal function to retrieve the default configurations
#'   (such as distribution parameters, link functions, and FORTRAN codes)
#'   for a specified model.
#'
#' @param model A character string specifying the model name.
#'
#' @return A list containing model settings including `fitd`, `code`,
#'   and distribution/link defaults.
#' @keywords internal
#' @noRd
.get.model.settings <- function(model) {
  # check if is iid before conversion
  is.iid <- model %in% .current.models("iid")
  is.barc <- model %in% .current.models("chaotic")
  endsV <- endsWith(model, "V")

  # BARC models do not have d
  fitd <- !is.barc

  # find the base model
  if (fitd) {
    model <- .get.base.model(model)
    fitd <- c(TRUE, TRUE)
  }

  out <- list(
    model = model,
    fitd = fitd,
    code = .name.to.code(model) # FORTRAN code
  )
  if (is.barc) out$map <- .default.map.barc

  # Distribution related configurations
  out <- c(out, .dist.defaults(model))

  # Link related configurations
  out <- c(out, .links.default(model = model, is.iid = is.iid, endsV = endsV))

  return(out)
}

#' @title Get link function information
#'
#' @description Internal function to retrieve information or integer codes
#'   for a given link function (or list of links) to be passed to FORTRAN
#'   or used in internal checks.
#'
#' @param link A character string or list/vector of link function names.
#' @param only.code Logical; if `TRUE`, returns only the integer codes.
#'   If `FALSE`, returns the complete information.
#'
#' @return A list containing numeric `codes` if `only.code = TRUE`, or
#'   a data frame with complete link details otherwise.
#' @keywords internal
#' @noRd
.get.link.info <- function(link, only.code = FALSE) {
  # in case a list of names is given
  link <- unlist(link)

  # link information
  info <- .valid.links(ifelse(only.code, "code", "all"))

  # if only codes are required (e.g. to pass to FORTRAN)
  if (only.code) {
    codes <- link %in% info$link
    for (i in 1:length(link)) {
      codes[i] <- ifelse(codes[i], info$code[which(link[i] == info$link)], NA)
    }
    return(list(codes = codes))
  }

  # if complete information is required (e.g, to perform checks)
  # here we don't need duplicates
  invisible(info[info$link %in% unique(link), ])
}
