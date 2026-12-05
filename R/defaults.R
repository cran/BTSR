# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# internal constants.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0: added this constants
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


# list of all models
# These correspond to the inputs accepted for the argument "model"
.btsr.models <- structure(
  rbind(
    # Beta
    c("Beta", "BETA", "BREG", "BARMA", "BARFIMA", "BARTFIMA", "BARC"),
    c("", "", "BREGV", "BARMAV", "BARFIMAV", "BARTFIMAV", ""),
    # Gamma
    c("Gamma", "GAMMA", "GREG", "GARMA", "GARFIMA", "GARTFIMA", ""),
    c("", "", "GREGV", "GARMAV", "GARFIMAV", "GARTFIMAV", ""),
    # Kuma
    c("Kumaraswamy", "KUMA", "KREG", "KARMA", "KARFIMA", "KARTFIMA", ""),
    c("", "", "KREGV", "KARMAV", "KARFIMAV", "KARTFIMAV", ""),
    # Matsu
    c("Matsuoka", "MATSU", "MREG", "MARMA", "MARFIMA", "MARTFIMA", ""),
    # UL
    c("Unit-Lindley", "UL", "ULREG", "ULARMA", "ULARFIMA", "ULARTFIMA", ""),
    # UW
    c("Unit-Weibull", "UW", "UWREG", "UWARMA", "UWARFIMA", "UWARTFIMA", ""),
    c("", "", "UWREGV", "UWARMAV", "UWARFIMAV", "UWARTFIMAV", "")
  ),
  dimnames = list(
    NULL,
    c(
      "Distribution", "i.i.d.", "Regression",
      "Short-Memory", "Long-Memory", "Tempered",
     "Chaotic"
    )
  )
)

# default map for BARC models
.default.map.barc <- 4
.default.u0.barc <- pi / 4

# error scale
.current.error.scale <- c(data = 0, predictive = 1)
.scale.message <- paste0(
  " Invalid error.scale. Valid options are",
  "\n  - 0: data scale",
  "\n  - 1: predictive scale"
)

# link names
.current.link.names <- c(
  "g1",  # v1 = g1(mu) (not implemented yet. Need the derivatives)
  "g11", # eta1 = g11(v1) = g11(mu) (for now)
  "g12", # g12(y_t)
  "g13", # here g13 = error.scale. In FORTRAN translates to rt = g13(Y_t, mu_t)
  "g2",  # v2 = g2(nu)
  "g21", # eta2 = g21(v2)
  "g22", # g22(v2)
  "g23"  # g23(rt)
  )

# extra configurations
.default.extra.configs <- list(
  m = 0,        # starting point for the llk sum
  llk = TRUE,   # flag to compute llk
  sco = FALSE,  # flag to compute the score vector
  info = FALSE, # flag to compute the information matrix
  extra = FALSE # flag to return the extra matrices
)

# information related to parameters
.btsr.pars <- data.frame(
    # parameter name
    name = c("alpha", "beta", "phi", "theta", "d", "lambda", "u0"),
    # ARFIMA model?
    arfima = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
    # ARMA model?
    arma = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
    # regression model?
    reg = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    # iid model?
    iid = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
    # BARC model?
    BARC = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE),
    # parameter is scalar?
    scalar = c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE),
    # parameter degree (for vectors)
    degree = c("scalar", "nreg", "p", "q", "scalar", "scalar", "scalar"),
    # row names for the data frame
    row.names = c("alpha", "beta", "phi", "theta", "d", "lambda", "u0")
  )

# filter some variables used frequently
.par.arfima <- .btsr.pars[.btsr.pars$arfima, "name"]
.par.barc <- .btsr.pars[.btsr.pars$BARC, "name"]
.par.scalar <- .btsr.pars[.btsr.pars$scalar, "name"]

# parts in the model
.parts <- c("part1", "part2")

# default names for prediction
.predict.names <- c(
  "gy", "fitted.values", "etat", "g22varthetat", "error", "forecast"
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  Maps for BARC model
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  1 = (kx)(mod 1).  k integer
#  2 = Rafael's map.  0 <= theta <= 1
#  3 = logistic map. 0 <= theta  <= 4
#  4 = Manneville-Pomeau. 0 < theta < 1
#  5 = Lasota-Mackey's map. No theta
.barc.maps <- data.frame(
  map = c(1:5),
  r = c(1, 1, 1, 1, 0),
  lower = c(1, 0, 0, 0, NA),
  upper = c(Inf, 1, 4, 1, NA)
)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Print currently implemented models
#'
#' @description Internal function to print or plot a formatted table
#'   containing all currently implemented models in the BTSR package.
#'
#' @param do.plot Logical; if `TRUE`, plots the table graphically. If
#'   `FALSE`, prints a text version to the console.
#'
#' @return `NULL` (invisibly). Called for its side effect.
#' @keywords internal
#' @noRd
#' @importFrom graphics lines mtext par rect text
.BTSR.model.table <- function(do.plot = interactive()) {
  # Create text table
  header <- colnames(.btsr.models)
  table_data <- .btsr.models
  nc <- ncol(table_data)
  nr <- nrow(table_data)

  if (do.plot) {
    # Set up empty plot
    par(mar = c(0.5, 0.5, 2, 0.5))
    plot(0, 0,
      type = "n", xlim = c(0, nc), ylim = c(0, nr + 1),
      axes = FALSE, xlab = "", ylab = "",
      main = "The BTSR package implements the following models:"
    )
    # Subtitle
    mtext("For more details, please refer to the documentation",
      side = 1, line = -1, cex = 1, font = 3, adj = 0
    )

    # Column positions
    col_x <- 1:nc - 0.5
    col_width <- 0.9
    row_height <- 0.8

    # Header with proper formatting
    header_bg <- c(0, nr + 0.5, nc, nr + 1)
    rect(header_bg[1], header_bg[2], header_bg[3], header_bg[4],
      col = "gray70", border = NA
    )
    text(col_x, rep(nr + 0.75, nc), header, font = 2, cex = 0.9)

    n <- nrow(table_data)
    opt <- c("gray88", "white")
    color_list <- opt[1]
    for (i in 2:nr) {
      if (table_data[i, 1] != "") opt <- rev(opt)
      color_list <- c(color_list, opt[1])
    }

    # Draw table cells with proper alignment
    for (i in 1:n) {
      y_pos <- n + 1 - i
      fill_col <- color_list[i]

      # Cell background
      rect(0, y_pos - row_height, nc, y_pos + row_height / 2,
        col = fill_col, border = NA
      )

      # Cell text centered
      for (j in 1:nc) {
        text(col_x[j], y_pos, table_data[i, j], cex = 0.8)
      }
    }

    # Grid lines (thinner and lighter)
    for (x in 0:nc) {
      lines(rep(x, 2), c(n + 0.5, 0.5), col = "gray20", lwd = 0.5)
    }
    lines(c(0, nc), rep(0.5, 2), col = "gray20", lwd = 0.5)
  } else {
    # Text output for terminals/non-interactive use
    cat("\nThe BTSR package implements the following models:\n")
    cat("For more details, please refer to the documentation\n\n")

    # Calculate column widths
    all_rows <- rbind(header, table_data)
    max_widths <- apply(all_rows, 2, function(x) max(nchar(x)))

    # Print header
    cat(paste(
      sapply(1:nc, function(i) {
        sprintf("%-*s", max_widths[i], header[i])
      }),
      collapse = " | "
    ), "\n")

    # Print divider
    cat(paste(rep("-", sum(max_widths) + 12), collapse = ""), "\n")

    # Print table rows
    for (i in 1:nr) {
      cat(paste(
        sapply(1:nc, function(j) {
          sprintf("%-*s", max_widths[j], table_data[i, j])
        }),
        collapse = " | "
      ), "\n")
    }
    cat("\n")
  }
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get expected output names
#'
#' @description Internal function to set the expected arguments that
#'   each function must return based on the provided model structure.
#'
#' @param model A character string specifying the model name.
#'
#' @return A list containing character vectors of expected argument
#'   names (`fitted`, `eta`, `xreg`, `error`, `forecast`, `xnew`).
#' @keywords internal
#' @noRd
.get.output.names <- function(model) {
  is.v <- endsWith(model, "V")

  # fitted.values
  fitted <- "mut"
  eta <- "eta1t"
  xreg <- "xreg1"
  forecast <- c("mut", "eta1t")
  xnew <- c("xnew1")
  error <- c("error1")
  if (is.v) {
    fitted <- c(fitted, "nut", "varthetat")
    eta <- c(eta, "eta2t")
    xreg <- c(xreg, "xreg2")
    forecast <- c(forecast, "nut", "varthetat", "eta2t")
    xnew <- c(xnew, "xnew2")
    error <- c(error, "error2")
  }
  if (model %in% .current.models("chaotic")) {
    fitted <- c("Tt", fitted)
    forecast <- c("Tt", forecast)
  }

  return(list(
    fitted = fitted, eta = eta, xreg = xreg, error = error,
    forecast = forecast, xnew = xnew
  ))
}


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get expected arguments by execution type
#'
#' @description Internal function to set the expected arguments for
#'   each type of function: simulation (`sim`), extraction (`extract`),
#'   and fitting (`fit`).
#'
#' @param type A character string indicating the execution type
#'   (`"sim"`, `"extract"`, or `"fit"`).
#'
#' @return A list containing character vectors of expected arguments
#'   categorized by configuration type.
#' @keywords internal
#' @noRd
.get.arguments <- function(type) {
  fit <- type == "fit"
  sim <- type == "sim"

  coefs.configs <- c("xregar") # all
  if (!fit) {
    # sim and extract
    coefs.configs <- c(coefs.configs, "coefs")
  }
  if (!sim) {
    # fit and extract
    coefs.configs <- c(coefs.configs, "lags", "fixed.values", "fixed.lags")
    if (fit) {
      # only fit
      coefs.configs <- c(coefs.configs, "start", "ignore.start", "lower", "upper")
    }
  }

  series <- "xreg"
  if (sim) {
    series <- c(series, "n", "burn") # sim
  } else {
    series <- c(series, "yt", "xnew", "nnew") # fit and extract
  }

  order.configs <- c("p", "q", "inf")
  if (fit) order.configs <- c(order.configs, "d", "tempered")

  extra.configs <- NULL
  if (!sim) extra.configs <- c("m", "llk", "sco", "info", "extra")


  # returning the list of arguments to be passed to extract and fit functions
  list(
    pdist = c("rho", "y.lower", "y.upper"),
    series = series,
    order.configs = order.configs,
    data.start = c("y.start", "xreg.start", "vt.start", "e2.start"),
    link.configs = c(
      "linkg", "linkh", "error.scale", "configs.linkg", "configs.linkh"
    ),
    coefs.configs = coefs.configs,
    extra.configs = extra.configs
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Convert model name to FORTRAN integer code
#'
#' @description Internal function to map the base model name to
#'   its corresponding integer code used by the FORTRAN subroutines.
#'
#' @param model A character string specifying the base model name
#'   (e.g., `"BARFIMA"`, `"GARFIMA"`).
#'
#' @return An integer representing the FORTRAN code for the model.
#' @keywords internal
#' @noRd
#
# Last revision: September, 2026
#  - BARC uses distribution code 1L (beta) via the chaotic FORTRAN engine
.name.to.code <- function(model) {
  # Here model is the base model
  switch(model,
    BARC = 1L,
    BARFIMA = 1L,
    GARFIMA = 2L,
    KARFIMA = 3L,
    MARFIMA = 4L,
    ULARFIMA = 5L,
    UWARFIMA = 6L
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - Added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get coefficient names
#'
#' @description Internal function to retrieve the expected list of
#'   coefficient names for a given model type.
#'
#' @param type A character string specifying the model type (e.g.,
#'   `"BARC"`, `"iid"`, `"reg"`, `"arma"`, `"arfima"`, or `"all"`).
#'
#' @return A character vector of coefficient names.
#' @keywords internal
#' @noRd
.names.coefs <- function(type) {
  # get the type of model: iid, REG, ARMA
  if (type %in% .current.models("chaotic")) {
    model <- "BARC"
  } else if (type %in% c("iid", "reg", "arma", "arfima", "all")) {
    model <- type
  } else {
    model <- tolower(.get.model.type(type))
    if (model == "arma") {
      temp <- grep("ima", type, ignore.case = TRUE)
      if (length(temp) > 0) model <- "arfima"
    }
  }

  # return the expected names
  switch(model,
    BARC = .par.barc,
    iid = .btsr.pars[.btsr.pars$iid, "name"],
    reg = .btsr.pars[.btsr.pars$reg, "name"],
    arma = .btsr.pars[.btsr.pars$arma, "name"],
    arfima = .par.arfima,
    all = .btsr.pars[, "name"]
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - Added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get coefficient update information
#'
#' @description Internal function to return information regarding which
#'   coefficients need to be updated during simulation, identifying
#'   scalar parameters and parameter degrees.
#'
#' @param model A character string specifying the model name.
#'
#' @return A list containing `need.update` (coefficient names), `scalar`
#'   (logical flags), and `npar.key` (degrees or `"dummy"`).
#' @keywords internal
#' @noRd
.need.update <- function(model) {
  if (model %in% .current.models("chaotic")) {
    model <- "BARC"
  } else {
    model <- "arfima"
  }
  need <- .names.coefs(type = model)
  scalar <- need %in% .btsr.pars[.btsr.pars$scalar, "name"]
  key <- .btsr.pars[need, "degree"]
  key[scalar] <- "dummy"
  return(list(need.update = need, scalar = scalar, npar.key = key))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# Last revision: September, 2026
#  - added the "chaotic" type, listing chaotic models in .btsr.models
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get currently implemented models
#'
#' @description Internal function to retrieve the names of the currently
#'   implemented models based on the specified type (e.g., base, i.i.d.,
#'   regression, ARMA-type).
#'
#' @param type A character string specifying the type of models to return.
#'   Options are `"base"`, `"iid"`, `"reg"`, `"arma"`, `"nonu"` and
#'   `"chaotic"`. Default is `"iid"`.
#'
#' @return A character vector of model names.
#' @keywords internal
#' @noRd
.current.models <- function(type = "iid") {
  # identify the *ARFIMAV available models
  # these are both, base and arma models
  w <- .btsr.models[, "Distribution"] != ""
  models <- .btsr.models[w, "Long-Memory"]

  # select the model names based on type
  switch(
    EXPR = type,
    base = models,
    iid = .btsr.models[w, "i.i.d."], # iid samples
    reg = .btsr.models[w, "Regression"], # regression models
    arma = gsub("(FIMA)$", "", models), # short/long memory models
    # one parameter distributions (Matsuoka, Unit-Lindley): no "nu"
    nonu = c("MARFIMA", "ULARFIMA"),
    # chaotic models
    chaotic = {
      cc <- .btsr.models[, "Chaotic"]
      cc[cc != ""]
    }
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get bound types for models
#'
#' @description Internal function to return the type of bounds for the
#'   support of the specified model.
#'
#' @param model A character string specifying the model name.
#'
#' @return A character string indicating the bounds type (e.g.,
#'   `"both"`, `"only.lower"`).
#' @keywords internal
#' @noRd
.current.models.bounds <- function(model) {
  bounds <- "both"
  gam <- unname(.btsr.models[.btsr.models[, "Distribution"] == "Gamma", -1])
  gam <- c(gam, paste0(gam, "V"))
  if (model %in% gam) {
    bounds <- "only.lower"
  }
  return(bounds)
}

#' @title Get valid link functions information
#'
#' @description Internal function to return information regarding the
#'   valid link functions implemented in the package, including their
#'   FORTRAN codes and boundary constraints.
#'
#' @param type A character string specifying the type of information to
#'   return. Options are `"names"`, `"code"`, `"code.base"`, or `"all"`.
#'
#' @return A character vector of names or a data frame containing
#'   the requested link function information.
#' @keywords internal
#' @noRd
.valid.links <- function(type = "all") {
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  #  0 = polynomial/linear: a real, b real
  #      g(x) = ax^b,
  #      from (l,u) to (min(g(l),g(u)), max(g(l),g(u)))
  #
  #  1 = logit:
  #      g(x) = log((x-l)/(u-x))
  #      from (l,u) to (-Inf, Inf)
  #
  #  2 = log:
  #      g(x) = log(x-l)
  #      from (l, u) to (-Inf, log(u-l))
  #
  #  3 = loglog:
  #      g(x) = log(-log((x-l)/(u-l)))
  #      from (l,u) to (-Inf, Inf)
  #
  #  4 = cloglog:
  #      g(x) = log(-log(1-(x-l)/(u-l)))
  #      from (l,u) to (-Inf, Inf)
  #
  #  5 = SIP = shifted inverse power
  #      g(x) = 1/(a+x)^b, a = 0,1 and b real
  #      from (l,u) to (g(u), g(l))
  #
  #      default link for beta regression:
  #      g(x) = 1/(1+x)
  #
  #      default link for gamma regression:
  #      g(x) = 1/x
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  names <- c(
    "linear", "polynomial",
    "logit", "log", "loglog", "cloglog",
    "SIP", "SIP1", "SIP0"
  )
  if (type == "names") {
    return(names)
  }
  # corresponding FORTRAN codes
  codes <- c(
    linear = 0, polynomial = 0,
    logit = 1, log = 2, loglog = 3, cloglog = 4,
    SIP = 5, SIP1 = 5, SIP0 = 5
  )
  if (type == "code") {
    return(data.frame(link = names, code = codes[names]))
  }
  if (type == "code.base") {
    basenames <- names[-c(1, 8, 9)]
    return(data.frame(link = basenames, code = codes[basenames]))
  }

  # can be used as gi1 and gi2? (iid models can use any link)
  allowed.unbounded.gi1 <- c(
    linear = TRUE, polynomial = TRUE,
    logit = FALSE, log = FALSE, loglog = FALSE, cloglog = FALSE,
    SIP = TRUE, SIP1 = TRUE, SIP0 = TRUE
  )
  allowed.bounded.gi1 <- c(
    linear = FALSE, polynomial = FALSE,
    logit = TRUE, log = FALSE, loglog = TRUE, cloglog = TRUE,
    SIP = FALSE, SIP1 = FALSE, SIP0 = FALSE
  )
  allowed.only.lower.gi1 <- c(
    linear = FALSE, polynomial = FALSE,
    logit = FALSE, log = TRUE, loglog = FALSE, cloglog = FALSE,
    SIP = FALSE, SIP1 = FALSE, SIP0 = FALSE
  )
  allowed.only.lower.gi2 <- c(
    linear = TRUE, polynomial = TRUE,
    logit = FALSE, log = TRUE, loglog = FALSE, cloglog = FALSE,
    SIP = TRUE, SIP1 = TRUE, SIP0 = TRUE
  )

  # can be used as g2(nu), with 0 < nu < Inf;
  # will g2(nu) have the same type of bounds as nu?
  allowed.only.lower.g2 <- c(
    linear = TRUE, polynomial = TRUE,
    logit = FALSE, log = TRUE, loglog = FALSE, cloglog = FALSE,
    SIP = TRUE, SIP1 = TRUE, SIP0 = TRUE
  )
  preserve.bounds <- c(
    linear = TRUE, polynomial = TRUE,
    logit = FALSE, log = FALSE, loglog = FALSE, cloglog = FALSE,
    SIP = TRUE, SIP1 = FALSE, SIP0 = TRUE
  )
  from.lower.to.bounds <- c(
    linear = FALSE, polynomial = FALSE,
    logit = FALSE, log = FALSE, loglog = FALSE, cloglog = FALSE,
    SIP = FALSE, SIP1 = TRUE, SIP0 = FALSE
  )

  return(data.frame(
    link = names,
    codes = codes[names],
    allowed.unbounded.gi1 = allowed.unbounded.gi1[names],
    allowed.bounded.gi1 = allowed.bounded.gi1[names],
    allowed.only.lower.gi1 = allowed.only.lower.gi1[names],
    allowed.only.lower.gi2 = allowed.only.lower.gi2[names],
    allowed.only.lower.g2 = allowed.only.lower.g2[names],
    preserve.bounds = preserve.bounds[names],
    from.lower.to.bounds = from.lower.to.bounds[names]
  ))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get default distribution bounds and parameters
#'
#' @description Internal function to return default lower and upper
#'   bounds for the support of `y` and the name of required parameters
#'   for specific models.
#'
#' @param model A character string specifying the model name.
#'
#' @return A list containing `p.names` (required parameters) and
#'   `pdist` (default range and parameter values).
#' @keywords internal
#' @noRd
.dist.defaults <- function(model) {
  # required parameters that will have default values in case
  # the user does not provide
  p.names <- switch(model,
    KARFIMA  = c("rho", "y.lower", "y.upper"),
    UWARFIMA = c("rho")
  )
  # default range and default parameter values
  pdist <- switch(model,
    BARC = c(y.lower = 0, y.upper = 1),
    BARFIMA = c(y.lower = 0, y.upper = 1),
    KARFIMA = c(rho = 0.5, y.lower = 0, y.upper = 1),
    GARFIMA = c(y.lower = 0, y.upper = Inf),
    MARFIMA = c(y.lower = 0, y.upper = 1),
    ULARFIMA = c(y.lower = 0, y.upper = 1),
    UWARFIMA = c(rho = 0.5, y.lower = 0, y.upper = 1)
  )

  return(list(p.names = p.names, pdist = pdist))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Version 1.0.0:
#  - added this function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#' @title Get default links and constants
#'
#' @description Internal function to return the default link functions,
#'   limits, and constants for a given model.
#'   \itemize{
#'     \item `g1` is a dummy argument to pass to FORTRAN.
#'     \item For BARC models, limits for `g2`, `g21` and `g22` are ignored.
#'     \item Limits for `g2(nu)` will be updated in FORTRAN.
#'     \item For KARFIMA, limits for `g11` and `g12` need update before
#'       sending to FORTRAN.
#'   }
#'
#' @param model A character string specifying the model name.
#' @param is.iid Logical; indicates if the model is an i.i.d. sample.
#' @param endsV Logical; indicates if the model has time-varying
#'   parameters (ends with "V").
#'
#' @return A list containing `linkg` (link names), `error.scale`, and
#'   `lconfig` (matrix with lower, upper, ctt, and power).
#' @keywords internal
#' @noRd
.links.default <- function(model, is.iid = TRUE, endsV = FALSE) {
  # default error scale for part 1 (predictive scale)
  error.scale <- 1

  # default links for all models
  linkg <- list(
    g1 = "polynomial",
    g11 = "polynomial",
    g12 = "polynomial",
    g13 = error.scale,
    g2 = "polynomial",
    g21 = "polynomial",
    g22 = "polynomial",
    g23 = "polynomial"
  )

  # default configs for all models
  lconfig <- rbind(
    g1 = c(0, 1, 1, 1), # dummy argument to pass to FORTRAN
    g11 = c(0, 1, 1, 1), # mu, y
    g12 = c(0, 1, 1, 1), # y
    g13 = c(-Inf, Inf, 1, 1), # error in part 1 (will be updated in FORTRAN)
    g2 = c(0, Inf, 1, 1), # nu
    g21 = c(0, Inf, 1, 1), # vt = g2(nu) (will be updated in FORTRAN)
    g22 = c(0, Inf, 1, 1), # vt = g2(nu) (will be updated in FORTRAN)
    g23 = c(0, Inf, 1, 2) # error in part 2 (will be updated in FORTAN)
  )
  colnames(lconfig) <- c("lower", "upper", "ctt", "power")

  # is this a chaotic model?
  is.chaotic <- model %in% .current.models("chaotic")

  # for iid models keep the default
  if (!is.chaotic && !is.iid) {
    # update g11 and g12
    linkg[c("g11", "g12")] <-
      switch(model,
        GARFIMA = "log",
        MARFIMA = "cloglog",
        "logit"
      )
  }

  # update g2, g12 and g22 only for time varying nu
  if (!is.chaotic && endsV) {
    linkg$g2 <- "default"
    linkg[c("g21", "g22")] <-
      switch(model,
        BARFIMA = "logit",
        "log"
      )
  }

  if (linkg$g2 == "default" && model == "GARFIMA") lconfig["g2", "ctt"] <- 0
  if (model == "GARFIMA") lconfig[c("g11", "g12"), "upper"] <- Inf # mu and y
  if (is.chaotic) {
    linkg$h <- "polynomial"
    lconfig <- rbind(lconfig, h = c(0, 1, 1, 1)) # h(T(u0))
  }

  return(
    list(linkg = linkg, error.scale = error.scale, lconfig = lconfig)
  )
}

#' @title Get starting theta for BARC models
#'
#' @description Internal function to retrieve the default starting
#'   value for the parameter `theta` based on the chaotic map selected
#'   by the user.
#'
#' @param map An integer (1 to 5) specifying the chosen map:
#'   - 1 = (kx)(mod 1),
#'   - 2 = Rafael's map,
#'   - 3 = logistic map,
#'   - 4 = Manneville-Pomeau,
#'   - 5 = Lasota-Mackey's map.
#'
#' @return A numeric value representing the starting `theta`.
#' @keywords internal
#' @noRd
.get.barc.starting.theta <- function(map) {
  theta <- c(3.0, 0.5, 3.5, 0.5, 0.0)
  theta[map]
}

#' @title Get starting values based on link function
#'
#' @description Internal function to provide default starting values
#'   for parameters based on the chosen link function and its bounds.
#'
#' @param link A character string specifying the link function name.
#' @param l A numeric value specifying the lower bound (default: 0).
#' @param u A numeric value specifying the upper bound (default: 1).
#'
#' @return A numeric value representing the starting value.
#' @keywords internal
#' @noRd
.get.link.starting.values <- function(link, l = 0, u = 1) {
  out <- switch(link,
    polynomial = 0.0,
    logit = (u - l) / 2.0,
    log = l + 1.0,
    loglog = l + (u - l) * exp(-1.0),
    cloglog = l + (u - l) * (1.0 - exp(-1.0)),
    0.0
  )
  return(out)
}
