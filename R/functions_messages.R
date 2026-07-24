#***********************************************************************
# Version 1.0.0:
#  - added this function
#***********************************************************************
#' @title Format a message string
#'
#' @description Internal function to format a message before passing it
#'   to `stop()`, `warning()`, or `cat()`. It splits the message into
#'   lines and adds a border of dashes based on the longest line.
#'
#' @param msg A character string containing the message to be formatted.
#'
#' @return A formatted character string with top and bottom borders.
#' @keywords internal
#' @noRd
.format.message <- function(msg) {
  # Split message into lines
  lines <- strsplit(msg, "\n")[[1]]
  # Get the longest line's length
  max_length <- max(nchar(lines))
  # Create dashes
  line <- paste(rep("-", max_length), collapse = "")
  # Ensure msg prints correctly
  formatted_msg <- paste(lines, collapse = "\n")
  paste0("\n", line, "\n", formatted_msg, "\n", line, "\n")
}

#***********************************************************************
# Version 1.0.0:
#  - added this function
#***********************************************************************
#' @title Stop execution with a formatted message
#'
#' @description Internal function to issue a formatted message and stop
#'   the execution of the code.
#'
#' @param msg A character string containing the error message to be
#'   formatted and displayed.
#'
#' @return No return value, called for its side effect of stopping
#'   execution.
#' @keywords internal
#' @noRd
.stop.with.message <- function(msg) {
  stop(.format.message(msg), call. = FALSE)
}

#***********************************************************************
# Version 1.0.0:
#  - added this function
#***********************************************************************
#' @title Issue a formatted warning message
#'
#' @description Internal function to issue a formatted warning message
#'   without stopping the execution of the code.
#'
#' @param msg A character string containing the warning message to be
#'   formatted and displayed.
#'
#' @return No return value, called for its side effect of issuing a
#'   warning.
#' @keywords internal
#' @noRd
.warning.with.message <- function(msg) {
  warning(.format.message(msg), immediate. = TRUE, call. = FALSE)
}

#***********************************************************************
# Version 1.0.0:
#  - added this function
#***********************************************************************
#' @title Translate FORTRAN codes to error messages
#'
#' @description Internal function to translate status and error codes
#'   returned by FORTRAN subroutines into human-readable messages.
#'
#' @param code An integer or character string representing the status
#'   code returned by FORTRAN.
#' @param method An optional character string indicating the optimization
#'   algorithm used (e.g., `"Nelder-Mead"` or `"L-BFGS-B"`).
#'
#' @return Invisibly returns the translated message string. Called for
#'   its side effect of issuing a warning.
#' @keywords internal
#' @noRd
.code.to.message <- function(code, method = NULL) {
  # check if is the output from a fitting algorithm
  # check if the method used is Nelder-Mead
  is.algo <- !is.null(method)
  is.nelder <- ifelse(is.algo, startsWith(tolower(method), "n"), FALSE)
  algo <- is.algo && is.nelder

  switch(as.character(code),
    "0" = {
      msg <- "SUCCESSFUL TERMINATION"
    },
    "1" = {
      msg <- ifelse(algo,
        "MAXIMUM NO. OF FUNCTION EVALUATIONS EXCEEDED",
        paste0(
          "Unknown error.\n",
          "  - Set `iprint = 1` in the `control` list to print details"
        )
      )
      code2 <- "fail"
    },
    "2" = {
      msg <- ifelse(algo,
        "NOP < 1 OR STOPCR <= 0",
        ""
      )
      code2 <- "fail"
    },
    "81" = {
      msg <- "Fail to evaluate g11(y): non-finite value computed"
      code2 <- "link"
    },
    "82" = {
      msg <- "Fail to evaluate g12(y): non-finite value computed"
      code2 <- "link"
    },
    "8182" = {
      msg <- "Fail to evaluate g11(y) and g12(y): non-finite value computed"
      code2 <- "link"
    },
    "11" = {
      msg <- "mu smaller than the lower limit."
      code2 <- "linkpar"
    },
    "12" = {
      msg <- "nu smaller than the lower limit."
      code2 <- "linkpar"
    },
    "21" = {
      msg <- "mu bigger than the upper limit."
      code2 <- "linkpar"
    },
    "22" = {
      msg <- "nu bigger than the upper limit."
      code2 <- "linkpar"
    },
    "123" = {
      msg <- "yt out-of-bounds."
      code2 <- "linkpar"
    },
    "91" = {
      msg <- "Fail to compute g12(y.start): y.start is out of bounds"
      code2 <- "start"
    },
    "92" = {
      msg <- "Fail to compute g22(vt.start): vt.start is out of bounds"
      code2 <- "start"
    },
    "9991" = {
      msg <- "Fail to compute g12(y.start): non-finite value"
      code2 <- "startlink"
    },
    "9992" = {
      msg <- "Fail to compute g22(vt.start): non-finite value"
      code2 <- "startlink"
    },
    {
      msg <- paste("Unknown FORTRAN status code:", code)
      code2 <- "fail"
    } # Default fallback para codigos desconhecidos
  )

  if (code != 0) {
    msg2 <- switch(code2,
      "link" = " - Try changing the link function",
      "linkpar" = " - Try changing the link function or some parameter values",
      "start" = " - Please, select a different starting value",
      "startlink" = " - Try, changing the link function or the starting value",
      "fail" = "FAIL / FUNCTION DID NOT CONVERGE!"
    )

    .warning.with.message(
      paste0(
        if (code2 != "fail") "Revision Required. ",
        if (is.algo) paste0(ifelse(is.nelder, "Nelder-Mead", "L-BFGS-B")),
        "\n", msg, "\n", msg2,
        if (code2 != "fail") {
          "\nReturning FORTRAN output without further processing"
        }
      )
    )
  }
  invisible(msg)
}
