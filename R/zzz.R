#' Internal function for package startup
#'
#' This function is automatically called when the package is attached.
#' It displays a welcome message with helpful commands for the user.
#'
#' @param libname A character string giving the library directory where the package was found.
#' @param pkgname A character string giving the name of the package.
.onAttach <- function(libname, pkgname) {
  msg <- paste0(
    "Attaching package: ", pkgname, "\n\n",
    "New features available. Type\n",
    " - BTSR.models() to see the list of available models.\n",
    " - help('BTSR-package') for a full description of the\n",
    "   models structure.\n"
  )
  packageStartupMessage(msg)
}
