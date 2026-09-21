#' International equity-market loss innovations
#'
#' A processed panel of daily loss innovations for 39 international equity
#' markets paired with the United States equity market. Daily log-returns were
#' obtained from Yahoo Finance. For each country, an AR(1)-GARCH(1,1) model
#' with Student-t innovations was fitted separately to the country returns and
#' to the United States returns observed on the corresponding common trading
#' dates. The standardized residuals were multiplied by minus one so that large
#' positive values represent unusually large market losses.
#'
#' @format A data frame with 173,130 rows and four variables:
#' \describe{
#'   \item{name}{
#'     Character identifier of the country or equity market.
#'   }
#'   \item{date}{
#'     Trading date.
#'   }
#'   \item{X1}{
#'     Negative standardized AR(1)-GARCH(1,1) residual for the United States
#'     equity-market return, fitted using the dates shared with the corresponding
#'     country.
#'   }
#'   \item{X2}{
#'     Negative standardized AR(1)-GARCH(1,1) residual for the corresponding
#'     country equity-market return.
#'   }
#' }
#'
#' @source Daily equity-index prices were downloaded from
#'   \url{https://finance.yahoo.com/}.
#'
#' @examples
#' data(finance_data)
#'
#' head(finance_data)
#' length(unique(finance_data$name))
#'
#' @keywords datasets
"finance_data"
