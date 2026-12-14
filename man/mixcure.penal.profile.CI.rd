\name{mixcure.penal.profile.CI}
\alias{mixcure.penal.profile.CI}
\title{Profile likelihood intervals for mixture cure coefficients}
\description{
Computes profile likelihood confidence intervals for the cure and latency
regression coefficients of a Weibull mixture cure model. The objective is the
ordinary likelihood or the Firth-type penalized likelihood.
}
\usage{
mixcure.penal.profile.CI(formula, data, init = NULL, pl = FALSE,
  apct = 0.05, LRT.pval = FALSE, iterlim = 200,
  cure_only = NULL, latency_only = NULL)
}
\arguments{
  \item{formula}{A right-censored survival formula containing every candidate covariate.}
  \item{data}{A data frame containing the response and covariates.}
  \item{init}{Initial parameters in incidence, latency, and Weibull shape order.
  For a component-specific model, the vector can contain all shared-model
  parameters or only the retained parameters. If \code{NULL}, default starting
  values are used. Supplying a numeric vector in the shared model uses the
  original shared-design algorithm.}
  \item{pl}{Use Firth-type penalized likelihood if \code{TRUE}.}
  \item{apct}{Total tail probability for the intervals.}
  \item{LRT.pval}{If \code{TRUE}, include the one-degree-of-freedom likelihood-ratio
  test p-value for each coefficient.}
  \item{iterlim}{Maximum number of iterations for each optimizer call.}
  \item{cure_only}{Character vector of formula terms to include in the cure
  predictor only. A factor term selects all its contrast columns.}
  \item{latency_only}{Character vector of formula terms to include in the
  latency predictor only. All other columns remain shared.}
}
\details{
Each interval fixes one retained coefficient
and profiles over the other parameters. The endpoints use a one-degree-of-freedom
chi-square cutoff. Under penalization the reference and constrained objectives
both use the information matrix for the selected model, including the fixed
coefficient. Coefficients excluded by the component specification are absent
from that model and its penalty.
}
\value{
An object of class \code{"mixcure"}. Its \code{coefficients} list contains
the cure and latency tables with coefficient estimates, exponentiated estimates,
and interval endpoints. With default starting values or a component-specific
model, the output also reports
the estimated Weibull shape, the reference log likelihood or penalized log
likelihood, the confidence level, and the retained design columns.
}
\references{Bull (2007). Heinze (2013).}
\author{Changchang Xu}
\examples{
data(Simdata_6var, package = "mixcuref")
simdata <- transform(Simdata_6var, age10 = (AGE - 55) / 10)
model_formula <- survival::Surv(Time, CENS == 1) ~
  age10 + Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2

\donttest{
# Profiling all shared coefficients requires repeated constrained fits.
mixcure.penal.profile.CI(model_formula, data = simdata)
}
}
