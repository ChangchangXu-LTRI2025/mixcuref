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
  Include a position for each design column in both components even if a term is
  restricted to one component. The component-specific path uses default initial
  values when this is \code{NULL}. Supply starting values when using the original
  shared-design path.}
  \item{pl}{Use Firth-type penalized likelihood if \code{TRUE}.}
  \item{apct}{Total tail probability for the intervals.}
  \item{LRT.pval}{If \code{TRUE}, include the one-degree-of-freedom likelihood-ratio
  test p-value for each coefficient in a component-specific fit.}
  \item{iterlim}{Maximum number of iterations for each optimizer call.}
  \item{cure_only}{Character vector of formula terms to include in the cure
  predictor only. A factor term selects all its contrast columns.}
  \item{latency_only}{Character vector of formula terms to include in the
  latency predictor only. All other columns remain shared.}
}
\details{
For a component-specific fit, each interval fixes one retained coefficient
and profiles over the other parameters. The endpoints use a one-degree-of-freedom
chi-square cutoff. Under penalization the reference and constrained objectives
both use the information matrix for the selected model, including the fixed
coefficient. Coefficients excluded by the component specification are absent
from that model and its penalty.
}
\value{
An object of class \code{"mixcure"}. Its \code{coefficients} list contains
the cure and latency tables with coefficient estimates, exponentiated estimates,
and interval endpoints. For a component-specific model, the output also reports
the estimated Weibull shape, the reference log likelihood or penalized log
likelihood, the confidence level, and the retained design columns.
}
\references{Bull (2007). Heinze (2013).}
\author{Changchang Xu}
\examples{
data(Simdata_6var, package = "mixcuref")

mixcure.penal.profile.CI(
  survival::Surv(Time, CENS == 1) ~ Subtype_1,
  data = Simdata_6var, latency_only = "Subtype_1"
)
}
