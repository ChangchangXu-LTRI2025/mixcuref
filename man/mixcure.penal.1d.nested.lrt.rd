\name{mixcure.penal.1d.nested.lrt}
\alias{mixcure.penal.1d.nested.lrt}
\title{Likelihood ratio tests for individual mixture cure coefficients}
\description{
Tests each cure and latency regression coefficient against zero using an
ordinary or Firth-type penalized likelihood ratio and a chi-square reference
distribution with one degree of freedom.
}
\usage{
mixcure.penal.1d.nested.lrt(formula, data, init0 = NULL, init1 = NULL,
  pl = FALSE, iterlim = 200, cure_only = NULL, latency_only = NULL)
}
\arguments{
  \item{formula}{A right-censored survival formula containing every candidate covariate.}
  \item{data}{A data frame containing the response and covariates.}
  \item{init0}{Initial parameters for the reference fit in incidence, latency,
  and Weibull shape order. Include positions for all design columns in each
  component. The component-specific path can construct defaults.}
  \item{init1}{Initial parameters for the constrained fits in the same order.
  If this is \code{NULL}, component-specific tests start from the reference fit.
  Supply both initial vectors for the original shared-design path.}
  \item{pl}{Use Firth-type penalized likelihood if \code{TRUE}.}
  \item{iterlim}{Maximum number of iterations for each optimizer call.}
  \item{cure_only}{Character vector of formula terms to include in the cure
  predictor only. A factor term selects all its contrast columns.}
  \item{latency_only}{Character vector of formula terms to include in the
  latency predictor only. All other columns remain shared.}
}
\details{
The component-specific path fixes each retained coefficient at zero in turn
and re-estimates the remaining parameters. For a penalized test, the penalty
uses the selected information matrix with the tested coefficient represented
in both the reference and constrained fits. A factor with multiple encoded
columns yields a separate test for each retained column.
}
\value{
An object of class \code{"mixcure.1d.nested.lrt"}. Its \code{coefficients}
list contains cure and latency tables of constrained log likelihoods or
penalized log likelihoods, test statistics, and p-values. For a component-specific
model, \code{loglik} gives the reference objective on the log-likelihood scale
and \code{component_terms} lists the retained cure and latency columns.
}
\references{Heinze (2020). Firth (1993).}
\author{Changchang Xu}
\examples{
data(Simdata_6var, package = "mixcuref")
simdata <- transform(Simdata_6var, age10 = (AGE - 55) / 10)
model_formula <- survival::Surv(Time, CENS == 1) ~
  age10 + Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2

init <- c(3, rep(0, 6), -5, rep(0, 6), 1.5)
fit_ml <- mixcure.penal.est(model_formula, data = simdata, init = init)
estimates <- fit_ml$coefficients
start <- c(estimates$cure[, "coef"], estimates$surv[, "coef"],
           estimates$alpha[, "coef"])

mixcure.penal.1d.nested.lrt(
  model_formula, data = simdata, init0 = start, init1 = start
)
}
