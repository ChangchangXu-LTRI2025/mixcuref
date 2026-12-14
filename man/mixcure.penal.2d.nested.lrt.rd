\name{mixcure.penal.2d.nested.lrt}
\alias{mixcure.penal.2d.nested.lrt}
\title{Joint likelihood ratio tests for paired mixture cure coefficients}
\description{
Tests whether both the cure and latency coefficients for an encoded design
column are zero using ordinary or Firth-type penalized likelihood. The
likelihood-ratio statistic uses a chi-square reference distribution with two
degrees of freedom.
}
\usage{
mixcure.penal.2d.nested.lrt(formula, data, init = NULL, pl = FALSE,
  loglik = NULL, iterlim = 200, cure_only = NULL, latency_only = NULL)
}
\arguments{
  \item{formula}{A right-censored survival formula containing every candidate covariate.}
  \item{data}{A data frame containing the response and covariates.}
  \item{init}{Initial parameters in incidence, latency, and Weibull shape order.
  Include a position for each design column in both components. The
  component-specific path can construct default initial values.}
  \item{pl}{Use Firth-type penalized likelihood if \code{TRUE}.}
  \item{loglik}{The reference log likelihood or penalized log likelihood. Supply
  this and \code{init} when using the original shared-design path. The
  component-specific path fits the reference model and checks a supplied
  \code{loglik} against it.}
  \item{iterlim}{Maximum number of iterations for each optimizer call.}
  \item{cure_only}{Character vector of formula terms to include in the cure
  predictor only. A factor term selects all its contrast columns.}
  \item{latency_only}{Character vector of formula terms to include in the
  latency predictor only. All other columns remain shared.}
}
\details{
The component-specific path tests only columns with a coefficient in both
components, including the intercept when it is shared. For each pair, it fixes
both coefficients at zero and re-estimates the remaining parameters. For a
penalized test, both coefficients remain represented in the selected information
matrix used for the penalty. Use \code{mixcure.penal.1d.nested.lrt()} to test
coefficients from covariates that occur in a single component.
}
\value{
An object of class \code{"mixcure.2d.nested.lrt"}. Its \code{coefficients}
matrix has rows for the constrained log likelihood or penalized log likelihood,
likelihood-ratio statistic, and p-value, with one column per shared design
column. A component-specific model without paired coefficients returns a
matrix with zero columns. For a component-specific model, \code{loglik} gives
the reference objective on the log-likelihood scale and \code{component_terms}
lists the retained cure and latency columns.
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

mixcure.penal.2d.nested.lrt(
  model_formula, data = simdata, init = start,
  loglik = estimates$alpha[, "loglik"]
)
}
