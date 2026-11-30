\name{mixcure_profile_model}
\alias{mixcure_profile_model}
\alias{mixcure_profile_fit}
\alias{mixcure_profile_ci}
\title{Fit and profile component-specific mixture cure models}
\usage{
mixcure_profile_model(formula, data = environment(formula), init = NULL,
                      cure_only = NULL, latency_only = NULL,
                      k.cure = NULL, k.surv = NULL)

mixcure_profile_fit(model, pl = FALSE, init = model$init,
                    fixed = numeric(), iterlim = 200, hessian = TRUE)

mixcure_profile_ci(model, fit, parameter, pl = FALSE,
                   level = 0.95, iterlim = 200)
}
\arguments{
  \item{formula}{Shared right-censored survival formula.}
  \item{data}{Data frame or environment supplying the formula variables.}
  \item{init}{Starting values in incidence, latency, and Weibull shape order.
    Model preparation accepts either the full design or the selected model.
    Fitting uses the selected model in the order of \code{model$init}.}
  \item{cure_only, latency_only}{Character vectors of formula terms assigned
    to incidence only or latency only. Unassigned terms enter both components.}
  \item{k.cure, k.surv}{Legacy one-based column positions to exclude from
    incidence or latency. Use these with a model specified by column position.}
  \item{model}{The result of \code{mixcure_profile_model()}.}
  \item{pl}{Use the Firth-type penalized likelihood if true.}
  \item{fixed}{Numeric vector of fixed values named by \code{names(model$init)}.}
  \item{iterlim}{Maximum number of iterations passed to \code{nlm()}.}
  \item{hessian}{Calculate the Hessian for the free parameters if true.}
  \item{fit}{Unconstrained fit from \code{mixcure_profile_fit()}.}
  \item{parameter}{Name or index of one parameter to profile.}
  \item{level}{Confidence level.}
}
\description{
Prepare the selected model, fit it with optional fixed coefficients, and
invert the profile likelihood ratio statistic. Profiling with a penalty
evaluates the determinant of the positive-definite observed information in
the same selected model as the unconstrained fit.
}
\value{
\code{mixcure_profile_model()} returns the compact starting vector, named
parameter indices for both components, the Weibull shape index, and the
objective function. \code{mixcure_profile_fit()} returns the minimized negative
objective and a vector of estimates including the fixed values. When requested,
its Hessian is for the free parameters. \code{mixcure_profile_ci()} returns
named lower and upper limits on the coefficient scale.
}
