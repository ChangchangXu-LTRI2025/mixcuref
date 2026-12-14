\name{mixcure.penal.sep.est}
\alias{mixcure.penal.sep.est}
\title{
mixcure.penal.sep.est
}
\description{
Parameter estimation of MC model with different latency and incidence covariates via a nonlinear minimization function ('nlm'), which utilizes a newton-type algorithm for optimization of all parameters. Optimization is based on either the usual likelihood or the Firth-type penalized likelihood (FT-PL). In the FT-PL method, Jeffry's invariant prior was used for constructing the penalized likelihood.  For hypothesis testing, a simple Wald-type test statistic was employed here, assuming normality of distribution of the estimates. The standard errors are obtained by extracting the diagonals of variance-covariancematrix, calculated by inverting the numeric hessian matrix using nlm.}
\usage{
mixcure.penal.sep.est(formula, k.cure = NULL, k.surv = NULL, data,
                      init = NULL, pl = FALSE, iterlim = 200,
                      cure_only = NULL, latency_only = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
A shared right-censored survival formula of the form \code{Surv(time, status) ~ covariates}.
}
  \item{data}{
  a data object in the form of dataframe.
  }
  \item{k.cure}{One-based design-matrix column positions to exclude from incidence.
  }
  \item{k.surv}{One-based design-matrix column positions to exclude from latency.
  }
  \item{init}{
  Starting values for the full design, in incidence, latency, and Weibull shape
  order. The function discards the starting values of excluded coefficients.
  The default uses zero regression coefficients and a shape of one.
  }
  \item{pl}{
  if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
  }
  \item{iterlim}{
  specifies the number of maximum iterations for model parameter optimization. DEFAULT set to 200.
  }
  \item{cure_only}{Character vector of formula terms used only to model the log odds of cure.}
  \item{latency_only}{Character vector of formula terms used only to model the log hazard among susceptible individuals.}
}
\details{
Use term names or column positions to assign terms to components. Unassigned
terms enter both components. Assigning a factor by term name applies to all
of its contrasts. Column positions count the intercept when present. The
penalty, covariance matrix, and Wald intervals use the estimated parameters.
}
\value{
An object of class \code{mixcure} with the following elements.
\describe{
  \item{coefficients}{Tables for cure coefficients (\code{cure}), latency
  coefficients (\code{surv}), and Weibull shape (\code{alpha}). The shape
  table also records the maximized log likelihood or penalized log likelihood.}
  \item{cov}{Covariance matrix in incidence, latency, and shape order.}
}
}
\references{
Firth, D. Bias reduction of maximum likelihood estimates. Biometrika 1993; 80, 27-38.

Xu C, Bull SB. Penalized maximum likelihood inference under the mixture cure model in sparse data. Statistics in Medicine 2023; 42: 2134-2161.
}
\author{
Changchang Xu
}
\note{
1. Supported methods for objects of class of 'mixcure' include:
i) print.mixcure
ii) coef.mixcure
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
data(Simdata_6var, package = "mixcuref")
simdata <- transform(Simdata_6var, age10 = (AGE - 55) / 10)
model_formula <- survival::Surv(Time, CENS == 1) ~
  age10 + Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2

# Fit both components with the same six covariates.
init <- c(3, rep(0, 6), -5, rep(0, 6), 1.5)
fit_ml <- mixcure.penal.sep.est(model_formula, data = simdata, init = init)
fit_ple <- mixcure.penal.sep.est(model_formula, data = simdata,
                                init = init, pl = TRUE)
fit_ml$coefficients
fit_ple$coefficients
}
