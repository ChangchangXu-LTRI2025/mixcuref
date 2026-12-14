\name{separation.detection}
\alias{separation.detection}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
separation.detection
}
\description{
A function for identifying whether or not separation has occurred under MC model.
}
\usage{
separation.detection(obj, pl, nsteps)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{obj}{A list with components \code{formula}, \code{data}, and \code{init} for \code{mixcure.penal.est}.
}
  \item{pl}{if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
}
  \item{nsteps}{Number of refits, with the optimizer iteration limit increasing from 1 to \code{nsteps}.}
}
\details{
Assesses separation by refitting the specified mixture cure model. At each iteration
the maximum number of allowed IWLS iterations is fixed starting from 1 to nsteps. For each value
of iterlim (under mixcure.penal.est function), the estimated asymptotic standard errors are divided to the corresponding ones resulted for iterlim=1. Based on the results in Lesaffre & Albert (1989), if the sequence of ratios in any column of the resultant matrix diverges, then separation occurs and the maximum likelihood estimate for the corresponding parameter has value minus or plus infinity.}
\value{
A list with \code{cure} and \code{surv} matrices of estimated standard error ratios. Each matrix has \code{nsteps} rows.
}
\references{
Lesaffre E. and Albert A. Partial Separation in Logistic Discrimination. Journal of the Royal Statistical Society: Series B (Methodological) (1989); 51 (1): 109-116.
}
\author{
Changchang Xu
}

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

model <- list(formula = model_formula, data = simdata, init = start)
separation.detection(model, pl = FALSE, nsteps = 15L)
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.
