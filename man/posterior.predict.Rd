\name{posterior.predict}

\alias{posterior.predict}

\title{ Posterior Predictive Samples }

\description{
Provides samples from the posterior predictive distribution.  
}

\usage{
posterior.predict(object, iter = 1, ...)
}

\arguments{
  \item{object}{Object of class \code{bdgraph} fitted with \code{save = TRUE}.}
  \item{iter}{ number of predictions. }

  \item{\dots}{ additional parameters. }
}

\details{
  Prediction for Student-t fits is approximate. The function samples graphs
  according to their waiting weights, draws a precision matrix for each graph
  using a Gaussian scatter matrix, and generates a zero-centered Student-t
  draw using the fitted degrees of freedom. Older Student-t fits without a
  stored \code{nu} use \code{nu = 1}.
}

\references{
Mohammadi, R. and Wit, E. C. (2019). \pkg{BDgraph}: An \code{R} Package for Bayesian Structure Learning in Graphical Models, \emph{Journal of Statistical Software}, 89(3):1-30, \doi{10.18637/jss.v089.i03} 

Mohammadi, A. and Wit, E. C. (2015). Bayesian Structure Learning in Sparse Gaussian Graphical Models, \emph{Bayesian Analysis}, 10(1):109-138, \doi{10.1214/14-BA889}

Mohammadi, R., Massam, H. and Letac, G. (2023). Accelerating Bayesian Structure Learning in Sparse Gaussian Graphical Models, \emph{Journal of the American Statistical Association}, \doi{10.1080/01621459.2021.1996377} 
  
Dobra, A. and Mohammadi, R. (2018). Loglinear Model Selection and Human Mobility, \emph{Annals of Applied Statistics}, 12(2):815-845, \doi{10.1214/18-AOAS1164}

Vogels, L., Mohammadi, R., Schoonhoven, M., and Birbil, S.I. (2024) Bayesian Structure Learning in Undirected Gaussian Graphical Models: Literature Review with Empirical Comparison, \emph{Journal of the American Statistical Association}, \doi{10.1080/01621459.2024.2395504}

Mohammadi, R., Schoonhoven, M., Vogels, L., and Birbil, S.I. (2025) Scalable Bayesian Structure Learning for Gaussian Graphical Models Using Marginal Pseudo-likelihood, \emph{Bayesian Analysis}, \doi{10.1214/25-BA1561}

Mohammadi, A. et al (2017). Bayesian modelling of Dupuytren disease by using Gaussian copula graphical models, \emph{Journal of the Royal Statistical Society: Series C}, 66(3):629-645, \doi{10.1111/rssc.12171} 
}

\value{ 
a \code{matrix} containing the predictive draws.
}

\author{ Reza Mohammadi \email{a.mohammadi@uva.nl} and Ernst Wit }

\seealso{ \code{\link[BDgraph]{bdgraph}}, \code{\link[BDgraph]{bdgraph.mpl}}, \code{\link[BDgraph]{bdgraph.dw}} }

\examples{
\dontrun{
# Generating multivariate normal data from a 'random' graph
data.sim <- bdgraph.sim(n = 50, p = 6, size = 7, vis = TRUE)
   
bdgraph.obj <- bdgraph(data = data.sim, save = TRUE)
   
posterior.predict(bdgraph.obj, iter = 20)
}
}
