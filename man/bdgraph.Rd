\name{bdgraph}
\alias{bdgraph}

\title{	Search algorithm in graphical models }
\description{
	As the main function of the \pkg{BDgraph} package, 
	this function consists of several MCMC sampling algorithms for Bayesian model determination in undirected graphical models. % based on birth-death MCMC method. 
	To speed up the computations, the birth-death MCMC sampling algorithms are implemented in parallel using \pkg{OpenMP} in \code{C++}.
}
\usage{
bdgraph(data, n = NULL, method = "ggm", algorithm = "bdmcmc", iter = 5000,
        burnin = iter / 2, not.cont = NULL, g.prior = 0.2, df.prior = 3,
        g.start = "empty", jump = NULL, save = FALSE,
        cores = NULL, threshold = 1e-8, verbose = TRUE, nu = 1)
}

\arguments{
	\item{data}{
	there are two options: (1) an (\eqn{n \times p}) \code{matrix} or a \code{data.frame} corresponding to the data, 
	(2) a symmetric (\eqn{p \times p}) scatter matrix \eqn{S=X'X}, where \eqn{X} is the data matrix
	(\eqn{n} is the sample size and \eqn{p} is the number of variables). 
	It also could be an object of class "\code{sim}", from function \code{\link[BDgraph]{bdgraph.sim}}.
	For \code{method = "ggm"}, symmetric input is interpreted as a scatter matrix regardless
	of dimnames. For \code{method = "gcgm"}, supply raw observations. This method treats
	symmetric input as observations.
	}

	\item{n}{number of observations. Supply it when \code{data} is a scatter matrix.
		For raw Gaussian observations, it defaults to the number of rows, and a supplied value must match that count.}
	  
	\item{method}{
		character with options "\code{ggm}" (default), "\code{gcgm}", and "\code{tgm}".
		Option "\code{ggm}" is for Gaussian graphical models based on Gaussianity assumption.
		Option "\code{gcgm}" is for Gaussian copula graphical models for the data that not follow Gaussianity assumption (e.g. continuous non-Gaussian, count, or mixed dataset).
		Option "\code{tgm}" fits a Student-t graphical model to raw observations without missing values, using \code{algorithm = "bdmcmc"} and \code{jump = 1}.
	}
	
	\item{algorithm}{
		character with two options "\code{bdmcmc}" (default) and "\code{rjmcmc}". 
		Option "\code{bdmcmc}" is based on birth-death MCMC algorithm.
		Option "\code{rjmcmc}" is based on reverible jump MCMC algorithm.
		Option "\code{bd-dmh}" is based on birth-death MCMC algorithm using double Metropolis Hasting.
		Option "\code{rj-dmh}" is based on reverible jump MCMC algorithm using double Metropolis Hasting.
	}
	
	\item{iter}{number of iterations for the sampling algorithm. For \code{method = "tgm"},
		each iteration either flips one edge or refreshes the parameters with the graph
		held fixed. A refresh has rate one. The state before the update is weighted by the
		reciprocal of the total event rate. If the prior fixes every edge, each iteration
		refreshes the parameters with weight one. For \code{method = "ggm"},
		\code{algorithm = "bdmcmc"}, and
		\code{jump = 1}, each iteration is either a single-edge jump or a fixed-graph
		precision refresh. A refresh has rate one. The current state is weighted by the
		reciprocal of the total event rate before the update. If the prior fixes every edge,
		each iteration refreshes the precision matrix with weight one.
		For Gaussian BDMCMC with \code{jump > 1} and movable edges, each iteration
		applies one batch of up to \code{jump} edge flips. The state before the batch
		contributes one waiting weight. Both \code{iter} and \code{burnin} count
		batches. The same \code{iter} can run more batches than under the previous
		edge-flip convention. If every edge is fixed, each iteration draws a precision
		matrix for that graph using the G-Wishart covariance projection and has weight one.
		For \code{method = "gcgm"}, \code{algorithm = "bdmcmc"}, and \code{jump = 1},
		each iteration counts one event. The event either flips one edge or refreshes
		the parameters with the graph held fixed. A refresh has rate one. The current
		state is weighted by the reciprocal of the total event rate. If the prior
		fixes every edge, each iteration refreshes the parameters with weight one.}
	\item{burnin}{number of initial iterations to discard. Both \code{iter} and
		\code{burnin} are rounded down and must satisfy \code{0 <= burnin < iter}.
		For Student-t and single-edge Gaussian copula BDMCMC, burn-in counts both parameter
		refreshes and edge flips. With \code{jump > 1} and movable edges, Gaussian copula BDMCMC
		and Gaussian or Gaussian copula BD-DMH count individual edge flips. Their
		batches stop at the burn-in and final iteration boundaries.}

	\item{not.cont}{ for the case \code{method = "gcgm"}, a vector with binary values in which \eqn{1} indicates not continuous variables. }

	\item{g.prior}{
		for determining the prior distribution of each edge in the graph. 
		There are two options: a single value between \eqn{0} and \eqn{1} (e.g. \eqn{0.5} as a noninformative prior) 
		or an (\eqn{p \times p}) matrix with elements between \eqn{0} and \eqn{1}.
		When every edge has prior probability 0 or 1, the graph is fixed. Each iteration
		updates the parameters conditional on that graph, with unit weight for each
		retained draw.
	}
	
	\item{df.prior}{
		degrees of freedom for the G-Wishart prior distribution \eqn{W_G(b,D)} of the precision matrix.
		Gaussian BDMCMC accepts fractional degrees of freedom greater than or equal to three.
		Single-edge Gaussian copula BDMCMC uses integer degrees of freedom and rounds
		fractional values down before computing the posterior degrees of freedom.
	}

	\item{g.start}{
		corresponds to a starting point of the graph. It could be an (\eqn{p \times p}) matrix, "\code{empty}" (default), or "\code{full}". 
		Option "\code{empty}" means the initial graph is an empty graph and "\code{full}" means a full graph. 
		It also could be an object with \code{S3} class "\code{bdgraph}" of \code{R} package \code{\link[BDgraph]{BDgraph}} or the class \code{"ssgraph"} of \code{R} package \code{\link[ssgraph:ssgraph]{ssgraph::ssgraph()}}; 
		this option can be used to run the sampling algorithm from the last objects of previous run (see examples).
		When the sampler uses a stored precision matrix, its dimensions must match
		the graph. If the precision is absent or incompatible with the graph after
		applying \code{g.prior}, the sampler initializes a precision for that graph.
	} 

	\item{jump}{
		it is only for the BDMCMC algorithm (\code{algorithm} = "\code{bdmcmc}").
		It is for simultaneously updating multiple links at the same time to update graph in the BDMCMC algorithm.
		For \code{method = "ggm"} and \code{algorithm = "bdmcmc"}, \code{jump} must
		be a single positive integer. An omitted or \code{NULL} value selects
		\code{jump = 1} for any number of variables.
		For \code{method = "tgm"}, an omitted or \code{NULL} value also selects
		\code{jump = 1}, and one is the only supported value.
	}	
	\item{save}{
		logical: if FALSE (default), the adjacency matrices are NOT saved. 
		If TRUE, the adjacency matrices after burn-in are saved.
	}
	\item{cores}{ number of cores to use for parallel execution. 
	   The case \code{cores} = "\code{all}" means all CPU cores to use for parallel execution. 
	   %The default is to use "all" CPU cores of the computer.
    }	
    \item{threshold}{threshold for convergence of the G-Wishart precision sampler.
        For single-edge Gaussian copula BDMCMC, it applies when drawing the starting
        precision. Subsequent precision refreshes use a Gibbs sweep.}
	\item{verbose}{ logical: if TRUE (default), report/print the MCMC running time. }
	\item{nu}{positive finite degrees of freedom of the Student-t likelihood for \code{method = "tgm"}.}
}

\details{
	Single-edge Gaussian and Gaussian copula BDMCMC use the common-neighbor Gamma approximation of
	Mohammadi, Massam and Letac (2023) for the ratio of G-Wishart prior
	normalizing constants with identity scale. The approximation is applied
	edge by edge. Its ratios can give different products along different
	sequences of moves between the same graphs, so inference is approximate
	in general.
}

\value{
	An object with \code{S3} class "\code{bdgraph}" is returned:
	
	\item{p_links}{ upper triangular matrix which corresponds the estimated posterior probabilities of all possible links. }
	
	\item{K_hat}{ posterior estimation of the precision matrix. }

	\item{nu}{Student-t degrees of freedom, included for \code{method = "tgm"}.}
	
	For the case "\code{save} = \code{TRUE}" is returned:

	\item{sample_graphs}{ vector of strings which includes the adjacency matrices of visited graphs after burn-in.}
	\item{graph_weights}{ vector which includes the waiting times of visited graphs after burn-in.
	                     See \code{log_weight_scale} for rescaled weights.}

	\item{all_graphs}{vector which includes the identity of the adjacency matrices for all iterations after burn-in. 
		  It is needed for monitoring the convergence of the BD-MCMC algorithm. For
		  single-edge Gaussian, Gaussian copula, and Student-t BDMCMC, consecutive
		  records can refer to the same graph when a refresh occurs.}

	\item{all_weights}{vector which includes the waiting times for all iterations after burn-in.
	                   It is needed for monitoring the convergence of the BD-MCMC algorithm.
	                   See \code{log_weight_scale} for rescaled weights.}
	\item{log_weight_scale}{For saved Gaussian BDMCMC fits with \code{jump > 1}, this
		field is present when a common rescaling is needed to keep the retained
		waiting weights and their total finite. It is the natural logarithm of
		the scale used to divide both \code{all_weights} and \code{graph_weights}.}
	\item{log_all_weights}{When rescaling is used, this vector contains the original
		log waiting weights for all iterations after burn-in, including those
		whose rescaled weight rounds to zero.}
}

\references{
Mohammadi, R. and Wit, E. C. (2019). \pkg{BDgraph}: An \code{R} Package for Bayesian Structure Learning in Graphical Models, \emph{Journal of Statistical Software}, 89(3):1-30, \doi{10.18637/jss.v089.i03} 

Mohammadi, A. and Wit, E. C. (2015). Bayesian Structure Learning in Sparse Gaussian Graphical Models, \emph{Bayesian Analysis}, 10(1):109-138, \doi{10.1214/14-BA889}

Mohammadi, R., Massam, H. and Letac, G. (2023). Accelerating Bayesian Structure Learning in Sparse Gaussian Graphical Models, \emph{Journal of the American Statistical Association}, \doi{10.1080/01621459.2021.1996377} 

Mohammadi, A. et al (2017). Bayesian modelling of Dupuytren disease by using Gaussian copula graphical models, \emph{Journal of the Royal Statistical Society: Series C}, 66(3):629-645, \doi{10.1111/rssc.12171}
  
Dobra, A. and Mohammadi, R. (2018). Loglinear Model Selection and Human Mobility, \emph{Annals of Applied Statistics}, 12(2):815-845, \doi{10.1214/18-AOAS1164}

Vogels, L., Mohammadi, R., Schoonhoven, M., and Birbil, S.I. (2024) Bayesian Structure Learning in Undirected Gaussian Graphical Models: Literature Review with Empirical Comparison, \emph{Journal of the American Statistical Association}, \doi{10.1080/01621459.2024.2395504}

Mohammadi, R., Schoonhoven, M., Vogels, L., and Birbil, S.I. (2025) Scalable Bayesian Structure Learning for Gaussian Graphical Models Using Marginal Pseudo-likelihood, \emph{Bayesian Analysis}, \doi{10.1214/25-BA1561}

Mohammadi, A. and Dobra A. (2017). The \code{R} Package \pkg{BDgraph} for Bayesian Structure Learning in Graphical Models, \emph{ISBA Bulletin}, 24(4):11-16
}

\author{ Reza Mohammadi \email{a.mohammadi@uva.nl} and Ernst Wit }

\seealso{ \code{\link[BDgraph]{bdgraph.mpl}}, \code{\link[BDgraph]{bdgraph.dw}}, \code{\link[BDgraph]{bdgraph.sim}}, \code{\link[BDgraph]{summary.bdgraph}}, \code{\link[BDgraph]{compare}} }

\examples{
\dontrun{
set.seed(10)

# - - Example 1

# Generating multivariate normal data from a 'random' graph
data.sim <- bdgraph.sim(n = 100, p = 10, size = 15, vis = TRUE)
   
bdgraph.obj <- bdgraph(data = data.sim, iter = 1000, save = TRUE)
  
summary(bdgraph.obj)

# Confusion Matrix
conf.mat(actual = data.sim, pred = bdgraph.obj)

conf.mat.plot(actual = data.sim, pred = bdgraph.obj)
   
# To compare our result with true graph
compare(bdgraph.obj, data.sim, main = c("Target", "BDgraph"), vis = T)

# Running algorithm with starting points from previous run
bdgraph.obj2 <- bdgraph(data = data.sim, g.start = bdgraph.obj)
    
compare(list(bdgraph.obj, bdgraph.obj2), data.sim,
        main = c("Target", "Frist run", "Second run"))

# - - Example 2

# Generating mixed data from a 'scale-free' graph
data.sim <- bdgraph.sim(n = 200, p = 7, type = "mixed", graph = "scale-free", vis = TRUE)
   
bdgraph.obj <- bdgraph(data = data.sim, method = "gcgm")
  
summary(bdgraph.obj)
   
compare(bdgraph.obj, data.sim, vis = T)

conf.mat(actual = data.sim, pred = bdgraph.obj)

conf.mat.plot(actual = data.sim, pred = bdgraph.obj)
}	  
}

\keyword{sampling algorithms}
\keyword{structure learning}
\keyword{iteration}
