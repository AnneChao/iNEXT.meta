\name{Spider}
\alias{Spider}
\docType{data}
\title{
  Spider species abundance data
}
\description{
  This dataset contains spider species abundance data (Stör et al. 2026)
  collected from 11 sites in Germany under two treatment conditions
  (Control and Enhanced). Each site consists of a pair of landscapes:
  a control district and an ESBC (Enhancement of Structural Beta
  Complexity) treatment district. Each district comprises either 9
  or 15 patches.

  The data are organized by site, treatment, and patch for the
  meta-analysis of taxonomic, phylogenetic, and functional diversity.
}
\usage{data(Spider)}
\format{
  \code{Spider} is a data.frame with the following structure:

  \itemize{
    \item \code{Site}: Identifier of the study site.
    \item \code{Treatment}: Treatment category (Control or Enhanced).
    \item \code{Patch}: Identifier of the sampling patch within each
    site and treatment combination.
    \item Species columns: All remaining columns correspond to spider
    species, with non-negative integer values representing species
    abundances within each patch.
  }
}

\references{
  Stör, J.-L., Rothacher, J., Cadotte, M., Chao, A.,
  Huszarik, M., Junginger, M., Köstler-Albert, L.,
  Mitesser, O., Mori, A., Wild, C., and Müller, J. (2026).
  Temperate forest heterogeneity decreases local and landscape-scale
  spider diversity through habitat filtering despite increasing
  species turnover. Journal of Animal Ecology, 95, 1793-1806.
}


\details{
  Each row represents a sampling patch within a particular site
  and treatment combination.

  The \code{Patch} column is metadata and is excluded from the
  species abundance matrix during analysis.
}
\keyword{datasets}
