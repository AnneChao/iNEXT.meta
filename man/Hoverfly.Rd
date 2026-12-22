\name{Hoverfly}
\alias{Hoverfly}
\docType{data}
\title{
  Hoverfly species incidence data
}
\description{
  This dataset contains hoverfly species incidence data
  (Massó Estaje et al. 2026) collected from 8 sites in Germany
  under two treatment conditions (Control and Enhanced).

  Although the original experimental design included 11 paired
  forest districts, only these 8 sites met the sample coverage
  threshold (0.8) used in Massó Estaje et al. (2026) and were
  retained to ensure reliable and consistent diversity estimates
  across TD, PD, and FD.

  The data are organized by site, treatment, patch, and sampling
  unit for meta-analysis of taxonomic, phylogenetic, and
  functional diversity.
}
\usage{data(Hoverfly)}
\format{
  \code{Hoverfly} is a data.frame with the following structure:

  \itemize{
    \item \code{Site}: Identifier of the study site.
    \item \code{Treatment}: Treatment category (Control or Enhanced).
    \item \code{Patch}: Identifier of the sampling patch (assemblage)
    within each site and treatment.
    \item \code{Sampling_unit}: Identifier of the sampling unit within
    each patch.
    \item Species columns: All remaining columns correspond to hoverfly
    species, with incidence recorded as 0 (non-detection) or
    1 (detection) for each sampling unit.
  }
}

\references{
  Massó Estaje, C., Rothacher, J., Vujić, A., Miličić, M.,
  Chao, A., Mitesser, O., Müller, J., Claßen, A.,
  and Steffan-Dewenter, I. (2026).
  Experimental enhancement of structural heterogeneity in
  forest landscapes promotes multidimensional hoverfly diversity.
  Journal of Applied Ecology, 63, e70252.
}


\details{
  Each row represents one sampling unit within a particular patch,
  site, and treatment combination.

  Multiple sampling units are recorded within each patch.
  For incidence-based diversity analysis, the sampling units within
  a patch provide the species detection history, while patches
  represent assemblages used in the meta-analysis.

  The \code{Sampling_unit} column is metadata and should not be
  treated as a species column.
}
\keyword{datasets}

