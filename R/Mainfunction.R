#' Combining iNEXT and Meta-Analysis to Assess Treatment Effects
#'
#' @description
#' iNEXT.meta provides a meta-analysis framework for assessing treatment effects based on biodiversity data from treatment and control groups across multiple sites. The package encompasses three dimensions (\strong{3D}) of biodiversity: taxonomic diversity (\strong{TD}), phylogenetic diversity (\strong{PD}), and functional diversity (\strong{FD}). A unified framework based on Hill numbers (for TD) and their generalizations, Hill-Chao numbers (for PD and FD), is adopted in the package. TD quantifies the effective number of species, PD quantifies the effective total branch length, mean-PD (PD divided by tree depth) quantifies the effective number of lineages, and FD quantifies the effective number of virtual functional groups (or functional “species”). Thus, TD, mean-PD, and FD are all expressed in comparable units of species/lineage equivalents, allowing meaningful comparisons across the three dimensions of biodiversity. See Chao et al. (2021) for a review of this unified framework.
#'
#' For each of the three dimensions, the multiplicative decomposition of diversity (beta = gamma/alpha) is adopted for any non-negative diversity order q. The resulting 3D beta diversity is expressed in units of effective number of assemblages and quantifies the extent of among-assemblage differentiation, reflecting differences in the composition and abundances of species, lineages, or functional groups across assemblages. The theoretical development of the alpha, beta, and gamma components under this framework is detailed in Chao et al. (2023b), and a concise review is provided in Chao et al. (2023a).
#'
#' We use spider abundance data (Stör et al. 2026) and hoverfly incidence data (Massó Estaje et al. 2026) collected from 11 sites in Germany to illustrate the method. Each site consists of a pair of landscapes: a control district and an ESBC (Enhancement of Structural Beta Complexity) treatment district. Each district comprises either 9 or 15 patches. In the treatment districts, structural heterogeneity was enhanced through different combinations of local patch-scale manipulations of light and deadwood features, leading to greater between-patch heterogeneity at the landscape scale.
#'
#' In our illustrative data, gamma diversity quantifies diversity at the district level (control or ESBC treatment) and represents the effective number of species, lineages, or functional groups in a district. Alpha diversity quantifies mean diversity at the patch level and can be interpreted as the effective number of species, lineages, or functional groups per patch. Beta diversity quantifies compositional differentiation among patches and can be interpreted as the effective number of non-overlapping patches (patch equivalents). It ranges from 1 (all patches are compositionally identical) to the total number of patches involved in the decomposition (9 or 15).
#'
#' To account for differences in the number of patches across sites, taxonomic beta diversity is transformed into four classes of dissimilarity indices: 1–S (Jaccard-type turnover), 1-C (Sørensen-type non-overlap), 1-U (Jaccard-type non-overlap), and 1–V (Sørensen-type turnover); see Table 1 of Chao et al. (2019). These dissimilarity measures range from 0 (compositionally identical patches) to 1 (completely distinct patches), enabling direct comparisons across sites with different numbers of patches. Analogous transformations are applied to phylogenetic and functional beta diversity to obtain the corresponding dissimilarity indices.
#'
#' Just as observed species richness cannot be meaningfully compared across incompletely sampled datasets without standardization for sample completeness, neither can observed alpha, beta and gamma diversity or their associated dissimilarity measures. All these observed measures are affected by incomplete sampling, and appropriate standardization is therefore needed to ensure meaningful comparisons. In the iNEXT.meta approach, alpha, beta and gamma diversity, as well as the four classes of dissimilarities are rigorously standardized to a common level of sample coverage. The resulting standardized estimates for each site are then used in a meta-analysis to assess treatment effects.
#'
#' In our illustrative data, meta-analysis is performed across the study sites (11 sites for spiders and 8 sites for hoverflies) based on coverage-standardized 3D gamma, alpha and beta diversity or any of the four classes of dissimilarity measures. The treatment effect can be quantified as either the difference or the ratio of standardized diversities or dissimilarity estimates between the treatment and control districts. When treatment effects are quantified as the ratio of standardized estimates, users can further assess the relative contributions of the alpha and beta components to the corresponding treatment effect on gamma diversity.
#'
#' In summary, iNEXT.meta integrates coverage-standardized diversity estimation, meta-analysis, and visualization (e.g., forest plots) for the three diversity components (alpha, beta, and gamma) and four classes of dissimilarity indices (1–S,1–C, 1–U, 1–V), thereby enabling meaningful assessments of treatment effects across studies or sites with varying levels of sample completeness. The software provides the following features:
#'
#' \itemize{
#'   \item \strong{Coverage-standardized 3D diversity estimation:} Estimates alpha, beta, and gamma diversity, as well as four dissimilarity indices, at a common level of sample coverage to enable meaningful comparisons.
#'
#'   \item \strong{Meta-analysis:} Integrates treatment effects across multiple studies or sites to provide an overall assessment of treatment effects on biodiversity.
#'
#'   \item \strong{Forest plot visualization:} Visualizes site-specific and overall treatment effects, quantified as differences or ratios of coverage-standardized diversity or dissimilarity estimates between treatment and control groups.
#' }
#'
#' \emph{Note that iNEXT.meta requires sufficient data to yield reliable estimates. Datasets containing very few species or insufficient abundance or incidence information may not provide enough information for meaningful analysis.}
#'
#'
#' This package contains three main functions:
#' \enumerate{
#'   \item \code{\link{iNEXTbeta3Dmeta}()}: Computes coverage-standardized diversity and dissimilarity estimates, and performs meta-analysis of treatment effects across studies or sites.
#'   \item \code{\link{ggiNEXTmeta}()}: Visualizes the meta-analysis results using forest plots.
#'   \item \code{\link{DataInfobeta3Dmeta}()}: Provides basic data information for each reference sample and summarizes alpha-reference sample coverage at twice the reference sample size.
#' }
#' 
#' @author Anne Chao, Yu-Ti Lee, Keng-Lei Lin, Po-Yen Chuang
#'
#' Maintainer: Anne Chao \email{chao@stat.nthu.edu.tw}
#'
#'
#' @references
#' 
#' Chao, A., Chiu, C.-H., Hu, K.-H., and Zelený, D. (2023a). Revisiting Alwyn H. Gentry's forest transect data: a statistical sampling-model-based approach. Japanese Journal of Statistics and Data Science, 6, 861-884. \doi{10.1007/s42081-023-00214-1}
#'
#' Chao, A., Chiu, C.-H., Wu, S.-H., Huang, C. L., and Lin, Y.-C. (2019). Comparing two classes of alpha diversities and their corresponding beta and (dis)similarity measures, with an application to the Formosan sika deer (Cervus nippon taiouanus) reintroduction programme. Methods in Ecology and Evolution, 10, 1286-1297.
#'
#' Chao, A., Henderson, P. A., Chiu, C.-H., Moyes, F., Hu, K.-H., Dornelas, M., and Magurran, A. E. (2021). Measuring temporal change in alpha diversity: a framework integrating taxonomic, phylogenetic and functional diversity and the iNEXT.3D standardization. Methods in Ecology and Evolution, 12, 1926-1940.
#'
#' Chao, A., Lee, Y.-T., Lin, K.-L., and Chuang, P.-Y. (2026). iNEXT.meta Online: Combining iNEXT and Meta-Analysis. Software available from \url{https://sites.google.com/view/chao-lab-website/software/inext-meta}
#'
#' Chao, A., Thorn, S., Chiu, C.-H., Moyes, F., Hu, K.-H., Chazdon, R. L., Wu, J., Magnago, L. F. S., Dornelas, M., Zelený, D., Colwell, R. K., and Magurran, A. E. (2023b). Rarefaction and extrapolation with beta diversity under a framework of Hill numbers: The iNEXT.beta3D standardization. Ecological Monographs, e1588. \doi{10.1002/ecm.1588}
#'
#' Massó Estaje, C., Rothacher, J., Vujić, A., Miličić, M., Chao, A., Mitesser, O., Müller, J., Claßen, A., and Steffan-Dewenter, I. (2026). Experimental enhancement of structural heterogeneity in forest landscapes promotes multidimensional hoverfly diversity. Journal of Applied Ecology, 63, e70252.
#'
#' Stör, J.-L., Rothacher, J., Cadotte, M., Chao, A., Huszarik, M., Junginger, M., Köstler-Albert, L., Mitesser, O., Mori, A., Wild, C., and Müller, J. (2026). Temperate forest heterogeneity decreases local and landscape-scale spider diversity through habitat filtering despite increasing species turnover. Journal of Animal Ecology, 95, 1793-1806.
#'
#'
#' @name iNEXT.meta-package
#' @aliases iNEXT.meta
#' @docType package
#' @keywords package
NULL

#'
#' Data information for reference samples
#'
#' \code{DataInfobeta3Dmeta()} displays basic data information for each reference sample for taxonomic (TD), phylogenetic (PD), and functional (FD) diversity. The output includes sample size, observed species richness, estimated sample coverage, and additional information specific to the selected diversity dimension. For each study/site and treatment combination, the output includes the pooled assemblage (for gamma diversity) and the joint assemblage (for alpha diversity).
#'
#' Regardless of the selected diversity dimension (TD, PD, or FD), the function also summarizes TD-based estimated sample coverage of the alpha reference samples at twice the reference sample size across all study/site and treatment combinations.
#'
#'
#' @param data A data frame containing species abundance or incidence data from multiple studies/sites under two treatment conditions. The software automatically organizes the data into the corresponding groups and performs analyses based on the site, treatment, and patch identifiers.\cr
#' For \code{datatype = "abundance"}, each row represents an assemblage (patch). The standard input format has the first three columns identifying the study/site (\code{Site}), treatment condition (\code{Treatment}), and patch ID (\code{Patch}). The remaining columns contain observed species abundances, with each column header representing a species name or unique species identification code and 0 indicating that the species was not observed in a given patch. In the R interface, the \code{Patch} column may be omitted for abundance data because each row already represents a separate patch.\cr
#' For \code{datatype = "incidence_raw"}, each row represents a sampling unit within a patch. The standard input format has the first four columns identifying the study/site (\code{Site}), treatment condition (\code{Treatment}), patch ID (\code{Patch}), and sampling unit ID (\code{Sampling_unit}). The remaining columns contain species detection/non-detection records (1 = detection; 0 = non-detection). In the R interface, the \code{Sampling_unit} column may be omitted because each row already represents a separate sampling unit; the \code{Patch} column is required for incidence raw data.\cr
#' For incidence raw data, all-zero patches are retained. Within each site-treatment combination, all patches must have the same sampling-unit IDs (or the same number of sampling units in corresponding row order if IDs are omitted). Every site-treatment combination (for both data types) must contain at least two patches and at least one observation. Globally unobserved species are removed.
#' @param diversity Selection of the diversity type: \code{diversity = "TD"} for taxonomic diversity, \code{diversity = "PD"} for phylogenetic diversity, and \code{diversity = "FD"} for functional diversity.
#' @param datatype Type of input data: individual-based abundance data (\code{datatype = "abundance"}) or sampling-unit-based incidence data (\code{datatype = "incidence_raw"}). For each assemblage, abundance data consist of observed species abundances in an empirical sample of individuals (the reference sample). For incidence raw data, the reference sample consists of species detection/non-detection records across multiple sampling units within each patch. Default is \code{datatype = "abundance"}.
#' @param PDtree Required when \code{diversity = "PD"}. An ultrametric phylogenetic tree (an R \code{phylo} object) spanning all observed species across the datasets is required in addition to species abundance or incidence data. The tree can be imported from a file in Newick format. Species names in the phylogenetic tree must exactly match those in the corresponding species abundance or incidence data.
#' @param PDreftime Argument only for \code{diversity = "PD"} and \code{PDtype = "meanPD"}. A positive numerical value specifying the reference time for phylogenetic diversity. By default (\code{PDreftime = NULL}), the reference time is set to the depth of the phylogenetic tree (i.e., the age of the root).
#' @param PDtype Argument only for \code{diversity = "PD"}. Specifies the phylogenetic diversity measure: \code{PDtype = "meanPD"} for the effective number of lineages with a lineage length equal to the specified reference time, or \code{PDtype = "AUC"} for an overall measure obtained by integrating and averaging mean phylogenetic diversity over all plausible reference times, ranging from zero to the root age of the phylogenetic tree. Default is \code{PDtype = "AUC"}.
#' @param FDdistM Required when \code{diversity = "FD"}. A species pairwise distance matrix computed from species traits or other characteristics is required in addition to species abundance or incidence data. The matrix must cover all observed species, and its row and column names must match the observed species column names in the data. Distances must be symmetric, finite, between 0 and 1, with a zero diagonal.
#' @param FDtype Argument only for \code{diversity = "FD"}. Specifies the functional diversity measure: \code{FDtype = "tau_value"} for FD at a specified threshold of functional distinctiveness (distances exceeding the threshold are truncated to that threshold), or \code{FDtype = "AUC"} for an overall FD measure obtained by integrating the FD curve over all plausible values of tau, ranging from 0 to 1. Default is \code{FDtype = "AUC"}.
#' @param FDtau Argument only for \code{diversity = "FD"} and \code{FDtype = "tau_value"}. A numerical value between 0 and 1 specifying the threshold of functional distinctiveness. Any functional distance between a pair of species that exceeds Tau is truncated to Tau. By default (\code{FDtau = NULL}), Tau is set to dmean, which represents the mean distance between any two individuals randomly selected from the pooled data across all sites and treatments.
#'
#' @importFrom dplyr group_by summarise filter select across pick everything ungroup reframe pull
#' @importFrom tidyr unnest
#' @importFrom iNEXT.beta3D DataInfobeta3D
#' @importFrom magrittr %>%
#' @importFrom stringr str_to_title
#' @importFrom utils globalVariables
#'
#'
#'
#'
#' @return A list containing two components:
#' \itemize{
#'   \item \code{DataInfo}: a data frame displaying basic data information for each study/site and treatment combination, including the pooled assemblage (gamma reference sample) and the joint assemblage (alpha reference sample).
#'
#'   \item \code{Summary_Coverage}: a data frame summarizing the TD-based estimated sample coverage attained by extrapolating each alpha reference sample to twice its original sample size. The five reported values are the minimum (\code{C_Min}), 25th percentile (\code{C_25quantile}), median (\code{C_50quantile}), 75th percentile (\code{C_75quantile}), and maximum (\code{C_Max}).
#' }
#'
#' The coverage columns in \code{DataInfo} describe the selected diversity dimension as returned by the underlying estimator. Regardless of the selected diversity dimension, for abundance data, alpha coverage in \code{Summary_Coverage} is based on \code{SC(2n)} of the joint assemblage. For incidence data, alpha coverage is based on \code{SC(2T)} of the joint assemblage.
#'
#' For abundance data, the basic information in \code{DataInfo} shared by TD, PD, and FD includes:
#' \describe{
#'   \item{Site}{The individual study sites (e.g., B04, B05).}
#'   \item{Treatment}{The treatment condition (e.g., Enhanced or Control).}
#'   \item{Assemblage}{Pooled assemblage (for gamma diversity) or Joint assemblage (for alpha diversity).}
#'   \item{n}{The number of observed individuals in the reference sample (reference sample size).}
#'   \item{S.obs}{The number of observed species in the reference sample.}
#'   \item{SC(n)}{The estimated sample coverage in the reference sample.}
#'   \item{SC(2n)}{The estimated sample coverage for an extrapolated sample of twice the reference sample size.}
#' }
#' Additional information for each diversity dimension is described below.
#'
#' \itemize{
#'   \item TD: The first five species abundance frequency counts in the reference sample (\code{f1-f5}, e.g., f1 = number of singletons, f2 = number of doubletons).
#'   \item PD (\code{PDtype = "meanPD"}): The observed phylogenetic diversity (\code{PD.obs}), representing the total observed branch length; the observed mean phylogenetic diversity (\code{meanPD.obs}), calculated as \code{PD.obs / Reftime}; the numbers of singletons (\code{f1*}) and doubletons (\code{f2*}) in the node/branch abundance set; their corresponding total branch lengths (\code{g1} and \code{g2}); and the reference time (\code{Reftime}). If \code{PDreftime = NULL}, the depth of the phylogenetic tree pruned to species observed across all input sites and treatments is used as the common reference time for all sites and treatments.
#'   \item PD (\code{PDtype = "AUC"}): The upper integration limit (\code{Tmax}) for AUC-based phylogenetic diversity, corresponding to the root age of the phylogenetic tree spanning the pooled observed species. The lower integration limit is fixed at zero.
#'   \item FD (\code{FDtype = "AUC"}): The minimum distance (\code{dmin}) among all non-diagonal elements in the species pairwise distance matrix; the mean distance (\code{dmean}) between any two individuals randomly selected from the pooled data; and the maximum pairwise distance (\code{dmax}) among species in the distance matrix.
#'   \item FD (\code{FDtype = "tau_value"}): The numbers of singletons (\code{a1*}) and doubletons (\code{a2*}) in the functional abundances at the specified threshold of functional distinctiveness (\code{Tau}), as well as the total contributions of functional singletons (\code{h1}) and doubletons (\code{h2}) at that threshold.
#' }
#'
#'
#' For incidence raw data, the basic information in \code{DataInfo} shared by TD, PD, and FD includes Site, Treatment, Assemblage, and S.obs as described above, together with:
#' \describe{
#'   \item{T}{The number of sampling units in the reference sample (reference sample size for incidence data).}
#'   \item{U}{The total number of incidences in the reference sample.}
#'   \item{SC(T)}{The estimated sample coverage in the reference sample.}
#'   \item{SC(2T)}{The estimated sample coverage for an extrapolated sample of twice the reference sample size.}
#' }
#' For TD, the output also includes the first five species incidence frequency counts in the reference sample (\code{Q1-Q5}). For PD and FD, additional output information is analogous to that described above for abundance data.
#'
#'
#'
#' @examples
#' ## Examples 1 and 3: Taxonomic diversity for abundance data
#' data("Spider")
#' info_TD_abu <- DataInfobeta3Dmeta(
#'   data = Spider, diversity = "TD", datatype = "abundance")
#' head(info_TD_abu$DataInfo)
#' info_TD_abu$Summary_Coverage
#'
#' ## Examples 2 and 4: Taxonomic diversity for incidence_raw data
#' data("Hoverfly")
#' info_TD_inc <- DataInfobeta3Dmeta(
#'   data = Hoverfly, diversity = "TD", datatype = "incidence_raw")
#' head(info_TD_inc$DataInfo)
#' info_TD_inc$Summary_Coverage
#'
#' \donttest{
#' ## Example 5: Analyze the demo incidence data (Hoverfly) for phylogenetic diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_tree")
#' info_PD_AUC_inc <- DataInfobeta3Dmeta(
#'   data = Hoverfly, diversity = "PD", datatype = "incidence_raw",
#'   PDtree = Hoverfly_tree, PDtype = "AUC")
#' head(info_PD_AUC_inc$DataInfo)
#' info_PD_AUC_inc$Summary_Coverage
#'
#' ## Example 6: Analyze the demo incidence data (Hoverfly) for functional diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_distM")
#' info_FD_AUC_inc <- DataInfobeta3Dmeta(
#'   data = Hoverfly, diversity = "FD", datatype = "incidence_raw",
#'   FDdistM = Hoverfly_distM, FDtype = "AUC")
#' head(info_FD_AUC_inc$DataInfo)
#' info_FD_AUC_inc$Summary_Coverage
#'
#'
#' }
#' @export

DataInfobeta3Dmeta <- function(data, diversity = "TD", datatype = "abundance",
                               PDtree = NULL, PDreftime = NULL, PDtype = "AUC",
                               FDdistM = NULL, FDtype = "AUC", FDtau = NULL){
  
  if (!is.character(diversity) || length(diversity) != 1L || !diversity %in% c("TD", "PD", "FD"))
    stop("diversity must be TD, PD, or FD.", call. = FALSE)
  data <- prepare_meta_data(data, datatype)
  
  if (diversity == "PD" && !PDtype %in% c("meanPD", "AUC")) {
    stop(
      "Incorrect phylogenetic diversity type. Please use 'meanPD' or 'AUC'.",
      call. = FALSE
    )
  }
  
  if (diversity == "PD") {
    PDtree <- prepare_meta_tree(PDtree, data, datatype)
    if (PDtype == "meanPD") {
      if (is.null(PDreftime))
        PDreftime <- max(ape::node.depth.edgelength(PDtree))
      if (!valid_meta_scalar(PDreftime) || PDreftime <= 0)
        stop("PDreftime must be a positive finite number.", call. = FALSE)
    }
  }
  
  if (diversity == "FD" && !FDtype %in% c("tau_value", "AUC"))
    stop("Incorrect functional diversity type. Please use 'tau_value' or 'AUC'.", call. = FALSE)
  
  
  
  if (diversity == "FD") {
    FDdistM <- prepare_meta_distance(FDdistM, data, datatype)
    if (FDtype == "tau_value") {
      if (is.null(FDtau))
        FDtau <- default_fd_tau(data, datatype, FDdistM)
      if (!valid_meta_scalar(FDtau) || FDtau < 0 || FDtau > 1)
        stop("FDtau must be a single number between 0 and 1.", call. = FALSE)
    }
  }
  
  
  
  
  if (datatype == "abundance"){
    
    output <- data |>
      group_by(across(1:2)) |>
      summarise(
        mat = list(
          t(pick(everything())) %>%
            DataInfobeta3D(data = ., diversity, datatype = "abundance", PDtype,
                           PDtree, PDreftime, FDdistM, FDtype, FDtau) |>
            filter(Assemblage %in% c("Pooled assemblage", "Joint assemblage"))
        ),
        .groups = "drop"
      ) |>
      unnest(mat) |>
      select(-Dataset)
    
    if (diversity == "TD")
      C_vector <- output |>
        filter(Assemblage == "Joint assemblage") |>
        pull(`SC(2n)`)
    
  } else if (datatype == "incidence_raw") {
    
    output <- data |>
      group_by(across(1:3)) |>
      summarise(
        mat = list(t(pick(everything()))),
        .groups = "drop"
      ) |>
      group_by(across(1:2)) |>
      summarise(
        mat = list(mat),
        .groups = "keep"
      ) %>%
      reframe(
        mat %>%
          DataInfobeta3D(data = ., diversity, datatype = "incidence_raw", PDtype, 
                         PDtree , PDreftime, FDdistM, FDtype, FDtau) |>
          filter(Assemblage %in% c("Pooled assemblage", "Joint assemblage"))) |>
      select(-Dataset)
    
    if (diversity == "TD")
      C_vector <- output |>
        filter(Assemblage == "Joint assemblage") |>
        pull(`SC(2T)`)
  }else{
    stop('Please specify datatype = "abundance" or "incidence_raw".', call. = FALSE)
  }
  
  # Use TD reference coverage for a common target across all diversity dimensions.
  if (diversity != "TD") {
    summary_C <- DataInfobeta3Dmeta(data, diversity = "TD", datatype = datatype)$Summary_Coverage
    return(list(DataInfo = output, Summary_Coverage = summary_C))
  }
  C_vector <- C_vector[is.finite(C_vector)]
  if (!length(C_vector))
    stop("No finite alpha reference coverage was produced.", call. = FALSE)
  summary_C <- stats::quantile(C_vector, probs = c(0, 0.25, 0.5, 0.75, 1))
  
  summary_C <- as.data.frame(t(summary_C))
  
  colnames(summary_C) <- c("C_Min", "C_25quantile", "C_50quantile", "C_75quantile", "C_Max")
  
  return(list(DataInfo = output, Summary_Coverage = summary_C))
}

#' Meta-analysis of standardized 3D diversity between two treatments
#'
#' \code{iNEXTbeta3Dmeta()} provides a meta-analysis framework for assessing treatment effects based on biodiversity data from treatment and control groups across multiple sites. The package encompasses three dimensions (3D) of biodiversity: taxonomic diversity (TD), phylogenetic diversity (PD), and functional diversity (FD).
#'
#' For each of the three dimensions, the multiplicative decomposition of diversity (beta = gamma/alpha) is adopted for any non-negative diversity order q. The resulting 3D beta diversity is expressed in units of effective number of assemblages and quantifies the extent of among-assemblage differentiation, reflecting differences in the composition and abundances of species, lineages, or functional groups across assemblages. The theoretical development of the alpha, beta, and gamma components under this framework is detailed in Chao et al. (2023b), and a concise review is provided in Chao et al. (2023a).
#'
#' The treatment effect can be quantified as either the difference or the ratio of standardized diversities or dissimilarity estimates between the treatment and control districts. When treatment effects are quantified as the ratio of standardized estimates, users can further assess the relative contributions of the alpha and beta components to the corresponding treatment effect on gamma diversity.
#'
#' The function integrates coverage-standardized diversity estimation and meta-analysis for the three diversity components (alpha, beta, and gamma) and four classes of dissimilarity indices (\code{1-S}, \code{1-C}, \code{1-U}, \code{1-V}), thereby enabling meaningful assessments of treatment effects across studies or sites with varying levels of sample completeness.
#'
#' Because iNEXT.meta adopts the multiplicative diversity decomposition (gamma = alpha \eqn{\times} beta), the site-level treatment effect ratio for gamma diversity equals the product of the corresponding treatment ratios for alpha and beta diversity, i.e., \eqn{Ratio_{\gamma} = Ratio_{\alpha} \times Ratio_{\beta}} within each individual site. However, the pooled gamma ratio obtained from the meta-analysis may differ from the exact product of the pooled alpha and beta ratios because the weights assigned to individual sites generally differ among the three diversity components. Comparing the pooled treatment effect ratios across the gamma, alpha, and beta forest plots allows users to assess the relative contributions of patch-level diversity (alpha) and among-patch differentiation (beta) to the overall landscape-level treatment effect (gamma).
#'
#' @param data A data frame containing species abundance or incidence data from multiple studies/sites under two treatment conditions. The software automatically organizes the data into the corresponding groups and performs analyses based on the site, treatment, and patch identifiers.\cr
#' For \code{datatype = "abundance"}, each row represents an assemblage (patch). The standard input format has the first three columns identifying the study/site (\code{Site}), treatment condition (\code{Treatment}), and patch ID (\code{Patch}). The remaining columns contain observed species abundances, with each column header representing a species name or unique species identification code and 0 indicating that the species was not observed in a given patch. In the R interface, the \code{Patch} column may be omitted for abundance data because each row already represents a separate patch.\cr
#' For \code{datatype = "incidence_raw"}, each row represents a sampling unit within a patch. The standard input format has the first four columns identifying the study/site (\code{Site}), treatment condition (\code{Treatment}), patch ID (\code{Patch}), and sampling unit ID (\code{Sampling_unit}). The remaining columns contain species detection/non-detection records (1 = detection; 0 = non-detection). In the R interface, the \code{Sampling_unit} column may be omitted because each row already represents a separate sampling unit; the \code{Patch} column is required for incidence raw data.\cr
#' For incidence raw data, all-zero patches are retained. Within each site-treatment combination, all patches must have the same sampling-unit IDs (or the same number of sampling units in corresponding row order if IDs are omitted). Every site-treatment combination (for both data types) must contain at least two patches and at least one observation. Globally unobserved species are removed.
#'
#' @param treatment_order A character vector of length two specifying the order of the treatment labels (e.g., \code{c("Enhanced", "Control")}). The treatment effect is quantified as the ratio (first treatment divided by the second) or the difference (first treatment minus the second) between the corresponding standardized diversity or dissimilarity estimates.
#'
#' @param diversity Selection of the diversity type: \code{diversity = "TD"} for taxonomic diversity, \code{diversity = "PD"} for phylogenetic diversity, and \code{diversity = "FD"} for functional diversity.
#'
#' @param order.q A numerical value or vector specifying non-negative diversity orders. Default is \code{order.q = c(0, 1, 2)}.
#'
#' @param effect Effect size criterion: \code{effect = "ratio"} (the log response ratio is used in the meta-analysis) or \code{effect = "difference"} (the raw difference between treatments is used in the meta-analysis). The treatment effect is quantified as the ratio (first treatment divided by the second) or the difference (first treatment minus the second) between the corresponding standardized diversity or dissimilarity estimates. For ratios, site-specific and pooled estimates and confidence limits are back-transformed to the original ratio scale by exponentiation. Default is \code{effect = "ratio"}.
#'
#' @param datatype Type of input data: individual-based abundance data (\code{datatype = "abundance"}) or sampling-unit-based incidence data (\code{datatype = "incidence_raw"}). For each assemblage, abundance data consist of observed species abundances in an empirical sample of individuals (the reference sample). For incidence raw data, the reference sample consists of species detection/non-detection records across multiple sampling units within each patch. Default is \code{datatype = "abundance"}.
#' 
#' @param level A numerical value strictly between 0 and 1 specifying the common sample coverage level at which diversity and dissimilarity measures are standardized. By default (\code{level = NULL}), the software automatically determines the minimum sample coverage attained by extrapolating each reference sample to twice its original sample size (denoted by Cmin). However, if Cmin is below 0.50, the default coverage level is automatically set to the 25th percentile of these coverage values. If the 25th percentile is still below 0.50, the dataset is not recommended for analysis using iNEXT.meta. Sufficient data are required to obtain reliable estimates and meaningful comparisons.
#'
#' @param nboot An integer of at least 3 specifying the number of bootstrap replications used to estimate treatment-specific standard errors and construct confidence intervals for the meta-analysis. Default is \code{nboot = 10}. We recommend starting with the default setting (10 replications) to verify that the data are correctly formatted and to examine preliminary results before increasing the number of bootstrap replications (e.g., to 50 or 100) for final analyses intended for publication. AUC computations can be particularly time-consuming. Because bootstrap resampling involves random sampling, repeated runs using the same dataset and settings may yield slightly different standard error estimates and confidence intervals.
#'
#' @param conf A positive number smaller than 1 specifying the confidence level. Default is 0.95.
#'
#' @param PDtree Required when \code{diversity = "PD"}. An ultrametric phylogenetic tree (an R \code{phylo} object) spanning all observed species across the datasets is required in addition to species abundance or incidence data. The tree can be imported from a file in Newick format. Species names in the phylogenetic tree must exactly match those in the corresponding species abundance or incidence data.
#'
#' @param PDreftime Argument only for \code{diversity = "PD"} and \code{PDtype = "meanPD"}. A positive numerical value specifying the reference time for phylogenetic diversity. By default (\code{PDreftime = NULL}), the reference time is set to the depth of the phylogenetic tree (i.e., the age of the root).
#'
#' @param PDtype Argument only for \code{diversity = "PD"}. Specifies the phylogenetic diversity measure: \code{PDtype = "meanPD"} for the effective number of lineages with a lineage length equal to the specified reference time, or \code{PDtype = "AUC"} for an overall measure obtained by integrating and averaging mean phylogenetic diversity over all plausible reference times, ranging from zero to the root age of the phylogenetic tree. Default is \code{PDtype = "AUC"}.
#' 
#' @param PDcut_number Argument only for \code{diversity = "PD"} and \code{PDtype = "AUC"}. An integer specifying the number of equally spaced integration points used to compute the AUC over the interval from zero to the root age of the phylogenetic tree. Default is \code{PDcut_number = 30}, and the minimum is 10.
#'
#' @param FDdistM Required when \code{diversity = "FD"}. A species pairwise distance matrix computed from species traits or other characteristics is required in addition to species abundance or incidence data. The matrix must cover all observed species, and its row and column names must match the observed species column names in the data. Distances must be symmetric, finite, between 0 and 1, with a zero diagonal.
#'
#' @param FDtype Argument only for \code{diversity = "FD"}. Specifies the functional diversity measure: \code{FDtype = "tau_value"} for FD at a specified threshold of functional distinctiveness (distances exceeding the threshold are truncated to that threshold), or \code{FDtype = "AUC"} for an overall FD measure obtained by integrating the FD curve over all plausible values of tau, ranging from 0 to 1. Default is \code{FDtype = "AUC"}.
#'
#' @param FDtau Argument only for \code{diversity = "FD"} and \code{FDtype = "tau_value"}. A numerical value between 0 and 1 specifying the threshold of functional distinctiveness. Any functional distance between a pair of species that exceeds Tau is truncated to Tau. By default (\code{FDtau = NULL}), Tau is set to dmean, which represents the mean distance between any two individuals randomly selected from the pooled data across all sites and treatments.
#'
#' @param FDcut_number Argument only for \code{diversity = "FD"} and \code{FDtype = "AUC"}. An integer specifying the number of equally spaced integration points used to compute the AUC over the interval from 0 to 1. Default is \code{FDcut_number = 30}, and the minimum is 10.
#'
#'
#'
#' @import iNEXT.3D
#' @importFrom dplyr group_by group_split summarise filter select mutate ungroup rename rename_with bind_rows across everything
#' @importFrom purrr map map2_dfr map_dfr map_df imap
#' @importFrom stringr str_to_title
#' @importFrom tibble tibble
#' @importFrom stats qnorm
#' @importFrom metafor rma
#' @importFrom iNEXT.beta3D iNEXTbeta3D
#'
#' @return
#' \code{iNEXTbeta3Dmeta()} returns a list containing seven summary data frames for gamma, alpha, and beta diversity and four dissimilarity measures (\code{1-C}, \code{1-U}, \code{1-V}, and \code{1-S}), together with the target standardized sample coverage (\code{SC}). The summary components are named \code{Summary_Gamma}, \code{Summary_Alpha}, \code{Summary_Beta}, \code{Summary_1-C}, \code{Summary_1-U}, \code{Summary_1-V}, and \code{Summary_1-S}.
#' Each summary data frame displays site-level estimates standardized to the specified sample coverage level through interpolation or extrapolation, together with the corresponding meta-analysis results. The output columns are described below:
#' \describe{
#'   \item{Site}{The individual study sites (e.g., B04, B05). The final row, labeled \code{Meta-analysis}, displays the overall (pooled) meta-analysis result.}
#'   \item{Ratio / Difference}{The estimated treatment effect size, expressed as either the ratio or the difference between the standardized estimates for the two treatments, depending on the selected effect size criterion.}
#'   \item{SE}{The standard error of the estimated difference when Difference is selected, or the standard error of the estimated ratio on the logarithmic scale when Ratio is selected.}
#'   \item{LCL, UCL}{The lower and upper confidence limits, calculated using a normal approximation based on bootstrap estimates of treatment-specific standard errors. For Difference, confidence intervals are constructed on the difference scale. For Ratio, confidence intervals are constructed on the log-ratio scale and then back-transformed to the original ratio scale by exponentiation. The default confidence level is 0.95.}
#'   \item{Order.q}{The diversity order q.}
#'   \item{Diversity}{The diversity type: \code{"TD"}, \code{"meanPD"}, \code{"PD_AUC"}, \code{"FD_tau"}, or \code{"FD_AUC"}, as applicable.}
#'   \item{Treatment columns}{The estimated diversity or dissimilarity measures for the two respective treatments (e.g., Enhanced and Control), standardized to the specified common level of sample coverage. Column names follow \code{treatment_order}; pooled meta-analysis values are not provided for these columns.}
#'   \item{Weight}{The statistical weight (expressed as a percentage) assigned to each site in the meta-analysis. The overall meta-analysis row has a weight of 100\%.}
#'   \item{Effect}{The effect measure used to compare the two treatments, either \code{"Ratio"} or \code{"Difference"}.}
#' }
#' The \code{SC} component is a numeric value representing the target standardized sample coverage. Site-specific effects with non-finite effect estimates or non-positive or non-finite estimated variances are excluded from the meta-analysis. Ratio analysis additionally requires positive treatment estimates. At least two valid sites are required for a pooled result for each measure and diversity order.
#'
#' @examples
#' \donttest{
#' ## Example 1: Analyze the demo abundance data (Spider) for taxonomic diversity using the "Ratio" criterion
#' data("Spider")
#' set.seed(2026)
#' TD_abu_ratio <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' TD_abu_ratio$SC  
#' subset(TD_abu_ratio$Summary_Gamma, Order.q == 0)
#'
#' ## Example 2: Analyze the demo incidence data (Hoverfly) for taxonomic diversity using the "Ratio" criterion
#' data("Hoverfly")
#' set.seed(2026)
#' TD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' TD_inc_ratio$SC  
#' subset(TD_inc_ratio$Summary_Gamma, Order.q == 0)
#'
#' ## Example 3: Analyze the demo abundance data (Spider) for taxonomic diversity using the "Difference" criterion
#' data("Spider")
#' set.seed(2026)
#' TD_abu_difference <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "difference", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' TD_abu_difference$SC  
#' subset(TD_abu_difference$Summary_Alpha, Order.q == 0)
#'
#' ## Example 4: Analyze the demo incidence data (Hoverfly) for taxonomic diversity using the "Difference" criterion
#' data("Hoverfly")
#' set.seed(2026)
#' TD_inc_difference <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "difference", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' TD_inc_difference$SC  
#' subset(TD_inc_difference$Summary_Alpha, Order.q == 0)
#'
#' }
#' \dontrun{
#'
#' ## Example 5: Analyze the demo incidence data (Hoverfly) for phylogenetic diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_tree")
#' set.seed(2026)
#' PD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "PD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   PDtree = Hoverfly_tree, PDtype = "AUC", PDcut_number = 30)
#' PD_inc_ratio$SC  
#' subset(PD_inc_ratio$Summary_Gamma, Order.q == 0)
#'
#' ## Example 6: Analyze the demo incidence data (Hoverfly) for functional diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_distM")
#' set.seed(2026)
#' FD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "FD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   FDdistM = Hoverfly_distM, FDtype = "AUC", FDcut_number = 30)
#' FD_inc_ratio$SC  
#' subset(FD_inc_ratio$Summary_Gamma, Order.q == 0)
#'
#' ## Overall pooled treatment effect ratios for Spider
#' data("Spider")
#' data("Spider_tree")
#' set.seed(2026)
#' PD_abu_ratio <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "PD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   PDtree = Spider_tree, PDtype = "AUC", PDcut_number = 30)
#' PD_abu_ratio$SC  
#' subset(PD_abu_ratio$Summary_Gamma, Order.q == 0)
#'
#' 
#' data("Spider")
#' data("Spider_distM")
#' set.seed(2026)
#' FD_abu_ratio <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "FD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   FDdistM = Spider_distM, FDtype = "AUC", FDcut_number = 30)
#' FD_abu_ratio$SC  
#' subset(FD_abu_ratio$Summary_Gamma, Order.q == 0)
#'
#' ## Overall pooled ratios across TD, PD and FD for all three orders
#' pooled_ratios <- function(fit) {
#'   do.call(rbind, lapply(c("Gamma", "Alpha", "Beta", "1-S"), function(type) {
#'     tab <- fit[[paste0("Summary_", type)]]
#'     if (is.null(tab) || !nrow(tab)) return(NULL)
#'     tab <- tab[tab$Site == "Meta-analysis", , drop = FALSE]
#'     if (!nrow(tab)) return(NULL)
#'     data.frame(Measure = type, Order.q = tab$Order.q,
#'                Ratio = tab$Ratio, LCL = tab$LCL, UCL = tab$UCL,
#'                Significant = tab$LCL > 1 | tab$UCL < 1)
#'   }))
#' }
#' lapply(list(TD = TD_abu_ratio, PD_AUC = PD_abu_ratio,
#'             FD_AUC = FD_abu_ratio), pooled_ratios)
#' lapply(list(TD = TD_inc_ratio, PD_AUC = PD_inc_ratio,
#'             FD_AUC = FD_inc_ratio), pooled_ratios)
#'
#' }
#' @export

iNEXTbeta3Dmeta <- function(data, treatment_order, diversity = "TD", order.q = c(0, 1, 2),
                            effect = "ratio", datatype = "abundance", level = NULL, 
                            nboot = 10, conf = 0.95, PDtree = NULL,
                            PDreftime = NULL, PDtype = "AUC", PDcut_number = 30,
                            FDdistM = NULL, FDtype = "AUC", FDtau = NULL,
                            FDcut_number = 30) 
{
  
  if (!is.character(diversity) || length(diversity) != 1L || !diversity %in% c("TD", "PD", "FD"))
    stop("diversity must be TD, PD, or FD.", call. = FALSE)
  data <- prepare_meta_data(data, datatype)
  
  if (diversity == "PD" && !PDtype %in% c("meanPD", "AUC"))
    stop("Incorrect phylogenetic diversity type. Please use 'meanPD' or 'AUC'.", call. = FALSE)
  if (diversity == "FD" && !FDtype %in% c("tau_value", "AUC"))
    stop("Incorrect functional diversity type. Please use 'tau_value' or 'AUC'.", call. = FALSE)
  if (diversity == "PD" && PDtype == "AUC" &&
      (!is.numeric(PDcut_number) || length(PDcut_number) != 1L || is.na(PDcut_number) ||
       !is.finite(PDcut_number) || PDcut_number < 10 || PDcut_number %% 1 != 0))
    stop("PDcut_number must be an integer of at least 10.", call. = FALSE)
  if (diversity == "FD" && FDtype == "AUC" &&
      (!is.numeric(FDcut_number) || length(FDcut_number) != 1L || is.na(FDcut_number) ||
       !is.finite(FDcut_number) || FDcut_number < 10 || FDcut_number %% 1 != 0))
    stop("FDcut_number must be an integer of at least 10.", call. = FALSE)
  if (!is.numeric(nboot) || length(nboot) != 1L || is.na(nboot) ||
      !is.finite(nboot) || nboot < 3 || nboot %% 1 != 0)
    stop("nboot must be an integer of at least 3.", call. = FALSE)
  if (!is.numeric(order.q) || !length(order.q) ||
      any(!is.finite(order.q)) || any(order.q < 0))
    stop("order.q must contain finite non-negative numerical values.",
         call. = FALSE)
  order.q <- sort(unique(order.q))
  if (!valid_meta_scalar(conf) || conf <= 0 || conf >= 1)
    stop("conf must be a single number strictly between 0 and 1.", call. = FALSE)
  if (!is.character(effect) || length(effect) != 1L || !effect %in% c("ratio", "difference"))
    stop("effect must be 'ratio' or 'difference'.", call. = FALSE)
  if (!is.null(level) && (!is.numeric(level) || length(level) != 1L ||
                          is.na(level) || !is.finite(level) || level <= 0 || level >= 1))
    stop("level must be a single value strictly between 0 and 1.", call. = FALSE)
  if (!is.character(treatment_order) || length(treatment_order) != 2 ||
      anyNA(treatment_order) || anyDuplicated(treatment_order) ||
      !setequal(treatment_order, unique(as.character(data[[2]]))) ||
      !all(treatment_order %in% unique(data[[2]])))
    stop("Invalid treatment_order.", call. = FALSE)
  if (any(!vapply(split(data[[2]], data[[1]], drop = TRUE),
                  function(z) all(treatment_order %in% z), logical(1))))
    stop("Each site must contain both treatments.", call. = FALSE)
  
  
  
  if (diversity == "PD") {
    PDtree <- prepare_meta_tree(PDtree, data, datatype)
    if (PDtype == "meanPD") {
      if (is.null(PDreftime))
        PDreftime <- max(ape::node.depth.edgelength(PDtree))
      if (!valid_meta_scalar(PDreftime) || PDreftime <= 0)
        stop("PDreftime must be a positive finite number.", call. = FALSE)
    }
  }
  
  if (diversity == "FD") {
    FDdistM <- prepare_meta_distance(FDdistM, data, datatype)
    if (FDtype == "tau_value") {
      if (is.null(FDtau))
        FDtau <- default_fd_tau(data, datatype, FDdistM)
      if (!valid_meta_scalar(FDtau) || FDtau < 0 || FDtau > 1)
        stop("FDtau must be a single number between 0 and 1.", call. = FALSE)
    }
  }
  
  info <- DataInfobeta3Dmeta(data, diversity = "TD", datatype = datatype)
  
  
  C_available <- as.numeric(
    unlist(info$Summary_Coverage, use.names = FALSE)
  )
  
  C_min <- C_available[1]
  C_25 <- C_available[2]
  
  if (is.null(level)) {
    level <- if (C_min < 0.5) C_25 else C_min
  }
  
  if (!valid_meta_scalar(level) || level <= 0 || level >= 1)
    stop("The selected coverage must be strictly between 0 and 1; specify level explicitly.", call. = FALSE)
  
  if (C_25 < 0.5) {
    warning(
      "The 25th percentile of reference sample coverage is below 0.5. ",
      "This dataset is not recommended for analysis using iNEXT.meta.",
      call. = FALSE
    )
  }
  
  
  get_sites <- function(treatment) {
    
    x <- data[data[[2]] == treatment, , drop = FALSE]
    
    split(x, x[[1]], drop = TRUE) |>
      lapply(function(s) {
        
        if (datatype == "abundance") {
          return(t(dplyr::select(s, -(1:2))))
        }
        
        # Each Patch represents an incidence assemblage
        patch_list <- split(s, s[[3]], drop = TRUE) |>
          lapply(function(p) {
            t(dplyr::select(p, -(1:3)))
          })
        
        return(patch_list)
      })
  }
  
  calc <- function(treatment) {
    res <- iNEXT.beta3D::iNEXTbeta3D(
      get_sites(treatment), diversity = diversity, q = order.q,
      datatype = datatype, level = level, base = "coverage", by_pair = FALSE,
      nboot = nboot, conf = conf,
      PDtree = PDtree, PDreftime = PDreftime, PDtype = PDtype,
      PDcut_number = PDcut_number, FDdistM = FDdistM, FDtype = FDtype,
      FDtau = FDtau, FDcut_number = FDcut_number)
    purrr::map(res, ~ purrr::imap(.x, function(z, key) {
      z <- dplyr::mutate(z, Type = stringr::str_to_title(key))
      dplyr::rename_with(z, ~ ifelse(.x %in% c("Gamma", "Alpha", "Beta", "Dissimilarity"),
                                     "qD", .x))
    })) |> purrr::map_dfr(dplyr::bind_rows)
  }
  a <- calc(treatment_order[1]); b <- calc(treatment_order[2])
  types <- c("Gamma", "Alpha", "Beta", "1-C", "1-U", "1-V", "1-S")
  
  output <- lapply(types, function(type) {
    x <- merge(dplyr::filter(a, Type == type), dplyr::filter(b, Type == type),
               by = c("Dataset", "Order.q"), suffixes = c("_T1", "_T2"))
    if (!nrow(x)) return(data.frame())
    if (effect == "ratio") {
      x <- x[is.finite(x$qD_T1) & is.finite(x$qD_T2) & x$qD_T1 > 0 & x$qD_T2 > 0, , drop = FALSE]
      if (!nrow(x)) return(data.frame())
      x$Effect <- log(x$qD_T1 / x$qD_T2)
      x$vi <- log1p((x$s.e._T1 / x$qD_T1)^2 + (x$s.e._T2 / x$qD_T2)^2)
    } else if (effect == "difference") {
      x$Effect <- x$qD_T1 - x$qD_T2
      x$vi <- x$s.e._T1^2 + x$s.e._T2^2
    } else stop("Invalid effect.", call. = FALSE)
    x <- x[is.finite(x$Effect) & is.finite(x$vi) & x$vi > 0, , drop = FALSE]
    if (!nrow(x)) return(data.frame())
    
    purrr::map_dfr(split(x, x$Order.q), function(z) {
      if (nrow(z) < 2L) {
        warning(sprintf("%s, q = %s: fewer than two valid sites; no pooled estimate.", type, z$Order.q[1]), call. = FALSE)
        return(data.frame())
      }
      fit <- metafor::rma(yi = z$Effect, vi = z$vi, method = "FE",
                          level = conf * 100)
      weight <- (1 / z$vi) / sum(1 / z$vi) * 100
      zscore <- stats::qnorm(1 - (1 - conf) / 2)
      eff <- c(z$Effect, as.numeric(fit$beta))
      se <- c(sqrt(z$vi), as.numeric(fit$se))
      lower <- c(z$Effect - zscore * sqrt(z$vi), as.numeric(fit$ci.lb))
      upper <- c(z$Effect + zscore * sqrt(z$vi), as.numeric(fit$ci.ub))
      is_ratio <- identical(effect, "ratio")
      if (is_ratio) {
        estimates <- exp(eff)
        lower <- exp(lower); upper <- exp(upper)
      } else estimates <- eff
      ans <- data.frame(
        Site = c(as.character(z$Dataset), "Meta-analysis"),
        Estimate = estimates, SE = se, LCL = lower, UCL = upper,
        Order.q = rep(z$Order.q[1], nrow(z) + 1L),
        Diversity = rep(as.character(z$Diversity_T1[1]), nrow(z) + 1L),
        T1 = c(z$qD_T1, NA_real_), T2 = c(z$qD_T2, NA_real_),
        Weight = c(weight, 100),Effect = if (is_ratio) "Ratio" else "Difference",
        check.names = FALSE)
      names(ans)[2] <- if (is_ratio) "Ratio" else "Difference"
      names(ans)[8:9] <- treatment_order
      ans
    })
  })
  names(output) <- paste0("Summary_", types)
  output$SC <- level
  output
}

#' Forest plots for meta-analysis of standardized 3D diversity
#'
#' \code{ggiNEXTmeta()} visualizes the meta-analysis results using forest plots.
#'
#' For each site, the forest plot displays the estimated treatment effect size (represented by a solid square) and its confidence interval (represented by a horizontal line extending from the square). The corresponding numerical values are displayed on the right-hand side of the plot, along with the weight assigned to each site in the meta-analysis. The diamond at the bottom of the plot represents the overall (pooled) effect size estimated from the meta-analysis, with its center indicating the pooled estimate and its width representing the corresponding confidence interval. The numerical values of the pooled estimate and its confidence limits are also displayed on the right-hand side of the plot.
#'
#' The vertical reference line indicates no treatment effect and is located at 0 for Difference (linear scale) and 1 for Ratio (logarithmic scale). An overall treatment effect is statistically significant at the specified confidence level when the confidence interval [LCL, UCL] does not contain the reference value (i.e., the diamond lies entirely to the right or left of the reference line). A confidence interval lying entirely to the right of the reference value indicates that the selected diversity or dissimilarity measure is significantly higher in the first treatment than in the second treatment, whereas an interval lying entirely to the left of the reference value indicates the reverse. When a confidence interval contains the reference value, this does not necessarily imply the absence of a treatment effect. If either confidence limit extends beyond the displayed axis range, an arrow is displayed to indicate that the confidence interval extends beyond the plotting range.
#'
#' @param output The output of the \code{iNEXTbeta3Dmeta()} function. The sample coverage used for standardization is automatically extracted from the output and displayed as a percentage in the forest plot title.
#' @param order.q A numerical value specifying the diversity order to be displayed in the forest plot. The specified value must be available in the output of \code{iNEXTbeta3Dmeta()}.
#' @param num_round The number of decimal places used to display numerical values in the forest plot. Default is 3.
#' @param range An optional numeric vector of length two specifying the lower and upper limits for clipping confidence intervals. For response-ratio plots, both values must be positive. Default is \code{NULL}. If a confidence limit extends beyond the displayed axis range, an arrow indicates that the confidence interval extends beyond the plotting range.
#' @param type A character string specifying the diversity or dissimilarity measure to be displayed: \code{"Gamma"}, \code{"Alpha"}, \code{"Beta"}, \code{"1-C"}, \code{"1-U"}, \code{"1-V"}, or \code{"1-S"}. A measure must be explicitly specified.
#'
#' @importFrom dplyr filter
#' @importFrom rlang .env
#' @importFrom forestplot forestplot fp_set_style fp_add_header fp_append_row fp_decorate_graph fp_set_zebra_style fp_add_lines fpTxtGp
#' @importFrom tibble tibble
#' @importFrom magrittr %>%
#' @importFrom grid grid.text gpar
#' @importFrom gridExtra grid.arrange
#'
#'
#'
#' @return A forest plot displaying the estimated treatment effect size and confidence interval for each study/site, the corresponding statistical weights, and the overall (pooled) meta-analysis result. Depending on the effect size criterion selected in \code{iNEXTbeta3Dmeta()}, the effect measure is displayed as either a difference or a response ratio.
#'
#'
#' @examples
#' \donttest{
#' ## Example 1: Analyze the demo abundance data (Spider) for taxonomic diversity using the "Ratio" criterion
#' data("Spider")
#' set.seed(2026)
#' TD_abu_ratio <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Gamma")
#' ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Alpha")
#' ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Beta")
#' ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "1-S")
#'
#' ## Example 2: Analyze the demo incidence data (Hoverfly) for taxonomic diversity using the "Ratio" criterion
#' data("Hoverfly")
#' set.seed(2026)
#' TD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' ggiNEXTmeta(TD_inc_ratio, order.q = 0, type = "Gamma")
#' ggiNEXTmeta(TD_inc_ratio, order.q = 0, type = "Alpha")
#' ggiNEXTmeta(TD_inc_ratio, order.q = 0, type = "Beta")
#' ggiNEXTmeta(TD_inc_ratio, order.q = 0, type = "1-S")
#'
#' ## Example 3: Analyze the demo abundance data (Spider) for taxonomic diversity using the "Difference" criterion
#' data("Spider")
#' set.seed(2026)
#' TD_abu_difference <- iNEXTbeta3Dmeta(
#'   data = Spider, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "difference", datatype = "abundance", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' ggiNEXTmeta(TD_abu_difference, order.q = 0, type = "Alpha")
#'
#' ## Example 4: Analyze the demo incidence data (Hoverfly) for taxonomic diversity using the "Difference" criterion
#' data("Hoverfly")
#' set.seed(2026)
#' TD_inc_difference <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
#'   effect = "difference", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95)
#' ggiNEXTmeta(TD_inc_difference, order.q = 0, type = "Alpha")
#'
#' }
#' \dontrun{
#'
#' ## Example 5: Analyze the demo incidence data (Hoverfly) for phylogenetic diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_tree")
#' set.seed(2026)
#' PD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "PD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   PDtree = Hoverfly_tree, PDtype = "AUC", PDcut_number = 30)
#' ggiNEXTmeta(PD_inc_ratio, order.q = 0, type = "Gamma")
#' ggiNEXTmeta(PD_inc_ratio, order.q = 0, type = "Alpha")
#' ggiNEXTmeta(PD_inc_ratio, order.q = 0, type = "Beta")
#' ggiNEXTmeta(PD_inc_ratio, order.q = 0, type = "1-S")
#'
#' ## Example 6: Analyze the demo incidence data (Hoverfly) for functional diversity using the "Ratio" criterion
#' data("Hoverfly")
#' data("Hoverfly_distM")
#' set.seed(2026)
#' FD_inc_ratio <- iNEXTbeta3Dmeta(
#'   data = Hoverfly, diversity = "FD", order.q = c(0, 1, 2),
#'   effect = "ratio", datatype = "incidence_raw", level = NULL,
#'   nboot = 10, treatment_order = c("Enhanced", "Control"),
#'   conf = 0.95,
#'   FDdistM = Hoverfly_distM, FDtype = "AUC", FDcut_number = 30)
#' ggiNEXTmeta(FD_inc_ratio, order.q = 0, type = "Gamma")
#' ggiNEXTmeta(FD_inc_ratio, order.q = 0, type = "Alpha")
#' ggiNEXTmeta(FD_inc_ratio, order.q = 0, type = "Beta")
#' ggiNEXTmeta(FD_inc_ratio, order.q = 0, type = "1-S")
#'
#'
#' }
#' @export

ggiNEXTmeta <- function(output, order.q, num_round = 3, range = NULL, type = NULL)
{
  
  level <- output$SC
  
  if(is.null(type)){
    stop('Please specify type = "Gamma", "Alpha", "Beta", "1-C", "1-U", "1-V", or "1-S".', call. = FALSE)
  }
  
  if (length(type) != 1L || !type %in% c("Gamma", "Alpha", "Beta", "1-C", "1-U", "1-V", "1-S"))
    stop("Invalid diversity or dissimilarity type.", call. = FALSE)
  output <- output[paste("Summary", type, sep = "_")]
  meta_output <- output[[1]]
  
  if (is.null(meta_output) || !nrow(meta_output))
    stop("No valid meta-analysis results are available for this measure.", call. = FALSE)
  
  meta_output <- meta_output |>
    dplyr::filter(.data$Order.q == .env$order.q)
  
  if(nrow(meta_output) == 0){
    stop(paste0("order.q = ", order.q, " is not available in the output."), call. = FALSE)
  }
  
  if("Ratio" %in% names(meta_output)){
    effect_type <- "Ratio"
    effect_value <- meta_output$Ratio
    xlog_value <- TRUE
    zero_value <- 1
  }else if("Difference" %in% names(meta_output)){
    effect_type <- "Difference"
    effect_value <- meta_output$Difference
    xlog_value <- FALSE
    zero_value <- 0
  }else{
    stop('The output must contain either a "Ratio" or "Difference" column.', call. = FALSE)
  }
  
  if(!is.null(range)){
    if(!is.numeric(range) || length(range) != 2L || any(!is.finite(range)) || range[1] >= range[2])
      stop('"range" must contain two increasing finite numerical values.', call. = FALSE)
    if(effect_type == "Ratio" && any(range <= 0)){
      stop('For ratio plots, both values in "range" must be greater than 0.', call. = FALSE)
    }
  }
  
  # meta_note_q <- paste0(
  #   meta_output[nrow(meta_output), 1], " (Q = ", meta_note$Q_val,
  #   ", df = ", meta_note$df_val, ", p = ", meta_note$p_val,
  #   "; I2 = ", meta_note$I2_val, ", tau2 = ", meta_note$tau2_val, ")"
  # )
  
  name <- colnames(meta_output)[1]
  name_treat <- colnames(meta_output)[c(8, 9)]
  ll <- nrow(meta_output)
  name_site <- meta_output[, 1][-ll]
  diversity <- meta_output$Diversity[1]
  order <- meta_output$Order.q[1]
  
  if(is.null(level)){
    plot_title <- paste0(
      "[", effect_type, "] ", diversity, " ", type
    )
  }else{
    level_show <- if(level <= 1) round(level * 100, 2) else level
    
    plot_title <- paste0(
      "[", effect_type, "] ", diversity, " ", type,
      " (SC = ", level_show, "%)"
    )
  }
  
  forestplot_q <- tibble::tibble(
    mean = effect_value[-ll],
    lower = meta_output$LCL[-ll],
    upper = meta_output$UCL[-ll],
    study = name_site,
    q_T1 = round(meta_output[, 8][-ll], num_round),
    q_T2 = round(meta_output[, 9][-ll], num_round),
    Effect = round(effect_value[-ll], num_round),
    LCL = round(meta_output$LCL[-ll], num_round),
    UCL = round(meta_output$UCL[-ll], num_round),
    Weight = paste0(round(meta_output$Weight[-ll], 2), "%")
  )
  
  if(is.null(range)){
    plot_range <- c(meta_output$LCL, meta_output$UCL, zero_value)
    plot_range <- plot_range[is.finite(plot_range)]
    
    if(effect_type == "Ratio"){
      plot_range <- plot_range[plot_range > 0]
    }
    
    plot_range <- base::range(plot_range)
  }else{
    plot_range <- range
  }
  
  fig <- forestplot_q |>
    forestplot::forestplot(
      labeltext = c(study, q_T1, q_T2, Effect, LCL, UCL, Weight),
      title = plot_title,
      clip = plot_range,
      zero = zero_value,
      xlog = xlog_value
    ) |>
    forestplot::fp_set_style(
      txt_gp = forestplot::fpTxtGp(ticks = grid::gpar(cex = 1))
    ) |>
    forestplot::fp_add_header(
      study = c("", name),
      q_T1 = c(paste0(diversity, " (q = ", order, ")"), name_treat[1]),
      q_T2 = c(paste0(diversity, " (q = ", order, ")"), name_treat[2]),
      Effect = c("", effect_type),
      LCL = c("", "LCL"),
      UCL = c("", "UCL"),
      Weight = c("", "Weight")
    ) |>
    forestplot::fp_append_row(
      mean = effect_value[ll],
      lower = meta_output$LCL[ll],
      upper = meta_output$UCL[ll],
      study = "Meta analysis",
      Effect = round(effect_value[ll], num_round),
      LCL = round(meta_output$LCL[ll], num_round),
      UCL = round(meta_output$UCL[ll], num_round),
      is.summary = TRUE
    ) |>
    forestplot::fp_decorate_graph(graph.pos = 4) |>
    forestplot::fp_set_zebra_style("#EFEFEF") |>
    forestplot::fp_add_lines()
  
  print(fig)
  # grid::grid.text(meta_note_q, x = 0.5, y = 0, just = "bottom", check.overlap = TRUE)
}





default_fd_tau <- function(data, datatype, distance_matrix) {
  
  meta_n <- if (identical(datatype, "incidence_raw")) 3L else 2L
  taxa <- names(data)[-(seq_len(meta_n))]
  
  if (identical(datatype, "abundance")) {
    
    frequency <- colSums(data[, taxa, drop = FALSE])
    
  } else {
    
    group_key <- interaction(match(data[[1L]], unique(data[[1L]])), match(data[[2L]], unique(data[[2L]])), drop = TRUE)
    
    group_frequency <- lapply(split(data, group_key, drop = TRUE), function(group) {
      
      patches <- split(group, group[[3L]], drop = TRUE)
      
      incidence <- lapply(
        patches,
        function(x) t(as.matrix(x[, taxa, drop = FALSE]))
      )
      
      pooled <- Reduce(`+`, incidence)
      pooled[pooled > 1] <- 1
      
      rowSums(pooled)
    })
    
    frequency <- Reduce(`+`, group_frequency)
  }
  
  missing_taxa <- setdiff(
    names(frequency), rownames(distance_matrix)
  )
  
  if (length(missing_taxa) > 0L) {
    stop(
      paste0(
        "The distance matrix is missing taxa needed to compute dmean: ",
        paste(missing_taxa, collapse = ", "), "."
      ),
      call. = FALSE
    )
  }
  
  frequency <- frequency[frequency > 0]
  
  if (length(frequency) == 0L || sum(frequency) <= 0) {
    stop(
      "Cannot compute dmean because no positive observations remain.",
      call. = FALSE
    )
  }
  
  aligned_distance <- distance_matrix[
    names(frequency), names(frequency), drop = FALSE
  ]
  
  probability <- as.numeric(frequency / sum(frequency))
  
  tau <- sum(
    outer(probability, probability) * aligned_distance
  )
  
  if (!is.finite(tau) || tau < 0 || tau > 1) {
    stop(
      "The computed functional dmean must be between 0 and 1.",
      call. = FALSE
    )
  }
  
  tau
}

# Internal input validation and alignment (no empty patches are removed).
valid_meta_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

prepare_meta_data <- function(data, datatype) {
  if (!is.character(datatype) || length(datatype) != 1L || !datatype %in% c("abundance", "incidence_raw"))
    stop("Invalid datatype.", call. = FALSE)
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) || any(!nzchar(names(data))))
    stop("data must be a non-empty data frame with unique, non-empty column names.", call. = FALSE)
  data <- as.data.frame(data, check.names = FALSE)
  incidence <- datatype == "incidence_raw"
  units <- if (incidence && "Sampling_unit" %in% names(data)) data[["Sampling_unit"]] else NULL
  if (incidence && (ncol(data) < 4L || names(data)[3L] != "Patch"))
    stop("The third column must be Patch for incidence_raw data.", call. = FALSE)
  data <- data[, !(names(data) %in% (if (incidence) "Sampling_unit" else c("Patch", "Sampling_unit"))), drop = FALSE]
  m <- if (incidence) 3L else 2L
  if (ncol(data) <= m || anyNA(data[, seq_len(m), drop = FALSE]) ||
      any(vapply(data[, seq_len(m), drop = FALSE], function(x) any(!nzchar(trimws(as.character(x)))), logical(1))))
    stop("Site, treatment and patch identifiers must be non-missing and species columns are required.", call. = FALSE)
  taxa <- names(data)[-seq_len(m)]
  if (!all(vapply(data[taxa], function(x) is.numeric(x) || is.logical(x), logical(1))))
    stop("Species columns must be numeric (or logical for incidence data).", call. = FALSE)
  mat <- as.matrix(data[taxa])
  if (any(!is.finite(mat)) || any(mat < 0) || any(mat != floor(mat)) || (incidence && any(mat > 1)))
    stop("Species values must be finite nonnegative integers (0 or 1 for incidence data).", call. = FALSE)
  groups <- split(seq_len(nrow(data)), interaction(match(data[[1]], unique(data[[1]])), match(data[[2]], unique(data[[2]])), drop = TRUE))
  rows <- seq_len(nrow(data))
  if (!is.null(units) && (anyNA(units) || any(!nzchar(trimws(as.character(units))))))
    stop("Sampling_unit IDs must be non-missing and non-empty.", call. = FALSE)
  for (g in groups) {
    if (sum(mat[g, , drop = FALSE]) <= 0)
      stop("Every site-treatment combination must contain at least one observation.", call. = FALSE)
    if (!incidence) {
      if (length(g) < 2L) stop("Each site-treatment combination must contain at least two patches.", call. = FALSE)
    } else {
      patches <- split(g, data[[3]][g], drop = TRUE)
      if (length(patches) < 2L) stop("Each site-treatment combination must contain at least two patches.", call. = FALSE)
      if (length(unique(lengths(patches))) != 1L)
        stop("All patches within a site-treatment combination must have equal sampling-unit counts.", call. = FALSE)
      if (!is.null(units)) {
        expected <- units[patches[[1L]]]
        for (patch in patches) {
          ids <- units[patch]
          if (anyDuplicated(ids) || !setequal(ids, expected))
            stop("Patches within a site-treatment combination must have identical, unique sampling-unit IDs.", call. = FALSE)
          rows[patch] <- patch[order(ids)]
        }
      }
    }
  }
  # Only globally unobserved species are removed; zero rows and patches remain.
  data[rows, c(names(data)[seq_len(m)], taxa[colSums(mat) > 0]), drop = FALSE]
}

prepare_meta_tree <- function(tree, data, datatype) {
  m <- if (datatype == "incidence_raw") 3L else 2L
  taxa <- names(data)[-seq_len(m)]
  
  
  if (!inherits(tree, "phylo") ||
      is.null(tree$edge.length) ||
      any(!is.finite(tree$edge.length)) ||
      anyDuplicated(tree$tip.label) ||
      !ape::is.rooted(tree))
    stop(
      "PDtree must be a rooted phylo object with unique tips and finite branch lengths.",
      call. = FALSE
    )
  
  # Allow small numerical errors in branch lengths
  tol <- 1e-7
  
  if (any(tree$edge.length < -tol))
    stop(
      "PDtree contains negative branch lengths exceeding the numerical tolerance.",
      call. = FALSE
    )
  
  # Set small negative branch lengths to zero
  tree$edge.length[tree$edge.length < 0] <- 0
  
  
  if (!all(taxa %in% tree$tip.label))
    stop("PDtree is missing observed species.", call. = FALSE)
  if (length(taxa) < 2L) stop("PD requires at least two observed species.", call. = FALSE)
  if (!setequal(taxa, tree$tip.label)) tree <- ape::keep.tip(tree, taxa)
  depth <- max(ape::node.depth.edgelength(tree))
  if (!is.finite(depth) || depth <= 0) stop("The phylogenetic tree depth must be positive and finite.", call. = FALSE)
  tree
}

prepare_meta_distance <- function(distance_matrix, data, datatype) {
  m <- if (datatype == "incidence_raw") 3L else 2L
  taxa <- names(data)[-seq_len(m)]
  if (is.null(distance_matrix)) stop("FDdistM is required for FD analysis.", call. = FALSE)
  x <- as.matrix(distance_matrix)
  if (!is.numeric(x) || nrow(x) != ncol(x) || is.null(rownames(x)) || is.null(colnames(x)) ||
      anyDuplicated(rownames(x)) || anyDuplicated(colnames(x)) || !setequal(rownames(x), colnames(x)) ||
      !all(taxa %in% rownames(x)))
    stop("FDdistM must be a named square numeric matrix covering all observed species.", call. = FALSE)
  x <- x[taxa, taxa, drop = FALSE]
  if (any(!is.finite(x)) || any(x < 0 | x > 1) || any(abs(diag(x)) > 1e-8) ||
      !isTRUE(all.equal(x, t(x), tolerance = 1e-8)))
    stop("FDdistM must be symmetric with a zero diagonal and finite distances in [0, 1].", call. = FALSE)
  x
}
