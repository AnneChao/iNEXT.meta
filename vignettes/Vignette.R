## ----setup, include=FALSE-----------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.retina = 2,
                      fig.align = "center", fig.width = 12, fig.height = 7,
                      out.width = "100%")
options(width = 110, digits = 4)
library(iNEXT.meta)
# Render the complete worked examples by default.
# Set INEXT_META_RUN_EXAMPLES=false for a code-only preview.
run_examples <- identical(tolower(Sys.getenv("INEXT_META_RUN_EXAMPLES", "true")), "true")

# Use the same estimates as the forest plot to describe the pooled result.
interpret_forest <- function(output, type, measure, q = 0) {
  tab <- output[[paste0("Summary_", type)]]
  if (is.null(tab) || !nrow(tab)) return(invisible(NULL))
  tab <- tab[tab$Order.q == q, , drop = FALSE]
  pooled <- tab[tab$Site == "Meta-analysis", , drop = FALSE]
  if (nrow(pooled) != 1L) return(invisible(NULL))
  ratio <- as.character(pooled$Effect[1]) == "Ratio"
  column <- if (ratio) "Ratio" else "Difference"
  null <- if (ratio) 1 else 0
  est <- pooled[[column]][1]
  lo <- pooled$LCL[1]; hi <- pooled$UCL[1]
  direction <- if (lo > null) {
    "significantly higher in Enhanced than in Control"
  } else if (hi < null) {
    "significantly lower in Enhanced than in Control"
  } else {
    "not significantly different between Enhanced and Control at the 5% level"
  }
  cat(sprintf("**Interpretation.** At $q=%s$ and common sample coverage %.4f, the pooled %s for %s is %.3f (95%% CI: %.3f to %.3f), based on %d eligible sites. Under the fixed-effect model, %s is %s. ",
              q, output$SC, tolower(column), measure, est, lo, hi,
              nrow(tab) - 1L, measure, direction))
  if (lo <= null && hi >= null)
    cat("The pooled diamond intersects or touches the reference line; this does not establish equality. ")
  else
    cat("The pooled diamond lies entirely on one side of the no-effect reference line. ")
  if (ratio) {
    cat(sprintf("The pooled ratio corresponds to an estimated %.1f%% %s relative to Control. ",
                abs(100 * (est - 1)), if (est >= 1) "increase" else "decrease"))
  } else {
    cat("The difference is expressed in the original units of the selected measure, not as a percentage. ")
  }
  cat("\n\n")
  invisible(NULL)
}

## ----installation, eval=FALSE-------------------------------------------------------------------------------
# # CRAN release
# install.packages("iNEXT.meta")
# # Alternatively, development version
# # install.packages("remotes")
# # remotes::install_github("AnneChao/iNEXT.meta")
# library(iNEXT.meta)

## ----spider-data--------------------------------------------------------------------------------------------
data("Spider")
head(Spider[, 1:7])

## ----hoverfly-data------------------------------------------------------------------------------------------
data("Hoverfly")
head(Hoverfly[, 1:8])

## ----tree-data----------------------------------------------------------------------------------------------
data("Hoverfly_tree")
Hoverfly_tree

## ----distance-data------------------------------------------------------------------------------------------
data("Hoverfly_distM")
Hoverfly_distM[1:3, 1:3]

## ----info-signature, eval=FALSE-----------------------------------------------------------------------------
# DataInfobeta3Dmeta(data, diversity = "TD", datatype = "abundance",
#                    PDtree = NULL, PDreftime = NULL, PDtype = "AUC",
#                    FDdistM = NULL, FDtype = "AUC", FDtau = NULL)

## ----main-signature, eval=FALSE-----------------------------------------------------------------------------
# iNEXTbeta3Dmeta(data, diversity = "TD", order.q = c(0, 1, 2), effect = "ratio",
#                 datatype = "incidence_raw", level = NULL, nboot = 10,
#                 treatment_order, conf = 0.95, PDtree = NULL,
#                 PDreftime = NULL, PDtype = "AUC", PDcut_number = 30,
#                 FDdistM = NULL, FDtype = "AUC", FDtau = NULL,
#                 FDcut_number = 30)

## ----plot-signature, eval=FALSE-----------------------------------------------------------------------------
# ggiNEXTmeta(output, order.q, num_round = 3, range = NULL, type = NULL)

## ----example-1-info-----------------------------------------------------------------------------------------
info_1 <- DataInfobeta3Dmeta(
  data = Spider, diversity = "TD", datatype = "abundance")
head(info_1$DataInfo)
info_1$Summary_Coverage

## ----example-1-fit-code, eval=FALSE, echo=TRUE--------------------------------------------------------------
# set.seed(2026)
# TD_abu_ratio <- iNEXTbeta3Dmeta(
#   data = Spider, diversity = "TD", order.q = c(0, 1, 2),
#   effect = "ratio", datatype = "abundance", level = NULL,
#   nboot = 10, treatment_order = c("Enhanced", "Control"),
#   conf = 0.95)

## ----example-1-fit, eval=run_examples, include=FALSE--------------------------------------------------------
set.seed(2026)
TD_abu_ratio <- iNEXTbeta3Dmeta(
  data = Spider, diversity = "TD", order.q = c(0, 1, 2),
  effect = "ratio", datatype = "abundance", level = NULL,
  nboot = 10, treatment_order = c("Enhanced", "Control"),
  conf = 0.95)

## ----example-1-fit-table, eval=run_examples, echo=TRUE------------------------------------------------------
TD_abu_ratio$SC
subset(TD_abu_ratio$Summary_Gamma, Order.q == 0)

## ----example-1-plot-gamma-code, eval=FALSE, echo=TRUE-------------------------------------------------------
# ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Gamma")

## ----example-1-plot-gamma, eval=run_examples, echo=FALSE, fig.width=12, fig.height=7.5, out.width="100%", fig.cap="Forest plot of ratios (Enhanced divided by Control) in taxonomic district-level diversity at q = 0 for spider abundance data. The title gives the common sample coverage."----
ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Gamma")

## ----example-1-plot-gamma-interpretation, eval=run_examples, echo=FALSE, results="asis"---------------------
interpret_forest(TD_abu_ratio, "Gamma", "taxonomic district-level diversity")

## ----example-1-plot-alpha-code, eval=FALSE, echo=TRUE-------------------------------------------------------
# ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Alpha")

## ----example-1-plot-alpha, eval=run_examples, echo=FALSE, fig.width=12, fig.height=7.5, out.width="100%", fig.cap="Forest plot of ratios (Enhanced divided by Control) in taxonomic mean patch-level diversity at q = 0 for spider abundance data. The title gives the common sample coverage."----
ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Alpha")

## ----example-1-plot-alpha-interpretation, eval=run_examples, echo=FALSE, results="asis"---------------------
interpret_forest(TD_abu_ratio, "Alpha", "taxonomic mean patch-level diversity")

## ----example-1-plot-beta-code, eval=FALSE, echo=TRUE--------------------------------------------------------
# ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Beta")

## ----example-1-plot-beta, eval=run_examples, echo=FALSE, fig.width=12, fig.height=7.5, out.width="100%", fig.cap="Forest plot of ratios (Enhanced divided by Control) in taxonomic among-patch differentiation at q = 0 for spider abundance data. The title gives the common sample coverage."----
ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "Beta")

## ----example-1-plot-beta-interpretation, eval=run_examples, echo=FALSE, results="asis"----------------------
interpret_forest(TD_abu_ratio, "Beta", "taxonomic among-patch differentiation")

## ----example-1-plot-1-s-code, eval=FALSE, echo=TRUE---------------------------------------------------------
# ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "1-S")

## ----example-1-plot-1-s, eval=run_examples, echo=FALSE, fig.width=12, fig.height=7.5, out.width="100%", fig.cap="Forest plot of ratios (Enhanced divided by Control) in taxonomic Jaccard-type turnover at q = 0 for spider abundance data. The title gives the common sample coverage."----
ggiNEXTmeta(TD_abu_ratio, order.q = 0, type = "1-S")

## ----example-1-plot-1-s-interpretation, eval=run_examples, echo=FALSE, results="asis"-----------------------
interpret_forest(TD_abu_ratio, "1-S", "taxonomic Jaccard-type turnover")

## ----example-1-pooled, eval=run_examples--------------------------------------------------------------------
pooled <- lapply(TD_abu_ratio[grep("^Summary_", names(TD_abu_ratio))], function(x) {
  if (nrow(x) == 0L) return(x)
  x[x$Site == "Meta-analysis", , drop = FALSE]
})
pooled

## ----example-2-info-----------------------------------------------------------------------------------------
info_2 <- DataInfobeta3Dmeta(
  data = Hoverfly, diversity = "TD", datatype = "incidence_raw")
head(info_2$DataInfo)
info_2$Summary_Coverage

## ----example-2-fit-code, eval=FALSE, echo=TRUE--------------------------------------------------------------
# set.seed(2026)
# TD_inc_ratio <- iNEXTbeta3Dmeta(
#   data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
#   effect = "ratio", datatype = "incidence_raw", level = NULL,
#   nboot = 10, treatment_order = c("Enhanced", "Control"),
#   conf = 0.95)

## ----example-2-fit, eval=run_examples, include=FALSE--------------------------------------------------------
set.seed(2026)
TD_inc_ratio <- iNEXTbeta3Dmeta(
  data = Hoverfly, diversity = "TD", order.q = c(0, 1, 2),
  effect = "ratio", datatype = "incidence_raw", level = NULL,
  nboot = 10, treatment_order = c("Enhanced", "Control"),
  conf = 0.95)

