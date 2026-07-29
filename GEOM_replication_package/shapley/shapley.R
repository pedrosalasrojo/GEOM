
#         Author: Pedro Salas Rojo, Paolo Brunori, and Pedro Torres-Lopez#         Name of project:Apply Shapley-value decomposition to IOp

rm(list = ls(all.names = TRUE))
library(dplyr)

# Locate this script's own folder, so paths below work regardless of the
# current working directory (works via RStudio "Source", source(), or Rscript)
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", cmd_args[grep("^--file=", cmd_args)])
  if (length(file_arg) == 1) return(dirname(normalizePath(file_arg)))
  for (fr in rev(sys.frames())) {
    if (!is.null(fr$ofile)) return(dirname(normalizePath(fr$ofile)))
  }
  warning("Could not auto-detect script location; using current working directory instead.")
  getwd()
}
repo_root <- dirname(get_script_dir())

source(file.path(repo_root, "Expost_IOp", "functions_exante.R"))
source(file.path(repo_root, "Expost_IOp", "functions_expost.R"))
source(file.path(repo_root, "shapley", "functions_shapley.R"))

# Get data, define model, define circumstances

data <- read.csv(file.path(repo_root, "Expost_IOp", "data.csv"))

circum <- c("eth", "focc", "fedu", "sex")

mod <- income ~ factor(eth) + factor(focc) + factor(fedu) + factor(sex)

# Examples

# Ctree Shapley

 ctreeshap <- shapley(model = mod, data = data, depname = "income", wts = "weights", 
                      vars = circum, type="ctree", ntree = 5, mincri = 0.5, minbu = 100,
                      resample = 0.7)
 
 ctreeshap[["rel_shapval"]]
 ctreeshap[["all_results"]]
 
 # Ctree Trafotree Shapley
 
 trafoshap <- shapley(model = mod, data = data, depname = "income", wts = "weights", 
                      vars = circum, type="trafotree", ntree = 2, mincri = 0.5, minbu = 100,
                      resample = 0.7, centiles = 99, order = 4)
 
 trafoshap[["rel_shapval"]]

 # EOp Shapley
 
eopshap <- shapley_eop(model = mod, data = data, depname = "income", wts = "weights", 
                       vars = circum, ntree = 2, mincri = 0.5, minbu = 100,
                       resample = 0.7, centiles = 99, order = 4, share_lenv = 0.1, lenv = TRUE)

eopshap[["rel_shap_max_eop"]]
eopshap[["rel_shap_max_eopx"]]


