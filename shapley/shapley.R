
#         Author: Pedro Salas Rojo, Paolo Brunori, and Pedro Torres-Lopez#         Name of project:Apply Shapley-value decomposition to IOp

rm(list = ls(all.names = TRUE))
library(dplyr)

# Set this to the folder that contains Exante_IOp/, Expost_IOp/ and shapley/
# e.g. YOUR_PATH <- "C:/Users/yourname/Downloads/GEOM_replication_package"
# e.g. YOUR_PATH <- "~/GEOM_replication_package"
YOUR_PATH <- "PATH/TO/YOUR/FOLDER"

source(file.path(YOUR_PATH, "Expost_IOp", "functions_exante.R"))
source(file.path(YOUR_PATH, "Expost_IOp", "functions_expost.R"))
source(file.path(YOUR_PATH, "shapley", "functions_shapley.R"))

# Get data, define model, define circumstances

data <- read.csv(file.path(YOUR_PATH, "Expost_IOp", "data.csv"))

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

