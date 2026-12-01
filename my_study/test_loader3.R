# Simulate being in my_study directory
setwd("my_study")
cat("Working directory:", getwd(), "\n")

# Load the function (should find files via here)
source("../R/load_my_study.R")

d <- load_my_study()
cat("Success! Samples:", ncol(d$genes), "\n")