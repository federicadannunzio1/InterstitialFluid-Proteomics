rm(list = ls())

options(stringsAsFactors = FALSE)

setwd("~/Documents/projects/ISF/ISF_fede/code/WGCNA/code/")
######################################
library(WGCNA)

source("src/script/getSource.R")
######################################
getSource()
input_parameter <- config()
input_file <- inputFiles()
output_file <- outputFiles()
######################################

dataInput()

networkConstruction()

relateModstoExt()

visualization()

exportNetwork()

# ── Session info ────────────────────────────────────────────────────────────
local({
  out <- "/Users/federicadannunzio/Documents/projects/ISF/ISF_fede/code/WGCNA/code/src/session_info_main.txt"
  sink(out)
  cat("Script : main.R\n")
  cat("Run    :", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  print(sessionInfo())
  sink()
  message("Session info saved: ", out)
})
