##***************************
## Assignment_03 
##
## Question: Do encapsulated and non-encapsulated Trichinella species differ in how many transposable elements (TEs) they have, how old those TEs are, and what their DNA looks like?
##
## Group07: Hasan, Rachel, Ben, and Amin
##
## 2026-12-12
##
##***************************

## _ Packages used ----
rm(list = ls())
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(Biostrings)
library(randomForest)
library(viridis)
theme_set(theme_light())

# Define function of %notin%
`%notin%` = function(x, y) !(x %in% y)

## Section 1: clean, combine, and count ----

## _ Which rows are real TEs? -----
ls_non_te = c( "Simple_repeat",
               "Low_complexity", "Satellite",
               "rRNA", "snRNA", "ARTEFACT",
               "Unknown")
ls_non_te
# list from the k-mer class script: repeats that are not transposable elements

## _ Cleaning function -----
fn_clean_te = function(file_path) {
  df_clean = read_csv(file_path, show_col_types = FALSE) |> 
    filter(matching_class %notin% ls_non_te) |> 
    # keep only the real TEs
    mutate(te_class = if_else(str_detect(matching_class, "^DNA|^RC"),
                              "DNA transposon", "Retrotransposon"),
           .after = matching_class) |> 
    # ^ means "starts with"; RC/Helitron is a DNA transposon (rolling circle)
    select(qry_id, perc_div, qry_width, repeat_id,
           matching_class, te_class, nucl_seq)
  return(df_clean)
}

# test the function on one file first
fn_clean_te("data/GCA_001447595.1.csv")
#==> 1,037 TE rows instead of 41,526 rows

## ___ Run the function on all 11 files -----
ls_te_files = list.files("data", pattern = "^GCA.*csv$", full.names = TRUE)
ls_te_files
# pattern keeps only the 11 TE files (starts with GCA, ends with csv)