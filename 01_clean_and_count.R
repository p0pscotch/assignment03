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

names(ls_te_files) = ls_te_files |> 
  basename() |> 
  str_remove(".csv")
ls_te_files
# the names become the accession, e.g. GCA_001447595.1

df_te = ls_te_files |> 
  map(fn_clean_te) |> 
  list_rbind(names_to = "Assembly_Accession")
df_te

df_te |> 
  count(Assembly_Accession)
#==> 11 species, each with 913 to 1,319 TEs (12,294 TEs in total)

## _ Add species names and group -----
df_genotypes = read_csv("data/2026-10-19_trich_genotypes.csv")
df_genotypes

ls_non_encapsulated = c("T4", "T10", "T11")
# T. pseudospiralis, T. papuae, T. zimbabwensis

df_te = df_te |> 
  left_join(select(df_genotypes, Taxon, Genotype, Assembly_Accession),
            by = "Assembly_Accession") |> 
  mutate(group = if_else(Genotype %in% ls_non_encapsulated,
                         "Non-encapsulated", "Encapsulated"),
         .after = Assembly_Accession)
df_te

df_te |> 
  count(Taxon, Genotype, group)
#==> 8 encapsulated and 3 non-encapsulated species

sum(is.na(df_te$group))
#==> 0, every row has a group

write_csv(df_te, "output/df_te_clean.csv")
# saved so Sections 2 and 3 can start from the clean table

## ___ Summary table -----
df_te_summary = df_te |> 
  group_by(Taxon, Genotype, group, te_class) |> 
  summarise(n_copies = n(),
            total_bp = sum(qry_width),
            median_div = median(perc_div),
            .groups = "drop")
df_te_summary

df_te_counts = df_te_summary |> 
  select(Taxon, Genotype, group, te_class, n_copies) |> 
  pivot_wider(names_from = te_class, values_from = n_copies) |> 
  mutate(total = `DNA transposon` + Retrotransposon) |> 
  arrange(group, desc(total))
df_te_counts
# (*_*) Table 1

write_csv(df_te_counts, "output/table1_te_counts.csv")

## _ Do the two groups have different numbers of TEs? -----
wilcox.test(total ~ group, data = df_te_counts)
#==> W = 15, p = 0.63: no difference in TE number between the groups
# one value per species (n = 11), not one per TE copy,
# to avoid pseudoreplication

## ___ Figure 1: TE copies per species -----
fig1 = df_te |> 
  ggplot(aes(x = Taxon, fill = te_class)) +
  geom_bar() +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_fill_viridis_d(end = 0.8) +
  labs(
    title = "Number of TE copies in each Trichinella species",
    x = "Species",
    y = "Number of TE copies",
    fill = "TE class"
  ) +
  theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1))
fig1
# (*_*) Figure 1

ggsave("output/fig1_te_counts.png", fig1, width = 9, height = 5)
