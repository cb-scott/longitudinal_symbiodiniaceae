#########################################################
# BAYESIAN MODEL OF DIV-LEVEL WEIGHTED UNIFRAC DISTANCE #
#########################################################
# Fits the weighted UniFrac sensitivity model with the same species-level
# phylogenetic, trait, and residual variance partition used for Bray-Curtis.

#-------- Load required packages ------------
library(tidyverse)
library(brms)
library(ape)
library(phytools)
library(posterior)
library(Matrix)
library(ggdist)

# Create the script-specific results directory before writing outputs.
dir.create("results/03e_Bayesian_DIVUniFrac", recursive = TRUE, showWarnings = FALSE)
dir.create("intermediate_data/03e_Bayesian_DIVUniFrac", recursive = TRUE, showWarnings = FALSE)

source("scripts/helpers.R")
set_script_plot_device("results/03e_Bayesian_DIVUniFrac")

###########################################
# PREPARE THE WEIGHTED-UNIFRAC MODEL DATA #
###########################################
# Join sequential UniFrac distances to environmental PCs and construct the hierarchical grouping variables.
# Join environmental PCs to sequential weighted UniFrac distances for the
# 2012-09-01 through 2024-04-28 DIV sampling period.
# CSV data exports (repository-relative):
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/all.colonydists.csv
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/alpha.csv
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/method.summary.csv
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/all.taxonchanges.csv
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/turnover.dat.csv
#   intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/turnover.partition.csv
load("intermediate_data/00c_SymPortal_BrayCurtis_UniFrac_Distances/ColonyDistances.Rdata")
# CSV data exports (repository-relative):
#   intermediate_data/01a_EnvironmentalData_Extraction_PCA/env.data.final.csv
load("intermediate_data/01a_EnvironmentalData_Extraction_PCA/EnvData_PCs.Rdata")

tomerge.env = env.data.final %>%
  select(lat, lon, DATE, PC1:PC3) %>%
  mutate(lat = round(lat, 8),
         lon = round(lon, 8),
         DATE = as.Date(DATE)) %>% distinct()

all.colonydists = all.colonydists %>%
  mutate(LATITUDE = ifelse(STUDY == "LEE", 5.610409515086883, LATITUDE),
         LONGITUDE = ifelse(STUDY == "LEE", 103.06064931859011, LONGITUDE),
         LATITUDE = round(LATITUDE, 8),
         LONGITUDE = round(LONGITUDE, 8),
         FROM_DATE = as.Date(FROM_DATE),
         TO_DATE = as.Date(TO_DATE))

c.dists = all.colonydists %>% 
  left_join(tomerge.env, by = c("FROM_DATE" = "DATE", "LATITUDE" = "lat", "LONGITUDE" = "lon")) %>%
  left_join(tomerge.env, by = c("TO_DATE" = "DATE", "LATITUDE" = "lat", "LONGITUDE" = "lon")) %>%
  mutate(delta_PC1 = PC1.y - PC1.x,
         delta_PC2 = PC2.y - PC2.x,
         delta_PC3 = PC3.y - PC3.x,
         delta_t = as.numeric(TO_DATE - FROM_DATE),
         log_delta_t = log(delta_t)) %>%
  separate(SPECIES, into = c("HOST_GEN", "HOST_SPEC"), sep = "_", remove = FALSE)

#-------- Standardize host species names ------------
c.dists$HOST_SPEC <- ifelse(c.dists$HOST_SPEC == "INTERMEDIA(NOBILIS)", "INTERMEDIA", c.dists$HOST_SPEC)
c.dists$HOST_GEN  <- case_when(
  c.dists$HOST_SPEC == "HYSTRIX"                     ~ "SERIATOPORA",
  c.dists$HOST_GEN  == "GONIASTREA (FAVIA)"          ~ "GONIASTREA",
  c.dists$HOST_SPEC == "PALIFERA"                    ~ "ISOPORA",
  .default = c.dists$HOST_GEN
)

c.dists <- c.dists %>%
  mutate(clean.spec = paste(str_to_title(HOST_GEN), tolower(HOST_SPEC), sep = "_")) %>%
  mutate(clean.spec = case_when(
    clean.spec == "Platygyra_daedalea"  ~ "Platygyra_daedalea",
    clean.spec == "Porites_sp."         ~ "Porites_lobata",
    clean.spec == "Pachyseris_rugosa"   ~ "Pachyseris_speciosa",
    clean.spec == "Dipastraea_pallida" ~ "Dipsastraea_pallida",
    clean.spec == "Porites_harrisoni" ~ "Porites_lobata",
    clean.spec == "Cyphastrea_microphtalma" ~ "Cyphastrea_microphthalma",
    clean.spec == "Diploria_labrynthiformis" ~ "Diploria_labyrinthiformis",
    clean.spec == "Pocillopora_spp" ~ "Pocillopora_capitata",
    .default = clean.spec
  )) %>%
  filter(clean.spec != "Acropora_sp.") %>%
  filter(clean.spec != "Dipsastraea_pallida") #no trait data for dipsastraea

dat = c.dists
#-------- Build the host phylogenetic covariance matrix ------------
# Source: Gault, J. A., Bentlage, B., Huang, D., & Kerr, A. M. (2021).
# Lineage-specific variation in the evolutionary stability of coral
# photosymbiosis. Science Advances. https://doi.org/10.1126/sciadv.abh4243
# Data:   https://datadryad.org/dataset/doi:10.5061/dryad.tdz08kq0p

trees     <- read.nexus("raw_data/mtree.trees")
tree      <- maxCladeCred(trees)

# Inspect coverage
missing <- setdiff(unique(dat$clean.spec), tree$tip.label)
cat("Species missing from tree:", length(missing), "\n")
print(missing)

# The DIV dataset contains fewer host species than the genus-level dataset, so
# only the missing taxa listed above require manual grafting.

#-------- Graft missing species onto the host phylogeny ------------

# 1. Pocillopora acuta — sister to P. damicornis / P. effusa clade
poc_dam_node <- getMRCA(tree, c("Pocillopora_damicornis", "Pocillopora_effusa"))
bl <- tree$edge.length[which(tree$edge[, 2] == poc_dam_node)]
tree <- bind.tip(tree, "Pocillopora_acuta",
                 where = poc_dam_node, edge.length = bl, position = 0.5 * bl)

# 2. Acropora downingi — sister to A. aspera
asp_node <- which(tree$tip.label == "Acropora_aspera")
bl <- tree$edge.length[which(tree$edge[, 2] == asp_node)]
tree <- bind.tip(tree, "Acropora_downingi",
                 where = asp_node, edge.length = bl, position = 0.5 * bl)


stopifnot(length(setdiff(unique(dat$clean.spec), tree$tip.label)) == 0)

#-------- Prune the phylogeny and calculate host covariance ------------
tree_final <- keep.tip(tree, unique(dat$clean.spec))
tree_final <- force.ultrametric(tree_final, method = "extend")
A          <- ape::vcv.phylo(tree_final, corr = TRUE)

plot(tree_final)
#-------- Build the host trait-similarity covariance matrix ------------
# McWilliam, Hoogenboom & Baird (2018) trait PCs
# Source: https://github.com/mikemcwilliam/biogeographical_disparity

# PCA source: raw_data/McWilliam_2018_coral_traits_and_biogeography.csv
# CSV data exports (repository-relative):
#   intermediate_data/McWilliam_2018_Trait_PCA/McWilliam_2018_coral_trait_PCA_scores.csv
load("intermediate_data/McWilliam_2018_Trait_PCA/McWilliam_2018_coral_trait_PCA_scores.RData")

mcmillian.sc <- mcmillian.sc %>%
  mutate(species = gsub(" ", "_", species))
mcmillian.sc$species[mcmillian.sc$species == "Montastrea_cavernosa"]  <- "Montastraea_cavernosa"
mcmillian.sc$species[mcmillian.sc$species == "Pocillopora_eydouxi"]   <- "Pocillopora_grandis"
mcmillian.sc$species[mcmillian.sc$species == "Dipsastrea_pallida"] <- "Dipsastraea_pallida"
rownames(mcmillian.sc) <- mcmillian.sc$species
colnames(mcmillian.sc) <- gsub(" ", "", colnames(mcmillian.sc))

#-------- Assemble the model-ready analysis dataset ------------
phy.dat <- dat %>% filter(clean.spec %in% rownames(A))
phy.dat <- left_join(phy.dat, mcmillian.sc, by = c("clean.spec" = "species"))
colnames(phy.dat) <- gsub(" ", "", colnames(phy.dat))

phy.dat$clean.spec       <- as.factor(phy.dat$clean.spec)
phy.dat$clean.spec_resid <- phy.dat$clean.spec

#-------- Calculate trait distances and covariance ------------
trait.sub   <- mcmillian.sc[as.character(unique(phy.dat$clean.spec)), ] %>% drop_na()
trait.dists <- as.matrix(dist(trait.sub, method = "euclidean"))
T_mat       <- 1 - (trait.dists / max(trait.dists))
diag(T_mat) <- 1
T_mat       <- as.matrix(nearPD(T_mat)$mat)   # ensure positive-definite

phy.dat$clean.spec_trait <- phy.dat$clean.spec

#-------- Build the trait dendrogram used in figures ------------
trait_dist_mat <- as.dist(1 - T_mat)
trait_hclust   <- hclust(trait_dist_mat, method = "average")   # UPGMA
trait_tree     <- as.phylo(trait_hclust)

plot(trait_tree)

phy.dat <- phy.dat %>% mutate(SITE = paste(LONGITUDE, LATITUDE, sep = "_")) %>%
  filter(clean.spec != "Porites_porites")


max_below_one <- max(phy.dat$UNIFRAC[phy.dat$UNIFRAC < .99], na.rm = TRUE)

phy.dat <- phy.dat %>%
  mutate(
    DIST_beta = if_else(
      UNIFRAC == 1,
      (1 + max_below_one) / 2,
      UNIFRAC
    )
  ) %>% filter(is.na(DIST_beta) == F)

###########################################
# FIT THE WEIGHTED-UNIFRAC DISTANCE MODEL #
###########################################
# Transform boundary distances for the beta likelihood, prepare Stan data,
# sample the custom distance model, and save the fitted object.
# Use weighted UniFrac as the phylogenetically informed sensitivity response.
stan_dat_distances <- standata(
  DIST_beta ~ log_delta_t + delta_PC1 + delta_PC2 + delta_PC3 + 
    (1 | STUDY/SITE/COLONY_ID) +
    (1 + delta_PC1 + delta_PC2 + delta_PC3 | gr(clean.spec, cov = A)) +
    (1 + delta_PC1 + delta_PC2 + delta_PC3 | gr(clean.spec_trait, cov = T_mat)) +
    (1 + delta_PC1 + delta_PC2 + delta_PC3 | clean.spec_resid),
  data = phy.dat,
  data2 = list(A = A, T_mat = T_mat),
  family = Beta(link = "logit")
)


mod_dists <- cmdstanr::cmdstan_model(
  "scripts/coral_dirichlet_partition_distance_beta.stan",
  dir = "intermediate_data/03e_Bayesian_DIVUniFrac"
)

stan_dat_distances$prior_only <- 0L

fit_dirichlet_partition_distances <- mod_dists$sample(
  data            = stan_dat_distances,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1000,
  seed            = 42,
  adapt_delta     = 0.95,
  refresh         = 50
)

fit_dirichlet_partition_distances$save_object(
  file = "intermediate_data/03e_Bayesian_DIVUniFrac/stan_dirichlet_distances_unifrac.RDS"
)

# Summarize the fitted beta-distance model and generate posterior diagnostics.
# Posterior visualization for the continuous beta DIST model
# Requires: fit_dirichlet_partition_distances, stan_dat_distances, phy.dat,
#           tidyverse, posterior, ggdist, readr, Ternary, viridisLite
# Phylogeny figures use the tree_final and trait_tree objects prepared above.
# Optional trait association: trait.sub


#################################################
# SUMMARIZE AND PLOT THE WEIGHTED-UNIFRAC MODEL #
#################################################
# Label posterior parameters, summarize model effects, partition species
# variance, and visualize expected species-level distances.

#-------- Extract posterior draws and center the predictor matrix ------------
fit <- fit_dirichlet_partition_distances
sd_data <- stan_dat_distances
draws_df <- posterior::as_draws_df(fit$draws())

stopifnot(sd_data$Kc == 4L, sd_data$K == 5L)
predictor_labels <- colnames(sd_data$X)[-1]
if (is.null(predictor_labels)) {
  stop("stan_dat_distances$X needs column names to label fixed effects")
}
b_names <- paste0("b[", seq_len(sd_data$Kc), "]")
stopifnot(all(c(b_names, "Intercept") %in% names(draws_df)))
names(predictor_labels) <- b_names

Xc <- sweep(sd_data$X[, -1, drop = FALSE], 2,
            colMeans(sd_data$X[, -1, drop = FALSE]), "-")
y_obs <- sd_data$Y
b_draws <- as.matrix(draws_df[, b_names, drop = FALSE])
colnames(b_draws) <- unname(predictor_labels)
intercept_draws <- draws_df$Intercept
# b_Intercept, if needed, is the uncentered intercept in generated quantities.

#-------- Summarize and plot fixed effects ------------
pretty_predictor <- function(x) {
  x <- sub("^delta_", "\u0394", x)
  x <- ifelse(x == "log_delta_t", "Log elapsed time", x)
  x
}

fes <- draws_df |>
  select(all_of(b_names)) |>
  pivot_longer(everything(), names_to = "param", values_to = "value") |>
  mutate(predictor = pretty_predictor(unname(predictor_labels[param])),
         predictor = factor(predictor,
                            levels = rev(pretty_predictor(unname(predictor_labels)))))

fe.p <- ggplot(fes, aes(x = value, y = predictor)) +
  stat_halfeye(.width = c(0.5, 0.95), point_interval = median_qi,
               fill = "#81C3D7", alpha = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  labs(x = "Effect on logit(expected community distance)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")
print(fe.p)

ggsave("results/03e_Bayesian_DIVUniFrac/FEs_Distance_Beta_UniFrac.svg", plot = fe.p,
       width = 4, height = 3.5)

#-------- Summarize fixed and random effects ------------
summarize_params <- function(vars) {
  vars <- intersect(vars, names(draws_df))
  if (!length(vars)) stop("No matching draw columns")
  posterior::summarise_draws(
    posterior::as_draws_df(draws_df[, vars, drop = FALSE]),
    median, ~posterior::quantile2(.x, probs = c(0.025, 0.975))
  ) |>
    select(variable, median, q2.5, q97.5)
}

fixed_summary <- summarize_params(b_names) |>
  mutate(term = unname(predictor_labels[variable])) |>
  select(term, median, q2.5, q97.5)

intercept_summary <- summarize_params("Intercept") |>
  mutate(term = "Beta mean intercept (centered logit scale)") |>
  select(term, median, q2.5, q97.5)

precision_summary <- summarize_params("phi") |>
  mutate(term = "Beta precision (phi)") |>
  select(term, median, q2.5, q97.5)

fixed_effects_table <- bind_rows(fixed_summary, intercept_summary,
                                 precision_summary)
readr::write_csv(fixed_effects_table, "results/03e_Bayesian_DIVUniFrac/FE_DiriBeta_UniFrac.csv", na = "")

coef_names <- c("Intercept", "PC1", "PC2", "PC3")
sd_labels_vec <- list(
  sd_1 = paste0("HOST.SPECIES_Phylo_", coef_names),
  sd_2 = paste0("HOST.SPECIES_Idio_", coef_names),
  sd_3 = paste0("HOST.SPECIES_Trait_", coef_names)
)
scalar_labels <- c(sd_4 = "STUDY_Intercept",
                   sd_5 = "STUDY:SITE_Intercept",
                   sd_6 = "STUDY:SITE:COLONY_ID_Intercept")

sd_vars <- c(unlist(lapply(1:3, function(i)
  paste0("sd_", i, "[", 1:4, "]"))), paste0("sd_", 4:6, "[1]"))
stopifnot(all(sd_vars %in% names(draws_df)))

sd_lookup <- tibble(
  variable = sd_vars,
  term = c(unlist(sd_labels_vec, use.names = FALSE), unname(scalar_labels))
)

random_summary <- summarize_params(sd_vars) |>
  left_join(sd_lookup, by = "variable") |>
  select(term, median, q2.5, q97.5)
readr::write_csv(random_summary, "results/03e_Bayesian_DIVUniFrac/RE_DiriBeta_UniFrac.csv", na = "")

raw_draws_long <- draws_df |>
  select(.chain, .iteration, .draw, all_of(sd_vars)) |>
  pivot_longer(all_of(sd_vars), names_to = "variable", values_to = "value") |>
  left_join(sd_lookup, by = "variable")

re.p <- ggplot(raw_draws_long, aes(x = value, y = term)) +
  stat_halfeye(.width = c(0.5, 0.95), point_interval = median_qi,
               normalize = "panels", alpha = 0.85) +
  labs(x = "SD (logit expected community distance)", y = "Random effect") +
  theme_bw(base_size = 8)
print(re.p)

ggsave("results/03e_Bayesian_DIVUniFrac/Posterior_REs_Distance_UniFrac.svg", plot = re.p,
       width = 4, height = 6)

#-------- Calculate and plot the variance partition ------------
coef_labels <- c("Baseline dissimilarity", "PC1 sensitivity",
                 "PC2 sensitivity", "PC3 sensitivity")
source_labels <- c("Phylogenetic", "Idiosyncratic", "Trait")
h2_vars <- grep("^h2\\[[0-9]+,[0-9]+\\]$", names(draws_df), value = TRUE)
stopifnot(length(h2_vars) == 12L)

h2_draws <- draws_df |>
  select(.draw, all_of(h2_vars)) |>
  pivot_longer(all_of(h2_vars), names_to = "param", values_to = "value") |>
  mutate(
    coef_idx = as.integer(str_match(param, "^h2\\[([0-9]+),([0-9]+)\\]$")[, 2]),
    source_idx = as.integer(str_match(param, "^h2\\[([0-9]+),([0-9]+)\\]$")[, 3]),
    coefficient = factor(coef_idx, levels = 1:4, labels = coef_labels),
    source = factor(source_idx, levels = 1:3, labels = source_labels)
  )

# Use genuine .draw identifiers to preserve the joint posterior.
h2_wide <- h2_draws |>
  select(.draw, coefficient, source, value) |>
  pivot_wider(id_cols = c(.draw, coefficient),
              names_from = source, values_from = value)

partition_probabilities <- h2_wide |>
  group_by(coefficient) |>
  summarise(
    p_phylo_above_third = mean(Phylogenetic > 1/3),
    p_trait_above_third = mean(Trait > 1/3),
    p_resid_above_third = mean(Idiosyncratic > 1/3),
    p_phylo_leads = mean(Phylogenetic > Trait & Phylogenetic > Idiosyncratic),
    p_trait_leads = mean(Trait > Phylogenetic & Trait > Idiosyncratic),
    p_resid_leads = mean(Idiosyncratic > Trait & Idiosyncratic > Phylogenetic),
    .groups = "drop"
  )
print(partition_probabilities)

readr::write_csv(partition_probabilities,
                    "results/03e_Bayesian_DIVUniFrac/Variance_Partition_Probabilities_Beta_UniFrac.csv", na = "")

h2_summary <- h2_draws |>
  group_by(coefficient, source) |>
  summarise(median = median(value), mean = mean(value),
            lower = quantile(value, 0.025),
            upper = quantile(value, 0.975), .groups = "drop")
print(h2_summary)
readr::write_csv(h2_summary, "results/03e_Bayesian_DIVUniFrac/Variance_Partition_Beta_UniFrac.csv", na = "")

total_var_vars <- grep("^total_var\\[[0-9]+\\]$", names(draws_df), value = TRUE)
total_var_summary <- summarize_params(total_var_vars) |>
  mutate(coefficient = factor(as.integer(str_extract(variable, "[0-9]+")),
                              levels = 1:4, labels = coef_labels))
print(total_var_summary)

h2.p <- ggplot(h2_draws, aes(x = value, y = source, fill = source)) +
  stat_halfeye(.width = c(0.5, 0.95), point_interval = median_qi,
               normalize = "panels", alpha = 0.85) +
  facet_wrap(~coefficient, nrow = 1) +
  scale_x_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  scale_fill_manual(values = c("Phylogenetic" = "#2166ac",
                               "Trait" = "#d6604d",
                               "Idiosyncratic" = "#4dac26")) +
  labs(x = "Fraction of species-level latent variance", y = NULL,
       title = "Variance decomposition of community dissimilarity") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))
print(h2.p)

ggsave("results/03e_Bayesian_DIVUniFrac/Variance_Partition_Beta_Unifrac.svg", plot = h2.p,
       width = 9, height = 3)

# Ternary plots, joint posterior draws, same palette as original analysis.
# Requires package Ternary (with TernaryPlot, TernaryDensity, ColourTernary).
if (requireNamespace("Ternary", quietly = TRUE) &&
    requireNamespace("viridisLite", quietly = TRUE)) {
  svg("results/03e_Bayesian_DIVUniFrac/Variance_Partitioned_Distance_UniFrac.svg",
      width = 6.5, height = 3)
  oldpar <- par(mfrow = c(1, 4), mar = c(1, 1, 2, 1), cex = 8/12)
  for (cf in levels(h2_wide$coefficient)) {
    sub <- h2_wide |>
      filter(coefficient == cf) |>
      select(Trait, Phylogenetic, Idiosyncratic) |>
      as.matrix()
    Ternary::TernaryPlot(
      alab = "Trait \u2192", blab = "Phylo. \u2192", clab = "\u2190 Idiosyn.",
      main = c("Baseline", "\u0394PC1", "\u0394PC2", "\u0394PC3")[match(cf, coef_labels)],
      grid.minor.lines = 0, lab.offset = 0.11,
      axis.labels = FALSE, axis.tick = FALSE, axis.cex = .8, lab.cex = 1
    )
    dens <- Ternary::TernaryDensity(sub, resolution = 20)
    Ternary::ColourTernary(dens, spectrum = viridisLite::mako(256))
    Ternary::TernaryLines(list(c(0, 1, 0), c(1, 0, 0)), col = "gray70", lwd = 0.5)
  }
  par(oldpar)
  dev.off()
}

#-------- Calculate species-level expected weighted-UniFrac distance ------------
# This section replaces ordinal expected-switching functions. It aligns
# the actual species indices through standata J_1 / J_2 / J_3.
extract_re <- function(block, coef_slot) {
  n <- sd_data[[paste0("N_", block)]]
  cols <- paste0("r_", block, "[", seq_len(n), ",", coef_slot, "]")
  missing <- setdiff(cols, names(draws_df))
  if (length(missing)) stop("Missing columns: ", paste(head(missing, 3), collapse = ", "))
  as.matrix(draws_df[, cols, drop = FALSE])
}

# Reconstruct the exact observation rows retained by brms::standata.
# STOP on a mismatch rather than silently mislabeling species.
model_vars <- c("DIST_beta", "log_delta_t", "delta_PC1", "delta_PC2", "delta_PC3",
                "STUDY", "SITE", "COLONY_ID", "clean.spec",
                "clean.spec_resid", "clean.spec_trait")
model_dat <- phy.dat |>
  select(all_of(model_vars)) |>
  drop_na()
if (nrow(model_dat) != sd_data$N ||
    !isTRUE(all.equal(as.numeric(model_dat$DIST_beta), as.numeric(sd_data$Y),
                      tolerance = 1e-10, check.attributes = FALSE))) {
  stop("Model-row order differs from phy.dat complete cases. Reconstruct the retained rows before mapping J indices to species.")
}

species_map <- model_dat |>
  mutate(j1 = sd_data$J_1, j2 = sd_data$J_2, j3 = sd_data$J_3) |>
  transmute(species = as.character(clean.spec), j1, j2, j3) |>
  distinct() |>
  arrange(species)

if (anyDuplicated(species_map$species) ||
    anyDuplicated(species_map$j1) ||
    anyDuplicated(species_map$j2) ||
    anyDuplicated(species_map$j3)) {
  stop("Species/group indices are not one-to-one; inspect the three clean.spec variables")
}
print(species_map)

# Predict conditional mean with study, site and colony REs set to zero.
# This is an average-level prediction, not a posterior predictive draw from Beta.
# X is already centered by the Stan model; use the same means.
model_means <- colMeans(sd_data$X[, -1, drop = FALSE])
names(model_means) <- colnames(sd_data$X)[-1]

re_by_slot <- lapply(1:4, function(k) {
  extract_re(1, k)[, species_map$j1, drop = FALSE] +
    extract_re(2, k)[, species_map$j2, drop = FALSE] +
    extract_re(3, k)[, species_map$j3, drop = FALSE]
})

predict_species_distance <- function(pc = "delta_PC1", value = 0,
                                     log_time = median(phy.dat$log_delta_t, na.rm = TRUE)) {
  new_x <- setNames(rep(0, length(model_means)), names(model_means))
  new_x["log_delta_t"] <- log_time
  if (!pc %in% c("delta_PC1", "delta_PC2", "delta_PC3")) stop("Unknown PC")
  new_x[pc] <- value
  
  # Same fixed-effect centering as Stan: Xc = X[,-1] - column means.
  fixed <- as.vector(b_draws %*% (new_x - model_means))
  nd <- nrow(b_draws)
  ns <- nrow(species_map)
  eta <- matrix(intercept_draws + fixed, nrow = nd, ncol = ns)
  eta <- eta + re_by_slot[[1]] +
    value * re_by_slot[[match(pc, c("delta_PC1", "delta_PC2", "delta_PC3")) + 1]]
  mu <- plogis(eta)
  tibble(species = species_map$species,
         median = apply(mu, 2, median),
         lower = apply(mu, 2, quantile, probs = 0.025),
         upper = apply(mu, 2, quantile, probs = 0.975),
         varied_pc = pc, pc_value = value)
}

# Equal and opposite environmental changes: 90th percentile of absolute values.
q90_abs_pc1 <- unname(quantile(abs(phy.dat$delta_PC1), 0.90, na.rm = TRUE))
q90_abs_pc3 <- unname(quantile(abs(phy.dat$delta_PC3), 0.90, na.rm = TRUE))

pred_pc1_summary <- bind_rows(
  predict_species_distance("delta_PC1", -q90_abs_pc1) |> mutate(level = "Low"),
  predict_species_distance("delta_PC1", 0) |> mutate(level = "Baseline"),
  predict_species_distance("delta_PC1", q90_abs_pc1) |> mutate(level = "High")
)
pred_pc3_summary <- bind_rows(
  predict_species_distance("delta_PC3", -q90_abs_pc3) |> mutate(level = "Low"),
  predict_species_distance("delta_PC3", 0) |> mutate(level = "Baseline"),
  predict_species_distance("delta_PC3", q90_abs_pc3) |> mutate(level = "High")
)

readr::write_csv(
  pred_pc1_summary,
  "results/03e_Bayesian_DIVUniFrac/Species_Distance_Predictions_UniFrac.csv",
  na = ""
)
readr::write_csv(
  pred_pc3_summary,
  "results/03e_Bayesian_DIVUniFrac/Species_Distance_Predictions_UniFrac__02_PC3.csv",
  na = ""
)

# Basic visualization that does not require phylogenetic plotting helpers.
species.p <- bind_rows(pred_pc1_summary, pred_pc3_summary) |>
  ggplot(aes(x = pc_value, y = median, group = species)) +
  geom_line(alpha = 0.15, linewidth = 0.35) +
  geom_point(alpha = 0.3, size = 0.5) +
  facet_wrap(~varied_pc, scales = "free_x") +
  labs(x = "Environmental change (PC units)",
       y = "Expected community distance (conditional beta mean)") +
  theme_bw(base_size = 10)
print(species.p)

ggsave("results/03e_Bayesian_DIVUniFrac/Species_Distance_Responses_UniFrac.tiff", plot = species.p,
       width = 6, height = 3.5, dpi = 600, device = ragg::agg_tiff)



#-------- Plot species predictions on phylogenetic and trait trees ------------


#-------- Extract species-specific intercept predictions ------------
# Includes the population intercept and all three species-level
# random intercepts (phylogenetic, residual, trait).
# Does not include PC slopes or study/site/colony random effects.

eta_intercept <- matrix(
  intercept_draws,
  nrow = length(intercept_draws),
  ncol = nrow(species_map)
) + re_by_slot[[1]]

mu_intercept <- plogis(eta_intercept)

pred_intercept <- tibble(
  species = species_map$species,
  median = apply(mu_intercept, 2, median),
  lower = apply(mu_intercept, 2, quantile, probs = 0.025),
  upper = apply(mu_intercept, 2, quantile, probs = 0.975),
  level = "Intercept"
)

#-------- Combine predictions with each tree ------------
# Existing Low / Baseline / High predictions use median
# elapsed time, with the other environmental PCs set to zero.
# Intercept is the model's species-specific intercept component.

pred_phylo <- bind_rows(
  pred_intercept,
  pred_pc3_summary %>%
    select(species, median, lower, upper, level)
) %>%
  mutate(
    condition = factor(
      level,
      levels = c("Intercept", "Low", "Baseline", "High"),
      labels = c("Intercept", "Low PC3", "Zero change", "High PC3")
    )
  )

pred_trait <- bind_rows(
  pred_intercept,
  pred_pc1_summary %>%
    select(species, median, lower, upper, level)
) %>%
  mutate(
    condition = factor(
      level,
      levels = c("Intercept", "Low", "Baseline", "High"),
      labels = c("Intercept", "Low PC1", "Zero change", "High PC1")
    )
  )

# Shared color scale across all trees
fill_limits <- range(
  c(pred_phylo$median, pred_trait$median),
  na.rm = TRUE
)

