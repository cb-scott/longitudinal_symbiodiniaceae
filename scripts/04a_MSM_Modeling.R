##############################################################
# MULTISTATE MARKOV (MSM) MODELS OF SYMBIONT SWITCHING RATES #
##############################################################
# Fits msm models to genus-level symbiont data: first a two-state (baseline
# vs. switched) model of annual switching/reversion probability as a function
# of environmental PCs, then a four-state (A/B/C/D) pairwise transition rate
# model with mixed-genotype states censored. Produces hazard ratio plots,
# transition-rate network diagrams, and pairwise switching-rate forest plots.



#-------- Load required packages ------------
library(msm)
library(tidyverse)
library(igraph)

# Create the script-specific results directory before writing outputs.
dir.create("results/04a_MSM_Modeling", recursive = TRUE, showWarnings = FALSE)

# Load the cleaned genus-level intervals and shared plotting helpers, then set a
# reproducible seed for model initialization and derived simulations.
# CSV data exports (repository-relative):
#   intermediate_data/02a_AnalysisDataset_Cleaning/genlevel.csv
#   intermediate_data/02a_AnalysisDataset_Cleaning/all_datapoints.csv
load("intermediate_data/02a_AnalysisDataset_Cleaning/LongZooxInputData_wEnv.Rdata")
source("scripts/helpers.R")
set_script_plot_device("results/04a_MSM_Modeling")
set.seed(123)


###################################
# PREPARE GENUS-LEVEL MARKOV DATA #
###################################
# Order observations within colonies, define original versus switched states,
# and calculate elapsed time and environmental changes.

#-------- Construct original and switched states ------------
dat <- genlevel |>
  filter(GENUS != "NA") %>%
  group_by(COLONY_ID) |>
  distinct(STUDY, HOST_SPEC_REVISED, SPECIES, COLONY_ID, DATE, .keep_all = TRUE) |>
  arrange(DATE) |>
  mutate(
    baseline_genus = first(GENUS),
    state = case_when(
      GENUS == baseline_genus ~ 1L,  # original
      GENUS != baseline_genus ~ 2L   # switched
    )
  ) %>%
  ungroup() %>% dplyr::mutate(ocean_basin = assign_ocean_basin(LONGITUDE, LATITUDE)) %>%
  mutate(Year = year(DATE),
         Years_Since_2000 = Year - 2000) %>%
  arrange(COLONY_ID, DATE)

dat <- dat |>
  group_by(COLONY_ID) |>
  filter(n() > 1) |>
  mutate(numeric_years = (as.numeric(as.Date(DATE))-min(as.numeric(as.Date(DATE))))/365) |>
  group_by(STUDY, HOST_SPEC_REVISED, SPECIES, COLONY_ID) |>
  mutate(
    delta_PC1   = PC1 - lag(PC1, 1),
    delta_PC2 = PC2 - lag(PC2, 1),
    delta_PC3 = PC3 - lag(PC3, 1)
  ) %>%
  ungroup()

#########################################
# FIT THE SWITCHING AND REVERSION MODEL #
#########################################
# Fit a two-state continuous-time Markov model, then add environmental PC changes as transition-rate covariates.

#-------- Supply the initial transition-rate matrix ------------

Q_init <- rbind(
  c(0,   0.1),  # Original → Switched
  c(0.5, 0)  # Switched → Original
)

#-------- Fit the baseline model without environmental covariates ------------

fit <- msm(state ~ numeric_years, subject = COLONY_ID,
           data = dat,
           qmatrix = Q_init)
fit 

#-------- Fit the final model with environmental PC covariates ------------
fit.pcs <- msm(state ~ numeric_years, subject = COLONY_ID,
           data = dat,
           qmatrix = Q_init,
          covariates = ~ delta_PC1 + delta_PC2 + delta_PC3)
fit.pcs 


#-------- Extract transition-rate estimates and confidence intervals ------------
msm.out <- data.frame(
  transition   = rownames(msm.form.qoutput(fit.pcs)),
  base.Estimate = msm.form.qoutput(fit.pcs)$base.Estimate,
  base.L        = msm.form.qoutput(fit.pcs)$base.L,
  base.U        = msm.form.qoutput(fit.pcs)$base.U,
  PC1.Estimate  = msm.form.qoutput(fit.pcs)$delta_PC1[, "Estimate"],
  PC1.L         = msm.form.qoutput(fit.pcs)$delta_PC1[, "L"],
  PC1.U         = msm.form.qoutput(fit.pcs)$delta_PC1[, "U"],
  PC2.Estimate  = msm.form.qoutput(fit.pcs)$delta_PC2[, "Estimate"],
  PC2.L         = msm.form.qoutput(fit.pcs)$delta_PC2[, "L"],
  PC2.U         = msm.form.qoutput(fit.pcs)$delta_PC2[, "U"],
  PC3.Estimate  = msm.form.qoutput(fit.pcs)$delta_PC3[, "Estimate"],
  PC3.L         = msm.form.qoutput(fit.pcs)$delta_PC3[, "L"],
  PC3.U         = msm.form.qoutput(fit.pcs)$delta_PC3[, "U"]
)

hr_long <- msm.out |>
  pivot_longer(
    cols = -transition,
    names_to = c("covariate", ".value"),
    names_sep = "\\."
  ) |>
  rename(L = L, U = U, HR = Estimate) |>
  filter(!is.na(HR), HR != 0)

hrs = hr_long %>% filter(transition != "State 1 - State 1") %>%
  filter(transition != "State 2 - State 2") %>%
  filter(grepl("^State 2", transition) == F)

hrs = hrs %>% filter(covariate != "base") %>% mutate(sig = ifelse(L < 1 & U > 1, "ns", "significant")) %>%
  mutate(covariate = paste("\u0394", covariate, sep = ""))
hrs$covariate = factor(hrs$covariate, levels = rev(sort(hrs$covariate)))

########################################
# PLOT SWITCHING AND REVERSION RESULTS #
########################################
# Visualize environmental hazard ratios and convert fitted rates to annual switching and reversion probabilities.

#-------- Plot environmental hazard ratios ------------
hrs %>%
  ggplot(aes(x = HR, y=covariate, col = sig)) +
  geom_errorbarh(aes(xmin = L, xmax = U), width = .1) + 
  geom_vline(xintercept = 1) + 
  geom_point(size = 3) + 
  scale_color_manual(values = c( "gray60", "black")) + 
  scale_x_continuous(breaks = c(1, 1.1, 1.2)) +
  theme_classic() + 
  theme(legend.position = "none",
        text = element_text(size = 8),
        panel.border = element_rect(color = "black", fill = NA, linewidth = .5)) +
  ylab("") + 
  xlab("HR Genus Turnover")
ggsave("results/04a_MSM_Modeling/Switch_fxn_PCs.svg", width = 1.5, height = 2)

# Annual transition probabilities at mean environmental covariates
P_annual <- pmatrix.msm(
  fit.pcs,
  t = 1,
  covariates = "mean",
  ci = "normal",
  cl = 0.95,
  B = 2000
)

P_annual$estimates  # Estimated annual probabilities


#-------- Plot annual switching and reversion probabilities ------------

set.seed(123)

# Annual transition probabilities at mean covariate values
P_annual <- pmatrix.msm(
  fit.pcs,
  t = 1,
  covariates = "mean",
  ci = "normal",
  cl = 0.95,
  B = 2000
)

state_names <- c("Base", "Novel")
transition_index <- rbind(c(1, 2), c(2, 1))

edges <- data.frame(
  from = c("Base", "Novel"),
  to   = c("Novel", "Base"),
  prob = P_annual$estimates[transition_index],
  L    = P_annual$L[transition_index],
  U    = P_annual$U[transition_index]
)

edges$label <- sprintf(
  "%.3g\n(%.3g\u2013%.3g)",
  edges$prob,
  edges$L,
  edges$U
)

g <- graph_from_data_frame(
  edges,
  directed = TRUE,
  vertices = data.frame(name = state_names)
)

# Base at lower left, Novel at upper right
layout_coords <- rbind(
  Base  = c(-0.5, -0.5),
  Novel = c( 0.5,  0.5)
)

# Place each label outside its curve
label_offset <- 0.2
label_side <- ifelse(ends(g, E(g))[, 1] == "Base", 1, -1)

svg(
  "results/04a_MSM_Modeling/Annual_Transition_Probability_Network.svg",
  width = 3.5,
  height = 3.5,
  pointsize = 12,
  bg = "white",
  family = "Arial"
)

par(mar = rep(0.5, 4))

plot(
  g,
  layout              = layout_coords,
  rescale             = FALSE,
  xlim                = c(-0.9, 0.9),
  ylim                = c(-0.9, 0.9),
  asp                 = 1,
  edge.width          = 8 * E(g)$prob,
  edge.arrow.size     = 0.5,
  edge.arrow.width    = 2,
  edge.curved         = 0.3,
  edge.color          = "#81C3D7",
  edge.label          = E(g)$label,
  edge.label.x        = -label_side * label_offset,
  edge.label.y        =  label_side * label_offset,
  edge.label.cex      = 8 / 12,
  edge.label.color    = "black",
  edge.label.family   = "Arial",
  vertex.size         = 35,
  vertex.color        = "gray95",
  vertex.frame.color  = "black",
  vertex.label.color  = "black",
  vertex.label.cex    = 1,
  vertex.label.family = "Arial"
)

dev.off()
###########################################
# FIT THE PAIRWISE GENUS TRANSITION MODEL #
###########################################
# Recode observations to single-genus states, censor mixed communities, and fit
# the observed pairwise transition network.

#-------- Prepare single-genus transition states ------------

dat <- genlevel |>
  filter(GENUS != "NA") %>%
  group_by(COLONY_ID) |>
  distinct(STUDY, HOST_SPEC_REVISED, SPECIES, COLONY_ID, DATE, .keep_all = TRUE) |>
  arrange(DATE) |>
  filter(GENUS %in% c("A", "A_B", "A_C", "A_D", "A_C_D", "B", "B_C", "B_C_D", "C", "C_D", "D")) %>%
  ungroup() %>% dplyr::mutate(ocean_basin = assign_ocean_basin(LONGITUDE, LATITUDE)) %>%
  mutate(Year = year(DATE),
         Years_Since_2000 = Year - 2000) %>%
  arrange(COLONY_ID, DATE)

dat <- dat |>
  group_by(COLONY_ID) |>
  filter(n() > 1) |>
  mutate(numeric_years = (as.numeric(as.Date(DATE))-min(as.numeric(as.Date(DATE))))/365) |>
  ungroup()

stateids = data.frame(GENUS = sort(unique(dat$GENUS)), state = 1:length(unique(dat$GENUS)))
dat = left_join(dat, stateids)

#-------- Censor mixed-genus states ------------
mixed_states = c("A_B", "A_C", "A_D", "A_C_D", "B_C", "B_C_D", "C_D")
dat <- dat |>
  mutate(state_censored = ifelse(GENUS %in% mixed_states, NA, state))

stateids_pure <- data.frame(
  GENUS = c("A", "B", "C", "D"),
  state = 1:4
)
stateids_censored <- data.frame(
  GENUS=mixed_states,
  state = 900:906
)
new_stateids = rbind(stateids_pure, stateids_censored)

dat <- dat |>
  select(-state) |>
  left_join(new_stateids, by = "GENUS") 

#-------- Initialize observed pairwise transitions ------------
observed <- statetable.msm(state, COLONY_ID, data = dat[dat$state < 100,])
Q_init <- matrix(0, nrow = 4, ncol = 4)
Q_init[observed > 0] <- 0.005
diag(Q_init) <- 0
Q_init
#any transition is possible 

#-------- Fit the pairwise model with censored mixed states ------------
fit <- msm(state ~ numeric_years, subject = COLONY_ID,
           data = dat,
           qmatrix = Q_init,
           control = list(fnscale = 8000, maxit = 3000),
           censor = c(900, 901, 902, 903,
                      904, 905,
                      906),
           censor.states = list(c(1,2), c(1,3), c(1,4), c(1,3,4),
                                c(2,3), c(2,3,4),
                                c(3,4)))
fit

# Extract hazard ratios from model
hr_table <- hazard.msm(fit)

###################################
# PLOT PAIRWISE GENUS TRANSITIONS #
###################################
# Display annual pairwise transition probabilities as a directed network and as interval estimates for each transition.

#-------- Plot the pairwise transition network ------------

# Extract Q matrix estimates (transition rates; instead let's use pvalues)
#Q_est <- qmatrix.msm(fit)$estimates
pmat = pmatrix.msm(fit, ci = "normal", t = 1)
Q_est <- pmat$estimates
#Q_L <- qmatrix.msm(fit)$L
Q_L <- pmat$L
#Q_H <- qmatrix.msm(fit)$U
Q_H <- pmat$U
#Q_est <- pmatrix.msm(fit, t = 1)

# State names
state_names <- c("A", "B", "C", "D")
rownames(Q_est) <- state_names
colnames(Q_est) <- state_names
rownames(Q_L) <- state_names
colnames(Q_L) <- state_names
rownames(Q_H) <- state_names
colnames(Q_H) <- state_names
# Build edge list
edges <- data.frame(from = character(), to = character(), rate = numeric())

for (i in 1:nrow(Q_est)) {
  for (j in 1:ncol(Q_est)) {
    if (i != j && Q_est[i, j] > 0) {
      edges <- rbind(edges, data.frame(
        from = state_names[i],
        to   = state_names[j],
        rate = Q_est[i, j]
      ))
    }
  }
}

# Build graph
g <- graph_from_data_frame(edges, directed = TRUE)

# Curve bidirectional edges, leave unidirectional straight
mutual_edges <- which_mutual(g)
edge_curves  <- ifelse(mutual_edges, 0.3, 0)

# Calculate one reproducible layout shared by nodes, edges, and labels.
layout_coords <- layout_with_fr(g)

# Draw the directed network with edge widths proportional to transition rates.
svg("results/04a_MSM_Modeling/ZooxNetwork.svg", width = 3.5, height = 3.5)
par(mar = c(.5, .5, .5, .5), bg = "white", family = "Arial", ps = 12)
plot(g,
     layout             = layout_coords,
     edge.width         = edges$rate * 50,
     edge.arrow.size    = 0.5,
     edge.arrow.width  = 2,
     edge.curved        = edge_curves,
     edge.label         = round(edges$rate, 3),
     edge.label.cex     = 8/12,
     edge.label.color   = "black",
     edge.label.family  = "Arial",
     edge.color         = "#81C3D7",
     vertex.size        = 35,
     vertex.color       = "gray95",
     vertex.frame.color = "black",
     vertex.label.color = "black",
     vertex.label.cex   = 1.0,
     vertex.label.family = "Arial")
dev.off()

png("results/04a_MSM_Modeling/ZooxNetwork_simple.png", width = 1.5, height = 1.5, units = "in", res = 500)
par(mar = c(.5, .5, .5, .5), bg = "white", family = "Arial", ps = 8)

plot(g,
     layout             = layout_coords,
     edge.width         = log10(edges$rate + 1) * 100,
     edge.arrow.size    = log10(edges$rate + 1) * 15,
     edge.arrow.width  = 2,
     edge.curved        = edge_curves,
     edge.color = rgb(red = 224/256, green = 178/256, blue = 90/256, alpha = 1) ,
     #edge.label         = round(edges$rate, 3),
    # edge.label.cex     = 8/12,
     #edge.label.color   = "black",
     #edge.label.family  = "Arial",
     #edge.color         = "#81C3D7",
     vertex.size        = 25,
     vertex.color       = "gray95",
     vertex.frame.color = "black",
     vertex.label.color = "black",
     vertex.label.cex   = 1.0,
     vertex.label.family = "Arial")
dev.off()
#-------- Plot pairwise transition estimates and intervals ------------
df.est <- as.data.frame(Q_est) |>
  tibble::rownames_to_column("from") |>
  pivot_longer(-from, names_to = "to", values_to = "rate")
df.L <-  as.data.frame(Q_L) |>
  tibble::rownames_to_column("from") |>
  pivot_longer(-from, names_to = "to", values_to = "L")
df.U <- as.data.frame(Q_H) |>
  tibble::rownames_to_column("from") |>
  pivot_longer(-from, names_to = "to", values_to = "U")
df.all = left_join(left_join(df.est, df.L), df.U) %>%
  filter(from != to) %>%
  mutate(label = paste(from, to, sep = " \u2192 ")) %>%
  mutate(pair = paste(pmin(from, to), pmax(from, to), sep = "_")) |>
  arrange(pair, from)

df.overlap <- df.all |>
  group_by(pair) |>
  summarise(
    overlap = max(L) < min(U),
    .groups = "drop"
  ) |>
  right_join(df.all, by = "pair")

df.overlap$label = factor(df.overlap$label, levels = df.overlap$label)

df.overlap %>%
  ggplot(aes(x = rate, y = label)) + 
  geom_point(aes(color = overlap)) + 
  geom_errorbarh(aes(xmin = L, xmax = U, col = overlap), width = .2) + 
  theme_classic() +
  scale_color_manual(values = c("black", "gray60")) +
  ylab("") + 
  xlab("Annual Switching Probability") + 
  facet_wrap(~pair, ncol = 1, scales = "free_y") +
  theme(
    legend.position = "none",
    text=element_text(size = 8),
    strip.text = element_blank(),
    strip.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = .5)
  )

ggsave("results/04a_MSM_Modeling/Ann_Switch_Rate.svg", width = 3, height = 3.5)
