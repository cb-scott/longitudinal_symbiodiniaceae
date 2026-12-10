############################################
# PREPARE THE GENUS-LEVEL ANALYSIS DATASET #
############################################
# Loads env PCs + manual symbiont data, generates basic dataset summary
# stats and a by-study summary table (results/02a_AnalysisDataset_Cleaning/StudySummary.csv), collapses
# select species into recognized species complexes, joins env PC data by
# lat/lon/date, and calls genus-level symbiont switching events per colony
# (NONE/MINOR/MAJOR/SUBTYPE_SWITCH) based on sequential sampling within
# each colony.



#-------- Load required packages ------------
library(tidyverse)

# Create the script-specific results directory before writing outputs.
dir.create("results/02a_AnalysisDataset_Cleaning", recursive = TRUE, showWarnings = FALSE)
dir.create("intermediate_data/02a_AnalysisDataset_Cleaning", recursive = TRUE, showWarnings = FALSE)

#################################
# LOAD AND SUMMARIZE INPUT DATA #
#################################
# Load the curated observations and environmental PCs, then report the core dimensions of the analysis database.

#-------- Load the curated database and environmental PCs ------------
# Load the environmental principal components and manually curated database.
# CSV data exports (repository-relative):
#   intermediate_data/01a_EnvironmentalData_Extraction_PCA/env.data.final.csv
load("intermediate_data/01a_EnvironmentalData_Extraction_PCA/EnvData_PCs.Rdata")
all_datapoints = readr::read_csv(
  "raw_data/Long_Symbiont_Manual.csv",
  na = "", guess_max = 100000, show_col_types = FALSE,
  col_types = readr::cols(DATE = readr::col_date(format = "%Y-%m-%d"), NOTES2 = readr::col_character())
)

# Report core dataset dimensions before applying analysis-specific cleaning.
paste("Number Unique Colonies =", length(unique(all_datapoints$COLONY_ID)))
paste("Number Unique Sites =", length(unique(paste(all_datapoints$LONGITUDE, all_datapoints$LATITUDE))))
paste("Number Studies =", length(unique(all_datapoints$STUDY)))
paste("Number Species Represented =", length(unique(all_datapoints$SPECIES)))

#-------- Build and export the study-level summary ------------
study_sum = all_datapoints %>% group_by(STUDY) %>%
  summarise(lat_min = round(min(LATITUDE), 2),
            lat_max = round(max(LATITUDE), 2),
            lon_min = round(min(LONGITUDE), 2),
            lon_max = round(max(LONGITUDE), 2),
            n_specs = n_distinct(SPECIES),
            n_colonies = n_distinct(COLONY_ID),
            time_min = year(as.Date(min(DATE))), 
            time_max = year(as.Date(max(DATE))),
            n_obs = n()) %>%
  mutate(lat_range = ifelse(lat_min > 0, paste(lat_min, "N", "-", lat_max, "N"),
                                          paste(-1*lat_min, "S", "-", -1*lat_min, "S")), 
         lon_range = ifelse(lon_min > 0, paste(lon_min, "E -", lon_max, "E", sep = " "),
                                        paste(-1*lon_min, "W -", -1*lon_max, "W", sep = " ")),
         date_range= ifelse(time_min != time_max, paste0(time_min, "-", time_max), time_min))
readr::write_csv(study_sum, file = "results/02a_AnalysisDataset_Cleaning/StudySummary.csv", na = "")

#########################################################
# STANDARDIZE HOST TAXONOMY AND JOIN ENVIRONMENTAL DATA #
#########################################################
# Harmonize selected host names for downstream grouping, then attach environmental PC scores to each observation.

#-------- Assign recognized host-species complexes ------------
# Collapse only well-established host complexes. Most downstream species
# relationships are represented continuously by the phylogenetic covariance.

all_datapoints = all_datapoints %>% 
  mutate(HOST_SPEC_REVISED = case_when(
    SPECIES %in% c("PORITES_LUTEA", "PORITES_LOBATA", "PORITES_SP.") ~ "MASSIVE PORITES SPECIES COMPLEX",
    SPECIES %in% c("POCILLOPORA_ACUTA", "POCILLOPORA_DAMICORNIS", "POCILLOPORA_VERRUCOSA") ~ "POCILLOPORA SPECIES COMPLEX",
    .default = SPECIES
  )) 


# Attach environmental PC scores by sampling date and coordinates.
all_datapoints = left_join(all_datapoints, env.data.final, by = c("DATE"= "DATE", "LONGITUDE"="lon", "LATITUDE" = "lat"))

################################################
# CONSTRUCT SEQUENTIAL GENUS-LEVEL TRANSITIONS #
################################################
# Order observations within each colony and classify each interval as no
# change, emergent co-dominance, or complete genus replacement.
genlevel <- all_datapoints %>%
  separate(GENUS, into = c("Gen1", "Gen2", "Gen3"), sep = "_", remove = FALSE) %>%
  filter(!is.na(GENUS)) %>%
  group_by(COLONY_ID) %>%
  arrange(DATE, .by_group = TRUE) %>%
  mutate(
    lag_GENUS   = lag(GENUS, 1),
    lag_SUBTYPE = lag(SUBTYPE, 1),
    
    # Identify intervals where a previous genus persists as part of a newly
    # co-dominant community.
    is_minor = {
      curr_parts <- pmap(list(Gen1, Gen2, Gen3), function(g1, g2, g3) {
        na.omit(c(g1, g2, g3))
      })
      map2_lgl(curr_parts, lag_GENUS, function(parts, lag_g) {
        if (is.na(lag_g) || length(parts) == 0) return(FALSE)  # Guard first observations and empty states.
        any(parts != "" & str_detect(lag_g, paste(parts, collapse = "|")))
      })
    },
    
    GenShift = case_when(
      is.na(lag_GENUS)   ~ NA_character_,   # first observation
      GENUS == lag_GENUS ~ "NONE",
      is_minor           ~ "MINOR",
      TRUE               ~ "MAJOR"
    ),
    
    GenShift = case_when(
      GenShift == "NONE" &
        !is.na(SUBTYPE) &
        !is.na(lag_SUBTYPE) &
        SUBTYPE != lag_SUBTYPE ~ "SUBTYPE_SWITCH",
      TRUE ~ GenShift
    )
  ) %>%
  select(-lag_GENUS, -lag_SUBTYPE, -is_minor)

save(genlevel, all_datapoints, file = "intermediate_data/02a_AnalysisDataset_Cleaning/LongZooxInputData_wEnv.Rdata")



