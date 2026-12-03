# =====================================================================================================
# MASTER SCRIPT - Macrophyte Growth Model (MGM / CHARISMA)
# Runs ALL scenario sets for multiple species in one lake (Chiemsee, lake 6):
#
#   base          : control run, no herbivory, no uprooting, no mowing
#   type2         : Holling Type II grazing, grid over MaxGrazing x HGrazing
#   type3         : Holling Type III grazing, grid over MaxGrazing x HGrazing (fixed exponent p)
#   uprooting     : Type III grazing + uprooting (no extra turbidity, Kd increase = 0)
#   uprooting_kd  : Type III grazing + uprooting + additional turbidity (Kd increase > 0)
#   mowing        : mowing only
#   bird          : Type III grazing, intensity DECREASES with depth (waterfowl)
#   fish          : Type III grazing + uprooting + Kd increase, intensity INCREASES with depth
#
# How it works:
#   1. Every scenario is a named numeric vector (see `para` / `mk()`).
#   2. For each scenario the script
#        a) modifies the lake config files (maxTemp / maxNutrient / maxKd; all 0 here),
#        b) writes general.config.txt, including an "override" line that is applied # nolint
#           on top of the default settings inside Julia (applyOverrides!),
#        c) runs the Julia model and saves the processed output.
# ===================================================================================================== 

# ---- R packages ------------------------------------------------------------------------------------- 
# (some are only needed by the sourced helper scripts, so they are kept)
library(parallel)
library(future.apply)
library(tidyverse)
library(DEoptim)
library(data.table)
library(here)
library(patchwork)
library(pak)

# =====================================================================================================
## 1. GENERAL CONFIGURATION ----
# =====================================================================================================
machine    <- "NoMachine"   # "home" or "NoMachine": selects the directory setup below
setting    <- "parallel"    # "parallel" (threaded Julia) or "local" (single thread)
n_species  <- 425           # minimum number of species that must be found in general.config.txt
chunk_size <- 1000          # chunk size used when post-processing / saving the model output

# Prefix of the output folders. The scenario name is appended: output/<modelrun_base>_<scenario>
modelrun_base <- "final_chiemsee_425"

# Skip scenarios whose output (all_res.rds) already exists. Avoids overwriting earlier runs.
skip_existing <- TRUE

# Which scenario sets to run. Remove entries to run only part of the experiment.
run_sets <- c("base", "type2", "type3", "uprooting", "uprooting_kd", 
              "mowing","bird", "fish") 
              

# Simulation settings (written into general.config.txt)
years       <- 20                      # number of simulated years
depths      <- c(-0.5, -1.5, -3, -5)   # simulated depths [m]; only 4 depths are possible here
yearsoutput <- 2                       # number of years written to the output
tempProfile <- "false"                 # "true": depth-dependent temperature, "false": steady temperature
k           <- 5                       # steepness factor of the temperature profile

# These three flags are overwritten for every scenario inside the loop (derived from `herb_type`
# and `uprooting`). They only need a default value here.
herbivory           <- FALSE   # Type II grazing on/off
herbivory_type3     <- FALSE   # Type III grazing on/off (only one of the two may be TRUE)
herbivory_uprooting <- FALSE   # uprooting on/off

# =====================================================================================================
## 2. SCENARIO DEFINITIONS ----
# =====================================================================================================

# ---- 2.1 Parameter vector -----------------------------------------------------------------------------
# Every scenario is one numeric vector in exactly this order.
#   maxTemp, maxNutrient, maxKd : lake changes. maxTemp is ADDED in degrees C, maxNutrient and maxKd
#                                 are RELATIVE changes (0.5 = +50 %). All 0 = unchanged lake.
#   herb_type        : 0 = no grazing, 2 = Holling Type II, 3 = Holling Type III
#   uprooting        : 0 = off, 1 = on
#   MaxGrazing       : maximal grazing rate gmax [g m^-2 d^-1]
#   HGrazing         : vegetation biomass at half the maximal grazing rate [g m^-2]
#   PGrazing         : Hill exponent (only used by Type III)
#   UprootRate       : fraction of individuals uprooted per day [d^-1]
#   UprootKdIncrease : extra light attenuation caused by uprooting (bioturbation) [m^-1]
#   GrazProfile      : depth profile of grazing; 0 = none, 1 = birds (decreasing with depth),
#                      2 = fish (increasing with depth)
#   GrazDepth50      : depth [m] at which grazing intensity is half of its maximum
#   GrazSteep        : width of the transition around GrazDepth50 [m]
#   Mowing           : 0 = off, 1 = on (uses MowingStartDay/EndDay/Events etc. from defaults.jl)
para <- c("maxTemp", "maxNutrient", "maxKd",
          "herb_type", "uprooting",
          "MaxGrazing", "HGrazing", "PGrazing", "UprootRate", "UprootKdIncrease",
          "GrazProfile", "GrazDepth50", "GrazSteep",
          "Mowing")

# Scenario constructor. The defaults describe the control: everything off.
mk <- function(herb_type = 0, MaxGrazing = 0, HGrazing = 100, PGrazing = 2,
               uprooting = 0, UprootRate = 0, UprootKdIncrease = 0,
               GrazProfile = 0, GrazDepth50 = 1.5, GrazSteep = 0.3,
               Mowing = 0) {
  c(0, 0, 0,                              # lake changes (unchanged in all scenarios here)
    herb_type, uprooting,
    MaxGrazing, HGrazing, PGrazing, UprootRate, UprootKdIncrease,
    GrazProfile, GrazDepth50, GrazSteep,
    Mowing)
}

# ---- 2.2 Parameter grids ------------------------------------------------------------------
# Grazing
max_graz_t23 <- c(2, 4, 8, 16, 32)           # MaxGrazing for the pure Type II / Type III grids
h_graz_t23   <- c(50, 100, 200)     # HGrazing for the pure Type II / Type III grids
p_graz       <- 2                   # PGrazing used in all Type III scenarios

# Uprooting grids. These use a fixed HGrazing and the Type III response.
max_graz_upr <- 2              # MaxGrazing
h_graz_upr   <- 100                            # HGrazing
upr_rate     <- c(0.0001, 0.0005, 0.005, 0.01) # UprootRate [d^-1]
upr_kd       <- c(0.1, 0.3, 0.6)               # UprootKdIncrease [m^-1] for the "uprooting_kd" set

# Bird / fish scenarios
bird_fish_maxgraz <- 2      # MaxGrazing (before scaling by the depth factor)
bird_fish_H       <- 100            # HGrazing
bird_fish_z50     <- c(1.0, 2.0)    # GrazDepth50 [m]: depth with half grazing intensity
bird_fish_steep   <- 0.3            # GrazSteep [m]: width of the transition
fish_uprootRate   <- 0.005          # fish: UprootRate [d^-1]
fish_kd           <- 0.3            # fish: UprootKdIncrease [m^-1]

# Helper: number formatting without scientific notation, used for scenario names
fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)

# ---- 2.3 Scenario builders: one function per set -----------------------------------------------------
# Each function returns a named list of parameter vectors. The list names become the scenario
# names and thus the output folder names.

# BASE: control without herbivory, uprooting or mowing
build_base <- function() {
  list(control = mk())
}

# TYPE II: Holling Type II grazing, grid over MaxGrazing x HGrazing
build_type2 <- function() {
  g <- expand.grid(MaxGrazing = max_graz_t23, HGrazing = h_graz_t23)
  sc <- list()
  for (i in seq_len(nrow(g))) {
    nm <- sprintf("t2_g%s_H%s", g$MaxGrazing[i], g$HGrazing[i])
    sc[[nm]] <- mk(herb_type = 2, MaxGrazing = g$MaxGrazing[i], HGrazing = g$HGrazing[i])
  }
  sc
}

# TYPE III: Holling Type III grazing (sigmoid, refuge at low biomass), same grid as Type II
build_type3 <- function() {
  g <- expand.grid(MaxGrazing = max_graz_t23, HGrazing = h_graz_t23)
  sc <- list()
  for (i in seq_len(nrow(g))) {
    nm <- sprintf("t3_g%s_H%s_p%s", g$MaxGrazing[i], g$HGrazing[i], p_graz)
    sc[[nm]] <- mk(herb_type = 3, MaxGrazing = g$MaxGrazing[i], HGrazing = g$HGrazing[i],
                   PGrazing = p_graz)
  }
  sc
}

# Shared helper for the two uprooting sets: Type III grazing + uprooting.
# `kd_values` is the vector of UprootKdIncrease values to combine with all other parameters.
build_uprooting_grid <- function(kd_values) {
  g <- expand.grid(MaxGrazing = max_graz_upr, UprootRate = upr_rate, UprootKdIncrease = kd_values)
  sc <- list()
  for (i in seq_len(nrow(g))) {
    nm <- sprintf("t3_g%s_H%s_p%s_u%s_k%s",
                  fmt(g$MaxGrazing[i]), h_graz_upr, p_graz,
                  fmt(g$UprootRate[i]), fmt(g$UprootKdIncrease[i]))
    sc[[nm]] <- mk(herb_type = 3, MaxGrazing = g$MaxGrazing[i], HGrazing = h_graz_upr,
                   PGrazing = p_graz, uprooting = 1,
                   UprootRate = g$UprootRate[i], UprootKdIncrease = g$UprootKdIncrease[i])
  }
  sc
}

# UPROOTING (Type III): uprooting WITHOUT additional turbidity (Kd increase = 0)
build_uprooting    <- function() build_uprooting_grid(kd_values = 0)

# UPROOTING + KD INCREASE (Type III): uprooting WITH additional turbidity (Kd increase > 0)
build_uprooting_kd <- function() build_uprooting_grid(kd_values = upr_kd)

# MOWING: mowing only, no grazing. Cutting days, residual height and buffer come from defaults.jl.
build_mowing <- function() {
  list(mowing = mk(Mowing = 1))
}

# BIRD: waterfowl grazing. GrazProfile = 1: intensity is highest in shallow water, falls with depth.
# Birds only graze (Type III), they neither uproot plants nor increase turbidity.
build_bird <- function() {
  g <- expand.grid(MaxGrazing = bird_fish_maxgraz, GrazDepth50 = bird_fish_z50)
  sc <- list()
  for (i in seq_len(nrow(g))) {
    nm <- sprintf("bird_t3_g%s_H%s_z%s", fmt(g$MaxGrazing[i]), fmt(bird_fish_H),
                  fmt(g$GrazDepth50[i]))
    sc[[nm]] <- mk(herb_type = 3, MaxGrazing = g$MaxGrazing[i], HGrazing = bird_fish_H,
                   PGrazing = p_graz,
                   GrazProfile = 1, GrazDepth50 = g$GrazDepth50[i], GrazSteep = bird_fish_steep)
  }
  sc
}

# FISH: GrazProfile = 2: grazing intensity INCREASES with depth.
# Fish only graze (Type III); no uprooting and no extra turbidity.
# The only difference to the bird scenarios is therefore the depth profile.
build_fish <- function() {
  g <- expand.grid(MaxGrazing = bird_fish_maxgraz, GrazDepth50 = bird_fish_z50)
  sc <- list()
  for (i in seq_len(nrow(g))) {
    nm <- sprintf("fish_t3_g%s_H%s_z%s",
                  fmt(g$MaxGrazing[i]), fmt(bird_fish_H), fmt(g$GrazDepth50[i]))
    sc[[nm]] <- mk(herb_type = 3, MaxGrazing = g$MaxGrazing[i], HGrazing = bird_fish_H,
                   PGrazing = p_graz,
                   GrazProfile = 2, GrazDepth50 = g$GrazDepth50[i], GrazSteep = bird_fish_steep)
  }
  sc
}

# ---- 2.4 Assemble the selected sets ------------------------------------------------------------------
builders <- list(base = build_base, type2 = build_type2, type3 = build_type3,
                 uprooting = build_uprooting, uprooting_kd = build_uprooting_kd,
                 mowing = build_mowing, bird = build_bird, fish = build_fish)

stopifnot(all(run_sets %in% names(builders)))   # catches typos in run_sets

sc <- list()
for (set in run_sets) {
  new_sc <- builders[[set]]()
  cat(sprintf("Set %-13s: %d scenarios\n", set, length(new_sc)))
  sc <- c(sc, new_sc)
}

stopifnot(!anyDuplicated(names(sc)))            # scenario names = folder names, must be unique

# One column per scenario, one row per parameter
scenarios <- data.table::as.data.table(sc)
cat("Total number of scenarios:", length(scenarios), "\n")

# =====================================================================================================
## 3. DIRECTORIES AND HELPER SCRIPTS ----
# =====================================================================================================
if (machine == "home") {
  print("home")
  source("C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/experiment/help-func.r")
  source("C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/output-analysis/func_data_prep.R")
  HypoFrac_dir <- "./input/lakeFractionParameters/HypoTemp_fraction.config.txt"
  MetaFrac_dir <- "./input/lakeFractionParameters/MetaDepth_fraction.config.txt"
  species_path <- "C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/input/species"
  juliaDIR     <- "C:\\Users\\vajah\\.julia\\juliaup\\julia-1.12.6+0.x64.w64.mingw32\\bin"
} else if (machine == "NoMachine") {
  print("NoMachine")
  setwd("C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/experiment")
  source("C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/experiment/help-func.r")
  source("C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/output-analysis/func_data_prep.R")
  HypoFrac_dir <- "./input/lakeFractionParameters/HypoTemp_fraction.config.txt"
  MetaFrac_dir <- "./input/lakeFractionParameters/MetaDepth_fraction.config.txt"
  species_path <- "C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/input/species"
  setting      <- "parallel"
} else {
  stop("Unknown machine: define the directory setup")
}

# =====================================================================================================
## 4. SPECIES AND LAKE SELECTION ----
# =====================================================================================================
# Take the species list from the existing general.config.txt (same species in every run).
path_configFile <- "C:/Users/vajah/Lokale Dokumente/Github/ForschVeg-MGM/master-MGM/input/general.config.txt"
species <- func_getSpecies_config(path_configFile)
print(paste("Number of species read:", length(species)))

if (length(species) < n_species) {
  stop(paste0("Only ", length(species), " species found in general.config.txt, ",
              "but n_species = ", n_species, " was requested."))
}

# Exclude species that fail testSettings() in Julia:
# "ERROR: reproDay < germinationDay + seedsEndAge"
ex <- paste0("species_", c(14249, 14264, 14121, 14233, 14251,
                           15040, 15044, 15174, 15191,
                           16043, 16231, 16233, 16299, 16300))
species <- species[!species %in% ex]
NSpec   <- length(species)
print(paste("Number of species after exclusion:", NSpec))

# Lakes: lake 6 = Chiemsee in general.config
lakes <- c(6)
Nlak  <- length(lakes)

cat("\n========== FINAL MODEL INPUT ==========\n")
cat("Species:", NSpec, "| Lakes:", Nlak, "| Scenarios:", length(scenarios), "\n")
print(lakes)
cat("=======================================\n\n")

# =====================================================================================================
## 5. JULIA SETUP ----
# =====================================================================================================
library(JuliaCall)

if (setting == "local") {
  julia_setup(JULIA_HOME = juliaDIR, installJulia = FALSE, verbose = TRUE)
} else {
  julia_setup()      # use the Julia found on the PATH
}

# Number of Julia threads. It is set BEFORE starting RStudio / VSCode (environment variable).
julia_command("Threads.nthreads()")

# Julia packages used by the model
julia_library("DelimitedFiles")
julia_library("Dates")
julia_library("Distributions")
julia_library("Random")
julia_library("CSV")
julia_library("DataFrames")
julia_library("StatsBase")
julia_library("Base.Threads")

# Move to the project folder (parent of "experiment"); its name must end with "MGM"
if (setting %in% c("local", "parallel")) {
  setwd("../")
  wd <- getwd()
  if (str_sub(wd, -3, -1) != "MGM") {
    print("Wrong path!")
    quit(save = "no")
  }
  print(wd)
}

# Load the model code into Julia (order matters: structs/defaults/input before the rest)
julia_source("model/CHARISMA_function.jl")
julia_source("model/structs.jl")
julia_source("model/defaults.jl")
julia_source("model/input.jl")
julia_source("model/functions.jl")
julia_source("model/run_simulation.jl")
julia_source("model/output.jl")

# Convert seconds to "hh:mm:ss" for the log output
fmt_time <- function(secs) {
  sprintf("%02d:%02d:%02d", floor(secs / 3600), floor((secs %% 3600) / 60), round(secs %% 60))
}

# =====================================================================================================
## 6. SCENARIO LOOP ----
# =====================================================================================================
for (S in seq_along(scenarios)) {

  # ---- 6.1 Scenario parameters ---------------------------------------------------------------------
  pv            <- setNames(as.numeric(scenarios[[S]]), para)  # named parameter vector of scenario S
  change        <- as.numeric(scenarios[[S]])                  # change[1:3] = maxTemp, maxNutrient, maxKd
  scenario_name <- colnames(scenarios)[S]
  modelrun      <- paste0(modelrun_base, "_", scenario_name)   # own output folder per scenario

  # Optional: skip scenarios that were already calculated
  if (skip_existing && file.exists(file.path(wd, "output", modelrun, "all_res.rds"))) {
    cat(sprintf("\n>>> Scenario %d / %d: %s already exists, skipped\n",
                S, length(scenarios), scenario_name))
    next
  }
  cat(sprintf("\n>>> Scenario %d / %d: %s\n", S, length(scenarios), scenario_name))

  # Derive the Julia switches from the parameter vector
  herbivory           <- unname(pv["herb_type"] == 2)  # Type II on
  herbivory_type3     <- unname(pv["herb_type"] == 3)  # Type III on
  herbivory_uprooting <- unname(pv["uprooting"] == 1)  # uprooting on

  # Parameters passed to Julia as overrides (applyOverrides! in CHARISMA_function.jl).
  # They replace the default values from defaults.jl and the lake / species config files.
  ov <- pv[c("MaxGrazing", "HGrazing", "PGrazing", "UprootRate", "UprootKdIncrease",
             "GrazProfile", "GrazDepth50", "GrazSteep", "Mowing")]

  # ---- 6.2 Adapt lake config files -----------------------------------------------------------------
  # The lake templates are copied into input/lakes and modified by the scenario change:
  #   maxTemp     : change[1] is ADDED
  #   maxNutrient : changed by the RELATIVE amount change[2]
  #   maxKd       : changed by the RELATIVE amount change[3]; minKd is set equal to maxKd
  # With change = c(0, 0, 0) the lakes stay unchanged, but the files are still rewritten.
  for (N in 1:31) {
    lak <- read.table(paste0(wd, "/input/template/lakes/lake_", N, ".config.txt"),
                      header = FALSE, comment.char = "#")

    lak[lak$V1 == "maxTemp", ]$V2 <- sprintf("%.1f",
      round(as.numeric(lak[lak$V1 == "maxTemp", ]$V2) + change[1], 1))
    lak[lak$V1 == "maxNutrient", ]$V2 <- as.numeric(lak[lak$V1 == "maxNutrient", ]$V2) +
      as.numeric(lak[lak$V1 == "maxNutrient", ]$V2) * change[2]
    lak[lak$V1 == "maxKd", ]$V2 <- as.numeric(lak[lak$V1 == "maxKd", ]$V2) +
      as.numeric(lak[lak$V1 == "maxKd", ]$V2) * change[3]
    lak[lak$V1 == "minKd", ]$V2 <- lak[lak$V1 == "maxKd", ]$V2

    data.table::fwrite(lak,
                       file = paste0(wd, "/input/lakes/lake_", N, ".config.txt"),
                       col.names = FALSE, sep = " ")
  }

  # ---- 6.3 Write general.config.txt ----------------------------------------------------------------
  L1 <- c(); S1 <- c()
  for (l in seq_along(lakes)) {
    L1 <- cbind(L1, paste0("./input/lakes/lake_", lakes[l], ".config.txt"))
  }
  for (l in seq_along(species)) {
    S1 <- cbind(S1, paste0("./input/species/", species[l], ".config.txt"))
  }

  to_print <- c(
    paste0("modelrun ", paste0(modelrun, collapse = " ")),
    paste0("years ", paste0(years, collapse = " ")),
    paste0("depths ", paste0(depths, collapse = " ")),
    paste0("yearsoutput ", paste0(yearsoutput, collapse = " ")),
    paste0("lakes ", paste0(L1, collapse = " ")),
    paste0("species ", paste0(S1, collapse = " ")),
    paste0("tempProfile ", paste0(tempProfile, collapse = " ")),
    paste0("k ", paste0(k, collapse = " ")),
    paste0("herbivory ", paste0(herbivory, collapse = " ")),
    paste0("herbivory_type3 ", paste0(herbivory_type3, collapse = " ")),
    paste0("herbivory_uprooting ", paste0(herbivory_uprooting, collapse = " ")),
    paste0("override ", paste(names(ov), ov, collapse = " ")),   # "Name Value Name Value ..."
    paste0("HypoFrac_dir ", paste0(HypoFrac_dir, collapse = " ")),
    paste0("MetaFrac_dir ", paste0(MetaFrac_dir, collapse = " "))
  )

  writeLines(text = to_print)                                     # echo to the console
  writeLines(text = to_print, con = paste0(wd, "/input/general.config.txt"))  # read by Julia

  # Keep a copy of the config in the output folder for reproducibility
  if (!dir.exists("output")) dir.create("output")
  if (!dir.exists(paste0("output/", modelrun))) dir.create(paste0("output/", modelrun))
  writeLines(text = to_print, con = paste0(wd, "/output/", modelrun, "/general.config.txt"))

  # ---- 6.4 Run the model ---------------------------------------------------------------------------
  # Returns for every lake x species: daily biomass, number of individuals, individual weight,
  # height (last simulated year, all depths) plus the grazing/uprooting losses ("consumed").
  print("start model")
  start_time <- Sys.time()

  if (setting == "parallel") {
    model2 <- julia_eval("CHARISMA_biomass_N_weight_hight_env_parallel_name()")
  } else if (setting == "local") {
    model2 <- julia_eval("CHARISMA_biomass_N_weight_hight_env()")
  }

  saveRDS(model2, file = file.path(wd, "output", modelrun, "model.rds"))
  cat(sprintf("model run %s: %s\n", modelrun,
              fmt_time(as.numeric(Sys.time() - start_time, units = "secs"))))

  # ---- 6.5 Process and save the output -------------------------------------------------------------
  print("start saving modeloutput")
  start_time_s <- Sys.time()

  all_out <- process_modeloutput(model2, chunk_size, modelrun, scenario_name)
  all_res <- data.table::rbindlist(all_out[["res"]])   # biomass etc. per species/depth/day
  all_env <- data.table::rbindlist(all_out[["env"]])   # environment per lake/day

  saveRDS(all_res, file = file.path(wd, "output", modelrun, "all_res.rds"))
  rm(all_res)                                          # free memory
  saveRDS(all_env, file = file.path(wd, "output", modelrun, "all_env.rds"))
  rm(all_env)
  message("modeloutput saved")

  cat(sprintf("saving %s: %s\n", modelrun,
              fmt_time(as.numeric(Sys.time() - start_time_s, units = "secs"))))
  cat(sprintf("total time %s: %s\n", modelrun,
              fmt_time(as.numeric(Sys.time() - start_time, units = "secs"))))

  rm(model2); gc()                                     # free memory before the next scenario
}
# =====================================================================================================
# END
# =====================================================================================================