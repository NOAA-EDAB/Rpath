# Build and balance a minimal toy ecosystem
groups <- c("Phyto", "Zoo", "Fish", "Detritus", "Fleet")
types  <- c(1, 0, 0, 2, 3)
params <- create.rpath.params(group = groups, type = types)

params$model$Biomass  <- c(10, 5, 2, 100, NA)
params$model$PB       <- c(100, 15, 1.5, NA, NA)
params$model$QB       <- c(NA, 45, 5, NA, NA)
params$model$BioAcc   <- c(0, 0, 0, 0, NA)
params$model$Unassim  <- c(0, 0.2, 0.2, 0, NA)
params$model$Detritus <- c(1, 1, 1, 1, 1)
params$model$Fleet    <- c(0, 0, 0.5, 0, NA)

params$diet$Zoo  <- c(0.8, 0, 0, 0.2, 0)
params$diet$Fish <- c(0, 1, 0, 0, 0)

eco   <- rpath(params, eco.name = "Toy Ecosystem")
scene <- rsim.scenario(eco, params, years = 1:5)

# Toy biomass and catch observation data
bio_dat <- data.frame(
  Group  = c("Fish", "Fish", "Fish", "Zoo", "Zoo"),
  Year   = c(1, 2, 3, 1, 2),
  Value  = c(2.1, 1.9, 2.0, 5.2, 4.8),
  Stdev  = c(0.2, 0.2, 0.2, 0.5, 0.5),
  Scale  = c(1, 1, 1, 1, 1),
  Source = c("Trawl", "Trawl", "Trawl", "Plankton", "Plankton"),
  Type   = c("index", "index", "index", "index", "index")
)

catch_dat <- data.frame(
  Group = c("Fish", "Fish", "Fish"),
  Year  = c(1, 2, 3),
  Value = c(0.5, 0.48, 0.52),
  Stdev = c(0.05, 0.05, 0.05),
  Scale = c(1, 1, 1)
)

scene <- read.fitting.biomass(scene, bio_dat)
scene <- read.fitting.catch(scene, catch_dat)