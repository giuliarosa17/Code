# ==============================================================================
# PART 0: Load packages and apply the R 4.5 compatibility patch
# ==============================================================================
library(BayesianTools)
library(threePGN)

fn_code <- deparse(BayesianTools::smcSampler)
fn_code <- gsub('class\\(([^)]+)\\)\\s*==\\s*"([^"]+)"', 'inherits(\\1, "\\2")', fn_code)
fn_code <- gsub('class\\(([^)]+)\\)\\s*!=\\s*"([^"]+)"', '!inherits(\\1, "\\2")', fn_code)
smcSampler <- eval(parse(text = fn_code))
environment(smcSampler) <- asNamespace("BayesianTools")


# ==============================================================================
# PART 1: Generate synthetic 3-PGN forest data and fast MCMC reference
# ==============================================================================
out.dir <- "out_threePGN/"
dir.create(out.dir, showWarnings = FALSE)

set.seed(123)
firstRun <- r3pgn(siteData = data_site[1:3, ], climate = data_climate,
                  parameters = data_param[, 2], outputs = c(1:5, 10:12, 26:27))

ref.ba  <- firstRun$output[, , 1][, 3] + rnorm(nrow(firstRun$output[, , 1]), sd = 1)
ref.gpp <- firstRun$output[, , 1][, 9] + rnorm(nrow(firstRun$output[, , 1]), sd = 1)

min.pars <- c(data_param$min, 0.2, 0.2)
max.pars <- c(data_param$max, 2, 2)

likelihood <- function(pars) {
  pgrun <- r3pgn(siteData = data_site[1:3, ], climate = data_climate,
                 parameters = pars[1:51], outputs = c(1:5, 10:12, 26:27))
  sim.ba  <- pgrun$output[, , 1][, 3]
  sim.gpp <- pgrun$output[, , 1][, 9]
  like <- sum(dnorm(ref.ba - sim.ba, sd = pars[52], log = TRUE)) +
    sum(dnorm(ref.gpp - sim.gpp, sd = pars[53], log = TRUE))
  return(like)
}

prior <- createUniformPrior(lower = min.pars, upper = max.pars)
pgSetup <- createBayesianSetup(likelihood = likelihood, prior = prior, parallel = FALSE)

cat("Running fast 30,000-iteration MCMC-DEzs reference for 3-PGN (~30 seconds)...\n")
ref_time <- system.time(
  reference <- runMCMC(bayesianSetup = pgSetup, sampler = "DEzs",
                       settings = list(iterations = 30000, nrChains = 3))
)[3]
cat("Reference MCMC finished in", round(ref_time, 2), "seconds.\n")

ref.sample <- getSample(reference, start = floor(30000 / 3 / 2))


# ==============================================================================
# PART 2: Run the scaled-down 8-configuration SMC subexperiment (~2-4 minutes)
# ==============================================================================
settings <- expand.grid(particles       = c(200, 500),
                        ess.limit       = c(0.5, 0.9),
                        proposalScale   = c(0.1),
                        resamplingSteps = c(2, 5))

settings$distance <- NA
settings$time     <- NA

set.seed(1)
for (i in 1:nrow(settings)) {
  cat("Running config", i, "of", nrow(settings),
      "| N =", settings$particles[i],
      "| a =", settings$ess.limit[i],
      "| gamma =", settings$proposalScale[i],
      "| S =", settings$resamplingSteps[i], "...\n")
  
  cur.time <- system.time(
    smc.3pg <- smcSampler(bayesianSetup    = pgSetup,
                          initialParticles = settings$particles[i],
                          ess.limit        = settings$ess.limit[i],
                          proposalScale    = settings$proposalScale[i],
                          mutate.method    = "DE",
                          resamplingSteps  = settings$resamplingSteps[i])
  )[3]
  
  settings$distance[i] <- getSampleDistance(ref.sample, getSample(smc.3pg), type = "D")
  settings$time[i]     <- cur.time
  
  cat("   -> Done in", round(cur.time, 2), "s | D_S =", round(settings$distance[i], 4), "\n")
}

# Save results immediately so you never have to re-run this
saveRDS(settings, file = paste0(out.dir, "case3_threePGN_sub_results.rds"))
write.csv(settings, file = paste0(out.dir, "case3_threePGN_sub_results.csv"), row.names = FALSE)


# ==============================================================================
# PART 3: Inspect the ranked table and plot Runtime vs. Distance (D_S)
# ==============================================================================
print(settings[order(settings$distance), ])

p_fac <- as.factor(settings$particles)

plot(settings$time, settings$distance,
     xlab = "Runtime [s]",
     ylab = "Distance from reference (D_S)",
     main = "Case Study 3: 3-PGN Subexperiment (8 SMC Configs)",
     pch = 19,
     col = p_fac)

legend("topright",
       legend = paste("N =", levels(p_fac)),
       col = seq_along(levels(p_fac)),
       pch = 19,
       title = "Particles")