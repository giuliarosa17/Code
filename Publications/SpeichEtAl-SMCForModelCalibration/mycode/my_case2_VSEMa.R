# ==============================================================================
# PART 0: Load BayesianTools and apply the R 4.5 compatibility patch
# ==============================================================================
library(BayesianTools)

fn_code <- deparse(BayesianTools::smcSampler)
fn_code <- gsub('class\\(([^)]+)\\)\\s*==\\s*"([^"]+)"', 'inherits(\\1, "\\2")', fn_code)
fn_code <- gsub('class\\(([^)]+)\\)\\s*!=\\s*"([^"]+)"', '!inherits(\\1, "\\2")', fn_code)
smcSampler <- eval(parse(text = fn_code))
environment(smcSampler) <- asNamespace("BayesianTools")


# ==============================================================================
# PART 1: Set up VSEMa ecosystem model, synthetic data, and fast MCMC reference
# ==============================================================================
out.dir <- "out_VSEMa/"
dir.create(out.dir, showWarnings = FALSE)

set.seed(123)
PAR <- VSEMcreatePAR(1:1000)

refPars <- VSEMgetDefaults()
refPars[12, ] <- c(2, 0.1, 4)
rownames(refPars)[12] <- "error-sd"

referenceData <- VSEM(refPars$best[1:11], PAR)
referenceData[, 1] <- 1000 * referenceData[, 1]
obs <- referenceData + rnorm(length(referenceData), sd = refPars$best[12])

parSel <- c(1:6, 12)

likelihood <- function(par, sum = TRUE) {
  x <- refPars$best
  x[parSel] <- par
  predicted <- VSEM(x[1:11], PAR)
  predicted[, 1] <- 1000 * predicted[, 1]
  diff <- c(predicted[, 1:4] - obs[, 1:4])
  llValues <- dnorm(diff, sd = x[12], log = TRUE)
  if (sum == FALSE) return(llValues) else return(sum(llValues))
}

prior <- createUniformPrior(lower = refPars$lower[parSel],
                            upper = refPars$upper[parSel],
                            best  = refPars$best[parSel])

bayesianSetup <- createBayesianSetup(likelihood, prior,
                                     names = rownames(refPars)[parSel],
                                     parallel = FALSE)

cat("Running fast 30,000-iteration MCMC-DEzs reference (~15 seconds)...\n")
ref_time <- system.time(
  reference <- runMCMC(bayesianSetup = bayesianSetup, sampler = "DEzs",
                       settings = list(iterations = 30000, nrChains = 3))
)[3]
cat("Reference MCMC finished in", round(ref_time, 2), "seconds.\n")

ref.sample <- getSample(reference, start = floor(30000 / 3 / 2))


# ==============================================================================
# PART 2: Run the scaled-down 16-configuration SMC subexperiment (~2-4 minutes)
# ==============================================================================
settings <- expand.grid(particles       = c(500, 2000),
                        ess.limit       = c(0.5, 0.9),
                        proposalScale   = c(0.1, 0.5),
                        resamplingSteps = c(2, 10))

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
    smc.VSEMa <- smcSampler(bayesianSetup    = bayesianSetup,
                            initialParticles = settings$particles[i],
                            ess.limit        = settings$ess.limit[i],
                            proposalScale    = settings$proposalScale[i],
                            mutate.method    = "DE",
                            resamplingSteps  = settings$resamplingSteps[i])
  )[3]
  
  settings$distance[i] <- getSampleDistance(ref.sample, getSample(smc.VSEMa), type = "D")
  settings$time[i]     <- cur.time
  
  cat("   -> Done in", round(cur.time, 2), "s | D_S =", round(settings$distance[i], 4), "\n")
}

# Save results immediately so you never have to re-run this
saveRDS(settings, file = paste0(out.dir, "case2_VSEMa_sub_results.rds"))
write.csv(settings, file = paste0(out.dir, "case2_VSEMa_sub_results.csv"), row.names = FALSE)


# ==============================================================================
# PART 3: Inspect the best configurations and plot Runtime vs. Distance (D_S)
# ==============================================================================
print(settings[order(settings$distance), ])

p_fac <- as.factor(settings$particles)

plot(settings$time, settings$distance,
     xlab = "Runtime [s]",
     ylab = "Distance from reference (D_S)",
     main = "Case Study 2: VSEMa Subexperiment (16 SMC Configs)",
     pch = 19,
     col = p_fac)

legend("topright",
       legend = paste("N =", levels(p_fac)),
       col = seq_along(levels(p_fac)),
       pch = 19,
       title = "Particles")
