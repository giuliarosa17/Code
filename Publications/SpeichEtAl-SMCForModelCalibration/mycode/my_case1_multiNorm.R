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
# PART 1: Setup output folder, Multivariate Normal model, MCMC reference & grid
# ==============================================================================
out.dir <- "out_multiNorm/"
dir.create(out.dir, showWarnings = FALSE)

norm.setup <- createBayesianSetup(likelihood = testDensityMultiNormal,
                                  lower = c(-5, -5, -5), upper = c(5, 5, 5))

ref.sampler <- runMCMC(bayesianSetup = norm.setup, sampler = "DEzs",
                       settings = list(iterations = 100000, nrChains = 3))
ref.sample <- getSample(ref.sampler, start = floor(100000/3/2))

settings <- expand.grid(particles = c(50, 100, 1000),
                        ess.limit = c(0.5, 0.75, 0.9),
                        proposalScale = c(0.01, 0.1, 0.333, 0.5),
                        resamplingSteps = c(2, 5, 10, 20, 30))


# ==============================================================================
# PART 2: Run the full 180-configuration SMC grid (~5-15 minutes)
# ==============================================================================
out.file.full <- paste0(out.dir, "smc_out_multiNorm_full.txt")
cat(c("time", "sd.time", "distance", "sd.distance", "converged"),
    file = out.file.full, append = FALSE)

for(i in 1:nrow(settings)){
  smc.list <- list()
  smc.dist.vec <- time.vec <- vector("numeric", 5)
  
  for(j in 1:5){
    cur.time <- system.time(
      cur.smc <- smcSampler(bayesianSetup = norm.setup,
                            initialParticles = settings$particles[i],
                            ess.limit = settings$ess.limit[i],
                            proposalScale = settings$proposalScale[i],
                            mutate.method = "DE",
                            resamplingSteps = settings$resamplingSteps[i])
    )[3]
    time.vec[j] <- cur.time
    smc.dist.vec[j] <- getSampleDistance(ref.sample, getSample(cur.smc), type = "D")
    smc.list[[j]] <- coda::mcmc(cur.smc$particles)
  }
  
  gelman <- coda::gelman.diag(smc.list)
  converged <- (max(gelman$psrf) <= 1.05 & gelman$mpsrf <= 1.2)
  
  cat("\n", file = out.file.full, append = TRUE)
  cat(c(mean(time.vec), sd(time.vec), mean(smc.dist.vec), sd(smc.dist.vec), converged),
      file = out.file.full, append = TRUE)
  
  if(i %% 10 == 0){
    cat("Completed configuration", i, "of", nrow(settings), "\n")
  }
}

cat("\n", file = out.file.full, append = TRUE)


# ==============================================================================
# PART 3: Summarize results and compare to Section 3.1 of the paper
# ==============================================================================
res <- read.table(out.file.full, header = TRUE)
full_results <- cbind(settings, res)
conv <- subset(full_results, converged == 1)

cat("Converged configurations:", nrow(conv), "out of", nrow(full_results), "\n")
cat("Lowest D_S among converged runs:", min(conv$distance), "\n")
cat("Runtime range of converged runs (seconds):", range(conv$time), "\n")

head(conv[order(conv$distance), ], 5)


# ==============================================================================
# PART 4: Plot Runtime vs. Distance (D_S) for converged runs
# ==============================================================================
conv <- subset(case1_full_results, converged == 1)
p_fac <- as.factor(conv$particles)

plot(conv$time, conv$distance,
     xlab = "Runtime [s]",
     ylab = "Distance from reference (D_S)",
     main = "Case Study 1: Multivariate Normal (Converged SMC Runs)",
     pch = 19,
     col = p_fac)

legend("topright",
       legend = paste("N =", levels(p_fac)),
       col = seq_along(levels(p_fac)),
       pch = 19,
       title = "Particles")