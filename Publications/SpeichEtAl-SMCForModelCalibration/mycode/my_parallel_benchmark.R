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
# PART 1: Generate synthetic 3-PGN forest data
# ==============================================================================
out.dir <- "out_parallel/"
dir.create(out.dir, showWarnings = FALSE)

set.seed(123)
true_run <- r3pgn(siteData = data_site[1:3, ], climate = data_climate,
                  parameters = data_param$mode, outputs = c(1:5, 10:12, 26:27))

ref.ba  <- true_run$output[, , 1][, 3] + rnorm(length(true_run$output[, , 1][, 3]), mean = 0, sd = 1)
ref.gpp <- true_run$output[, , 1][, 9] + rnorm(length(true_run$output[, , 1][, 9]), mean = 0, sd = 1)

min.pars <- c(data_param$min, 0.2, 0.2)
max.pars <- c(data_param$max, 2, 2)
prior <- createUniformPrior(lower = min.pars, upper = max.pars)


# ==============================================================================
# PART 2: Run the scaled-down parallelization benchmark (~3 to 5 minutes)
# ==============================================================================
cores_to_test <- c(1, 2, 4, 8, 16)
sleeps_ms     <- c(0, 20, 50)

results_grid <- expand.grid(cores = cores_to_test, sleep_ms = sleeps_ms)
results_grid$runtime_sec <- NA

for (idx in 1:nrow(results_grid)) {
  n_cores <- results_grid$cores[idx]
  sleep_s <- results_grid$sleep_ms[idx] / 1000
  
  cat("Running sleep =", results_grid$sleep_ms[idx], "ms on", n_cores, "core(s)...\n")
  
  lik_fn <- function(pars) {
    library(threePGN)
    pgrun <- r3pgn(siteData = data_site[1:3, ], climate = data_climate,
                   parameters = pars[1:51], outputs = c(1:5, 10:12, 26:27))
    sim.ba  <- pgrun$output[, , 1][, 3]
    sim.gpp <- pgrun$output[, , 1][, 9]
    like <- sum(dnorm(ref.ba - sim.ba, sd = pars[52], log = TRUE)) +
      sum(dnorm(ref.gpp - sim.gpp, sd = pars[53], log = TRUE))
    if (sleep_s > 0) Sys.sleep(sleep_s)
    return(like)
  }
  
  if (n_cores == 1) {
    pgSetup <- createBayesianSetup(likelihood = lik_fn, prior = prior, parallel = FALSE)
  } else {
    pgSetup <- createBayesianSetup(
      likelihood = lik_fn, prior = prior, parallel = n_cores,
      parallelOptions = list(variables = list("ref.ba", "ref.gpp", "sleep_s"))
    )
  }
  
  set.seed(1)
  elapsed <- system.time(
    smc <- smcSampler(bayesianSetup    = pgSetup,
                      initialParticles = 100,
                      ess.limit        = 0.5,
                      mutate.method    = "DE",
                      proposalScale    = 0.1,
                      resamplingSteps  = 2,
                      lastMutateSteps  = 2)
  )[3]
  
  results_grid$runtime_sec[idx] <- elapsed
  cat("   -> Finished in", round(elapsed, 2), "seconds.\n")
  
  if (n_cores > 1) stopParallel(pgSetup)
}

# Save results immediately so you never have to re-run this
saveRDS(results_grid, file = paste0(out.dir, "parallel_scaling_results.rds"))
write.csv(results_grid, file = paste0(out.dir, "parallel_scaling_results.csv"), row.names = FALSE)
print(results_grid)


#Image generation, run after 
res <- readRDS("out_parallel/parallel_scaling_results.rds")

par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1.5))

for (s in c(0, 20, 50)) {
  sub_df <- res[res$sleep_ms == s, ]
  
  # Fit log10-log10 linear model
  fit <- lm(log10(runtime_sec) ~ log10(cores), data = sub_df)
  slope <- coef(fit)[2]
  
  plot(sub_df$cores, sub_df$runtime_sec,
       log = "xy",
       pch = 19, col = "steelblue4", cex = 1.3,
       xlab = "Number of CPU Cores",
       ylab = "Runtime [s]",
       main = paste0("3-PGN (Sleep = ", s, " ms)\nSlope = ", round(slope, 2)),
       xaxt = "n")
  axis(1, at = sub_df$cores, labels = sub_df$cores)
  
  # Ideal -1.0 scaling reference line (dashed gray)
  ideal_y <- sub_df$runtime_sec[sub_df$cores == 1] / sub_df$cores
  lines(sub_df$cores, ideal_y, lty = 2, col = "gray50", lwd = 1.5)
  
  # Fitted scaling line (solid red)
  lines(sub_df$cores, 10^predict(fit), col = "firebrick", lwd = 2)
  
  legend("topright",
         legend = c("Observed", "Fitted slope", "Ideal (-1.0)"),
         col = c("steelblue4", "firebrick", "gray50"),
         pch = c(19, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 2, 1.5),
         bty = "n", cex = 0.85)
}

par(mfrow = c(1, 1))