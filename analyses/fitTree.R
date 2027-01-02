###################Started by Mao####################
###################Oct 18,2026######################

rm(list = ls())
options(stringsAsFactors = FALSE)
options(mc.cores = parallel::detectCores())

library("dplR")
library("dplyr")
library("ggplot2")
library("rstan")
setwd("C:/PhD/Project/PhD_thesis/seeingTrees/analyses")
util <- new.env()
source("mcmc_analysis_tools_rstan.R", local=util)
source("mcmc_visualization_tools.R", local=util)

# Read in the WLDAS climate data
#wldas <- readRDS("C:/PhD/Project/PhD_thesis/seeingTrees/data/climate/wldas_climpredictors_updated.rds")

# Read in the climateNA climate data
#climateNA <- read.csv("C:/PhD/Project/PhD_thesis/seeingTrees/data/climate/climateNA/climateNAMORAStands.csv")

# Read in the prism climate data
prism <- read.csv("C:/PhD/Project/PhD_thesis/seeingTrees/data/climate/prism/prismClimate19002024.csv")

# specify summer months
summer <- subset(prism, month %in% c(6, 7, 8))
# calculate GDD5
## get data for each row of data
prism$date <- as.Date(paste(prism$year, prism$month, "01", sep = "-"))

## consider the leap year
prism$days <- as.numeric(as.Date(format(prism$date + 32, "%Y-%m-01")) - prism$date)

## calculate GDD for each month
prism$GDD5_month <- pmax(prism$tmean - 5, 0) * prism$days

GDD5 <- aggregate(
  GDD5_month ~ site + year,
  data = prism,
  FUN = sum,
  na.rm = TRUE
)

names(GDD5)[1] <- "stand_id"
names(GDD5)[3] <- "GDD5"
# calculate mean summer vpd
summer_vpdmax <- aggregate(
  vpdmax ~ site + year,
  data = summer,
  FUN = mean,
  na.rm = TRUE
)
names(summer_vpdmax)[1] <- "stand_id"
names(summer_vpdmax)[3] <- "summer_vpd"
# specify winter months
winter <- subset(prism, month %in% c(9, 10, 11, 12, 1, 2, 3, 4, 5))
# calculate whole winter precipitation
winter_ppt <- aggregate(
  ppt ~ site + year,
  data = winter,
  FUN = sum,
  na.rm = TRUE
)
names(winter_ppt)[1] <- "stand_id"
names(winter_ppt)[3] <- "winter_ppt"

prism_season <- merge(merge(
  GDD5,
  winter_ppt,
  by = c("stand_id", "year")), summer_vpdmax, by = c("stand_id", "year"))


# Read in the ring width data
AB08THSE <- read.rwl("C:/PhD/Project/PhD_thesis/seeingTrees/data/treeCores/AB08_TSHE_dated.rwl", format = "auto")

treeID <- sub("\\(.*\\)$", "", colnames(AB08THSE))

# Average across cores from the same tree
ring <- sapply(split(seq_along(treeID), treeID), function(i) {
  if (length(i) == 1) {
    AB08THSE[, i]
  } else {
    rowMeans(AB08THSE[, i, drop = FALSE], na.rm = TRUE)
  }
})

rownames(ring) <- rownames(AB08THSE)

# Run model with only one tree ----
oneTree <- data.frame(
  year  = as.numeric(rownames(ring)),
  width = ring[, "4195"]
)
plot(width~year, oneTree, pch=16, cex=0.25)
lines(width~year, oneTree)

# subset to years with climate data
all_years <- 1980:2023
oneTree_1980 <- oneTree[oneTree$year %in% all_years, ]

x <- oneTree_1980$year-1000
y <- oneTree_1980$width*10


## subset to AB08
wldas_AB08 <- wldas[wldas$plotname == "AB08",]
gdd_wldas <- wldas_AB08$gdd_ings/100


data <- list(
  N_obs = length(x),
  x_obs = x,
  y_obs = y,
  temp_obs = gdd_wldas,
  
  N_pred = length(x),
  x_pred = x)


modelhere <- stan_model('stan/gpTreeGrowth.stan')
fit <- sampling(modelhere, data = data, iter = 4000, warmup = 3000, chains = 4, cores = 4)

diagnostics <- util$extract_hmc_diagnostics(fit)
util$check_all_hmc_diagnostics(diagnostics)

samples <- util$extract_expectand_vals(fit)
base_samples <- util$filter_expectands(samples, c('rho', 'gamma', 'sigma'))
util$check_all_expectand_diagnostics(base_samples)

names <- paste0('y_pred[',1:data$N_pred,']')
util$plot_conn_pushforward_quantiles(samples, names, data$x_pred)
points(data$x_obs, data$y_obs, pch=16, cex=1, col="white")
points(data$x_obs, data$y_obs, pch=16, cex=0.5, col="black")

# Multiple trees ----
ring <- data.frame(
  year = rep(as.integer(rownames(ring)), times = ncol(ring)),
  tree = rep(colnames(ring), each = nrow(ring)),
  rw   = as.vector(as.matrix(ring))
)
ring <- ring[!is.na(ring$rw), ]

climateNA_AB08 <- climateNA[climateNA$stand_id == "AB08",]
climateNA_AB08$DD5 <- climateNA_AB08$DD5/1000

gdd_climateNA <- data.frame(year = as.integer(climateNA_AB08[["year"]]), temp = climateNA_AB08[["DD5"]])

n_before <- nrow(ring)
ring <- merge(ring, gdd_climateNA, by = "year")
ring <- ring[!is.na(ring$temp), ]
ring <- ring[order(ring$tree, ring$year), ]

tree_id <- unique(ring$tree)
n_tree <- as.integer(table(factor(ring$tree, levels = tree_id)))

end <- cumsum(n_tree)
start <- end - n_tree + 1

all_year_obs <- seq_len(max(n_tree))

stan_data <- list(
  N_tree = length(n_tree),
  N_obs = nrow(ring),
  N_all_year_obs = length(all_year_obs),
  temp_obs = ring$temp,
  start = as.integer(start),
  end = as.integer(end),
  N_obs_tree = as.integer(n_tree),
  all_year_obs = as.integer(all_year_obs),
  year_obs = as.numeric(ring$year),
  log_rw_obs = log(as.numeric(ring$rw))
)

modelhere <- stan_model('stan/gpTreeGrowthMulti.stan')
fit <- sampling(modelhere, data = stan_data, iter = 4000, warmup = 3000, chains = 4, cores = 4)

diagnostics <- util$extract_hmc_diagnostics(fit)
util$check_all_hmc_diagnostics(diagnostics)

samples <- util$extract_expectand_vals(fit)
base_samples <- util$filter_expectands(samples, c
                                       ('rho', 'gamma', 'sigma'))
util$check_all_expectand_diagnostics(base_samples)

names(samples)

names <- c(grep('alpha', names(samples), value = TRUE),
           grep('beta', names(samples), value = TRUE),
           grep('rho_long', names(samples), value = TRUE),
           grep('gamma_long', names(samples), value = TRUE),
           grep('rho_short', names(samples), value = TRUE),
           grep('gamma_short', names(samples), value = TRUE),
           grep('sigma', names(samples), value = TRUE))

print(fit, pars = names)

## Posterior predictive check ----
pdf("figures/climateNAAB08.pdf", width = 15, height = 15)
par(mfrow = c(2, 2), mar = c(4,4,1,1))

for (i in seq_len(stan_data$N_tree)) {
  idx <- stan_data$start[i]:stan_data$end[i]
  names_log <- paste0("log_rw_pred[", idx, "]")
  names_natural <- paste0("rw_pred[", idx, "]")
  
  for (k in seq_along(idx)){
    samples[[names_natural[k]]] <- exp(samples[[names_log[k]]])
  }
  util$plot_conn_pushforward_quantiles(samples, names_natural, stan_data$year_obs[idx],xlab = "Year", ylab = "Ring width", main = tree_id[i])
  
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 1,   col = "white")
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 0.5, col = "black")
}

dev.off()

## Posterior for the gp parameters ----
pdf("figures/climateNAAB08TsheParameters.pdf", width = 9, height = 3)
par(mfrow = c(1, 3), mar = c(4,4,1,1))

util$plot_expectand_pushforward(samples[["rho_long"]], 100,
                                display_name = "rho_long",
                                flim = c(0, 50))

util$plot_expectand_pushforward(samples[["gamma_long"]], 100,
                                display_name = "gamma_long",
                                flim = c(0, 1))
util$plot_expectand_pushforward(samples[["rho_short"]], 100,
                                display_name = "rho_short",
                                flim = c(0, 10))

util$plot_expectand_pushforward(samples[["gamma_short"]], 100,
                                display_name = "gamma_short",
                                flim = c(0, 1))

util$plot_expectand_pushforward(samples[["beta"]], 100,
                                display_name = "beta",
                                flim = c(-0.5, 0.5))


dev.off()


# Read in the ring width data from Ailene, prepare the data for site-specific slope ----
files <- c(AE10 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/AE10.Abam.rwl",
           PARA = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/PARA.Abam.rwl",
           AG05 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/AG05.Abam.rwl",
           TO04 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/TO04.Abam.rwl")

all_rings <- list()
for (s in names(files)) {
  rwl <- read.rwl(files[s], format = "auto") 
  treeID <- sub("[ab]$", "", colnames(rwl))
  ring <- sapply(split(seq_along(treeID), treeID), function(i) {
    if (length(i) == 1) {
      rwl[, i]
    } else {
      rowMeans(rwl[, i, drop = FALSE], na.rm = TRUE)
    }
  })
  rownames(ring) <- rownames(rwl)
  # Wide -> long: one row per tree-year
  long <- data.frame(
    stand_id = s,
    tree  = rep(paste(s, colnames(ring), sep = "_"), each = nrow(ring)), 
    year  = rep(as.integer(rownames(ring)), times = ncol(ring)),
    rw    = as.vector(ring)
  )
  all_rings[[s]] <- long[!is.na(long$rw), ]
}

rings <- do.call(rbind, all_rings)

rings$log_rw <- log(rings$rw)

# Add climate data

rings <- merge(rings, climateNA[, c("stand_id", "year", "DD5")], by = c("stand_id", "year"))
rings$DD5 <- rings$DD5/1000

rings <- rings[order(rings$stand_id, rings$tree, rings$year), ]

tree_ids <- unique(rings$tree)
n_tree   <- as.integer(table(factor(rings$tree, levels = tree_ids)))
end      <- cumsum(n_tree)
start    <- end - n_tree + 1

stand_levels <- unique(rings$stand_id)
stand_idx    <- match(rings$stand_id[match(tree_ids, rings$tree)], stand_levels)

stan_data <- list(
  N_tree = length(tree_ids),
  N_site = length(stand_levels),
  N_obs = nrow(rings),
  N_all_year_obs = max(n_tree),
  site_idx = as.integer(stand_idx),
  temp_obs = rings$DD5,
  start = as.integer(start),
  end = as.integer(end),
  N_obs_tree = as.integer(n_tree),
  all_year_obs = seq_len(max(n_tree)),
  year_obs = as.numeric(rings$year),
  log_rw_obs = rings$log_rw
)

modelhere <- stan_model('stan/gpTreeGrowthMulti.stan')
fit <- sampling(modelhere, data = stan_data, iter = 4000, warmup = 3000, chains = 4, cores = 4)

diagnostics <- util$extract_hmc_diagnostics(fit)

saveRDS(fit, file = 'C:/PhD/Project/PhD_thesis/seeingTrees/analyses/output/modelResults/fourSites2GPclimateNA.rds')

util$check_all_hmc_diagnostics(diagnostics)

samples <- util$extract_expectand_vals(fit)

base_samples <- util$filter_expectands(samples, c('rho_long', 'gamma_long', 'rho_short', 'gamma_short', 'alpha', 'sigma', 'beta', 'sigma'))
util$check_all_expectand_diagnostics(base_samples)

names(samples)

names <- c(grep('alpha', names(samples), value = TRUE),
           grep('beta_', names(samples), value = TRUE),
           grep('rho_long', names(samples), value = TRUE),
           grep('gamma_long', names(samples), value = TRUE),
           grep('rho_short', names(samples), value = TRUE),
           grep('gamma_short', names(samples), value = TRUE),
           grep('sigma', names(samples), value = TRUE))

print(fit, pars = names)

## Posterior predictive check ----
pdf("figures/climateNAAB08.pdf", width = 15, height = 15)
par(mfrow = c(2, 2), mar = c(4,4,1,1))

for (i in seq_len(stan_data$N_tree)) {
  idx <- stan_data$start[i]:stan_data$end[i]
  names_log <- paste0("log_rw_pred[", idx, "]")
  names_natural <- paste0("rw_pred[", idx, "]")
  
  for (k in seq_along(idx)){
    samples[[names_natural[k]]] <- exp(samples[[names_log[k]]])
  }
  util$plot_conn_pushforward_quantiles(samples, names_natural, stan_data$year_obs[idx],xlab = "Year", ylab = "Ring width", main = tree_id[i])
  
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 1,   col = "white")
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 0.5, col = "black")
}

dev.off()

## Posterior for the gp parameters ----
pdf("figures/climateNAAB08TsheParameters.pdf", width = 9, height = 3)
par(mfrow = c(1, 3), mar = c(4,4,1,1))

util$plot_expectand_pushforward(samples[["rho_long"]], 100,
                                display_name = "rho_long",
                                flim = c(0, 50))

util$plot_expectand_pushforward(samples[["gamma_long"]], 100,
                                display_name = "gamma_long",
                                flim = c(0, 1))
util$plot_expectand_pushforward(samples[["rho_short"]], 100,
                                display_name = "rho_short",
                                flim = c(0, 10))

util$plot_expectand_pushforward(samples[["gamma_short"]], 100,
                                display_name = "gamma_short",
                                flim = c(0, 1))

util$plot_expectand_pushforward(samples[["beta_site[1]"]], 100,
                                display_name = "beta_site[AE10]",
                                flim = c(-1, 1))

util$plot_expectand_pushforward(samples[["beta_site[2]"]], 100,
                                display_name = "beta_site[AG05]",
                                flim = c(-1, 1))

util$plot_expectand_pushforward(samples[["beta_site[3]"]], 100,
                                display_name = "beta_site[PARA]",
                                flim = c(-1, 1))

util$plot_expectand_pushforward(samples[["beta_site[4]"]], 100,
                                display_name = "beta_site[TO04]",
                                flim = c(-1, 1))


dev.off()

# Read in the ring width data from Ailene, prepare the data for universal climate slope ----

stan_data <- list(
  N_tree = length(tree_ids),
  N_obs = nrow(rings),
  N_all_year_obs = max(n_tree),

  start = as.integer(start),
  end = as.integer(end),
  N_obs_tree = as.integer(n_tree),
  all_year_obs = seq_len(max(n_tree)),
  year_obs = as.numeric(rings$year),
  log_rw_obs = rings$log_rw
)

modelhere <- stan_model('stan/gpTreeGrowthMulti.stan')
fit <- sampling(modelhere, data = stan_data, iter = 4000, warmup = 3000, chains = 4)
saveRDS(fit, file = 'output/modelResults/2gpMoreDataOneSlope.rds')
fit <- readRDS("output/modelResults/2gpMoreDataOneSlope.rds")
diagnostics <- util$extract_hmc_diagnostics(fit)
util$check_all_hmc_diagnostics(diagnostics)

samples <- util$extract_expectand_vals(fit)
base_samples <- util$filter_expectands(samples, c('rho', 'alpha','beta', 'beta_wp', 'beta_vpd',  'gamma', 'sigma'))
util$check_all_expectand_diagnostics(base_samples)

names(samples)

names <- c(grep('alpha', names(samples), value = TRUE),
           grep('beta', names(samples), value = TRUE),
           grep('rho_long', names(samples), value = TRUE),
           grep('gamma_long', names(samples), value = TRUE),
           grep('rho_short', names(samples), value = TRUE),
           grep('gamma_short', names(samples), value = TRUE),
           grep('sigma', names(samples), value = TRUE))

print(fit, pars = names)
pdf("figures/climateNAAbam4StandsOneSlope2Gp.pdf", width = 9, height = 3)
par(mfrow = c(1, 3), mar = c(4,4,1,1))
util$plot_expectand_pushforward(samples[["rho_long"]], 100,
                                display_name = "rho_long",
                                flim = c(0, 50))

util$plot_expectand_pushforward(samples[["gamma_long"]], 100,
                                display_name = "gamma_long",
                                flim = c(0, 1))
util$plot_expectand_pushforward(samples[["rho_short"]], 100,
                                display_name = "rho_short",
                                flim = c(0, 10))

util$plot_expectand_pushforward(samples[["gamma_short"]], 100,
                                display_name = "gamma_short",
                                flim = c(0, 1))

util$plot_expectand_pushforward(samples[["beta"]], 100,
                                display_name = "beta",
                                flim = c(-1, 1))
dev.off()

# We have to remove the GP part to get the pure climate effect
f_mean <- sapply(seq_len(stan_data$N_obs), function(n) mean(samples[[paste0("f[", n, "]")]]))
yclim_mean <- sapply(seq_len(stan_data$N_obs), function(n) mean(samples[[paste0("y_clim[", n, "]")]]))
gp_part <- f_mean - yclim_mean

# subtract gp part from the observed ring width
partial_log <- stan_data$log_rw_obs - gp_part
partial_rw  <- exp(partial_log)

# take draws from the model output and make mean, 10% and 90% intervals. Code copied from egret
alpha_draws <- as.vector(samples[["alpha"]])
beta_draws <- as.vector(samples[["beta"]])
gdd_all_seq <- seq(min(stan_data$temp_obs), max(stan_data$temp_obs), length.out = 50)

grand_draws <- outer(alpha_draws, rep(1, length(gdd_all_seq))) + outer(beta_draws, gdd_all_seq - 1)
grand_mu_draws <- exp(grand_draws)
grand_mu_mean <- colMeans(grand_mu_draws)
grand_mu_low <- apply(grand_mu_draws, 2, quantile, probs = 0.1)
grand_mu_high <- apply(grand_mu_draws, 2, quantile, probs = 0.9)

# color code by elevation, the higher the elevation of the site, the darker the color is
site_f <- factor(rings$stand_id, levels = c("TO04", "AG05", "AE10", "PARA"))
site_cols <- c("#A6E1F4", "#59C7EB","#00A9E0", "#008ECE")
pt_cols <- adjustcolor(site_cols[as.integer(site_f)], alpha.f = 0.4)

plot(stan_data$temp_obs, partial_rw, type = "n",
     xlab = "GDD5", ylab = "Ring width (mm)")
polygon(c(gdd_all_seq, rev(gdd_all_seq)), c(grand_mu_low, rev(grand_mu_high)),
        col = "grey80", border = NA)
points(stan_data$temp_obs, partial_rw, col = pt_cols, pch = 16, cex = 0.6)
lines(gdd_all_seq, grand_mu_mean, col = "black", lwd = 2)
legend("topright", legend = levels(site_f), col = site_cols, pch = 16, bty = "n")

# site-specific intercept, all climate data from prism ----

files <- c(AE10 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/AE10.Abam.rwl",
           PARA = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/PARA.Abam.rwl",
           AG05 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/AG05.Abam.rwl",
           TO04 = "C:/PhD/Project/PhD_thesis/seeingTrees/data/ailene/rwlFiles/TO04.Abam.rwl")

all_rings <- list()
for (s in names(files)) {
  rwl <- read.rwl(files[s], format = "auto") 
  treeID <- sub("[ab]$", "", colnames(rwl))
  ring <- sapply(split(seq_along(treeID), treeID), function(i) {
    if (length(i) == 1) {
      rwl[, i]
    } else {
      rowMeans(rwl[, i, drop = FALSE], na.rm = TRUE)
    }
  })
  rownames(ring) <- rownames(rwl)
  # Wide -> long: one row per tree-year
  long <- data.frame(
    stand_id = s,
    tree  = rep(paste(s, colnames(ring), sep = "_"), each = nrow(ring)), 
    year  = rep(as.integer(rownames(ring)), times = ncol(ring)),
    rw    = as.vector(ring)
  )
  all_rings[[s]] <- long[!is.na(long$rw), ]
}

rings <- do.call(rbind, all_rings)

rings$log_rw <- log(rings$rw)

# Add climate data

rings <- merge(rings, prism_season[, c("stand_id", "year", "GDD5", "winter_ppt", "summer_vpd")], by = c("stand_id", "year"))

rings <- rings[order(rings$stand_id, rings$tree, rings$year), ]

tree_ids <- unique(rings$tree)
n_tree   <- as.integer(table(factor(rings$tree, levels = tree_ids)))
end      <- cumsum(n_tree)
start    <- end - n_tree + 1

stand_levels <- unique(rings$stand_id)
stand_idx    <- match(rings$stand_id[match(tree_ids, rings$tree)], stand_levels)

stan_data <- list(
  N_tree = length(tree_ids),
  N_site = length(stand_levels),
  N_obs = nrow(rings),
  N_all_year_obs = max(n_tree),
  site_idx = as.integer(stand_idx),
  gdd_obs = rings$GDD5,
  wp_obs = rings$winter_ppt,
  vpd_obs = rings$summer_vpd,
  start = as.integer(start),
  end = as.integer(end),
  N_obs_tree = as.integer(n_tree),
  all_year_obs = seq_len(max(n_tree)),
  year_obs = as.numeric(rings$year),
  log_rw_obs = rings$log_rw
)
if(run_model){
modelhere <- stan_model('stan/gpTreeGrowthMulti.stan')
fit <- sampling(modelhere, data = stan_data, iter = 4000, warmup = 3000, chains = 4)

saveRDS(fit, file = 'C:/PhD/Project/PhD_thesis/seeingTrees/analyses/output/modelResults/fourSites2GPPrismFullNonCentered.rds')
}

diagnostics <- util$extract_hmc_diagnostics(fit)
util$check_all_hmc_diagnostics(diagnostics)

samples <- util$extract_expectand_vals(fit)
base_samples <- util$filter_expectands(samples, c('rho_long', 'alpha','beta_gdd', 'beta_wp', 'beta_vpd', 'gamma_long', 'sigma', 'rho_short', 'gamma_short', 'alpha_site[1]', 'alpha_site[2]', 'alpha_site[3]','alpha_site[4]'))
util$check_all_expectand_diagnostics(base_samples)

names(samples)

names <- c(grep('alpha', names(samples), value = TRUE),
           grep('beta_gdd', names(samples), value = TRUE),
           grep('beta_wp', names(samples), value = TRUE),
           grep('beta_vpd', names(samples), value = TRUE),
           grep('alpha_site[1]', names(samples), value = TRUE),
           grep('alpha_site[2]', names(samples), value = TRUE),
           grep('alpha_site[3]', names(samples), value = TRUE),
           grep('alpha_site[4]', names(samples), value = TRUE),
           grep('sigma_site', names(samples), value = TRUE),
           grep('rho_long', names(samples), value = TRUE),
           grep('gamma_long', names(samples), value = TRUE),
           grep('rho_short', names(samples), value = TRUE),
           grep('gamma_short', names(samples), value = TRUE),
           grep('sigma', names(samples), value = TRUE))

samples <- util$extract_expectand_vals(fit)
pdf("figures/pairsfourSites2GPPrismAllAlpha.pdf", width = 15, height = 15)
util$plot_div_pairs(c("sigma_site", "alpha"),
                    c("alpha_site[1]", "alpha_site[2]", "alpha_site[3]", "alpha_site[4]"),
                    samples, diagnostics)

dev.off()

# Check for funnel ship
x_names <- paste0("alpha_site[", 1:stan_data$N_site, "]")
util$plot_div_pairs(x_names, "sigma_site", samples, diagnostics,
                    transforms = list("sigma_site" = 1)) 

# Save some posteriors
pdf("figures/abam4StandsOneSlope2GpPrismAll.pdf", width = 9, height = 3)
par(mfrow = c(1, 3), mar = c(4,4,1,1))
util$plot_expectand_pushforward(samples[["rho_long"]], 100,
                                display_name = "rho_long",
                                flim = c(0, 50))

util$plot_expectand_pushforward(samples[["gamma_long"]], 100,
                                display_name = "gamma_long",
                                flim = c(0, 1))
util$plot_expectand_pushforward(samples[["rho_short"]], 100,
                                display_name = "rho_short",
                                flim = c(0, 10))

util$plot_expectand_pushforward(samples[["gamma_short"]], 100,
                                display_name = "gamma_short",
                                flim = c(0, 1))

util$plot_expectand_pushforward(samples[["beta_temp"]], 100,
                                display_name = "beta_temp",
                                flim = c(-0.5, 0.5))

util$plot_expectand_pushforward(samples[["beta_wp"]], 100,
                                display_name = "beta_wp",
                                flim = c(-0.5, 0.5))

util$plot_expectand_pushforward(samples[["beta_vpd"]], 100,
                                display_name = "beta_vpd",
                                flim = c(-0.5, 0.5))

util$plot_expectand_pushforward(samples[["alpha"]], 100,
                                display_name = "alpha",
                                flim = c(-1, 1))

dev.off()

## Posterior predictive check ----

for (s in seq_len(stan_data$N_site)) {
  par(mfrow = c(2, 2), mar = c(4,4,1,1))
  trees_in_stand <- which(stan_data$site_idx == s)
  
  pdf(paste0("figures/PPC_siteNonCentered_", stand_levels[s], ".pdf"),
      width = 8, height = 5)

for (i in trees_in_stand) {
  idx <- stan_data$start[i]:stan_data$end[i]
  
  names_log <- paste0("log_rw_pred[", idx, "]")
  names_natural <- paste0("rw_pred[", idx, "]")
  
  for (k in seq_along(idx)){
    samples[[names_natural[k]]] <- exp(samples[[names_log[k]]])
  }
  util$plot_conn_pushforward_quantiles(samples, names_natural, stan_data$year_obs[idx],xlab = "Year", ylab = "Ring width", main = paste("Site:", stand_levels[s], "Tree:", tree_ids[i]))
  
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 1,   col = "white")
  points(stan_data$year_obs[idx], exp(stan_data$log_rw_obs[idx]), pch = 16, cex = 0.5, col = "black")
}

dev.off()
}

