###################Started by Mao####################
###################Noc 27,2026######################

#house keeping
rm(list = ls())
options(stringsAsFactors = FALSE)

#loading packages
library("prism")
library("terra")

#setting working directory
prism_set_dl_dir("C:/PhD/Project/PhD_thesis/seeingTrees/data/climate/prism")

#download prism data using the package command, default resolution is 4km, so we need to define the resolution to be 800m here.
#Info on how to use this package can be fou     nd here: https://docs.ropensci.org/prism/articles/prism.html#prism-data-and-parameters
get_prism_monthlys(type = "vpdmax", year = 1900:2024, mon = 1:12, keepZip = FALSE, resolution = "800m")
                      
   # get the file paths for the downloaded monthly rasters
files <- pd_to_file(prism_archive_subset("vpdmax", "monthly", years = 1900:2024, mon = 1:12, resolution = "800m"))

r <- rast(files)   # one layer per month

# get the coordinates for all the sites
sites <- data.frame(
  site = c("TO04", "AG05", "AV06", "AM16", "AE10", "PARA", "TA01", "AO03", "AB08", "SUNR", "AR07", "AX15", "TB13"),
  lon  = c(-121.8883492, -121.8043788, -121.7842335, -121.757518, -121.7432644, -121.7323181, -121.5580695, -121.5481655, -121.5372401, -121.6550646, -121.7479238, -121.8246074, -121.8480313),
  lat  = c(46.7404328, 46.7473436, 46.77629794, 46.7686046, 46.76820597, 46.77645454, 46.74125599, 46.82679491, 46.92012097, 46.92860325, 46.77625738, 46.75028896, 46.74041198)
)

# PRISM is in NAD83 (EPSG:4269); match the CRS of the raster (AI generated code)
pts <- vect(sites, geom = c("lon", "lat"), crs = "EPSG:4326")
pts <- project(pts, crs(r))

# one row per site, one column per month
vals <- extract(r, pts)           

vals <- extract(r, pts)[, -1]
vals <- as.matrix(vals)

out <- data.frame(
  site  = rep(sites$site, times = ncol(vals)),
  layer = rep(names(r), each = nrow(vals)),
  vpdmax = as.vector(vals)
)

# take the last 6 digits for extracting year and month
ym <- sub(".*_(\\d{6})$", "\\1", out$layer)

# date formatting
out$date  <- as.Date(paste0(ym, "01"), format = "%Y%m%d")
out$year  <- as.integer(format(out$date, "%Y"))
out$month <- as.integer(format(out$date, "%m"))

# get rid of columns we don't need in the final output
out$layer <- NULL
out$date <- NULL
rownames(out) <- NULL

write.csv(out, "C:/PhD/Project/PhD_thesis/seeingTrees/data/climate/prism/prismvpdMax19002024.csv", row.names = FALSE)

# delete all the data folders
dl_dir <- prism_get_dl_dir()
prism_dirs <- list.dirs(dl_dir, recursive = FALSE, full.names = TRUE)
prism_dirs <- prism_dirs[grepl("^prism_", basename(prism_dirs))]

unlink(prism_dirs, recursive = TRUE)
