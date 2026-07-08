## ---------------------------
## Objective:
##    - Builds the study region and covariates (or loads cached versions)
##    - Loads species data
##    - Scales covariates
##    - Sets up species and covariate data for NIMBLE
##
## Input:
##    - code/model-specs.csv (model settings, selected by nums.do)
##    - data/00-data-summary-flexiSDM.csv (species data file summary)
##    - data/data-ready/ (species data files)
##    - data/covariate-labels.csv (covariate display labels)
##    - data/gbif-raw.csv (iNat records, for ORM covariate)
##    - data/USA/ (flowline, landcover, elevation source data)
##
## Output:
##    - outputs/<number>_<sp.code>_<model>/setup_<block.out>.RData (saves environment for import to fit model)
##    - outputs/<number>_<sp.code>_<model>/ (diagnostic maps and covariate plots)
##    - data/<number>_<sp.code>_<model>/region.rds, covariates.rds (cached region/covariate data)
##
## ---------------------------

# Use correct versions of SpFut packages
# remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-flexiSDM.git",
#                      ref = "1.1.0")
# remotes::install_github("rileymummah/SpFut.flexiSDM-dev",
#                         auth_token = Sys.getenv("GITHUB_PAT"))
# remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-covariates.git",
#                      ref = "1.0.2")
# remotes::install_git("https://code.usgs.gov/eastern-ecological-science-center/nearmi/SpFut-processGBIF.git",
#                      ref = "1.0.1")


# Load libraries ----
library(tidyverse)
library(sf)
library(nimble)
library(SpFut.flexiSDM)
library(SpFut.covariates)
library(SpFut.processGBIF)
library(rnaturalearth)


start1 <- Sys.time() 
print(paste0('Beginning 01-flexiSDM script at ', start1))




# EDIT THIS SECTION (this is overwritten when using the HPC) ----
nums.do <- 2
block <- "none"
# ---


# DO NOT EDIT BELOW HERE ----
args = commandArgs(trailingOnly = TRUE)

if (length(args) > 0) {
  
  # Number of model to run
  nums.do = as.numeric(args[1])
  
  # Assign a block to run if running locally
  block = as.numeric(args[2])
  
  if (block == 4) {
    block <- 'none'
  }  
} 



# Set up model variables ----
mods <- read.csv("code/model-specs.csv") %>% filter(number %in% nums.do)

tmp <- expand.grid(block.out = block, number = unique(mods$number))
mods <- full_join(mods, tmp, by = c("number"))



# Get variables for model from MVPv1.csv
number <- mods$number[1]
sp.code <- mods$sp.code[1]
model <- mods$model[1]


sp.auto <- mods$sp.auto[1]
coarse.grid <- mods$coarse.grid[1]
year.start <- mods$year.start[1]
year.end <- mods$year.end[1]
buffer <- mods$buffer[1]
filter.region <- mods$filter.region[1]
spat.thin <- mods$spat.thin[1]
coordunc <- mods$coordunc[1]
coordunc_na.rm <- mods$coordunc_na.rm[1]
block.folds <- mods$block.folds[1]
block.rows <- mods$block.rows[1]
block.cols <- mods$block.cols[1]
block.out <- mods$block.out[1]

if (block.out == "none") {
  blockname <- "full"
} else {blockname <- block.out}

zero_mean <- mods$zero_mean[1]
tau <- mods$tau[1]
min.visits.incl <- mods$min.visits.incl[1]


iter <- mods$iter[1]
thin <- mods$thin[1]
burnin <- floor(iter*0.75)
region.sub <- mods$region.sub[1]
lat.hi <- mods$lat.hi[1]
lat.lo <- mods$lat.lo[1]
lon.hi <- mods$lon.hi[1]
lon.lo <- mods$lon.lo[1]

project <- mods$project[1]
if (block.out != "none") {
  project <- 0
}

# Get covariates from MVPv1.csv
covs.PO <- unlist(str_split(mods$covs.PO[1], pattern = ", "))
covs.inat <- unlist(str_split(mods$covs.inat[1], pattern = ", "))
covs.lin <- unlist(str_split(mods$covs.lin[1], pattern = ", "))
covs.quad <- unlist(str_split(mods$covs.quad[1], pattern = ", "))
check.covs <- mods$check.covs[1]

Bprior <- mods$Bprior[1]
obsprior <- mods$obsprior[1]

covs.z <- c(covs.lin, covs.quad)
if ("" %in% covs.z) {
  covs.z <- covs.z[-which(covs.z == "")]  
}
if (NA %in% covs.z) {
  covs.z <- covs.z[-which(is.na(covs.z))]
}






# Ready to start processing ----
print(paste0("MODEL: ",number,"_",sp.code,"_",model))
print(paste0("BLOCK: ", block.out))
print(paste0("PROJECTIONS: ", project))
print(paste0("COVARIATES: ", paste0(c(covs.lin, covs.quad), collapse = ", ")))


# Make folders ----
out.dir <- paste0("outputs/", number, "_", sp.code, "_", model, "/")
if (dir.exists(out.dir) == F) {
  dir.create(out.dir, recursive = T)
}

data.dir <- paste0("data/", number, "_", sp.code, "_", model, "/")
if (dir.exists(data.dir) == F) {
  dir.create(data.dir, recursive = T)
}


# Make region ----

# CONUS boundary
usa <- rnaturalearth::ne_states(country = "United States of America") %>%
  select(name, geometry) %>%
  summarize(geometry = st_union(geometry)) %>%
  st_crop(c(ymin = 20, ymax = 50, xmin = -130, xmax = -60)) %>%
  st_transform(crs = 3857)

# Generating region requires files that are too big for github, just read it in
if (file.exists(paste0(data.dir, "region.rds"))) {
  region <- read_rds(file = paste0(data.dir, "region.rds"))
} else {
  # Load ranges
  range.path <- c(paste0("data/", sp.code, "/GAP/"),
                  paste0("data/", sp.code, "/IUCN/"))
  range.name <- c("GAP", "IUCN")
  rangelist <- get_range(range.path,
                         range.name,
                         crs = 4326)
  
  gridstart <- rangelist %>% 
    bind_rows() %>% summarize(geometry = st_union(geometry)) %>%
    st_transform(crs = 3857) %>% st_buffer(buffer)
  
  # set resolution
  if (sp.code == "DMAR") cellarea <- 10e6 # 10km2
  if (sp.code == "GPOR") cellarea <- 25e6 # 25km2
  cellsize <- 2 * sqrt(cellarea/((3*sqrt(3)/2))) * sqrt(3)/2
  grid <- st_make_grid(gridstart, cellsize = cellsize, square = F) %>% st_as_sf() %>% rename(geometry = x) %>% mutate(conus.grid.id = 1:nrow(.))
  
  # Region
  region <- make_region(rangelist,
                        buffer = buffer,
                        sub = region.sub,
                        boundary = usa,
                        grid = grid,
                        rm.clumps = T,
                        clump.size = 50, 
                        continuous = F)
  
  # identify cells that overlap multiple states
  statemap <- ne_states(country = c("Canada", "Mexico", "United States of America"),
                        returnclass = "sf")
  region$state_grid <- get_state_grid(region, statemap)
  
  xstate <- region$state_grid %>% 
    group_by(conus.grid.id) %>% 
    summarize(nstate = n()) %>% 
    filter(nstate > 1) %>% 
    pull(conus.grid.id)
  
  region$sp.grid <- region$sp.grid %>%
    mutate(nstate = case_when(conus.grid.id %in% xstate ~ "multi",
                              T ~ "single"))
  
  
  write_rds(region, file = paste0(data.dir, "region.rds"))
}

# Define coarse grid
if (coarse.grid == T) {
  spatRegion <- suppressWarnings(make_spatkey(region$sp.grid))
  
  # Print spatial grid
  if (block.out == 'none') {
    pl <- ggplot(spatRegion$spat.grid) + geom_sf() + theme_bw()
    ggsave(pl, file = paste0(out.dir, "2_inputmap-e_spatGrid.jpg"), height = 8, width = 10)
  }
} else {
  spatRegion <- NULL
}


# Set up cross validation blocks ----
spatblocks <- make_CV_blocks(region, rows = block.rows, cols = block.cols, k = block.folds)

# Set up training and test sets based on cross validation blocks
if (block.out == "none") {
  test.i <- c()
  train.i <- region$sp.grid$conus.grid.id
  
} else {
  block1 <- filter(spatblocks, folds == block.out)
  
  # find grid.ids for test block, everything else is train
  test.i <- st_intersection(region$sp.grid, block1) %>%
    pull(conus.grid.id) %>%
    unique()
  train.i <- filter(region$sp.grid, conus.grid.id %in% test.i == F) %>%
    pull(conus.grid.id)
  
}



# Make gridkey ----
gridkey <- make_gridkey(region, spatblocks, fold.out = block)



# Species data ----


# codeKey <- read.csv("data/model-specieslist.csv")
# common <- codeKey %>%
#   filter(DS.code == sp.code) %>%
#   pull(SSAR.common)
# sp.code.all <- codeKey %>%
#   filter(DS.code == sp.code) %>%
#   pull(all.codes)
# sciname <- codeKey %>%
#   filter(DS.code == sp.code) %>%
#   pull(SSAR.scientific)
# 
# gen <- stringr::word(sciname, 1)
# 
# if (gen %in% c("Acris", "Anaxyrus", "Aquarana", "Ascaphus", 
#                "Craugastor", "Dendrobates", "Dryophytes", "Eleutherodactylus",
#                "Gastrophryne", "Glandirana", "Hyla", "Hypopachus", "Incilius",
#                "Leptodactylus", "Lithobates", "Osteopilus",
#                "Pseudacris", "Rana", "Rhinella", "Rhinophrynus",
#                "Scaphiopus", "Smilisca", "Spea", "Xenopus")) spp.type <- "Frog/Toad"
# if (gen %in% c("Ambystoma", "Amphiuma", "Aneides", "Batrachoseps",
#                "Cryptobranchus", "Desmognathus", "Dicamptodon", 
#                "Ensatina", "Eurycea", "Gyrinophilus", "Hemidactylium",
#                "Hydromantes", "Necturus", "Notophthalmus",
#                "Phaeognathus", "Plethodon", "Pseudobranchus",
#                "Pseudotriton", "Rhyacotriton", "Siren", 
#                "Stereochilus", "Taricha", "Urspelerpes")) spp.type <- "Salamander"



# get all files that have data for that species
allfiles <- read.csv("data/00-data-summary-flexiSDM.csv") %>%
  rename(file.name = Data.Swamp.file.name,
         file.label = Name,
         covar.mean = Covar.mean,
         covar.sum = Covar.sum,
         data.type = Type.true,
         thin.res = Thin.res) %>%
  select(file.name, file.label, covar.mean, covar.sum, data.type, PO.extent, thin.res, GPOR, DMAR)


if (sp.code == "DMAR") {
  allfiles <- filter(allfiles, DMAR == 1)
  sp.code.all <- "DMAR"
  common <- "Northern shovelnose salamander"
}
if (sp.code == "GPOR") {
  allfiles <- filter(allfiles, GPOR == 1)
  sp.code.all <- "GPOR|GPORDA|GPORDU|GPORDR|GPORPO"
  common <- "Spring salamander"
  
}


species.data <- load_species_data(sp.code,
                                  sp.code.all,
                                  file.info = allfiles,
                                  file.path = "data/data-ready/",
                                  region = region, 
                                  filter.region = filter.region,
                                  year.start = year.start,
                                  year.end = year.end,
                                  coordunc = coordunc,
                                  coordunc_na.rm = coordunc_na.rm,
                                  spat.thin = spat.thin,
                                  keep.conus.grid.id = gridkey$conus.grid.id[which(gridkey$group == "train")])




### Plot species data ----
if (block == "none") {
  title <- ", full model"
} else {
  title <- paste0(", excluding block ", block)
}

pl <- map_species_data(region = region,
                       species.data = species.data,
                       year.start = year.start,
                       year.end = year.end,
                       plot = "samples",
                       plot.region = T,
                       details = T,
                       title = paste0(common, " (", sp.code, ")", title))
ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-b_data-", blockname, "-details.jpg"), height = 8, width = 10)

pl <- map_species_data(region = region,
                       species.data = species.data,
                       year.start = year.start,
                       year.end = year.end,
                       plot = "samples",
                       plot.region = T,
                       details = F,
                       title = paste0(common, " (", sp.code, ")", title))
ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-a_data-", blockname, ".jpg"), height = 8, width = 10)


if (block.out != "none") {
  
  pl <- map_species_data(region = region,
                         species.data = species.data,
                         year.start = year.start,
                         year.end = year.end,
                         plot = "samples",
                         blocks = spatblocks[which(spatblocks$folds == block),],
                         plot.region = T,
                         details = T,
                         title = paste0(common, " (", sp.code, ")", title))
  ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-d_blocks-", blockname, "-details.jpg"), height = 8, width = 10)
  
  pl <- map_species_data(region = region,
                         species.data = species.data,
                         year.start = year.start,
                         year.end = year.end,
                         plot = "samples",
                         blocks = spatblocks[which(spatblocks$folds == block),],
                         plot.region = T,
                         details = F, 
                         title = paste0(common, " (", sp.code, ")", title))
  ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-c_blocks-", blockname, ".jpg"), height = 8, width = 10)
  
  
} else {
  pl <- map_species_data(region = region,
                         species.data = species.data,
                         year.start = year.start,
                         year.end = year.end,
                         plot = "samples",
                         blocks = spatblocks,
                         plot.region = T,
                         details = T,
                         title = paste0(common, " (", sp.code, ")", title))
  ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-d_blocks-", blockname, "-details.jpg"), height = 8, width = 10)
  
  pl <- map_species_data(region = region,
                         species.data = species.data,
                         year.start = year.start,
                         year.end = year.end,
                         plot = "samples",
                         blocks = spatblocks,
                         plot.region = T,
                         details = F,
                         title = paste0(common, " (", sp.code, ")", title))
  ggsave(pl$plot, file = paste0(out.dir, "2_inputmap-c_blocks-", blockname, ".jpg"), height = 8, width = 10)
  
}





# Covariate data ----

# salamander genera to use for ORM
genera <- c("Ambystoma", "Amphiuma", "Aneides", "Batrachoseps",
            "Cryptobranchus", "Desmognathus", "Dicamptodon", 
            "Ensatina", "Eurycea", "Gyrinophilus", "Hemidactylium",
            "Hydromantes", "Necturus", "Notophthalmus",
            "Phaeognathus", "Plethodon", "Pseudobranchus",
            "Pseudotriton", "Rhyacotriton", "Siren", 
            "Stereochilus", "Taricha", "Urspelerpes")

if (sp.code == "DMAR") {
  
  if (file.exists(paste0(data.dir, "covariates.rds"))) {
    covar <- read_rds(paste0(data.dir, "covariates.rds"))
  } else {
    
    # Note that flowlines, landcover, and elevation data must be downloaded before running 
    # get_flowlines(), get_landcover(), and get_elevation(). See documentation for details.
    stream <- get_flowlines(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    landcover <- get_landcover(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    tri <- get_elevation(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    
    climate <- get_climate(locs = region$sp.grid, id.label = "conus.grid.id")
    soil <- get_soil(locs = region$sp.grid, id.label = "conus.grid.id") %>%
      rename(silt = `silt_0-5cm`)
    traveltime <- get_traveltime(locs = region$sp.grid, id.label = "conus.grid.id")
    footprint <- get_footprint(locs = region$sp.grid, id.label = "conus.grid.id")
    density <- get_population(locs = region$sp.grid, id.label = "conus.grid.id", path = tempdir(), year = 2010, res = 0.5, method = "fast")
    
    # Get ORM for iNat data
    gbif <- read.delim("data/gbif-raw.csv",
                       sep = "\t", quote = "", na.strings = "")
    dat <- list(dat = gbif,
                citation = NULL)
    
    
    dat1 <- dat$dat %>%
      mutate(include = case_when(coordinateUncertaintyInMeters < 25000 | 
                                   species == "Desmognathus marmoratus" ~ 1,
                                 T ~ 0)) %>%
      filter(genus %in% genera,
             include == 1,
             is.na(coordinateUncertaintyInMeters) == F,
             datasetKey == "50c9509d-22c7-4a22-a47d-8c48425ef4a7") # this is more accurate than institutionCode == "iNaturalist"
    dat.grid <- clean_gbif(dat1) %>%
      st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) %>%
      st_transform(crs = st_crs(region$sp.grid)) %>%
      st_intersection(region$sp.grid) %>%
      st_drop_geometry() %>%
      group_by(conus.grid.id) %>%
      summarize(ORM = n())
    
    
    # Combine
    covar <- stream %>%
      # full_join(landcover, by = "conus.grid.id") %>%
      full_join(climate, by = "conus.grid.id") %>%
      full_join(tri, by = "conus.grid.id") %>%
      full_join(soil, by = "conus.grid.id") %>%
      full_join(traveltime, by = "conus.grid.id") %>%
      full_join(dat.grid, by = "conus.grid.id") %>%
      full_join(density, by = "conus.grid.id") %>%
      full_join(footprint, by = "conus.grid.id") %>%
      select(conus.grid.id, streamLength.km, prec, silt, elevation, footprint, traveltime, ORM, density)
    # select(conus.grid.id, streamLength.km, prec, footprint, forest, traveltime, ORM, silt, elevation)
    covar$ORM[which(is.na(covar$ORM))] <- 0
    
    
    
    covar <- covar[order(match(covar$conus.grid.id, region$sp.grid$conus.grid.id)),]
    write_rds(covar, file = paste0(data.dir, "covariates.rds"))
    
    
  }
}


if (sp.code == "GPOR") {
  
  if (file.exists(paste0(data.dir, "covariates.rds"))) {
    covar <- read_rds(paste0(data.dir, "covariates.rds"))
  } else {
    
    # Note that flowlines, landcover, and elevation data must be downloaded before running 
    # get_flowlines(), get_landcover(), and get_elevation(). See documentation for details.
    tri <- get_elevation(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    stream <- get_flowlines(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    landcover <- get_landcover(locs = region$sp.grid, path = "data/USA/", id.label = "conus.grid.id")
    
    climate <- get_climate(locs = region$sp.grid, id.label = "conus.grid.id")
    traveltime <- get_traveltime(locs = region$sp.grid, id.label = "conus.grid.id")
    
    
    # Get ORM for iNat data
    gbif <- read.delim("data/gbif-raw.csv",
                       sep = "\t", quote = "", na.strings = "")
    dat <- list(dat = gbif,
                citation = NULL)
    
    
    
    dat1 <- dat$dat %>%
      mutate(include = case_when(coordinateUncertaintyInMeters < 25000 | 
                                   species == "Desmognathus marmoratus" ~ 1,
                                 T ~ 0)) %>%
      filter(genus %in% genera,
             include == 1,
             is.na(coordinateUncertaintyInMeters) == F,
             datasetKey == "50c9509d-22c7-4a22-a47d-8c48425ef4a7") # this is more accurate than institutionCode == "iNaturalist"
    dat.grid <- clean_gbif(dat1) %>%
      st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) %>%
      st_transform(crs = st_crs(region$sp.grid)) %>%
      st_intersection(region$sp.grid) %>%
      st_drop_geometry() %>%
      group_by(conus.grid.id) %>%
      summarize(ORM = n())
    
    
    # Combine
    covar <- full_join(tri, stream, by = "conus.grid.id") %>%
      full_join(landcover, by = "conus.grid.id") %>%
      full_join(climate, by = "conus.grid.id") %>%
      full_join(traveltime, by = "conus.grid.id") %>%
      full_join(dat.grid, by = "conus.grid.id") %>%
      select(conus.grid.id, streamLength.km, prec, forest, elevation, traveltime, ORM)
    covar$ORM[which(is.na(covar$ORM))] <- 0
    
    
    
    covar <- covar[order(match(covar$conus.grid.id, region$sp.grid$conus.grid.id)),]
    write_rds(covar, file = paste0(data.dir, "covariates.rds"))
    
    
  }
}


# remove cells that are missing covariate data
covs.all <- c(covs.z, covs.PO)
if ("iNaturalist" %in% names(species.data$obs)) covs.all <- c(covs.all, covs.inat)
rm <- which(complete.cases(covar[,covs.all]) == F)
if (length(rm) > 0) {
  cat(paste0("\nRemoving ", length(rm), " grid cells with missing covariates\n"))
  covar <- covar[-rm,]
  region$sp.grid <- region$sp.grid[-rm,]
  
  # fix gridkey
  gridkey <- gridkey[-rm,]
  gridkey$grid.id <- 1:nrow(gridkey)
  
} else {
  cat("\nNo missing covariates found. All grid cells retained.\n")
}


### Fix up region ----
# Now make sure there are no small islands leftover after removing some cells
grid.use <- region$sp.grid


# group neighboring cells
grid1 <- grid.use %>%
  summarize(geometry = st_union(geometry, by_feature = F)) %>%
  st_cast("POLYGON") %>%
  # Changed from 1:nrow() to 1:n()
  mutate(group.id = 1:n())

# see how many cells are in each group
suppressWarnings(tmp <- st_intersection(grid.use, grid1))
tmp <- tmp %>%
  mutate(type = sf::st_geometry_type(.data$geometry)) %>%
  filter(.data$type == "POLYGON") %>%
  group_by(.data$group.id) %>%
  summarize(n = n())
rm.group <- filter(tmp, n < 10)

# # remove cells in group of < 20 (area < 500000000)
# mutate(area = as.numeric(st_area(.data$geometry))) %>%
# filter(.data$area >= cell.size * clump.size)
suppressWarnings(gridd <- st_intersection(grid.use, grid1) %>% ungroup())
gridd <- gridd %>%
  mutate(type = sf::st_geometry_type(.data$geometry)) %>%
  filter(.data$type == "POLYGON",
         !.data$group.id %in% rm.group$group.id)
cat("Removing clumps of cells...\n")



# find which cells have <= 1 neighbor and remove
tmp <- st_touches(gridd)
tmp1 <- unlist(lapply(tmp, length))
orphans <- which(tmp1 <= 1)
cat("Removing cells with <=1 neighbor...\n")

while (length(orphans) > 0) {
  
  cat(paste0("   ", (length(orphans)), " remaining ", "\n"))
  gridd <- gridd[-orphans,]
  
  tmp <- st_touches(gridd)
  tmp1 <- unlist(lapply(tmp, length))
  orphans <- which(tmp1 <= 1)
}



rm.id <- region$sp.grid$conus.grid.id[which(!region$sp.grid$conus.grid.id %in% gridd$conus.grid.id)]
rm <- which(region$sp.grid$conus.grid.id %in% rm.id)

cat(paste0("\nRemoving ", length(rm), " grid cells that are in a small clump or have <=1 neighbor\n"))
covar <- covar[-rm,]
region$sp.grid <- region$sp.grid[-rm,]
# fix gridkey
gridkey <- gridkey[-rm,]
gridkey$grid.id <- 1:nrow(gridkey)


# Scale covariates 
covar_unscaled <- covar
numcols <- sapply(covar, is.numeric)
numcols <- which(numcols)
covar[,numcols] <- sapply(covar[,numcols], scale_this)

### Add quadratic covariates ----
if (length(covs.quad) > 0 & paste0(covs.quad, collapse = "") != "") {
  for (c in 1:length(covs.quad)) {
    covar[,paste0(covs.quad[c], "2")] <- covar[,covs.quad[c]] * covar[,covs.quad[c]]
    covs.z <- c(covs.z, paste0(covs.quad[c], "2"))
  }
}

### Plot covariates ----
if (block.out == "none") {
  
  
  # Process covs
  
  # get covariate labels
  covlabs <- read.csv("data/covariate-labels.csv") %>%
    filter(covariate %in% covs.z)
  
  pl <- plot_covar(covar,
                   region,
                   scaled = T,
                   cov.labs = covlabs)
  
  ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-a_process-map.jpg"), 
         height = 15, width = 15)
  
  pl <- cor_covar(covar,
                  cov.labs = covlabs,
                  color.threshold = 0.25)
  
  ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-a_process-correlations.jpg"), 
         height = 5, width = 9)
  
  
  
  # iNat covs
  if ("iNaturalist" %in% names(species.data$obs)) {
    # get covariate labels
    covlabs <- read.csv("data/covariate-labels.csv") %>%
      filter(covariate %in% covs.inat)
    
    pl <- plot_covar(covar,
                     region,
                     scaled = T,
                     cov.labs = covlabs)
    
    ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-b_iNat-map.jpg"), 
           height = 15, width = 15)
    
    if (length(covs.inat) > 1) {
      pl <- cor_covar(covar,
                      cov.labs = covlabs,
                      color.threshold = 0.25)
      
      ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-b_iNat-correlations.jpg"), 
             height = 5, width = 9)
    }
  }
  
  
  
  
  # PO covs
  
  # get covariate labels
  covlabs <- read.csv("data/covariate-labels.csv") %>%
    filter(covariate %in% covs.PO)
  
  pl <- plot_covar(covar,
                   region,
                   scaled = T,
                   cov.labs = covlabs)
  
  ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-c_PO-map.jpg"), 
         height = 15, width = 15)
  
  if (length(covs.PO) > 1) {
    pl <- cor_covar(covar,
                    cov.labs = covlabs,
                    color.threshold = 0.25)
    
    ggsave(pl$plot, filename = paste0(out.dir, "1_covariates-c_PO-correlations.jpg"), 
           height = 5, width = 9)
  }
  
}




# NIMBLE ----

# if (sp.code == "DMAR") file.info <- filter(allfiles, DMAR == 1)
# if (sp.code == "GPOR") file.info <- filter(allfiles, GPOR == 1)

sp.data <- sppdata_for_nimble(species.data,
                              region,
                              file.info = allfiles,
                              covar = covar,
                              stategrid = region$state_grid,
                              covs.inat = covs.inat,
                              covs.PO = covs.PO,
                              DND.maybe = 1, 
                              min.visits.incl = min.visits.incl,
                              keep.conus.grid.id = gridkey$conus.grid.id[which(gridkey$group == "train")]) # get rid of PO cells that are in the wrong grid cells


### Data/constants ----
tmp <- data_for_nimble(sp.data, covar = covar, covs.z,
                       sp.auto = sp.auto, coarse.grid = coarse.grid, region = region,
                       gridkey = gridkey, spatRegion= spatRegion)

data <- tmp$data
constants <- tmp$constants


# Add state indicator variable for iNat data to indicate which states have taxon geoprivacy
# Add state indicator for multi-state PO to indicate which states have data
if (sp.code == "GPOR") obsc.state <- c("CT", "MS", "NJ", "RI")
if (sp.code == "DMAR") obsc.state <- c("GA", "SC")
# if (sp.code == "DMAR") obsc.state <- NA
constants <- add_state_ind(species.data,
                           region,
                           gridkey,
                           constants,
                           stategrid = region$state_grid,
                           obsc.state = obsc.state,
                           keep.conus.grid.id = gridkey$conus.grid.id[which(gridkey$group == "train")])




### Code ----
code <- nimble_code(data,
                    constants, 
                    path = out.dir,
                    sp.auto = sp.auto, 
                    coarse.grid = coarse.grid,
                    Bprior = Bprior, 
                    obsprior = obsprior,
                    block.out = block.out,
                    min.visits.incl = min.visits.incl,
                    zero_mean = zero_mean,
                    rm.state = F,
                    tau = tau)

### Initial values ----
inits <- function(x){nimble_inits(data,
                                  constants,
                                  sp.auto = sp.auto,
                                  seed = x)}

### Parameters ----
params <- nimble_params(data,
                        constants,
                        lambda = T,
                        XB = T,
                        sp.auto = sp.auto,
                        effort = T)



end1 <- Sys.time() - start1


# Remove local and block in case the setup is run locally but the model is fit on the HPC.
# Remove other unnecessary files to reduce the size of setup_BLOCK.RData
rm(list=c('block','args','pl','a','c','rm','tmp'))


# Save environment and full set up
save.image(paste0(out.dir, "setup_",block.out,".RData"))


# End script - proceed to 02-flexiSDM.R
