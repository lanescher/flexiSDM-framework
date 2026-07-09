## ---------------------------
## Objective:
##    - Generate manuscript figures and tables from fitted model output
##
## Input:
##    - outputs/1_DMAR_iSDM/, outputs/2_GPOR_iSDM/ (model output: datafull.RData,
##      datafull-info.RData, region.RData, setup_none.RData, data1-3-info.RData)
##    - data/1_DMAR_iSDM/region.rds, data/2_GPOR_iSDM/region.rds (cached region objects)
##    - data/00-data-summary-flexiSDM.csv, data/data-ready/ (species data files)
##    - data/model-specieslist.csv (species code key)
##    - data/covariate-labels.csv (covariate display labels)
##
## Output:
##    - outputs/figures/Fig2-dmarmap.jpg, Fig3-dmarparameters.jpg,
##      Fig4-gporprocess.jpg, Fig5-gporPO.jpg
##    - outputs/figures/FigS1-DMARdata.jpg, FigS2-CV.jpg, FigS5-coarsegrid.jpg,
##      FigS6-AUC.jpg, FigS7-datasetintercepts.jpg, FigS8-GPORmarginaleffects.jpg
##    - outputs/tables/TabS3-datasummary.csv
##
## ---------------------------




library(sf)
library(tidyverse)
library(ggpubr)
library(patchwork)
library(SpFut.flexiSDM)



# Figure sizing parameters ----
# Output column widths (cm): single = 8 cm, double = 16 cm
fig_w_single  <- 8
fig_w_double  <- 16

# Font sizes (pt), 6-8 pt target
sz_base       <- 7    # base ggplot font size
sz_title      <- 8    # axis & legend titles
sz_axis       <- 6.5  # axis tick text
sz_legend     <- 6.5  # legend text
sz_strip      <- 7    # facet strip text
sz_tag        <- 8    # patchwork (a) (b) (c) tags

# Visual element sizing
sz_point      <- 0.6  # geom_point size
sz_pointrange <- 0.25 # pointrange size
sz_line       <- 0.3  # general line width
sz_hex_outline <- 0.1   # outline on hex/sf fill cells (matches fill via color = aes; small +linewidth hides anti-aliasing gaps)

# Convenience theme for non-map plots (re-applied per figure)
theme_pub <- function() {
  theme_bw(base_size = sz_base) +
    theme(axis.text   = element_text(size = sz_axis),
          axis.title  = element_text(size = sz_title),
          legend.text = element_text(size = sz_legend),
          legend.title = element_text(size = sz_title),
          strip.text  = element_text(size = sz_strip),
          strip.background = element_blank(),
          plot.tag    = element_text(size = sz_tag, face = "bold"))
}



# Misc ----

# get size of ranges
region <- read_rds("data/1_DMAR_iSDM/region.rds")
tmp <- region$range[which(region$range$range.name == "IUCN"),]
as.numeric(sf::st_area(tmp))/1000000


region <- read_rds("data/2_GPOR_iSDM/region.rds")
tmp <- region$range[which(region$range$range.name == "IUCN"),]
sum(as.numeric(sf::st_area(tmp)))/1000000

nrow(region$sp.grid)
spatRegion <- suppressWarnings(make_spatkey(region$sp.grid))
nrow(spatRegion$spat.grid)

## Are there any detections outside of region? ----
allfiles <- read.csv("data/00-data-summary-flexiSDM.csv") %>%
  # filter(Species == sp.code) %>%
  rename(file.name = Data.Swamp.file.name,
         file.label = Name,
         covar.mean = Covar.mean,
         covar.sum = Covar.sum,
         data.type = Type.true) %>%
  select(file.name, file.label, covar.mean, covar.sum, data.type, PO.extent, GPOR, DMAR)


# load all DMAR data
region <- read_rds("data/1_DMAR_iSDM/region.rds")
species.data <- load_species_data(sp.code = "DMAR",
                                  sp.code.all = "DMAR",
                                  file.info = allfiles,
                                  file.path = "data/data-ready/",
                                  region = region, 
                                  filter.region = F,
                                  year.start = 0,
                                  year.end = 2030,
                                  coordunc = Inf,
                                  coordunc_na.rm = F,
                                  spat.thin = F,
                                  keep.conus.grid.id = "all")


# figure out which ones have detections
det <- bind_rows(species.data$obs) %>%
  filter(count > 0) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = F)


ggplot() + 
  geom_sf(data = region$region) +
  geom_sf(data = region$range) +
  geom_sf(data = det, aes(color = source))


# load all GPOR data
region <- read_rds("data/2_GPOR_iSDM/region.rds")
species.data <- load_species_data(sp.code = "GPOR",
                                  sp.code.all = "GPOR",
                                  file.info = allfiles,
                                  file.path = "data/data-ready/",
                                  region = region, 
                                  filter.region = F,
                                  year.start = 0,
                                  year.end = 2030,
                                  coordunc = Inf,
                                  coordunc_na.rm = F,
                                  spat.thin = F,
                                  keep.conus.grid.id = "all")


# figure out which ones have detections
det <- bind_rows(species.data$obs) %>%
  filter(count > 0) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)


ggplot() + 
  geom_sf(data = region$region) +
  geom_sf(data = region$range) +
  geom_sf(data = det, aes(color = source))






# Figure 1: Model framework ----



## Figure 2: DMAR- range (a), intensity (b), suitable habitat (c), uncertainty (d) ----
# load(paste0(out.dir, "datafull.RData"))
out.dir <- "outputs/1_DMAR_iSDM/"
load(paste0(out.dir, "datafull-info.RData"))
load(paste0(out.dir, "datafull.RData"))
load(paste0(out.dir, "region.RData"))


na <- rnaturalearth::ne_countries(continent = "North America", 
                                  returnclass = "sf", 
                                  scale = 10) %>%
  st_transform(crs = 3857)

wa <- rnaturalearth::ne_download(type = "lakes", 
                                 category = "physical", load = T,
                                 returnclass = "sf",
                                 scale = 10) %>%
  st_transform(crs = 3857)

st <- rnaturalearth::ne_states(country = c("Canada", "Mexico", "United States of America"),
                               returnclass = "sf") %>%
  st_transform(crs = 3857)


bb <- st_bbox(region$region)
xlim <- c(bb[1], bb[3])
ylim <- c(bb[2], bb[4])

base <- ggplot() +
  geom_sf(data = na, fill = "gray90") +
  geom_sf(data = st, fill = "gray90", color= "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  theme_bw(base_size = sz_base) +
  theme(panel.background = element_rect(fill = "lightsteelblue"),
        panel.grid = element_blank(),
        axis.text = element_text(size = sz_axis),
        axis.text.x = element_text(angle = 45,
                                   vjust = 1,
                                   hjust = 1),
        legend.text = element_text(size = sz_legend),
        legend.title = element_text(size = sz_title),
        strip.background = element_blank(),
        strip.text.x = element_blank(),
        title = element_text(hjust = 0.5),
        plot.tag = element_text(size = sz_tag, face = "bold"))


tmp <- region$sp.grid %>%
  full_join(out$lambda0, by = "conus.grid.id")
q99 <- quantile(tmp$mean, 0.99, na.rm = T)
tmp$mean[which(tmp$mean > q99)] <- q99
tmp$mean <- (tmp$mean - min(tmp$mean, na.rm = T)) /
  (max(tmp$mean, na.rm = T) - min(tmp$mean, na.rm = T))
mapint <- base +
  geom_sf(data = region$region, fill = "gray85", color = NA) +
  # geom_sf(data = region$range, color = "gray20", fill = NA, linewidth = 0.2) +
  geom_sf(data = tmp, aes(fill = mean, color = mean), linewidth = sz_hex_outline) +
  geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  scale_y_continuous(breaks = c(34, 35, 36, 37, 38)) +
  coord_sf(xlim = xlim, ylim = ylim) +
  viridis::scale_fill_viridis(guide = guide_colorbar(),
                              option = "magma",
                              na.value = NA,
                              direction = -1,
                              limits = c(0, 1),
                              breaks = c(0, 1),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(guide = guide_colorbar(),
                               option = "magma",
                               na.value = NA,
                               direction = -1,
                               limits = c(0, 1),
                               breaks = c(0, 1),
                               labels = c("Low", "High")) +
  theme(legend.position = "bottom",
        legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.8, "cm"),
        axis.text.x = element_blank()) +
  labs(fill = "", color = "")


# # Get psi threshold
# val.dat <- c()
# for (d in 1:length(species.data$obs)) {
#   tmp <- species.data$obs[[d]] %>%
#     mutate(site.id = as.character(.data$site.id))
#   val.dat <- bind_rows(val.dat, tmp)
# }
# 
# val.dat1 <- val.dat %>%
#   filter(data.type != "PO") %>%
#   mutate(pa = case_when(count > 0 ~ 1,
#                         count == 0 ~ 0)) %>%
#   select(conus.grid.id, source, pa) %>%
#   group_by(conus.grid.id, source) %>%
#   summarize(pa = max(pa), .groups = "drop") %>%
#   mutate(pa = case_when(pa == 1 ~ "observed",
#                         pa == 0 ~ "not observed"))
# 
# pred <- out$psi0 %>%
#   select(conus.grid.id, mean)
# 
# # remove acoustic surveys
# dat <- inner_join(val.dat1, pred, by = "conus.grid.id") 
# 
# ggplot(dat) +
#   geom_histogram(aes(x = mean, fill = source)) +
#   facet_wrap(~ pa) +
#   theme_bw() +
#   labs(x = "Estimated psi", y = "Number of cells", fill = "Source (all DND)")
# 
# roc_obj <- pROC::roc(response = dat$pa, predictor = dat$mean)
# 
# best <- pROC::coords(roc_obj, "best", ret = "threshold", best.method = "youden")
# threshold <- best$threshold
# 
# tmp <- region$sp.grid %>%
#   full_join(out$psi0, by = "conus.grid.id") %>%
#   mutate(pres = case_when(mean > threshold ~ "Occupied",
#                           mean <= threshold ~ "Unoccupied"))
# q99 <- quantile(tmp$mean, 0.99, na.rm = T)
# tmp$mean[which(tmp$mean > q99)] <- q99
# mapocc <- base +
#   geom_sf(data = region$region, fill = "gray85", color = NA) +
#   # geom_sf(data = region$range, color = "gray20", fill = NA, linewidth = 0.2) +
#   geom_sf(data = tmp, aes(fill = pres, color = pres), linewidth = sz_hex_outline) +
#   geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
#   geom_sf(data = wa, fill = "lightsteelblue") +
#   scale_x_continuous(breaks = c(-84, -82, -80)) +
#   coord_sf(xlim = xlim, ylim = ylim) +
#   scale_fill_manual(values = c("Unoccupied" = "white", "Occupied" = "darkblue"), na.value = NA) +
#   scale_color_manual(values = c("Unoccupied" = "white", "Occupied" = "darkblue"), na.value = NA) +
#   theme(legend.position = "bottom",
#         legend.key.size = unit(0.3, "cm"),
#         axis.text.y = element_blank()) +
#   labs(fill = "", color = "")

tmp <- region$sp.grid %>%
  full_join(out$lambda0, by = "conus.grid.id")
q99 <- quantile(tmp$unc.rel, 0.99, na.rm = T)
tmp$unc.rel[which(tmp$unc.rel > q99)] <- q99
tmp$unc.rel <- (tmp$unc.rel - min(tmp$unc.rel, na.rm = T)) /
  (max(tmp$unc.rel, na.rm = T) - min(tmp$unc.rel, na.rm = T))
mapunc <- base +
  geom_sf(data = region$region, fill = "gray85", color = NA) +
  # geom_sf(data = region$range, color = "gray20", fill = NA, linewidth = 0.2) +
  geom_sf(data = tmp, aes(fill = unc.rel, color = unc.rel), linewidth = sz_hex_outline) +
  geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  scale_y_continuous(breaks = c(34, 35, 36, 37, 38)) +
  coord_sf(xlim = xlim, ylim = ylim) +
  viridis::scale_fill_viridis(guide = guide_colorbar(),
                              option = "magma",
                              na.value = NA,
                              direction = -1,
                              limits = c(0, 1),
                              breaks = c(0, 1),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(guide = guide_colorbar(),
                               option = "magma",
                               na.value = NA,
                               direction = -1,
                               limits = c(0, 1),
                               breaks = c(0, 1),
                               labels = c("Low", "High")) +
  theme(legend.position = "bottom",
        legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.8, "cm")) +
  labs(fill = "", color = "")

maprange <- base +
  geom_sf(data = region$region, fill = "gray85", color = NA) +
  geom_sf(data = region$range, color = "black", fill = NA, linewidth = 0.3, aes(linetype = range.name)) +
  geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  scale_y_continuous(breaks = c(34, 35, 36, 37, 38)) +
  coord_sf(xlim = xlim, ylim = ylim) +
  viridis::scale_fill_viridis(guide = guide_colorbar(),
                              option = "magma",
                              na.value = NA,
                              direction = -1) +
  viridis::scale_color_viridis(guide = guide_colorbar(),
                               option = "magma",
                               na.value = NA,
                               direction = -1) +
  theme(legend.position = "bottom",
        legend.key = element_rect(fill = "white"),
        legend.key.size = unit(0.4, "cm"),
        axis.text.x = element_blank()) +
  labs(fill = "", color = "", linetype = "Range")

# Linetype legend for maprange (placed to the right of panel a)
leg_range <- ggpubr::as_ggplot(
  ggpubr::get_legend(
    maprange + theme(legend.position = "right",
                     legend.direction = "vertical",
                     legend.key.size = unit(0.4, "cm"),
                     legend.key.spacing.y = unit(0.2, "cm"))
  )
)

# Shared vertical fill legend for mapint and mapunc (centered between b and c on the right)
leg_intunc <- ggpubr::as_ggplot(
  ggpubr::get_legend(
    mapint + theme(legend.position = "right",
                   legend.direction = "vertical",
                   legend.key.height = unit(0.8, "cm"),
                   legend.key.width = unit(0.25, "cm"))
  )
)

dmar_design <- "
AD
BE
CE
"

dmarmap <- (maprange + theme(legend.position = "none") + labs(tag = "a")) +
  (mapint + theme(legend.position = "none") + labs(tag = "b")) +
  (mapunc + theme(legend.position = "none") + labs(tag = "c")) +
  leg_range +
  leg_intunc +
  plot_layout(design = dmar_design, widths = c(1, 0.25)) &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))

ggsave(dmarmap, file = "outputs/figures/Fig2-dmarmap.jpg",
       height = 18, width = fig_w_single, units = "cm", dpi = 600)





## Figure 3: DMAR- parameters ----
load("outputs/1_DMAR_iSDM/datafull-info.RData")
load("outputs/1_DMAR_iSDM/datafull.RData")
cov.labs <- read.csv("data/covariate-labels.csv")

dat <- out$process.coef %>%
  mutate(x = covariate) %>%
  mutate(cov1 = gsub("2", "", covariate),
         tmp = gsub("_x_.*", "", covariate),
         quad = case_when(substr(tmp, nchar(tmp), nchar(tmp)) == 2 ~ "^2",
                          T ~ "")) %>%
  left_join(cov.labs, by = c("cov1" = "covariate")) %>%
  mutate(x = paste0(Label, quad)) %>%
  select(!tmp)

pars <- ggplot(dat) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 0,
                                   hjust = 0.5,
                                   vjust = 1)) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10)) +
  scale_color_manual(values = c("#88CCEE", "#88CCEE","#AA4499", "#117733"), guide = "none") +
  geom_point(aes(x = x, y = mean, color = x), size = sz_point) +
  geom_segment(aes(x = x, xend = x,
                   y = lo, yend = hi, color = x), linewidth = sz_line) +
  labs(y = 'Estimate', x = NULL)



breaks <- 0.01
# Start with process covariates
ball <- out$process.coef

# Get names of covariates, excluding intercepts, squares, and interactions
covs <- colnames(data$Xz)
rm <- grep("Z1|2|_x_", covs)
if (length(rm) > 0) covs <- covs[-rm]


# For each covariate, produce marginal effect curve
all <- c()
all.labs <- c()
for (n in 1:length(covs)) {
  cov <- covs[n]
  
  # get index of main effect
  ind <- grep(cov, ball$covariate, value = T)
  ind1 <- grep(cov, ball$covariate)
  ind1 <- ind1[ind == covs[n]]
  
  # get index of quadratic (if it exists)
  ind <- grep(paste0(cov, "2"), ball$covariate, value = T)
  ind2 <- grep(paste0(cov, "2"), ball$covariate)
  ind2 <- ind2[ind == paste0(cov, "2")]
  
  # get scaled covariate values
  q99 <- quantile(data$Xz[,cov], 0.99)
  data$Xz[,cov][data$Xz[,cov] > q99] <- q99
  s <- seq(min(data$Xz[,cov]), max(data$Xz[,cov]), breaks)
  
  
  
  # linear term with no interaction
  # b1 * x
  if (length(ind2) == 0) {
    
    b <- as.numeric(ball[ind1, "mean"])
    blo <- as.numeric(ball[ind1, "lo"])
    bhi <- as.numeric(ball[ind1, "hi"])
    
    use <- data.frame(cov = cov,
                      x = s,
                      mean = exp(b * s),
                      hi = exp(bhi * s),
                      lo = exp(blo * s),
                      factor = "none")
    
    # now get unscaled values
    mn <- mean(covar_unscaled[,cov])
    sd <- sd(covar_unscaled[,cov])
    
    use$x_unscaled <- (use$x * sd) + mn
    
    
    all <- bind_rows(all, use)
  }
  
  
  # quadratic term
  # b1 * x + b2 * x^2
  if (length(ind2) == 1) {
    
    quad <- ind2
    main <- ind1
    
    b1 <- as.numeric(ball[main, "mean"])
    blo1 <- as.numeric(ball[main, "lo"])
    bhi1 <- as.numeric(ball[main, "hi"])
    
    b2 <- as.numeric(ball[quad, "mean"])
    blo2 <- as.numeric(ball[quad, "lo"])
    bhi2 <- as.numeric(ball[quad, "hi"])
    
    
    use <- data.frame(cov = cov,
                      x = s,
                      mean = exp(b1 * s + b2 * s^2),
                      hi = exp(bhi1 * s + bhi2 * s^2),
                      lo = exp(blo1 * s + blo2 * s^2),
                      factor = "none")
    
    # now get unscaled values
    mn <- mean(covar_unscaled[,cov])
    sd <- sd(covar_unscaled[,cov])
    
    use$x_unscaled <- (use$x * sd) + mn
    
    
    all <- bind_rows(all, use)
  }
  

}


all1 <- inner_join(all, cov.labs, by = c("cov" = "covariate")) %>%
  mutate(cov = Label)


effects <- ggplot(filter(all1)) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  geom_ribbon(aes(x = x_unscaled, ymax = hi, ymin = lo, fill = cov), alpha = 0.4) +
  geom_line(aes(x = x_unscaled, y = mean, color = cov), linewidth = sz_line) +
  scale_color_manual(values = c("#88CCEE","#AA4499", "#117733"), guide = "none") +
  scale_fill_manual(values = c("#88CCEE","#AA4499", "#117733"), guide = "none") +
  facet_wrap(~ cov, scales = "free") +
  theme_pub() +
  labs(x = "Covariate value", y = "Exp(Estimate)")
effects


covs <- pars / effects
covs <- covs +
  plot_annotation(tag_levels = "a") +
  plot_layout(widths = c(1, 1.2)) &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))

ggsave(covs, file = "outputs/figures/Fig3-dmarparameters.jpg",
       height = 12, width = fig_w_double, units = "cm", dpi = 600)












# Figure 4: GPOR- Process model ----

load("outputs/2_GPOR_iSDM/datafull-info.RData")
load("outputs/2_GPOR_iSDM/datafull.RData")
load("outputs/2_GPOR_iSDM/region.RData")

na <- rnaturalearth::ne_countries(continent = "North America", 
                                  returnclass = "sf", 
                                  scale = 10) %>%
  st_transform(crs = 3857)

wa <- rnaturalearth::ne_download(type = "lakes", 
                                 category = "physical", load = T,
                                 returnclass = "sf",
                                 scale = 10) %>%
  st_transform(crs = 3857)

st <- rnaturalearth::ne_states(country = c("Canada", "Mexico", "United States of America"),
                               returnclass = "sf") %>%
  st_transform(crs = 3857)


bb <- st_bbox(region$region)
xlim <- c(bb[1], bb[3])
ylim <- c(bb[2], bb[4])

base <- ggplot() +
  geom_sf(data = na, fill = "gray90") +
  geom_sf(data = st, fill = "gray90", color= "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  theme_bw(base_size = sz_base) +
  theme(panel.background = element_rect(fill = "lightsteelblue"),
        panel.grid = element_blank(),
        axis.text = element_text(size = sz_axis),
        axis.text.x = element_text(angle = 45,
                                   vjust = 1,
                                   hjust = 1),
        legend.text = element_text(size = sz_legend),
        legend.title = element_text(size = sz_title),
        strip.background = element_blank(),
        strip.text.x = element_blank(),
        title = element_text(hjust = 0.5),
        plot.tag = element_text(size = sz_tag, face = "bold"))

betas <- out$process.coef %>%
  mutate(covariate = case_when(covariate == "elevation" ~ "Elevation",
                               covariate == "elevation2" ~ "Elevation^2",
                               covariate == "forest" ~ "Forest",
                               covariate == "prec" ~ "Precipitation",
                               covariate == "streamLength.km" ~ "Stream length"))

plotbetas <- ggplot(betas) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  geom_pointrange(aes(x = covariate, y = mean,
                      ymin = lo, ymax = hi),
                  size = sz_pointrange, linewidth = sz_line) +
  theme_pub() +
  theme(axis.text.x = element_text(hjust = 0.5)) +
  labs(x = "Covariate", y = "Estimate")




lam <- out$lambda0 %>%
  full_join(region$sp.grid, ., by = "conus.grid.id")
q99 <- quantile(lam$mean, 0.99, na.rm = T)
lam$mean[which(lam$mean > q99)] <- q99
lam$mean <- (lam$mean - min(lam$mean, na.rm = T)) /
  (max(lam$mean, na.rm = T) - min(lam$mean, na.rm = T))

maplam <- base +
  geom_sf(data = lam, aes(fill = mean, color = mean), linewidth = sz_hex_outline) +
  geom_sf(data = region$range, fill = NA, color = "gray35", linewidth = 0.3, aes(linetype = range.name)) +
  #geom_sf(data = st, fill = NA, color= "gray40") +
  coord_sf(xlim = xlim, ylim = ylim) +
  labs(fill = "", color = "") +
  theme(legend.title = element_text(hjust = 0.5, size = sz_title),
        legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.9, "cm")) +
  viridis::scale_fill_viridis(option = "magma",
                              na.value = "black",
                              direction = -1,
                              limits = c(0, 1),
                              breaks = c(0, 1),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(option = "magma",
                               na.value = "black",
                               direction = -1,
                               limits = c(0, 1),
                               breaks = c(0, 1),
                               labels = c("Low", "High")) +
  guides(color = guide_colorbar(title.position = "top",
                                position = "bottom"),
         fill = guide_colorbar(title.position = "top",
                               position = "bottom"),
         linetype = "none")


xb <- out$XB0 %>%
  full_join(region$sp.grid, ., by = "conus.grid.id")
q99 <- quantile(xb$mean, 0.99, na.rm = T)
xb$mean[which(xb$mean > q99)] <- q99
xb$mean <- (xb$mean - min(xb$mean, na.rm = T)) /
  (max(xb$mean, na.rm = T) - min(xb$mean, na.rm = T))

mapxb <- base +
  geom_sf(data = xb, aes(fill = mean, color = mean), linewidth = sz_hex_outline) +
  #geom_sf(data = st, fill = NA, color= "gray40") +
  coord_sf(xlim = xlim, ylim = ylim) +
  labs(fill = "", color = "") +
  theme(axis.text.y = element_blank(),
        legend.title = element_text(hjust = 0.5, size = sz_title),
        legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.9, "cm")) +
  viridis::scale_fill_viridis(option = "magma",
                              na.value = "black",
                              direction = -1,
                              limits = c(0, 1),
                              breaks = c(0, 1),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(option = "magma",
                               na.value = "black",
                               direction = -1,
                               limits = c(0, 1),
                               breaks = c(0, 1),
                               labels = c("Low", "High")) +
  guides(color = guide_colorbar(title.position = "top",
                                position = "bottom"),
         fill = guide_colorbar(title.position = "top",
                               position = "bottom"))



spat <- out$spat %>%
  full_join(region$sp.grid, ., by = "conus.grid.id")
q99 <- quantile(spat$mean, 0.99, na.rm = T)
spat$mean[which(spat$mean > q99)] <- q99

mapspat <- base +
  geom_sf(data = spat, aes(fill = mean, color = mean), linewidth = sz_hex_outline) +
  #geom_sf(data = st, fill = NA, color= "gray40") +
  coord_sf(xlim = xlim, ylim = ylim) +
  labs(fill = "", color = "") +
  theme(axis.text.y = element_blank(),
        legend.title = element_text(hjust = 0.5, size = sz_title),
        legend.key.height = unit(0.25, "cm"),
        legend.key.width = unit(0.9, "cm")) +
  ggplot2::scale_fill_gradient2(guide = ggplot2::guide_colorbar(), high = "darkblue", low = "darkred", mid = "white", na.value = NA) +
  ggplot2::scale_color_gradient2(guide = "none", high = "darkblue", low = "darkred", mid = "white", na.value = NA) +
  guides(color = guide_colorbar(title.position = "top",
                                position = "bottom"),
         fill = guide_colorbar(title.position = "top",
                               position = "bottom"))




bc_pair <- (maplam | mapxb) +
  plot_layout(guides = "collect")

bottom_row <- bc_pair | mapspat

pl <- plotbetas / bottom_row +
  plot_layout(heights = c(2, 3)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"),
        legend.position = "bottom",
        legend.box = "horizontal")

ggsave(pl, file = "outputs/figures/Fig4-gporprocess.jpg",
       height = 12, width = fig_w_double, units = "cm", dpi = 600)


## Figure 5: GPOR- PO data and effort ----

load("outputs/2_GPOR_iSDM/datafull-info.RData")
load("outputs/2_GPOR_iSDM/datafull.RData")
load("outputs/2_GPOR_iSDM/region.RData")




na <- rnaturalearth::ne_countries(continent = "North America", 
                                  returnclass = "sf", 
                                  scale = 10) %>%
  st_transform(crs = 3857)

wa <- rnaturalearth::ne_download(type = "lakes", 
                                 category = "physical", load = T,
                                 returnclass = "sf",
                                 scale = 10) %>%
  st_transform(crs = 3857)

st <- rnaturalearth::ne_states(country = c("Canada", "Mexico", "United States of America"),
                               returnclass = "sf") %>%
  st_transform(crs = 3857)


codeKey <- read.csv("data/model-specieslist.csv")
sp.code.all <- codeKey %>%
  filter(DS.code == "GPOR") %>%
  pull(all.codes)

allfiles <- read.csv("data/00-data-summary-flexiSDM.csv") %>%
  filter(Species == "GPOR") %>%
  rename(file.name = Data.Swamp.file.name,
         file.label = Name,
         covar.mean = Covar.mean,
         covar.sum = Covar.sum,
         data.type = Type.true) %>%
  select(file.name, file.label, covar.mean, covar.sum, data.type, PO.extent)


species.data <- load_species_data("GPOR",
                                  sp.code.all,
                                  file.info = allfiles,
                                  file.path = "data/data-ready/",
                                  region = region, 
                                  filter.region = T,
                                  year.start = 1994,
                                  year.end = 2025,
                                  coordunc = 1000,
                                  coordunc_na.rm = T,
                                  spat.thin = T,
                                  keep.conus.grid.id = gridkey$conus.grid.id[which(gridkey$group == "train")])


bb <- st_bbox(region$region)
xlim <- c(bb[1], bb[3])
ylim <- c(bb[2], bb[4])

base <- ggplot() +
  geom_sf(data = na, fill = "gray90") +
  geom_sf(data = st, fill = "gray90", color= "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  theme_bw(base_size = sz_base) +
  theme(panel.background = element_rect(fill = "lightsteelblue"),
        panel.grid = element_blank(),
        axis.text = element_text(size = sz_axis),
        axis.text.x = element_text(angle = 45,
                                   vjust = 1,
                                   hjust = 1),
        legend.text = element_text(size = sz_legend),
        legend.title = element_text(size = sz_title),
        strip.background = element_blank(),
        strip.text.x = element_blank(),
        plot.tag = element_text(size = sz_tag, face = "bold"))


use1 <- species.data$locs$cont %>%
  filter(source %in% c("VT PO", "NY Atlas", "WV PO", "MA PO", "MD PO", "ME PO")) %>%
  mutate(map = "state")
use1$source <- factor(use1$source, levels = c("VT PO", "NY Atlas", "WV PO", "MA PO", "MD PO", "ME PO", "iNaturalist"))

pl1 <- base +
  geom_sf(data = use1, aes(color = source), alpha = 0.6, size = 0.3, show.legend = T) +
  geom_sf(data = region$range, color = "black", fill = NA, linewidth = 0.3,
          aes(linetype = range.name)) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  coord_sf(xlim = xlim, ylim = ylim) +
  labs(color = "Source", linetype = "Range") +
  scale_color_manual(values = c("NY Atlas" = "#CC79A7",
                                "VT PO" = "#0072B2",
                                "WV PO" = "#E69F00",
                                "MA PO" = "#009E73",
                                "MD PO" = "#E63833FF",
                                "ME PO" = "#881C00FF",
                                "iNaturalist" = "gray20"),
                     drop = F) +
  theme(legend.key = element_rect(fill = "white", color = NA),
        legend.key.size = unit(0.4, "cm"),
        legend.position = "right",
        axis.text.x = element_blank()) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 1.5),
                              ncol = 1,
                              title.position = "top"),
         linetype = guide_legend(override.aes = list(shape = NA)))

use2 <- species.data$locs$cont %>%
  filter(source %in% c("iNaturalist")) %>%
  mutate(map = "state")
use2$source <- factor(use2$source, levels = c("VT PO", "NY Atlas", "WV PO", "MA PO", "MD PO", "ME PO", "iNaturalist"))

pl2 <- base +
  geom_sf(data = use2, aes(color = source), alpha = 0.6, size = 0.3, show.legend = F) +
  geom_sf(data = region$range, color = "black", fill = NA, linewidth = 0.3,
          aes(linetype = range.name), show.legend = F) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  coord_sf(xlim = xlim, ylim = ylim) +
  # labs(color = "Source") +
  scale_color_manual(values = c("NY Atlas" = "#CC79A7",
                                "VT PO" = "#0072B2",
                                "WV PO" = "#E69F00",
                                "MA PO" = "#009E73",
                                "MD PO" = "#E63833FF",
                                "ME PO" = "#881C00FF",
                                "iNaturalist" = "gray20"),
                     drop = F) +
  theme(legend.key = element_rect(fill = NA),
        legend.key.size = unit(0.3, "cm"),
        legend.position = "right",
        axis.text.y = element_blank(),
        axis.text.x = element_blank()) #+
  # guides(color = guide_legend(override.aes = list(alpha = 1, size = 1.5),
  #                             ncol = 1,
  #                             title.position = "top"))

pla <- pl1 + pl2 +
  plot_layout(guides = "collect")


tmp1 <- out$effort %>%
  filter(PO.dataset.name %in% c("MA PO, MD PO, ME PO, NY Atlas, VT PO, WV PO")) %>%
  full_join(region$sp.grid, ., by = "conus.grid.id") 

tmp <- tmp1 %>%
  filter(mean != 0)

pl3 <- base +
  geom_sf(data = tmp1, fill = "white", color = 'white', linewidth = sz_hex_outline) +
  geom_sf(data = tmp, aes(fill = log(mean), color = log(mean)), linewidth = sz_hex_outline) +
  geom_sf(data = region$range, color = "black", fill = NA, linewidth = 0.3,
          aes(linetype = range.name), show.legend = F) +
  coord_sf(xlim = xlim, ylim = ylim) +
  viridis::scale_fill_viridis(option = "magma",
                              na.value = "black",
                              direction = -1,
                              limits = range(c(log(tmp$mean), log(tmp$mean))),
                              breaks = c(log(min(tmp$mean)), log(max(tmp$mean))),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(option = "magma",
                               na.value = "black",
                               direction = -1,
                               limits = range(c(log(tmp$mean), log(tmp$mean))),
                               breaks = c(log(min(tmp$mean)), log(max(tmp$mean))),
                               labels = c("Low", "High")) +
  guides(fill = guide_colorbar(title.position = "top",
                               position = "right"),
         color = guide_colorbar(title.position = "top",
                                position = "right")) +
  labs(color = "Log(Effort)", fill = "Log(Effort)") +
  theme(legend.key.height = unit(0.5, "cm"),
        legend.key.width = unit(0.3, "cm"))

tmp1 <- out$effort %>%
  filter(PO.dataset.name %in% c("iNaturalist")) %>%
  full_join(region$sp.grid, ., by = "conus.grid.id") 
tmp <- tmp1 %>%
  filter(mean != 0)

pl4 <- base +
  geom_sf(data = tmp1, fill = "white", color = 'white', linewidth = sz_hex_outline) +
  geom_sf(data = tmp, aes(fill = log(mean), color = log(mean)), linewidth = sz_hex_outline) +
  geom_sf(data = region$range, color = "black", fill = NA, linewidth = 0.3,
          aes(linetype = range.name), show.legend = F) +
  coord_sf(xlim = xlim, ylim = ylim) +
  viridis::scale_fill_viridis(option = "magma",
                              na.value = "black",
                              direction = -1,
                              limits = range(c(log(tmp$mean), log(tmp$mean))),
                              breaks = c(log(min(tmp$mean)), log(max(tmp$mean))),
                              labels = c("Low", "High")) +
  viridis::scale_color_viridis(option = "magma",
                               na.value = "black",
                               direction = -1,
                               limits = range(c(log(tmp$mean), log(tmp$mean))),
                               breaks = c(log(min(tmp$mean)), log(max(tmp$mean))),
                               labels = c("Low", "High")) +
  guides(fill = guide_colorbar(title.position = "top",
                               position = "right"),
         color = guide_colorbar(title.position = "top",
                                position = "right")) +
  labs(color = "Log(Effort)", fill = "Log(Effort)") +
  theme(axis.text.y = element_blank(),
        legend.key.height = unit(0.5, "cm"),
        legend.key.width = unit(0.3, "cm"))

plc <- pl3 + pl4 +
  plot_layout(guides = "collect")


pars1 <- out$obs.coef %>%
  filter(name %in% c("MA PO, MD PO, ME PO, NY Atlas, VT PO, WV PO")) %>%
  mutate(covariate = case_when(covariate == "traveltime" ~ "Travel time",
                               T ~ covariate))
pars1$covariate <- factor(pars1$covariate, levels = c("MD", "ME", "NY", "VT", "WV", "Travel time"))

pl5 <- ggplot(pars1) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  geom_pointrange(aes(x = covariate, y = mean,
                      ymin = lo, ymax = hi),
                  size = sz_pointrange, linewidth = sz_line) +
  theme_pub() +
  theme(axis.text.x = element_text(hjust = 0.5)) +
  labs(x = "Covariate", y = "Estimate")

pars2 <- out$obs.coef %>%
  filter(name %in% c("iNaturalist")) %>%
  mutate(covariate = case_when(covariate == "ORM" ~ "ORM",
                               covariate == "intercept" ~ "Intercept"))

pl6 <- ggplot(pars2) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  geom_pointrange(aes(x = covariate, y = mean,
                      ymin = lo, ymax = hi),
                  size = sz_pointrange, linewidth = sz_line) +
  theme_pub() +
  theme(axis.text.x = element_text(hjust = 0.5)) +
  labs(x = "Covariate", y = "")


plb <- pl5 + pl6



pl <- pla / plc / plb + #leg_range +
  plot_layout(heights = c(1, 1, 0.4)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))

ggsave(pl, file = "outputs/figures/Fig5-gporPO.jpg",
       height = 16, width = fig_w_double, units = "cm", dpi = 600)





# Figure S1: DMAR data map ----
# since we want to include the 3 records that are outside of the buffer, we can't
# use the automatically generated figure

out.dir <- "outputs/1_DMAR_iSDM/"
load(paste0(out.dir, "region.RData"))
load(paste0(out.dir, "setup_none.RData"))


allfiles <- read.csv("data/00-data-summary-flexiSDM.csv")

allfiles <- filter(allfiles, DMAR == 1)

allfiles <- allfiles %>%
  rename(file.name = Data.Swamp.file.name,
         file.label = Name,
         covar.mean = Covar.mean,
         covar.sum = Covar.sum,
         data.type = Type.true,
         thin.res = Thin.res) %>%
  select(file.name, file.label, covar.mean, covar.sum, data.type, PO.extent, thin.res, GPOR, DMAR)


species.data <- load_species_data(sp.code,
                                  sp.code.all,
                                  file.info = allfiles,
                                  file.path = "data/data-ready/",
                                  region = region, 
                                  filter.region = F,
                                  year.start = year.start,
                                  year.end = year.end,
                                  coordunc = coordunc,
                                  coordunc_na.rm = coordunc_na.rm,
                                  spat.thin = spat.thin,
                                  keep.conus.grid.id = gridkey$conus.grid.id[which(gridkey$group == "train")])




# Plot species data
title <- ", full model"

pl <- map_species_data(region = region,
                       species.data = species.data,
                       year.start = year.start,
                       year.end = year.end,
                       plot = "samples",
                       plot.region = T,
                       details = T,
                       title = paste0(common, " (", sp.code, ")", title))
ggsave(pl$plot, file = "outputs/figures/FigS1-DMARdata.jpg", height = 8, width = 10)



# Figure S2: GPOR data map from auto-generated output ----




# Figure S3: CV maps ----

na <- rnaturalearth::ne_countries(continent = "North America", 
                                  returnclass = "sf", 
                                  scale = 10) %>%
  st_transform(crs = 3857)

wa <- rnaturalearth::ne_download(type = "lakes", 
                                 category = "physical", load = T,
                                 returnclass = "sf",
                                 scale = 10) %>%
  st_transform(crs = 3857)

st <- rnaturalearth::ne_states(country = c("Canada", "Mexico", "United States of America"),
                               returnclass = "sf") %>%
  st_transform(crs = 3857)



blockcols <- c("none" = "black", "1" = "#e79f1e", "2" = "#009e73", "3" = "#cb79a8")



base <- ggplot() +
  geom_sf(data = na, fill = "gray90") +
  geom_sf(data = st, fill = "gray90", color= "gray40", linewidth = 0.2) +
  geom_sf(data = wa, fill = "lightsteelblue") +
  theme_bw(base_size = sz_base) +
  theme(panel.background = element_rect(fill = "lightsteelblue"),
        panel.grid = element_blank(),
        axis.text = element_text(size = sz_axis),
        axis.text.x = element_text(angle = 45,
                                   vjust = 1,
                                   hjust = 1),
        legend.text = element_text(size = sz_legend),
        legend.title = element_text(size = sz_title),
        title = element_text(hjust = 0.5),
        plot.tag = element_text(size = sz_tag, face = "bold"))



# DMAR
# load("outputs/1_DMAR_iSDM/datafull-info.RData")
region1 <- read_rds("data/1_DMAR_iSDM/region.rds")

spatblocks <- make_CV_blocks(region1, rows = 5, cols = 5, k = 3)


blocks <- spatblocks %>%
  st_intersection(region1$region)

bb <- st_bbox(region1$region)
xlim <- c(bb[1], bb[3])
ylim <- c(bb[2], bb[4])



dmar <- base +
  geom_sf(data = wa, fill = "lightsteelblue") +
  geom_sf(data = blocks, aes(fill = as.character(folds)), alpha = 0.5, color = NA) +
  geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
  scale_fill_manual(values = blockcols) +
  # scale_x_continuous(breaks = c(-124, -122, -120)) +
  coord_sf(xlim = xlim, ylim = ylim) +
  theme(legend.key = element_rect(fill = NA),
        legend.key.size = unit(0.35, "cm")) +
  labs(fill = "Excluded\nfold")




# GPOR
# load("outputs/2_GPOR_iSDM/datafull-info.RData")
region2 <- read_rds("data/2_GPOR_iSDM/region.rds")

spatblocks <- make_CV_blocks(region2, rows = 5, cols = 5, k = 3)


blocks <- spatblocks %>%
  st_intersection(region2$region)

bb <- st_bbox(region2$region)
xlim <- c(bb[1], bb[3])
ylim <- c(bb[2], bb[4])


gpor <- base +
  geom_sf(data = wa, fill = "lightsteelblue") +
  geom_sf(data = blocks, aes(fill = as.character(folds)), alpha = 0.5, color = NA) +
  geom_sf(data = st, fill = NA, color = "gray40", linewidth = 0.2) +
  scale_fill_manual(values = blockcols) +
  coord_sf(xlim = xlim, ylim = ylim) +
  theme(legend.key = element_rect(fill = NA),
        legend.key.size = unit(0.35, "cm")) +
  labs(fill = "Excluded\nfold")




pl <- dmar | gpor
pl <- pl +
  plot_annotation(tag_levels = "a") +
  plot_layout(guides = 'collect') &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))

ggsave(pl, file = "outputs/figures/FigS2-CV.jpg",
       height = 11, width = fig_w_double, units = "cm", dpi = 600)



# Figure S4: coarse spatial effect ----
region <- read_rds("data/2_GPOR_iSDM/region.rds")
spatRegion <- suppressWarnings(make_spatkey(region$sp.grid))


coarse <- spatRegion$spat.grid %>%
  st_transform(crs = 4326)
fine <- region$sp.grid %>%
  st_transform(crs = 4326)


main <- ggplot() +
  geom_sf(data = coarse, fill = "white", linewidth = 0.1) +
  geom_rect(aes(xmin = -86.5, xmax = -84.6, ymin = 36.6, ymax = 37.75),
            color = "black", fill = NA, linewidth = 0.3) +
  theme_bw(base_size = sz_base) +
  theme(axis.text = element_text(size = sz_axis),
        plot.tag = element_text(size = sz_tag, face = "bold"))
inset <- ggplot() +
  geom_sf(data = fine, fill = "white", color = "gray80", linewidth = 0.2) +
  geom_sf(data = coarse, fill = NA, color = "gray20", linewidth = 0.35) +
  theme_bw(base_size = sz_base) +
  coord_sf(ylim = c(36.6, 37.8), xlim = c(-86.5, -84.6), expand = F) +
  theme(axis.text = element_text(size = sz_axis),
        #axis.text = element_blank(),
        #axis.ticks = element_blank(),
        #axis.title = element_blank(),
        plot.tag = element_text(size = sz_tag, face = "bold"))


pl <- main | inset
pl <- pl + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))


ggsave(pl, file = "outputs/figures/FigS5-coarsegrid.jpg",
       height = 7, width = fig_w_double, units = "cm", dpi = 600)



# Figure S5: AUC ----

blockcols <- c("none" = "black", "1" = "#e79f1e", "2" = "#009e73", "3" = "#cb79a8")

auc <- c()


out.dir <- "outputs/1_DMAR_iSDM/"
# Load data from all model runs
for (i in 1:3) {
  load(paste0(out.dir, "data", i, "-info.RData"))
  all.auc$block <- as.character(all.auc$block)
  auc <- bind_rows(auc, all.auc) 
}
# now add full model
load(paste0(out.dir, "datafull-info.RData"))
auc <- bind_rows(auc, all.auc)

out.dir <- "outputs/2_GPOR_iSDM/"
# Load data from all model runs
for (i in 1:3) {
  load(paste0(out.dir, "data", i, "-info.RData"))
  all.auc$block <- as.character(all.auc$block)
  auc <- bind_rows(auc, all.auc)
}
# now add full model
load(paste0(out.dir, "datafull-info.RData"))
auc <- bind_rows(auc, all.auc)



mean(auc$AUCout, na.rm = T)
mean(auc$AUCin, na.rm = T)

auc1 <- auc %>%
  select(block, AUCin.full, AUCout.full) %>%
  distinct()
auc1$species <- c(rep("Northern shovel-nosed salamander", times = 4), rep("Spring salamander", times = 4))

mean(auc1$AUCout.full, na.rm = T)
mean(auc1$AUCin.full, na.rm = T)

auc2 <- pivot_longer(auc1, cols = !c("species", "block")) %>%
  mutate(inout = case_when(name == "AUCin.full" ~ "In-sample",
                           name == "AUCout.full" ~ "Out-of-sample"))

pla <- ggplot(filter(auc2, species == "Northern shovel-nosed salamander")) +
  geom_hline(yintercept = 0.5, color = "darkgray", linewidth = sz_line) +
  geom_line(aes(x = block, y = value,
                group = interaction(block), color = as.factor(block)),
            linewidth = sz_line,
            position = position_dodge(width = 0.6)) +
  geom_point(aes(x = block, y = value, shape = inout,
                 color = as.factor(block), group = as.factor(block)),
             size = sz_point * 2,
             position = position_dodge(width = 0.6)) +
  theme_pub() +
  scale_shape_manual(values = c(16, 1)) +
  scale_color_manual(values = blockcols) +
  labs(x = "Dataset", y = "AUC", color = "Excluded fold",
       shape = "Validation") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "bottom",
        legend.key.size = unit(0.3, "cm")) +
  scale_x_discrete(labels = scales::label_wrap(15)) +
  guides(color = guide_legend(title.position="top", title.hjust = 0.5),
         shape = guide_legend(title.position="top", title.hjust = 0.5)) +
  coord_cartesian(ylim = c(0.4, 1))

plb <- ggplot(filter(auc2, species == "Spring salamander")) +
  geom_hline(yintercept = 0.5, color = "darkgray", linewidth = sz_line) +
  geom_line(aes(x = block, y = value,
                group = interaction(block), color = as.factor(block)),
            linewidth = sz_line,
            position = position_dodge(width = 0.6)) +
  geom_point(aes(x = block, y = value, shape = inout,
                 color = as.factor(block), group = as.factor(block)),
             size = sz_point * 2,
             position = position_dodge(width = 0.6)) +
  theme_pub() +
  scale_shape_manual(values = c(16, 1)) +
  scale_color_manual(values = blockcols) +
  labs(x = "Dataset", y = "AUC", color = "Excluded fold",
       shape = "Validation") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "bottom",
        legend.key.size = unit(0.3, "cm")) +
  scale_x_discrete(labels = scales::label_wrap(15)) +
  guides(color = guide_legend(title.position="top", title.hjust = 0.5),
         shape = guide_legend(title.position="top", title.hjust = 0.5)) +
  coord_cartesian(ylim = c(0.4, 1))



pl <- pla | plb
pl <- pl +
  plot_layout(guides = "collect",
              axes = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom",
        plot.tag = element_text(size = sz_tag, face = "bold"))

pl
ggsave(pl, file = "outputs/figures/FigS6-AUC.jpg",
       height = 9, width = fig_w_double, units = "cm", dpi = 600)








# Figure S6: Dataset intercepts ----


load("outputs/1_DMAR_iSDM/datafull.RData")

dp <- out$alpha %>%
  arrange(mean)
dp$name <- factor(dp$name, levels = dp$name)

a <- ggplot(dp) +
  geom_pointrange(aes(x = name, y = log(mean),
                      ymax = log(hi), ymin = log(lo),
                      color = data.type),
                  size = sz_pointrange, linewidth = sz_line) +
  scale_color_manual(values = c("#000000", "#56B4E9", "#CC79A7")) +
  scale_x_discrete(labels = stringr::str_wrap(dp$name, 20)) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90,
                                   hjust = 1,
                                   vjust = 0.5),
        legend.key.size = unit(0.3, "cm"),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = "Dataset", y = "Log(Dataset intercept)", color = "Data type") +
  coord_cartesian(ylim = c(-10, 3))




load("outputs/2_GPOR_iSDM/datafull.RData")

dp <- out$alpha %>%
  arrange(mean)
dp$name <- factor(dp$name, levels = dp$name)


b <- ggplot(dp) +
  geom_pointrange(aes(x = name, y = log(mean),
                      ymax = log(hi), ymin = log(lo),
                      color = data.type),
                  size = sz_pointrange, linewidth = sz_line) +
  scale_color_manual(values = c("#000000", "#56B4E9", "#CC79A7")) +
  scale_x_discrete(labels = stringr::str_wrap(dp$name, 20)) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90,
                                   hjust = 1,
                                   vjust = 0.5),
        axis.text.y = element_blank(),
        legend.key.size = unit(0.3, "cm"),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = "Dataset", y = "Log(Dataset intercept)", color = "Data type") +
  coord_cartesian(ylim = c(-10, 3))

b
pl <- a | b
pl <- pl +
  plot_layout(guides = "collect",
              axes = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = sz_tag, face = "bold"))

ggsave(pl, file = "outputs/figures/FigS7-datasetintercepts.jpg",
       height = 9, width = fig_w_double, units = "cm", dpi = 600)




# Figure S7: GPOR marginal effects ----

load("outputs/2_GPOR_iSDM/datafull-info.RData")
load("outputs/2_GPOR_iSDM/datafull.RData")
cov.labs <- read.csv("data/covariate-labels.csv")

dat <- out$process.coef %>%
  mutate(x = covariate) %>%
  mutate(cov1 = gsub("2", "", covariate),
         tmp = gsub("_x_.*", "", covariate),
         quad = case_when(substr(tmp, nchar(tmp), nchar(tmp)) == 2 ~ "^2",
                          T ~ "")) %>%
  left_join(cov.labs, by = c("cov1" = "covariate")) %>%
  mutate(x = paste0(Label, quad)) %>%
  select(!tmp)



breaks <- 0.01
# Start with process covariates
ball <- out$process.coef

# Get names of covariates, excluding intercepts, squares, and interactions
covs <- colnames(data$Xz)
rm <- grep("Z1|2|_x_", covs)
if (length(rm) > 0) covs <- covs[-rm]


# For each covariate, produce marginal effect curve
all <- c()
all.labs <- c()
for (n in 1:length(covs)) {
  cov <- covs[n]
  
  # get index of main effect
  ind <- grep(cov, ball$covariate, value = T)
  ind1 <- grep(cov, ball$covariate)
  ind1 <- ind1[ind == covs[n]]
  
  # get index of quadratic (if it exists)
  ind <- grep(paste0(cov, "2"), ball$covariate, value = T)
  ind2 <- grep(paste0(cov, "2"), ball$covariate)
  ind2 <- ind2[ind == paste0(cov, "2")]
  
  # get scaled covariate values
  q99 <- quantile(data$Xz[,cov], 0.99)
  data$Xz[,cov][data$Xz[,cov] > q99] <- q99
  s <- seq(min(data$Xz[,cov]), max(data$Xz[,cov]), breaks)
  
  
  
  # linear term with no interaction
  # b1 * x
  if (length(ind2) == 0) {
    
    b <- as.numeric(ball[ind1, "mean"])
    blo <- as.numeric(ball[ind1, "lo"])
    bhi <- as.numeric(ball[ind1, "hi"])
    
    use <- data.frame(cov = cov,
                      x = s,
                      mean = exp(b * s),
                      hi = exp(bhi * s),
                      lo = exp(blo * s),
                      factor = "none")
    
    # now get unscaled values
    mn <- mean(covar_unscaled[,cov])
    sd <- sd(covar_unscaled[,cov])
    
    use$x_unscaled <- (use$x * sd) + mn
    
    
    all <- bind_rows(all, use)
  }
  
  
  # quadratic term
  # b1 * x + b2 * x^2
  if (length(ind2) == 1) {
    
    quad <- ind2
    main <- ind1
    
    b1 <- as.numeric(ball[main, "mean"])
    blo1 <- as.numeric(ball[main, "lo"])
    bhi1 <- as.numeric(ball[main, "hi"])
    
    b2 <- as.numeric(ball[quad, "mean"])
    blo2 <- as.numeric(ball[quad, "lo"])
    bhi2 <- as.numeric(ball[quad, "hi"])
    
    
    use <- data.frame(cov = cov,
                      x = s,
                      mean = exp(b1 * s + b2 * s^2),
                      hi = exp(bhi1 * s + bhi2 * s^2),
                      lo = exp(blo1 * s + blo2 * s^2),
                      factor = "none")
    
    # now get unscaled values
    mn <- mean(covar_unscaled[,cov])
    sd <- sd(covar_unscaled[,cov])
    
    use$x_unscaled <- (use$x * sd) + mn
    
    
    all <- bind_rows(all, use)
  }
  
  
}


all1 <- inner_join(all, cov.labs, by = c("cov" = "covariate")) %>%
  mutate(cov = Label,
         x_unscaled = case_when(cov == "Forest (% cover)" ~ x_unscaled * 100,
                          T ~ x_unscaled))


effects <- ggplot(filter(all1)) +
  geom_hline(yintercept = 0, linewidth = sz_line) +
  geom_ribbon(aes(x = x_unscaled, ymax = hi, ymin = lo), alpha = 0.4) +
  geom_line(aes(x = x_unscaled, y = mean), linewidth = sz_line) +
  facet_wrap(~ cov, scales = "free") +
  theme_pub() +
  labs(x = "Covariate value", y = "Exp(Estimate)")


effects
ggsave(effects, file = "outputs/figures/FigS8-GPORmarginaleffects.jpg",
       height = 10, width = fig_w_double, units = "cm", dpi = 600)






# Table S3: Data summary ----

dat <- c()

load("outputs/1_DMAR_iSDM/setup_none.RData")
dat1 <- species.data$locs$disc %>%
  mutate(species = "Northern shovelnose salamander",
         sp.code = "DMAR")
dat <- bind_rows(dat, dat1)

load("outputs/2_GPOR_iSDM/setup_none.RData")
dat1 <- species.data$locs$disc %>%
  mutate(species = "Spring Salamander",
         sp.code = "GPOR")
dat <- bind_rows(dat, dat1)



n.obs <- dat %>%
  select(species, sp.code, source, data.type, survey.id) %>%
  distinct() %>%
  group_by(species, sp.code, source, data.type) %>%
  summarize(n.obs = n(), .groups = "drop")

n.site <- dat %>%
  select(species, sp.code, source, data.type, site.id) %>%
  distinct() %>%
  group_by(species, sp.code, source, data.type) %>%
  summarize(n.site = n(), .groups = "drop")

n.cell <- dat %>%
  select(species, sp.code, source, data.type, conus.grid.id) %>%
  distinct() %>%
  group_by(species, sp.code, source, data.type) %>%
  summarize(n.cell = n(), .groups = "drop")

datsum <- full_join(n.obs, n.site, by = c("species", "source", "data.type")) %>%
  full_join(n.cell, by = c("species", "source", "data.type")) %>%
  select(species, sp.code, data.type, source, n.obs, n.site, n.cell)


sum <- read.csv("data/00-data-summary-flexiSDM.csv")

datsum <- inner_join(datsum, select(sum, !Species), by = c("source" = "Name")) %>%
  select(species, data.type, source, Method, n.obs, n.site, n.cell, 
         Covar.mean, Covar.sum, PO.extent) %>%
  arrange(species, data.type, desc(n.site)) %>%
  mutate(covariates = paste0(Covar.mean, ", ", Covar.sum),
         n.site = paste0(n.site, " (", n.obs, ")")) %>%
  select(-Covar.sum, -Covar.mean, -n.obs) %>%
  distinct()
datsum$covariates[substr(datsum$covariates, 1, 1) == ","] <- gsub(", ", "", datsum$covariates[substr(datsum$covariates, 1, 1) == ","])
datsum$covariates[grep("^yday, $", datsum$covariates)] <- 'yday'

colnames(datsum) <- c("Species", "Data type", "Dataset", "Method", #"Number of observations", 
                      "Number of sites (total observations)", "Number of hexbins", "Extent", "Covariates")

write.csv(datsum, file = "outputs/tables/TabS3-datasummary.csv",
          row.names = F)



