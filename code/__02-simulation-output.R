
library(tidyverse)
library(ggpubr)
library(legendry)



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
sz_tag        <- 8    # patchwork / ggarrange (a) (b) (c) tags

# Visual element sizing
sz_point      <- 0.6  # geom_point size
sz_pointrange <- 0.25 # pointrange size
sz_line       <- 0.3  # general line width
sz_hex_outline <- 0   # outline on hex/sf fill cells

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



# Model label ordering and nested x-axis groupings ----
# Inner labels keep the visit/covariate info; outer bracket carries data type.
model_levels <- c("PO",
                  "DND, 1 visit", "DND, 1 visit, covs",
                  "DND, many visits", "DND, many visits, covs",
                  "count, 1 visit", "count, 1 visit, covs",
                  "count, many visits", "count, many visits, covs",
                  "all", "all, covs")

# Innermost label: just whether covariates are present (brackets carry the rest)
model_axis_labels <- c(
  "PO"                       = "1 covariate",
  "count, 1 visit"           = "constant",
  "count, 1 visit, covs"     = "1 covariate",
  "count, many visits"       = "constant",
  "count, many visits, covs" = "1 covariate",
  "DND, 1 visit"             = "constant",
  "DND, 1 visit, covs"       = "1 covariate",
  "DND, many visits"         = "constant",
  "DND, many visits, covs"   = "1 covariate",
  "all"                      = "constant",
  "all, covs"                = "1 covariate"
)

# Nested x-axis: level 1 = number of visits, level 2 = data type (PO, count, DND, all)
nested_key <- key_range_manual(
  start = c(# level 1: number of visits (groups 'no covs' + 'covs')
            "count, 1 visit",       "count, many visits",
            "DND, 1 visit",         "DND, many visits",
            # level 2: data type / model grouping
            "PO",
            "count, 1 visit",
            "DND, 1 visit",
            "all"),
  end   = c("count, 1 visit, covs", "count, many visits, covs",
            "DND, 1 visit, covs",   "DND, many visits, covs",
            "PO",
            "count, many visits, covs",
            "DND, many visits, covs",
            "all, covs"),
  name  = c("1 visit",  "many visits",
            "1 visit",  "many visits",
            "PO",
            "count",
            "DND",
            "all"),
  level = c(1, 1, 1, 1, 2, 2, 2, 2)
)


# read in output files ----

files <- list.files("outputs/0_simulation/")

proc <- c()
obs <- c()
alpha <- c()
sum <- c()
for (f in 1:length(files)) {
  load(paste0("outputs/0_simulation/", files[f]))
  
  proc <- bind_rows(proc, parproc)
  obs <- bind_rows(obs, parobs)
  alpha <- bind_rows(alpha, paralpha)
  
  spsum$species <- gsub("sp|[.]RData", "", files[f])
  sum <- bind_rows(sum, spsum)
}

# Process output ----
proc <- proc %>%
  mutate(recovered = case_when(true < hi & true > lo ~ 1,
                               T ~ 0),
         sign = case_when(true * mean > 0 ~ 1,
                          T ~ 0),
         diff = mean - true,
         mixed = case_when(rhat < 1.1 ~ 1,
                           T ~ 0),
         spatial = case_when(species < 11 ~ "no spatial effect",
                             species >= 11 ~ "spatial effect"),
         model.lab = factor(case_when(model == 1 ~ "PO",
                                      model == 2 ~ "count, 1 visit",
                                      model == 3 ~ "count, 1 visit, covs",
                                      model == 4 ~ "count, many visits",
                                      model == 5 ~ "count, many visits, covs",
                                      model == 6 ~ "DND, 1 visit",
                                      model == 7 ~ "DND, 1 visit, covs",
                                      model == 8 ~ "DND, many visits",
                                      model == 9 ~ "DND, many visits, covs",
                                      model == 10 ~ "all",
                                      model == 11 ~ "all, covs"),
                            levels = model_levels))


ggplot(proc) +
  geom_hline(yintercept = 0) +
  geom_point(aes(x = covariate, y = true), size = 3, shape = 9, stroke = 1) +
  geom_pointrange(aes(x = covariate, y = mean, ymin = lo, ymax = hi, color = model.lab), position = position_dodge(width = 0.5)) +
  facet_wrap(~ species) +
  theme_bw() +
  labs(x = "Covariate", y = "Estimate", color = "Model") +
  coord_cartesian(ylim = c(-2.5, 2.5))



obs <- obs %>%
  mutate(recovered = case_when(true < hi & true > lo ~ 1,
                               T ~ 0),
         sign = case_when(true * mean > 0 ~ 1,
                          T ~ 0),
         diff = mean - true,
         mixed = case_when(rhat < 1.05 ~ 1,
                           T ~ 0),
         spatial = case_when(species < 11 ~ "no spatial effect",
                             species >= 11 ~ "spatial effect"),
         model.lab = factor(case_when(model == 1 ~ "PO",
                                      model == 2 ~ "count, 1 visit",
                                      model == 3 ~ "count, 1 visit, covs",
                                      model == 4 ~ "count, many visits",
                                      model == 5 ~ "count, many visits, covs",
                                      model == 6 ~ "DND, 1 visit",
                                      model == 7 ~ "DND, 1 visit, covs",
                                      model == 8 ~ "DND, many visits",
                                      model == 9 ~ "DND, many visits, covs",
                                      model == 10 ~ "all",
                                      model == 11 ~ "all, covs"),
                            levels = model_levels))

alpha <- alpha %>%
  mutate(recovered = case_when(true < hi & true > lo ~ 1,
                               T ~ 0),
         sign = case_when(true * mean > 0 ~ 1,
                          T ~ 0),
         diff = mean - true,
         mixed = case_when(rhat < 1.05 ~ 1,
                           T ~ 0),
         spatial = case_when(species < 11 ~ "no spatial effect",
                             species >= 11 ~ "spatial effect"),
         model.lab = factor(case_when(model == 1 ~ "PO",
                                      model == 2 ~ "count, 1 visit",
                                      model == 3 ~ "count, 1 visit, covs",
                                      model == 4 ~ "count, many visits",
                                      model == 5 ~ "count, many visits, covs",
                                      model == 6 ~ "DND, 1 visit",
                                      model == 7 ~ "DND, 1 visit, covs",
                                      model == 8 ~ "DND, many visits",
                                      model == 9 ~ "DND, many visits, covs",
                                      model == 10 ~ "all",
                                      model == 11 ~ "all, covs"),
                            levels = model_levels))

# multi-visit datasets have number of total visits, divide by 30 which is the number of visits
sum1 <- sum %>%
  mutate(ncountm = ncountm/30,
         ncountmc = ncountmc/30,
         nDNDm = nDNDm/30,
         nDNDmc = nDNDmc/30)


# Plot output ----
rhatthresh <- 1.1
unmix <- proc %>%
  filter(rhat > rhatthresh)
table(unmix$model.lab, unmix$species)
nrow(unmix)/nrow(proc)
nrow(unmix[which(unmix$spatial == "spatial effect"),])/nrow(unmix)

other <- bind_rows(obs, alpha)
unmix <- other %>%
  filter(rhat > rhatthresh)
table(unmix$model.lab, unmix$species)
nrow(unmix)/nrow(other)

nrow(unmix[which(unmix$spatial == "spatial effect"),])/nrow(unmix)


# of process parameters, how many are recovered by each model?

rec <- bind_rows(proc, obs, alpha) %>%
  filter(rhat <= rhatthresh) %>%
  group_by(model.lab, type, spatial) %>%
  summarize(recovered = mean(recovered),
            sign = mean(sign),
            .groups = "drop") %>%
  mutate(recovered = round(recovered, 2)) %>%
  pivot_wider(names_from = type, values_from = c(recovered, sign)) %>%
  select(model.lab, spatial, 
         recovered_process, recovered_alpha, recovered_obs,
         sign_process, sign_alpha, sign_obs)
colnames(rec) <- c("Model", "Spatial effect", "Process parameters.value", "Dataset intercepts.value", "Observation parameters.value", "Process parameters.sign", "Dataset intercepts.sign", "Observation parameters.sign")

write.csv(rec, file = "outputs/tables/S2-1-recoveredparameters.csv", row.names = F)

rec <- bind_rows(proc, obs, alpha) %>%
  filter(rhat <= rhatthresh) %>%
  group_by(species, model.lab, model, spatial, type) %>%
  summarize(recovered = mean(recovered),
            sign = mean(sign),
            .groups = "drop") %>%
  mutate(type = case_when(type == "alpha" ~ "Dataset intercept",
                          type == "obs" ~ "Observation parameter",
                          type == "process" ~ "Process parameter"))
rec1 <- bind_rows(proc, obs, alpha) %>%
  filter(rhat <= rhatthresh) %>%
  group_by(model.lab, model, spatial, type) %>%
  summarize(recovered = mean(recovered),
            sign = mean(sign),
            .groups = "drop") %>%
  mutate(type = case_when(type == "alpha" ~ "Dataset intercept",
                          type == "obs" ~ "Observation parameter",
                          type == "process" ~ "Process parameter"))


parproc <- bind_rows(proc, obs, alpha) %>%
  # filter(type == "process") %>%
  filter(rhat <= rhatthresh) %>%
  group_by(species, model.lab, model, spatial, type) %>%
  summarize(unc.range = mean(unc.range),
            diff = mean(diff), .groups = "drop") %>%
  mutate(model.lab1 = case_when(model == 1 ~ "PO",
                                model == 2 ~ "no covariate, 1 visit, count",
                                model == 3 ~ "covariate, 1 visit, count",
                                model == 4 ~ "no covariate, many visits, count",
                                model == 5 ~ "covariate, many visits, count",
                                model == 6 ~ "no covariate, 1 visit, DND",
                                model == 7 ~ "covariate, 1 visit, DND",
                                model == 8 ~ "no covariate, many visits, DND",
                                model == 9 ~ "covariate, many visits, DND",
                                model == 10 ~ "no covariate, all", 
                                model == 11 ~ "covariate, all")) %>%
  mutate(type = case_when(type == "alpha" ~ "Dataset intercept",
                          type == "obs" ~ "Observation parameter",
                          type == "process" ~ "Process parameter"))

a <- ggplot(rec) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  # dodge by `spatial` only (matches the fill dodge in b/c boxplots), so the
  # 3 parameter-type shapes stack within each colored column

  geom_boxplot(aes(x = model.lab, y = recovered, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  geom_point(data = rec1, 
             aes(x = model.lab, y = recovered, fill = spatial,
                 group = spatial),
             size = sz_point * 2, shape = 23,
             position = position_dodge(width = 0.75)) +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm")) +
  labs(x = "Spatial effect", y = "Proportion of \ntrue value within CI",
       fill = "Spatial model") +
  scale_fill_manual(values = c("cornflowerblue", "tomato"),
                     labels = c("no spatial effect" = "none",
                                "spatial effect" = "ICAR")) +
  # scale_color_manual(values = c("cornflowerblue", "tomato"),
  #                   labels = c("no spatial effect" = "none",
  #                              "spatial effect" = "ICAR")) +
  # scale_color_manual(labels = c("alpha"   = "dataset intercept",
  #                                 "obs"     = "observation",
  #                                 "process" = "process"),
  #                      values = c(1, 4, 19)) +
  # parameter-type legend above the spatial-effect legend
  guides(shape = guide_legend(order = 1),
         color = guide_legend(order = 2)) +
  coord_cartesian(ylim = c(0, 1)) +
  facet_wrap(~ type)
a
b <- ggplot(rec) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  # dodge by `spatial` only (matches the fill dodge in b/c boxplots), so the
  # 3 parameter-type shapes stack within each colored column
  # geom_point(aes(x = model.lab, y = sign, color = spatial,
  #                group = spatial),
  #            size = sz_point * 2,
  #            position = position_dodge(width = 0.75)) +
  geom_boxplot(aes(x = model.lab, y = sign, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  geom_point(data = rec1, 
             aes(x = model.lab, y = sign, fill = spatial,
                 group = spatial),
             size = sz_point * 2, shape = 23,
             position = position_dodge(width = 0.75)) +
  theme_pub() +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm"), 
        strip.text = element_blank()) +
  labs(x = "Model", y = "Proportion of \nsigns recovered",
       color = "Spatial model") +
  scale_fill_manual(values = c("cornflowerblue", "tomato"),
                     labels = c("no spatial effect" = "none",
                                "spatial effect" = "ICAR")) +
  # scale_color_manual(labels = c("alpha"   = "dataset intercept",
  #                               "obs"     = "observation",
  #                               "process" = "process"),
  #                    values = c(1, 4, 19)) +
  # parameter-type legend above the spatial-effect legend
  guides(shape = guide_legend(order = 1),
         color = guide_legend(order = 2)) +
  coord_cartesian(ylim = c(0, 1)) +
  facet_wrap(~ type)




c <- ggplot(parproc) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  geom_boxplot(aes(x = model.lab, y = unc.range, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm"),
        axis.title.y = element_text(vjust = 1), 
        strip.text = element_blank()) +
  labs(y = "Size of \ncredible interval",
       fill = "Spatial model") +
  scale_fill_manual(values = c("cornflowerblue", "tomato")) +
  coord_cartesian(ylim = c(0, 3)) +
  facet_wrap(~ type)


d <- ggplot(parproc) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  geom_boxplot(aes(x = model.lab, y = diff, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5, vjust = 0.5),
        legend.key.size = unit(0.3, "cm"),
        axis.title.y = element_text(vjust = 1), 
        strip.text = element_blank()) +
  labs(x = "Model", y = "Difference in \nmean estimate",
       fill = "Spatial model") +
  scale_fill_manual(values = c("cornflowerblue", "tomato")) +
  coord_cartesian(ylim = c(-0.75, 0.75)) +
  scale_x_discrete(labels = model_axis_labels,
                   guide = guide_axis_nested(key = nested_key)) +
  facet_wrap(~ type)


fig <- ggarrange(a, b, c, d, ncol = 1, labels = "auto", common.legend = T, legend = "right",
          font.label = list(size = sz_tag, face = "bold"),
          heights = c(1.2, 1, 1, 2.5),
          align = "v")
ggsave(fig, file = "outputs/figures/S2-1-simulation.jpg",
       height = 16, width = fig_w_double, units = "cm", dpi = 600)




# now make the same but don't split it up on the x- axis
a <- ggplot(rec) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  # dodge by `spatial` only (matches the fill dodge in b/c boxplots), so the
  # 3 parameter-type shapes stack within each colored column
  geom_boxplot(aes(x = type, y = recovered, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm")) +
  labs(y = "Proportion of \ntrue value within CI",
       fill = "Spatial model") +
  # scale_fill_manual(values = c("cornflowerblue", "tomato"),
  #                    labels = c("no spatial effect" = "none",
  #                               "spatial effect" = "ICAR")) +
  # # parameter-type legend above the spatial-effect legend
  scale_fill_manual(values = c("cornflowerblue", "tomato"),
                     labels = c("no spatial effect" = "none",
                                "spatial effect" = "ICAR")) +
  # guides(shape = guide_legend(order = 1),
  #        color = guide_legend(order = 2)) +
  coord_cartesian(ylim = c(0, 1))

b <- ggplot(rec) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  # dodge by `spatial` only (matches the fill dodge in b/c boxplots), so the
  # 3 parameter-type shapes stack within each colored column
  geom_boxplot(aes(x = type, y = sign, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm")) +
  labs(y = "Proportion of \nsigns recovered",
       fill = "Spatial model") +
  scale_fill_manual(values = c("cornflowerblue", "tomato"),
                     labels = c("no spatial effect" = "none",
                                "spatial effect" = "ICAR")) +
  # scale_fill_manual(values = c("cornflowerblue", "tomato"),
  #                    labels = c("no spatial effect" = "none",
  #                               "spatial effect" = "ICAR")) +
  # parameter-type legend above the spatial-effect legend
  # guides(shape = guide_legend(order = 1),
  #        color = guide_legend(order = 2)) +
  coord_cartesian(ylim = c(0, 1))




# parproc <- bind_rows(proc, obs, alpha) %>%
#   # filter(type == "process") %>%
#   group_by(species, model.lab, model, spatial,type) %>%
#   summarize(unc.range = mean(unc.range),
#             diff = mean(diff), .groups = "drop") %>%
#   mutate(model.lab1 = case_when(model == 1 ~ "PO",
#                                 model == 2 ~ "no covariate, 1 visit, count",
#                                 model == 3 ~ "covariate, 1 visit, count",
#                                 model == 4 ~ "no covariate, many visits, count",
#                                 model == 5 ~ "covariate, many visits, count",
#                                 model == 6 ~ "no covariate, 1 visit, DND",
#                                 model == 7 ~ "covariate, 1 visit, DND",
#                                 model == 8 ~ "no covariate, many visits, DND",
#                                 model == 9 ~ "covariate, many visits, DND",
#                                 model == 10 ~ "no covariate, all", 
#                                 model == 11 ~ "covariate, all"))

c <- ggplot(parproc) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  geom_boxplot(aes(x = type, y = unc.range, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.key.size = unit(0.3, "cm"),
        axis.title.y = element_text(vjust = 1)) +
  scale_fill_manual(values = c("cornflowerblue", "tomato")) +
  coord_cartesian(ylim = c(0, 3)) +
  labs(y = "Size of \ncredible interval",
       fill = "Spatial model") 

d <- ggplot(parproc) +
  geom_hline(yintercept = 0, color = "gray25", linewidth = sz_line) +
  geom_boxplot(aes(x = type, y = diff, fill = spatial),
               linewidth = sz_line, outlier.size = sz_point) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
        legend.key.size = unit(0.3, "cm"),
        axis.title.y = element_text(vjust = 1)) +
  scale_fill_manual(values = c("cornflowerblue", "tomato")) +
  scale_x_discrete(labels = scales::label_wrap(width = 15)) +
  coord_cartesian(ylim = c(-0.75, 0.75)) +
  labs(x = "", y = "Difference in \nmean estimate",
       fill = "Spatial model")

fig <- ggarrange(a, b, c, d, ncol = 1, labels = "auto", common.legend = T, legend = "right",
                 font.label = list(size = sz_tag, face = "bold"),
                 heights = c(1, 1, 1, 1.2),
                 align = "v")
ggsave(fig, file = "outputs/figures/Fig2-simulation.jpg",
       height = 16, width = fig_w_single, units = "cm", dpi = 600)


