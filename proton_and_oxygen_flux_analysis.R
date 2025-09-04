# -------------------------------------------------------------------------------
# This is the final source code script for the analysis of proton and oxygen flux
# data that is supported in the manuscript "Species-specific proton and oxygen flux 
# in Hawaiian corals under ocean acidification—a microsensor analysis of the concentration 
# boundary layer"
# 
# David A. Armstrong, Conall McNicholl, and Keisha D. Bahr
# Submitted to Scientific Reports
# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# Loading required libraries
# -------------------------------------------------------------------------------
library(readr)
library(tidyverse)
library(writexl)
library(lme4)
library(lmerTest)
library(MuMIn)
library(sjPlot)
library(emmeans)
library(stats)
library(openxlsx)
library(car)
library(broom)
library(multcomp)
library(gt)
library(stringr)
library(ggpp)
library(seacarb)

# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# Load profile data
# -------------------------------------------------------------------------------
profiles_data <- read_csv("profiles_calculated.csv")
# qc loaded data
glimpse(profiles_data)
# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# Assessment of [H+] flux, handling pH measured values only
# -------------------------------------------------------------------------------
profiles_data_pH <- 
                    profiles_data %>%
                    filter(measure == "pH")
# qc data
glimpse(profiles_data_pH)
# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# CBL thickness for [H+]
# -------------------------------------------------------------------------------
cbl_thickness_hplus <- 
  profiles_data_pH %>%
  group_by(species, treatment, condition, genotype) %>%
  summarize({
  df <- pick(everything()) %>%
  filter(!is.na(hplus), hplus > 0)
    
  bulks <- unique(df$bulk)
  if (nrow(df) < 2) 
  {
  return(tibble(cbl_thickness = NA_real_, r2 = NA_real_))
  }
    
  fit <- lm(log10(hplus) ~ distance_um, data = df)
  pred <- predict(fit, newdata = df)
  bulk_log <- log10(bulks)
    
  idx <- which.min(abs(pred - bulk_log))
    
  tibble(
      cbl_thickness = df$distance_um[idx],
      r2            = summary(fit)$r.squared
    )
  }, .groups = "drop")

# qc data
glimpse(cbl_thickness_hplus)
# -------------------------------------------------------------------------------
# plot the data
# -------------------------------------------------------------------------------
cbl_thickness_hplus <- cbl_thickness_hplus %>%
  mutate(
    species   = fct_relevel(species, "m.cap", "p.acuta"),
    treatment = fct_relevel(treatment, "control", "oa"),
    condition = fct_relevel(condition, "dark", "light"),
    x_key = interaction(species, condition, treatment, sep = ".")
  )

x_levels <- c("m.cap.dark.control",  "m.cap.dark.oa",
              "m.cap.light.control", "m.cap.light.oa",
              "p.acuta.dark.control","p.acuta.dark.oa",
              "p.acuta.light.control","p.acuta.light.oa")

# y max for placing labels
y_max <- max(cbl_thickness_hplus$cbl_thickness, na.rm = TRUE)

# plot
cbl_thick_hplus <- ggplot(
  cbl_thickness_hplus %>% mutate(x_key = factor(x_key, levels = x_levels)),
  aes(x = x_key, y = cbl_thickness)
) +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = 0, ymax = y_max,
           fill = "grey95") +
  annotate("rect", xmin = 4.5, xmax = 6.5, ymin = 0, ymax = y_max,
           fill = "grey95") +
  geom_vline(xintercept = 4.5, linetype = "dashed", linewidth = 0.4) +
  geom_boxplot(aes(fill = treatment), width = 0.7,
               outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.4, color = "black") +
  scale_fill_manual(
    name = NULL,
    breaks = c("control","oa"),
    labels = c("Control", expression("\u2191 pCO"[2])),
    values = c("control" = "white", "oa" = "grey40")
  ) +
  scale_x_discrete(limits = x_levels, labels = rep("", length(x_levels))) +
  labs(
    y = expression(bold("[H"^"+"*"] CBL Thickness ("*mu*"m)")),
    x = NULL
  ) +
  coord_cartesian(clip = "on") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 12)),
    axis.text.y  = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.key.height = unit(12, "pt"),
    plot.margin = margin(10, 20, 30, 10)
  ) +
  annotate("text", x = 1.5, y = -0.045*y_max, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 3.5, y = -0.045*y_max, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 5.5, y = -0.045*y_max, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 7.5, y = -0.045*y_max, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 2.5, y = -0.11*y_max,
           label = "italic(M.~capitata)", parse = TRUE, vjust = 1, size = 4.2) +
  annotate("text", x = 6.5, y = -0.11*y_max,
           label = "italic(P.~acuta)", parse = TRUE, vjust = 1, size = 4.2) +
  # figure annotations
  annotate("text", x = 0.6, y = 0.98*y_max, label = "a", size = 5) +
  annotate("text", x = 4.8, y = 0.98*y_max, label = "b", size = 5) +
  
  # signif. annotations
  annotate("text", x = 1, y = -100, label = "a", size = 3) +
  annotate("text", x = 2, y = -100, label = "a", size = 3) +
  annotate("text", x = 3, y = -100, label = "b", size = 3) +
  annotate("text", x = 4, y = -100, label = "b", size = 3) +
  annotate("text", x = 5, y = -100, label = "a", size = 3) +
  annotate("text", x = 6, y = -100, label = "a", size = 3) +
  annotate("text", x = 7, y = -100, label = "b", size = 3) +
  annotate("text", x = 8, y = -100, label = "b", size = 3) 
  

cbl_thick_hplus

# save
ggsave(
  "cbl_thick_hplus.tif",
  plot   = cbl_thick_hplus,
  device = "tiff",
  width  = 180,      
  height = 120,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw"  
)
# -------------------------------------------------------------------------------
# statistics CBL thickness Hplus
# -------------------------------------------------------------------------------
summary_table_hplus <- cbl_thickness_hplus %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_thickness = mean(cbl_thickness, na.rm = TRUE),
    sd_thickness = sd(cbl_thickness, na.rm = TRUE),
    count = n()
  )
print(summary_table_hplus)
glimpse(summary_table_hplus)

# Hypothesis testing
# Global model
m1 <- lmer(cbl_thickness ~ species * treatment * condition + (1|genotype), data = cbl_thickness_hplus)

# Global model fits singular, reducing model to drop random effect
lm_full <- lm(cbl_thickness ~ species * treatment * condition, data = cbl_thickness_hplus)
lm_add  <- lm(cbl_thickness ~ species + treatment + condition, data = cbl_thickness_hplus)

AIC(lm_full, lm_add)

# Use this instead - no difference
lm_full <- lm(cbl_thickness ~ treatment * species * condition, data = cbl_thickness_hplus)
lm_add  <- lm(cbl_thickness ~ treatment + species + condition, data = cbl_thickness_hplus)

AIC(lm_full, lm_add)

# Best AIC is the additive model - order of variables does not effect
# Checking diagnostics
par(mfrow = c(2,2))
plot(lm_add)
shapiro.test(resid(lm_add))

aov_add <- aov(lm_add)
TukeyHSD(aov_add)


# Slight deviations in normality - will run an influence check to ensure outliers are not influencing significance
infl <- influence.measures(lm_add)
summary(infl)
# No influential data
# Running cooks dist checks
cooks <- cooks.distance(lm_add)
plot(cooks, type = "h", ylab = "Cook's distance")
abline(h = 4/length(cooks), col = "red", lty = 2) 

influencePlot(lm_add,
              id.method = "identify",
              main = "Influence Plot",
              sub = "Circle size ~ Cook's Distance")
avPlots(lm_add)

# Slightly influential points #3, #4, and #23
# Running robust lm to identify if condition still remains significant
lm_robust <- rlm(cbl_thickness ~ species + treatment + condition,
                 data = cbl_thickness_hplus)
summary(lm_robust)

# Condition was still significant in the robust lm, referring to the original model for reporting
# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# Proton flux analysis (H+): J = -D * d[H+]/dx
# Units:
#   D:        cm^2/s
#   distance: cm  (distance_um / 1e4)
#   [H+]:     µM  (hplus [mol/L] * 1e6; 1 µM == 1 nmol cm^-3)
#   J:        nmol cm^-2 s^-1
# Requires: profiles_data_pH (with distance_um, hplus) and
#           cbl_thickness_hplus (per-group cbl_thickness in µm)
# -------------------------------------------------------------------------------
# Attach CBL thickness
profiles_with_cbl <- profiles_data_pH %>%
  dplyr::left_join(
    cbl_thickness_hplus %>%
      dplyr::select(species, treatment, condition, genotype, cbl_thickness),
    by = c("species","treatment","condition","genotype")
  )

# Diffusion coefficient for H+ at S=35, T=26.5 °C
H_D_cm2_s <- 9.31e-5

# Flux per profile, trimming to CBL; fallback to the nearest positive (110 µm) when CBL == 0
proton_flux <- profiles_with_cbl %>%
  dplyr::mutate(
    distance_cm = distance_um / 1e4,   
    H_uM        = hplus * 1e6          
  ) %>%
  dplyr::group_by(species, treatment, condition, genotype) %>%
  dplyr::group_modify(~{
    dat <- .x %>%
      dplyr::select(distance_cm, H_uM, cbl_thickness) %>%
      tidyr::drop_na(distance_cm, H_uM)
    
    # CBL window
    cbl_vals <- dat$cbl_thickness[!is.na(dat$cbl_thickness)]
    cbl_um   <- if (length(cbl_vals)) unique(cbl_vals)[1] else NA_real_
    
    min_pos_cm <- suppressWarnings(min(dat$distance_cm[dat$distance_cm > 0], na.rm = TRUE))
    if (!is.finite(min_pos_cm)) min_pos_cm <- Inf
    
    if (is.finite(cbl_um) && cbl_um > 0) {
      cbl_used_cm <- cbl_um / 1e4
    } else {
      cbl_used_cm <- min_pos_cm  
    }
    
    dat <- dplyr::filter(dat, distance_cm <= cbl_used_cm)
    
    if (nrow(dat) > 1 &&
        dplyr::n_distinct(dat[["distance_cm"]]) > 1 &&
        dplyr::n_distinct(dat[["H_uM"]])        > 1) {
      
      fit   <- stats::lm(H_uM ~ distance_cm, data = dat)
      slope <- unname(stats::coef(fit)[["distance_cm"]])      
      flux  <- - H_D_cm2_s * slope                              
      
      dplyr::tibble(
        proton_flux_nmol_cm2_s = flux,
        slope_uM_per_cm        = slope,
        n_points               = nrow(dat),
        r2                     = summary(fit)$r.squared,
        cbl_used_cm            = cbl_used_cm
      )
    } else {
      dplyr::tibble(
        proton_flux_nmol_cm2_s = NA_real_,
        slope_uM_per_cm        = NA_real_,
        n_points               = nrow(dat),
        r2                     = NA_real_,
        cbl_used_cm            = cbl_used_cm
      )
    }
  }) %>%
  dplyr::ungroup()

# seeing different scales
proton_flux <- proton_flux %>%
  dplyr::mutate(
    proton_flux_umol_m2_s = 10 * proton_flux_nmol_cm2_s
  )

# plot the data
flux_df <- proton_flux %>%
  filter(!is.na(proton_flux_umol_m2_s)) %>%
  mutate(
    species   = fct_relevel(species, "m.cap", "p.acuta"),
    treatment = fct_relevel(treatment, "control", "oa"),
    condition = fct_relevel(condition, "dark", "light"),
    x_key     = interaction(species, condition, treatment, sep = ".")
  )

x_levels <- c("m.cap.dark.control",  "m.cap.dark.oa",
              "m.cap.light.control", "m.cap.light.oa",
              "p.acuta.dark.control","p.acuta.dark.oa",
              "p.acuta.light.control","p.acuta.light.oa")

flux_df <- flux_df %>% mutate(x_key = factor(x_key, levels = x_levels))

# Y-range (shared axis) and padding for bottom annotations
y_min <- min(flux_df$proton_flux_umol_m2_s, na.rm = TRUE)
y_max <- max(flux_df$proton_flux_umol_m2_s, na.rm = TRUE)
y_rng <- y_max - y_min
pad   <- if (is.finite(y_rng) && y_rng > 0) 0.10 * y_rng else 1

# plot
y_arrow_up   <-  0.00037   # green arrow 
y_arrow_down <- -0.00010   # red arrow 

proton_flux_plot <-
  ggplot(flux_df, aes(x = x_key, y = proton_flux_umol_m2_s)) +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = y_min, ymax = y_max, fill = "grey95") +
  annotate("rect", xmin = 4.5, xmax = 6.5, ymin = y_min, ymax = y_max, fill = "grey95") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey40") +
  geom_boxplot(aes(fill = treatment), width = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.4, color = "black") +
  annotate("segment",
           x = 4.5, xend = 4.5, y = 0, yend = y_arrow_up,
           colour = "forestgreen", linewidth = 1.5,
           arrow = arrow(length = grid::unit(9, "pt"), type = "closed")) +
  annotate("segment",
           x = 4.5, xend = 4.5, y = 0, yend = y_arrow_down,
           colour = "#cc0000", linewidth = 1.5,
           arrow = arrow(length = grid::unit(9, "pt"), type = "closed")) +
  
  scale_fill_manual(
    name   = NULL,
    breaks = c("control","oa"),
    labels = c("Control", expression("\u2191 pCO"[2])),
    values = c("control" = "white", "oa" = "grey40")
  ) +
  scale_x_discrete(limits = x_levels, labels = rep("", length(x_levels))) +
  scale_y_continuous(labels = function(x) format(x, trim = TRUE, scientific = FALSE)) +
  labs(
    y = expression(bold("Proton flux ("*mu*"mol "*m^{-2}*" "*s^{-1}*")")),
    x = NULL
  ) +
  coord_cartesian(
    ylim = c(min(y_min - pad, y_arrow_down), max(y_max, y_arrow_up)),
    clip = "off"
  ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 12)),
    axis.text.y  = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.key.height = unit(12, "pt"),
    plot.margin = margin(10, 20, 40, 10)
  ) +
  annotate("text", x = 1.5, y = y_min - 0.06*y_rng, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 3.5, y = y_min - 0.06*y_rng, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 5.5, y = y_min - 0.06*y_rng, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 7.5, y = y_min - 0.06*y_rng, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 2.5, y = y_min - 0.12*y_rng,
           label = "italic(M.~capitata)", parse = TRUE, vjust = 1, size = 4.2) +
  annotate("text", x = 6.5, y = y_min - 0.12*y_rng,
           label = "italic(P.~acuta)", parse = TRUE, vjust = 1, size = 4.2) +
  # figure annotations
  annotate("text", x = 0.6, y = 0.98*y_max, label = "a", size = 5) +
  annotate("text", x = 5.2, y = 0.98*y_max, label = "b", size = 5) +
  
  # significant annotations
  annotate("text", x = 1, y = -0.0001, label = "a", size = 3) +
  annotate("text", x = 2, y = -0.0001, label = "a", size = 3) +
  annotate("text", x = 3, y = -0.0001, label = "a", size = 3) +
  annotate("text", x = 4, y = -0.0001, label = "ac", size = 3) +
  annotate("text", x = 5, y = -0.0001, label = "b", size = 3) +
  annotate("text", x = 6, y = -0.0001, label = "a", size = 3) +
  annotate("text", x = 7, y = -0.0001, label = "ac", size = 3) +
  annotate("text", x = 8, y = -0.0001, label = "c", size = 3)

proton_flux_plot

# save
ggsave(
  "proton_flux_plot.tif",
  plot   = proton_flux_plot,
  device = "tiff",
  width  = 180,      
  height = 160,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw")

# -------------------------------------------------------------------------------
# statistics proton flux
# -------------------------------------------------------------------------------
glimpse(proton_flux)
summary_table_pf <- proton_flux %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_pf = mean(proton_flux_umol_m2_s, na.rm = TRUE),
    sd_pf = sd(proton_flux_umol_m2_s, na.rm = TRUE),
    count = n()
  )
print(summary_table_pf)
glimpse(summary_table_pf)
hist(proton_flux$proton_flux_umol_m2_s)
# not normal, will try robust lm and transformation of residuals

# Fit a linear mixed-effects model
proton_flux_lmm_interact <- lmer(proton_flux_umol_m2_s ~ species * treatment * condition + (1 | genotype), data = proton_flux)
summary(proton_flux_lmm_interact)

proton_flux_lmm_additive <- lmer(proton_flux_umol_m2_s ~ treatment + species + condition + (1 | genotype), data = proton_flux)
summary(proton_flux_lmm_additive)

# Additive with lowest AIC, but fits singularly, removing the genotype random factor
AIC(proton_flux_lmm_interact, proton_flux_lmm_additive) 

# using linear model
proton_flux_lm_additive <- lm(proton_flux_umol_m2_s ~ treatment + species + condition, data = proton_flux)
summary(proton_flux_lm_additive)

proton_flux_lm_interact <- lm(proton_flux_umol_m2_s ~ treatment * species * condition, data = proton_flux)
summary(proton_flux_lm_interact)

AIC(proton_flux_lm_additive, proton_flux_lm_interact) 

# lowest AIC model is with interactions 
par(mfrow = c(2,2))
plot(proton_flux_lm_interact)
shapiro.test(resid(proton_flux_lm_interact))

# slightly non-normal data, running an influence test and robust lm to test
infl <- influence.measures(proton_flux_lm_interact)
summary(infl)
# No influential data
# Running cooks dist checks
cooks <- cooks.distance(proton_flux_lm_interact)
plot(cooks, type = "h", ylab = "Cook's distance")
abline(h = 4/length(cooks), col = "red", lty = 2) 

influencePlot(proton_flux_lm_interact,
              id.method = "identify",
              main = "Influence Plot",
              sub = "Circle size ~ Cook's Distance")
avPlots(proton_flux_lm_interact)

# Slightly influential 
# Running robust lm to identify if condition still remains significant
lm_robust <- rlm(proton_flux_umol_m2_s ~ treatment * species * condition, data = proton_flux)
summary(lm_robust)
# still significant but ensuring significance through transformation

# Deciding to transform data based from Yeo-Johnson transformation 
# Yeo–Johnson inverse (keeps sign; works with any real z)
inv_yj <- function(z, lambda, eps = 1e-8) {
  ifelse(
    z >= 0,
    if (abs(lambda) > eps) (lambda * z + 1)^(1 / lambda) - 1 else exp(z) - 1,
    if (abs(2 - lambda) > eps) 1 - (1 - (2 - lambda) * z)^(1 / (2 - lambda)) else 1 - exp(-z)
  )
}

# estimate Yeo–Johnson lambda
yj <- powerTransform(
  proton_flux_umol_m2_s ~ treatment * species * condition,
  data   = proton_flux,
  family = "yjPower"
)
lam <- yj$lambda
print(summary(yj))

# transform response & fit interaction model 
proton_flux <- proton_flux %>%
  mutate(pf_yj = yjPower(proton_flux_umol_m2_s, lam))

lm_yj <- lm(pf_yj ~ treatment * species * condition, data = proton_flux)
print(summary(lm_yj))

# diagnostics
oldpar <- par(no.readonly = TRUE)
par(mfrow = c(2, 2))
plot(lm_yj)                        
par(oldpar)
print(shapiro.test(resid(lm_yj)))  

# estimated marginal means & back-transform
emm_yj <- emmeans(lm_yj, ~ species * treatment * condition)  

emm_bt <- as.data.frame(emm_yj) %>%
  mutate(
    response = inv_yj(emmean,   lam),
    lower.CL = inv_yj(lower.CL, lam),
    upper.CL = inv_yj(upper.CL, lam)
  )
# view back-transformed EMMs on original units:
emm_bt

# pairwise contrasts (Bonferroni)
pair_all <- pairs(emm_yj, adjust = "bonferroni")
pair_df  <- as.data.frame(pair_all)

# significant contrasts at alpha = 0.05, sorted by p-value
sig_pairs <- pair_df %>%
  filter(p.value < 0.05) %>%
  arrange(p.value)
# view
sig_pairs

# significant letter
cld_tbl <- multcomp::cld(
  emm_yj,
  adjust = "bonferroni",  
  alpha  = 0.05,
  Letters = letters,
  sort = FALSE            
)
# view
cld_tbl

# calculate perecent change
# raw group means (original units)
grp_means <- proton_flux %>%
  dplyr::group_by(species, treatment, condition) %>%
  dplyr::summarise(mean_raw = mean(proton_flux_umol_m2_s, na.rm = TRUE), .groups = "drop")

# percent change (lhs vs rhs) using raw means
pct_simple_raw <- sig_pairs %>%
  dplyr::mutate(contrast = as.character(contrast)) %>%
  tidyr::separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  tidyr::separate(lhs, into = c("sp1","trt1","cond1"), sep = " ", remove = FALSE) %>%
  tidyr::separate(rhs, into = c("sp2","trt2","cond2"), sep = " ", remove = FALSE) %>%
  dplyr::left_join(
    grp_means %>% dplyr::rename(mean1 = mean_raw),
    by = c("sp1"="species","trt1"="treatment","cond1"="condition")
  ) %>%
  dplyr::left_join(
    grp_means %>% dplyr::rename(mean2 = mean_raw),
    by = c("sp2"="species","trt2"="treatment","cond2"="condition")
  ) %>%
  dplyr::transmute(
    contrast, mean1, mean2,
    pct_change = 100 * (mean1 - mean2) /
      dplyr::if_else(abs(mean2) < 1e-12, NA_real_, mean2)  # % vs RHS, guard near-zero
  )

pct_simple_raw

# supplementary info - create table of reported interaction statistics
fmt_species <- function(x) {
  parts <- str_split_fixed(x, "\\.", 2)
  genus_i <- toupper(parts[,1])
  epithet <- parts[,2]
  paste0("*", genus_i, ". ", epithet, "*")
}

fmt_treatment <- function(x) ifelse(x == "oa", "↑ pCO₂", x)
fmt_condition <- function(x) str_to_title(x)

sig_pairs_tbl <- sig_pairs %>%
  mutate(contrast = as.character(contrast)) %>%
  separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  separate(lhs, into = c("Species_A","Treatment_A","Condition_A"), sep = " ", remove = FALSE) %>%
  separate(rhs, into = c("Species_B","Treatment_B","Condition_B"), sep = " ", remove = FALSE) %>%
  transmute(
    `Group A` = paste(
      fmt_species(Species_A),
      fmt_treatment(Treatment_A),
      fmt_condition(Condition_A),
      sep = " - "
    ),
    `Group B` = paste(
      fmt_species(Species_B),
      fmt_treatment(Treatment_B),
      fmt_condition(Condition_B),
      sep = " - "
    ),
    `Δ (YJ scale)` = estimate,
    SE, df, t = t.ratio, `p (Bonferroni)` = p.value
  ) %>%
  mutate(
    `Δ (YJ scale)`   = signif(`Δ (YJ scale)`, 3),
    SE               = signif(SE, 3),
    df               = round(df, 1),
    t                = signif(t, 3),
    `p (Bonferroni)` = ifelse(`p (Bonferroni)` < 1e-4, "<0.0001",
                              formatC(`p (Bonferroni)`, format = "f", digits = 4))
  )

# final table
sig_pairs_gt_h <- sig_pairs_tbl %>%
  gt() %>%
  fmt_markdown(columns = c(`Group A`, `Group B`)) %>%
  tab_header(
    title = md("**Significant pairwise contrasts (Bonferroni-adjusted, α = 0.05)**"),
    subtitle = "Model: LM on Yeo–Johnson–transformed proton flux; estimates on transformed scale"
  ) %>%
  cols_align(columns = c(`Group A`, `Group B`), align = "left") %>%
  cols_align(columns = c(`Δ (YJ scale)`, SE, df, t, `p (Bonferroni)`), align = "right") %>%
  tab_options(table.font.size = "small")

sig_pairs_gt_h

gt::gtsave(
  sig_pairs_gt_h,
  filename = "sig_pairs_table_hplus.docx",  
  vwidth   = 1600,   
  vheight  = 0,      
  zoom     = 2,      
  expand   = 10      
)
# -------------------------------------------------------------------------------
# This concludes the analysis and figure generation of proton flux and CBL thickness
# -------------------------------------------------------------------------------
# -------------------------------------------------------------------------------
# Generation of O2 df
# -------------------------------------------------------------------------------
profiles_data_o2 <- 
  profiles_data %>%
  filter(measure == "o2")
# qc data
glimpse(profiles_data_o2)

# -------------------------------------------------------------------------------
# CBL thickness for [O2]
# -------------------------------------------------------------------------------
cbl_thickness_o2 <- 
  profiles_data_o2 %>%
  group_by(species, treatment, condition, genotype) %>%
  summarize({
    df <- pick(everything()) %>%
      filter(!is.na(value), value > 0)
    
    bulks <- unique(df$bulk)
    if (nrow(df) < 2) 
    {
      return(tibble(cbl_thickness = NA_real_, r2 = NA_real_))
    }
    
    fit <- lm(log10(value) ~ distance_um, data = df)
    pred <- predict(fit, newdata = df)
    bulk_log <- log10(bulks)
    
    idx <- which.min(abs(pred - bulk_log))
    
    tibble(
      cbl_thickness = df$distance_um[idx],
      r2            = summary(fit)$r.squared
    )
  }, .groups = "drop")

# qc data
glimpse(cbl_thickness_o2)

# -------------------------------------------------------------------------------
# plot the data
# -------------------------------------------------------------------------------
cbl_thickness_o2 <- cbl_thickness_o2 %>%
  mutate(
    species   = fct_relevel(species, "m.cap", "p.acuta"),
    treatment = fct_relevel(treatment, "control", "oa"),
    condition = fct_relevel(condition, "dark", "light"),
    x_key = interaction(species, condition, treatment, sep = ".")
  )

x_levels <- c("m.cap.dark.control",  "m.cap.dark.oa",
              "m.cap.light.control", "m.cap.light.oa",
              "p.acuta.dark.control","p.acuta.dark.oa",
              "p.acuta.light.control","p.acuta.light.oa")

y_max <- max(cbl_thickness_o2$cbl_thickness, na.rm = TRUE)

# plot
cbl_thick_o2 <- ggplot(
  cbl_thickness_o2 %>% mutate(x_key = factor(x_key, levels = x_levels)),
  aes(x = x_key, y = cbl_thickness)
) +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = 0, ymax = y_max,
           fill = "grey95") +
  annotate("rect", xmin = 4.5, xmax = 6.5, ymin = 0, ymax = y_max,
           fill = "grey95") +
  geom_vline(xintercept = 4.5, linetype = "dashed", linewidth = 0.4) +
  geom_boxplot(aes(fill = treatment), width = 0.7,
               outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.4, color = "black") +
  scale_fill_manual(
    name = NULL,
    breaks = c("control","oa"),
    labels = c("Control", expression("\u2191 pCO"[2])),
    values = c("control" = "white", "oa" = "grey40")
  ) +
  scale_x_discrete(limits = x_levels, labels = rep("", length(x_levels))) +
  labs(
    y = expression(bold("[" * O[2] * "] CBL Thickness (" * mu * "m)")),
    x = NULL
  ) +
  coord_cartesian(clip = "on") +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 12)),
    axis.text.y  = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.key.height = unit(12, "pt"),
    plot.margin = margin(10, 20, 30, 10)
  ) +
  annotate("text", x = 1.5, y = -0.045*y_max, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 3.5, y = -0.045*y_max, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 5.5, y = -0.045*y_max, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 7.5, y = -0.045*y_max, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 2.5, y = -0.11*y_max,
           label = "italic(M.~capitata)", parse = TRUE, vjust = 1, size = 4.2) +
  annotate("text", x = 6.5, y = -0.11*y_max,
           label = "italic(P.~acuta)", parse = TRUE, vjust = 1, size = 4.2) +
  # figure annotations
  annotate("text", x = 0.6, y = 0.98*y_max, label = "a", size = 5) +
  annotate("text", x = 4.8, y = 0.98*y_max, label = "b", size = 5) 


cbl_thick_o2

# save
ggsave(
  "cbl_thick_o2.tif",
  plot   = cbl_thick_o2,
  device = "tiff",
  width  = 180,      
  height = 120,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw"  
)

# -------------------------------------------------------------------------------
# statistics CBL thickness O2
# -------------------------------------------------------------------------------
summary_table_o2 <- cbl_thickness_o2 %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_thickness = mean(cbl_thickness, na.rm = TRUE),
    sd_thickness = sd(cbl_thickness, na.rm = TRUE),
    count = n()
  )
print(summary_table_o2)
glimpse(summary_table_o2)

# hypothesis testing
# global model
g_o2_interact <- lmer(cbl_thickness ~ species * treatment * condition + (1|genotype), data = cbl_thickness_o2)
g_o2_additive <- lmer(cbl_thickness ~ species + treatment + condition + (1|genotype), data = cbl_thickness_o2)

summary(g_o2_interact)
summary(g_o2_additive)

AIC(g_o2_interact, g_o2_additive)

g_o2_interact <- lmer(cbl_thickness ~ treatment * species *  condition + (1|genotype), data = cbl_thickness_o2)
g_o2_additive <- lmer(cbl_thickness ~ treatment + species + condition + (1|genotype), data = cbl_thickness_o2)

summary(g_o2_interact)
summary(g_o2_additive)

AIC(g_o2_interact, g_o2_additive)

# best AIC is the interaction model - order of variables does not effect
# checking diagnostics
par(mfrow = c(1,2))
plot(fitted(g_o2_interact), resid(g_o2_interact),
     xlab = "Fitted", ylab = "Residuals"); abline(h = 0, lty = 2)
qqnorm(resid(g_o2_interact)); qqline(resid(g_o2_interact))
par(mfrow = c(1,1))

shapiro.test(resid(g_o2_interact)) 

# residual data are normal - no significant values

# -------------------------------------------------------------------------------
# Oxygen flux analysis (O2): J = -D * d[O2]/dx
# Units:
#   D:        cm^2/s
#   distance: cm   (distance_um / 1e4)
#   [O2]:     µM   (value [mg/L] * 31.25)
#   J:        µmol m^-2 s^-1
# Requires: profiles_with_cbl_o2 (with distance_um, value [mg/L], cbl_thickness)
# -------------------------------------------------------------------------------
# Attach CBL thickness
profiles_with_cbl_o2 <- profiles_data_o2 %>%
  dplyr::left_join(
    cbl_thickness_o2 %>%
      dplyr::select(species, treatment, condition, genotype, cbl_thickness),
    by = c("species","treatment","condition","genotype")
  )

glimpse(profiles_with_cbl_o2)


# Diffusion coefficient for O2 at S=35, T=26.5 °C
O2_D_cm2_s <- 2.2e-5

# Flux per profile, trimming to CBL; fallback to the nearest positive (110 µm) when CBL == 0
oxygen_flux <- profiles_with_cbl_o2 %>%
  dplyr::mutate(
    distance_cm = distance_um / 1e4,
    O2_uM       = value * 31.25   # convert mg/L -> µM
  ) %>%
  dplyr::group_by(species, treatment, condition, genotype) %>%
  dplyr::group_modify(~{
    dat <- .x %>%
      dplyr::select(distance_cm, O2_uM, cbl_thickness) %>%
      tidyr::drop_na(distance_cm, O2_uM)
    
    # CBL window
    cbl_vals <- dat$cbl_thickness[!is.na(dat$cbl_thickness)]
    cbl_um   <- if (length(cbl_vals)) unique(cbl_vals)[1] else NA_real_
    
    min_pos_cm <- suppressWarnings(min(dat$distance_cm[dat$distance_cm > 0], na.rm = TRUE))
    if (!is.finite(min_pos_cm)) min_pos_cm <- Inf
    
    if (is.finite(cbl_um) && cbl_um > 0) {
      cbl_used_cm <- cbl_um / 1e4
    } else {
      cbl_used_cm <- min_pos_cm
    }
    
    dat <- dplyr::filter(dat, distance_cm <= cbl_used_cm)
    
    if (nrow(dat) > 1 &&
        dplyr::n_distinct(dat[["distance_cm"]]) > 1 &&
        dplyr::n_distinct(dat[["O2_uM"]])       > 1) {
      
      fit   <- stats::lm(O2_uM ~ distance_cm, data = dat)
      slope <- unname(stats::coef(fit)[["distance_cm"]])  
      flux  <- - O2_D_cm2_s * slope * 1e4                    
      
      dplyr::tibble(
        oxygen_flux_umol_m2_s = flux,
        slope_uM_per_cm       = slope,
        n_points              = nrow(dat),
        r2                    = summary(fit)$r.squared,
        cbl_used_cm           = cbl_used_cm
      )
    } else {
      dplyr::tibble(
        oxygen_flux_umol_m2_s = NA_real_,
        slope_uM_per_cm       = NA_real_,
        n_points              = nrow(dat),
        r2                    = NA_real_,
        cbl_used_cm           = cbl_used_cm
      )
    }
  }) %>%
  dplyr::ungroup()

glimpse(oxygen_flux)


# plot the data
flux_df <- oxygen_flux %>%
  filter(!is.na(oxygen_flux_umol_m2_s)) %>%
  mutate(
    species   = fct_relevel(species, "m.cap", "p.acuta"),
    treatment = fct_relevel(treatment, "control", "oa"),
    condition = fct_relevel(condition, "dark", "light"),
    x_key     = interaction(species, condition, treatment, sep = ".")
  )

x_levels <- c("m.cap.dark.control",  "m.cap.dark.oa",
              "m.cap.light.control", "m.cap.light.oa",
              "p.acuta.dark.control","p.acuta.dark.oa",
              "p.acuta.light.control","p.acuta.light.oa")

flux_df <- flux_df %>% mutate(x_key = factor(x_key, levels = x_levels))

# Y-range 
y_min <- min(flux_df$oxygen_flux_umol_m2_s, na.rm = TRUE)
y_max <- max(flux_df$oxygen_flux_umol_m2_s, na.rm = TRUE)
y_rng <- y_max - y_min
pad   <- if (is.finite(y_rng) && y_rng > 0) 0.10 * y_rng else 1

# plot

y_arrow_up   <-  420   # green arrow 
y_arrow_down <- -200   # red arrow 

oxygen_flux_plot <-
  ggplot(flux_df, aes(x = x_key, y = oxygen_flux_umol_m2_s)) +
  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = y_min, ymax = y_max, fill = "grey95") +
  annotate("rect", xmin = 4.5, xmax = 6.5, ymin = y_min, ymax = y_max, fill = "grey95") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey40") +
  geom_boxplot(aes(fill = treatment), width = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.4, color = "black") +
  annotate("segment",
           x = 4.5, xend = 4.5, y = 0, yend = y_arrow_up,
           colour = "forestgreen", linewidth = 1.5,
           arrow = arrow(length = grid::unit(9, "pt"), type = "closed")) +
  annotate("segment",
           x = 4.5, xend = 4.5, y = 0, yend = y_arrow_down,
           colour = "#cc0000", linewidth = 1.5,
           arrow = arrow(length = grid::unit(9, "pt"), type = "closed")) +
  
  scale_fill_manual(
    name   = NULL,
    breaks = c("control","oa"),
    labels = c("Control", expression("\u2191 pCO"[2])),
    values = c("control" = "white", "oa" = "grey40")
  ) +
  scale_x_discrete(limits = x_levels, labels = rep("", length(x_levels))) +
  scale_y_continuous(labels = function(x) format(x, trim = TRUE, scientific = FALSE)) +
  labs(
    y = expression(bold("Oxygen flux ("*mu*"mol "*m^{-2}*" "*s^{-1}*")")),
    x = NULL
  ) +
  coord_cartesian(
    ylim = c(min(y_min - pad, y_arrow_down), max(y_max, y_arrow_up)),
    clip = "off"
  ) +
  theme_classic(base_size = 14, base_family = "sans") +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 12)),
    axis.text.y  = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.key.height = unit(12, "pt"),
    plot.margin = margin(10, 20, 40, 10)
  ) +
  
  annotate("text", x = 1.5, y = y_min - 0.06*y_rng, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 3.5, y = y_min - 0.06*y_rng, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 5.5, y = y_min - 0.06*y_rng, label = "Dark",  vjust = 1, size = 4) +
  annotate("text", x = 7.5, y = y_min - 0.06*y_rng, label = "Light", vjust = 1, size = 4) +
  annotate("text", x = 2.5, y = y_min - 0.12*y_rng,
           label = "italic(M.~capitata)", parse = TRUE, vjust = 1, size = 4.2) +
  annotate("text", x = 6.5, y = y_min - 0.12*y_rng,
           label = "italic(P.~acuta)", parse = TRUE, vjust = 1, size = 4.2) +
  # figure annotations
  annotate("text", x = 0.6, y = 0.98*y_max, label = "a", size = 5) +
  annotate("text", x = 5.2, y = 0.98*y_max, label = "b", size = 5) +
  
  # significant annotations
  annotate("text", x = 1, y = -200, label = "ab", size = 3) +
  annotate("text", x = 2, y = -200, label = "ab", size = 3) +
  annotate("text", x = 3, y = -200, label = "d", size = 3) +
  annotate("text", x = 4, y = -200, label = "bd", size = 3) +
  annotate("text", x = 5, y = -200, label = "c", size = 3) +
  annotate("text", x = 6, y = -200, label = "ac", size = 3) +
  annotate("text", x = 7, y = -200, label = "d", size = 3) +
  annotate("text", x = 8, y = -200, label = "e", size = 3)

oxygen_flux_plot

# save
ggsave(
  "oxygen_flux_plot.tif",
  plot   = oxygen_flux_plot,
  device = "tiff",
  width  = 180,      
  height = 160,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw")

# -------------------------------------------------------------------------------
# statistics oxygen flux
# -------------------------------------------------------------------------------
summary_table_of <- oxygen_flux %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_pf = mean(oxygen_flux_umol_m2_s, na.rm = TRUE),
    sd_pf = sd(oxygen_flux_umol_m2_s, na.rm = TRUE),
    count = n()
  )
print(summary_table_of)
glimpse(summary_table_of)
hist(oxygen_flux$oxygen_flux_umol_m2_s)
# not normal, will try robust lm and transformation of residuals

# Fit a linear mixed-effects model
oxygen_flux_lmm_interact <- lmer(oxygen_flux_umol_m2_s ~ species * treatment * condition + (1 | genotype), data = oxygen_flux)
summary(oxygen_flux_lmm_interact)

oxygen_flux_lmm_additive <- lmer(oxygen_flux_umol_m2_s ~ treatment + species + condition + (1 | genotype), data = oxygen_flux)
summary(oxygen_flux_lmm_additive)

# interaction with lowest AIC, but fits singularly, removing the genotype random factor
AIC(oxygen_flux_lmm_interact, oxygen_flux_lmm_additive) 

# using linear model
oxygen_flux_lm_additive <- lm(oxygen_flux_umol_m2_s ~ treatment + species + condition, data = oxygen_flux)
summary(proton_flux_lm_additive)

oxygen_flux_lm_interact <- lm(oxygen_flux_umol_m2_s ~ treatment * species * condition, data = oxygen_flux)
summary(proton_flux_lm_interact)

AIC(oxygen_flux_lm_additive, oxygen_flux_lm_interact) 

# lowest AIC model is with interactions 
par(mfrow = c(2,2))
plot(oxygen_flux_lm_interact)
shapiro.test(resid(oxygen_flux_lm_interact))
#residuals meet assumptions

# Post-hoc
emm_oxy <- emmeans(
  oxygen_flux_lm_interact,
  ~ species * treatment * condition,    
  type = "response"                     
)

# View back-transformed EMMs
emm_oxy

# pairwise contrasts
pair_all <- pairs(emm_oxy, adjust = "bonferroni")
pair_df  <- as.data.frame(pair_all)

# significant contrasts at alpha = 0.05, sorted by p
sig_pairs <- pair_df %>%
  filter(p.value < 0.05) %>%
  arrange(p.value)

sig_pairs

# compact letter display 
cld_tbl <- multcomp::cld(
  emm_oxy,
  adjust = "bonferroni",
  alpha  = 0.05,
  Letters = letters,
  sort = FALSE
)
cld_tbl

# simple % change using raw group means 
grp_means <- oxygen_flux %>%
  group_by(species, treatment, condition) %>%
  summarise(mean_raw = mean(oxygen_flux_umol_m2_s, na.rm = TRUE), .groups = "drop")

pct_simple_raw <- sig_pairs %>%
  mutate(contrast = as.character(contrast)) %>%
  separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  separate(lhs, into = c("sp1","trt1","cond1"), sep = " ", remove = FALSE) %>%
  separate(rhs, into = c("sp2","trt2","cond2"), sep = " ", remove = FALSE) %>%
  left_join(grp_means %>% rename(mean1 = mean_raw),
            by = c("sp1"="species","trt1"="treatment","cond1"="condition")) %>%
  left_join(grp_means %>% rename(mean2 = mean_raw),
            by = c("sp2"="species","trt2"="treatment","cond2"="condition")) %>%
  transmute(
    contrast, mean1, mean2,
    pct_change = 100 * (mean1 - mean2) /
      if_else(abs(mean2) < 1e-12, NA_real_, mean2)   
  )

pct_simple_raw

# nicely formatted table of significant contrasts
fmt_species <- function(x) {
  parts <- str_split_fixed(x, "\\.", 2)
  genus_i <- toupper(parts[,1])
  epithet <- parts[,2]
  paste0("*", genus_i, ". ", epithet, "*")
}
fmt_treatment <- function(x) ifelse(x == "oa", "↑ pCO₂", x)
fmt_condition <- function(x) str_to_title(x)

sig_pairs_tbl <- sig_pairs %>%
  mutate(contrast = as.character(contrast)) %>%
  separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  separate(lhs, into = c("Species_A","Treatment_A","Condition_A"), sep = " ", remove = FALSE) %>%
  separate(rhs, into = c("Species_B","Treatment_B","Condition_B"), sep = " ", remove = FALSE) %>%
  transmute(
    `Group A` = paste(
      fmt_species(Species_A),
      fmt_treatment(Treatment_A),
      fmt_condition(Condition_A),
      sep = " - "
    ),
    `Group B` = paste(
      fmt_species(Species_B),
      fmt_treatment(Treatment_B),
      fmt_condition(Condition_B),
      sep = " - "
    ),
    `Δ (response scale)` = estimate,   
    SE, df, t = t.ratio, `p (Bonferroni)` = p.value
  ) %>%
  mutate(
    `Δ (response scale)` = signif(`Δ (response scale)`, 3),
    SE                   = signif(SE, 3),
    df                   = round(df, 1),
    t                    = signif(t, 3),
    `p (Bonferroni)`     = ifelse(`p (Bonferroni)` < 1e-4, "<0.0001",
                                  formatC(`p (Bonferroni)`, format = "f", digits = 4))
  )

sig_pairs_gt_o2 <- sig_pairs_tbl %>%
  gt() %>%
  fmt_markdown(columns = c(`Group A`, `Group B`)) %>%
  tab_header(
    title = md("**Significant pairwise contrasts (Bonferroni-adjusted, α = 0.05)**"),
    subtitle = "Model: LM on oxygen flux; estimates on response (original) scale"
  ) %>%
  cols_align(columns = c(`Group A`, `Group B`), align = "left") %>%
  cols_align(columns = c(`Δ (response scale)`, SE, df, t, `p (Bonferroni)`), align = "right") %>%
  tab_options(table.font.size = "small")

sig_pairs_gt_o2

# save
gt::gtsave(
  sig_pairs_gt_o2,
  filename = "sig_pairs_table_o2.docx",  
  vwidth   = 1600,   
  vheight  = 0,      
  zoom     = 2,      
  expand   = 10 )    



# -------------------------------------------------------------------------------
# Surface (0 um) pH & O2: genotype slopes + mean +/- SE, patchworked 
# -------------------------------------------------------------------------------
# prep
surf <- profiles_data %>%
  dplyr::filter(distance_um == 0) %>%
  dplyr::mutate(measure_lc = tolower(measure)) %>%
  dplyr::filter(measure_lc %in% c("ph","o2")) %>%
  dplyr::mutate(
    treatment  = factor(treatment, levels = c("control","oa")),
    condition  = factor(condition, levels = c("dark","light"),
                        labels = c("Dark","Light")),
    measure    = ifelse(measure_lc == "ph","pH","O2"),
    species_lab = dplyr::recode(
      species,
      "m.cap"   = "italic(M.~capitata)",
      "p.acuta" = "italic(P.~acuta)"
    ),
    species_lab = factor(
      species_lab,
      levels = c("italic(M.~capitata)", "italic(P.~acuta)")
    )
  )

# mean +/- SE 
surf_sum <- surf %>%
  dplyr::group_by(species_lab, treatment, condition, measure) %>%
  dplyr::summarise(
    n = dplyr::n(),
    mean = mean(value, na.rm = TRUE),
    se   = sd(value,  na.rm = TRUE) / sqrt(n),
    .groups = "drop"
  )

# plot function 
slope_one <- function(data_measure, y_lab) {
  dd    <- surf    %>% dplyr::filter(measure == data_measure) %>% droplevels()
  means <- surf_sum %>% dplyr::filter(measure == data_measure) %>% droplevels()
  
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1.5, ymin = -Inf, ymax = Inf,
             fill = "grey95") +
    geom_line(
      data = dd,
      aes(x = condition, y = value,
          group = interaction(species_lab, treatment, genotype),
          linetype = factor(genotype), color = treatment),
      alpha = 0.5, linewidth = 0.6
    ) +
    geom_errorbar(
      data = means,
      aes(x = condition, ymin = mean - se, ymax = mean + se, color = treatment),
      width = 0.12, position = position_dodge(width = 0.35), linewidth = 0.7
    ) +
    geom_point(
      data = means,
      aes(x = condition, y = mean, fill = treatment),
      position = position_dodge(width = 0.35),
      shape = 21, size = 3.5, color = "black"
    ) +
    facet_grid(. ~ species_lab, labeller = labeller(species_lab = label_parsed),
               scales = "free_y") +
    scale_x_discrete(limits = c("Dark","Light"), drop = FALSE) +
    scale_color_manual(
      name = NULL,
      breaks = c("control","oa"),
      labels = c("Control", expression("\u2191 pCO"[2])),
      values = c("control"="#581845","oa"="#FF5733")
    ) +
    scale_fill_manual(
      name = NULL,
      breaks = c("control","oa"),
      labels = c("Control", expression("\u2191 pCO"[2])),
      values = c("control"="#581845","oa"="#FF5733")
    ) +
    labs(x = NULL, y = y_lab, linetype = "Genotype") +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x  = element_text(margin = margin(t = 8), face = "bold"),
      axis.text.y  = element_text(size = 12, face = "bold"),
      axis.title.y = element_text(size = 14, face = "bold"),
      strip.text   = element_text(size = 12, face = "bold"),
      legend.text  = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      strip.background = element_blank()
    )
}

p_ph_slope <- slope_one("pH", expression(bold("Surface pH"[T]))) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

p_o2_slope <- slope_one("O2", expression(bold("Surface [O"[2]*"] (mg L"^-1*")"))) +
  theme(strip.text = element_blank())


# facet letters
facet_labs_ph <- data.frame(
  species_lab = c("italic(M.~capitata)", "italic(P.~acuta)"),
  lab = c("a", "b"),
  x = factor("Dark", levels = c("Dark","Light")),
  y = Inf
)

facet_labs_o2 <- data.frame(
  species_lab = c("italic(M.~capitata)", "italic(P.~acuta)"),
  lab = c("c", "d"),
  x = factor("Dark", levels = c("Dark","Light")),
  y = Inf
)

p_ph_slope <- p_ph_slope +
  geom_text(
    data = facet_labs_ph,
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    hjust = 8, vjust = 1.15,
    fontface = "bold", size = 4
  )

p_o2_slope <- p_o2_slope +
  geom_text(
    data = facet_labs_o2,
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    hjust = 8, vjust = 1.15,
    fontface = "bold", size = 4
  )

# re-combine
surf_ph_o2_plot <-
(p_ph_slope / p_o2_slope) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

surf_ph_o2_plot

# save
ggsave(
  "surf_ph_o2_plot.tif",
  plot   = surf_ph_o2_plot,
  device = "tiff",
  width  = 180,      
  height = 200,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw")

# -------------------------------------------------------------------------------
# Surface statistics
# -------------------------------------------------------------------------------
# summary stats o2
summary_table_surf_o2 <- surf %>%
  filter(measure == "O2") %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_o2 = mean(value, na.rm = TRUE),
    sd_o2 = sd(value, na.rm = TRUE),
    count = n()
  )
print(summary_table_surf_o2)
glimpse(summary_table_surf_o2)

#summary stats ph
summary_table_surf_ph <- surf %>%
  filter(measure == "pH") %>%
  group_by(species, treatment, condition) %>%
  summarize(
    mean_ph = mean(value, na.rm = TRUE),
    sd_ph = sd(value, na.rm = TRUE),
    count = n()
  )
print(summary_table_surf_ph)
glimpse(summary_table_surf_ph)

# create two df for stats
surf_o2 <-
  surf %>%
  filter(measure == "O2")
glimpse(surf_o2)

surf_ph <-
  surf %>%
  filter(measure == "pH")
glimpse(surf_ph)

# fit a linear mixed-effects model (o2)
oxygen_surf_lmm_interact <- lmer(value ~  treatment * species * condition + (1 | genotype), data = surf_o2)
summary(oxygen_surf_lmm_interact)

oxygen_surf_lmm_additive <- lmer(value ~ treatment + species + condition + (1 | genotype), data = surf_o2)
summary(oxygen_surf_lmm_additive)

# interaction with lowest AIC, additive fits singularly but has a higher AIC
# keeping interaction as our model
AIC(oxygen_surf_lmm_interact, oxygen_surf_lmm_additive) 

par(mfrow = c(2,2))
plot(oxygen_surf_lmm_interact)
shapiro.test(resid(oxygen_surf_lmm_interact))
# is normal and residuals look good

# fit a linear mixed-effects model (ph)
ph_surf_lmm_interact <- lmer(value ~ treatment * species * condition + (1 | genotype), data = surf_ph)
summary(ph_surf_lmm_interact)

ph_surf_lmm_additive <- lmer(value ~ treatment + species + condition + (1 | genotype), data = surf_ph)
summary(ph_surf_lmm_additive)

# lowest AIC is the interaction model
AIC(ph_surf_lmm_interact, ph_surf_lmm_additive) 

par(mfrow = c(2,2))
plot(ph_surf_lmm_interact)
shapiro.test(resid(ph_surf_lmm_interact))
# data are normal and residuals look good

# pairs analysis for O2
# Post-hoc
emm_o2_surf <- emmeans(
  oxygen_surf_lmm_interact,
  ~ species * treatment * condition,    
  type = "response"                     
)

# view back-transformed EMMs
emm_o2_surf

# pairwise contrasts
pair_all_o2_surf <- pairs(emm_o2_surf, adjust = "bonferroni")
pair_all_o2_surf_df  <- as.data.frame(pair_all_o2_surf)

# significant contrasts at alpha = 0.05, sorted by p
sig_pairs_o2_surf <- pair_all_o2_surf_df %>%
  filter(p.value < 0.05) %>%
  arrange(p.value)

sig_pairs_o2_surf

# compact letter display 
cld_tbl_o2_surf <- multcomp::cld(
  emm_o2_surf,
  adjust = "bonferroni",
  alpha  = 0.05,
  Letters = letters,
  sort = FALSE
)
cld_tbl_o2_surf

# pairs analysis for ph
# Post-hoc
emm_ph_surf <- emmeans(
  ph_surf_lmm_interact,
  ~ species * treatment * condition,    
  type = "response"                     
)

# View back-transformed EMMs
emm_ph_surf

# pairwise contrasts
pair_all_ph_surf <- pairs(emm_ph_surf, adjust = "bonferroni")
pair_all_ph_surf_df  <- as.data.frame(pair_all_ph_surf)

# significant contrasts at alpha = 0.05, sorted by p
sig_pairs_ph_surf <- pair_all_ph_surf_df %>%
  filter(p.value < 0.05) %>%
  arrange(p.value)

sig_pairs_ph_surf

# compact letter display 
cld_tbl_ph_surf <- multcomp::cld(
  emm_ph_surf,
  adjust = "bonferroni",
  alpha  = 0.05,
  Letters = letters,
  sort = FALSE
)

#for plot
glimpse(cld_tbl_ph_surf)
glimpse(cld_tbl_o2_surf)


# formatted table of significant contrasts
fmt_species <- function(x) {
  parts <- str_split_fixed(x, "\\.", 2)
  genus_i <- toupper(parts[,1])
  epithet <- parts[,2]
  paste0("*", genus_i, ". ", epithet, "*")
}
fmt_treatment <- function(x) ifelse(x == "oa", "↑ pCO₂", x)
fmt_condition <- function(x) str_to_title(x)

sig_pairs_tbl <- sig_pairs_o2_surf %>%
  mutate(contrast = as.character(contrast)) %>%
  separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  separate(lhs, into = c("Species_A","Treatment_A","Condition_A"), sep = " ", remove = FALSE) %>%
  separate(rhs, into = c("Species_B","Treatment_B","Condition_B"), sep = " ", remove = FALSE) %>%
  transmute(
    `Group A` = paste(
      fmt_species(Species_A),
      fmt_treatment(Treatment_A),
      fmt_condition(Condition_A),
      sep = " - "
    ),
    `Group B` = paste(
      fmt_species(Species_B),
      fmt_treatment(Treatment_B),
      fmt_condition(Condition_B),
      sep = " - "
    ),
    `Δ (response scale)` = estimate,   
    SE, df, t = t.ratio, `p (Bonferroni)` = p.value
  ) %>%
  mutate(
    `Δ (response scale)` = signif(`Δ (response scale)`, 3),
    SE                   = signif(SE, 3),
    df                   = round(df, 1),
    t                    = signif(t, 3),
    `p (Bonferroni)`     = ifelse(`p (Bonferroni)` < 1e-4, "<0.0001",
                                  formatC(`p (Bonferroni)`, format = "f", digits = 4))
  )

sig_pairs_gt_o2_surf <- sig_pairs_tbl %>%
  gt() %>%
  fmt_markdown(columns = c(`Group A`, `Group B`)) %>%
  tab_header(
    title = md("**Significant pairwise contrasts (Bonferroni-adjusted, α = 0.05)**"),
    subtitle = "Model: LM on oxygen flux; estimates on response (original) scale"
  ) %>%
  cols_align(columns = c(`Group A`, `Group B`), align = "left") %>%
  cols_align(columns = c(`Δ (response scale)`, SE, df, t, `p (Bonferroni)`), align = "right") %>%
  tab_options(table.font.size = "small")

sig_pairs_gt_o2_surf

# save
gt::gtsave(
  sig_pairs_gt_o2_surf,
  filename = "sig_pairs_gt_o2_surf.docx",  
  vwidth   = 1600,   
  vheight  = 0,      
  zoom     = 2,      
  expand   = 10 ) 

# ph table
sig_pairs_tbl <- sig_pairs_ph_surf %>%
  mutate(contrast = as.character(contrast)) %>%
  separate(contrast, into = c("lhs","rhs"), sep = " - ", remove = FALSE) %>%
  separate(lhs, into = c("Species_A","Treatment_A","Condition_A"), sep = " ", remove = FALSE) %>%
  separate(rhs, into = c("Species_B","Treatment_B","Condition_B"), sep = " ", remove = FALSE) %>%
  transmute(
    `Group A` = paste(
      fmt_species(Species_A),
      fmt_treatment(Treatment_A),
      fmt_condition(Condition_A),
      sep = " - "
    ),
    `Group B` = paste(
      fmt_species(Species_B),
      fmt_treatment(Treatment_B),
      fmt_condition(Condition_B),
      sep = " - "
    ),
    `Δ (response scale)` = estimate,   
    SE, df, t = t.ratio, `p (Bonferroni)` = p.value
  ) %>%
  mutate(
    `Δ (response scale)` = signif(`Δ (response scale)`, 3),
    SE                   = signif(SE, 3),
    df                   = round(df, 1),
    t                    = signif(t, 3),
    `p (Bonferroni)`     = ifelse(`p (Bonferroni)` < 1e-4, "<0.0001",
                                  formatC(`p (Bonferroni)`, format = "f", digits = 4))
  )

sig_pairs_gt_ph_surf <- sig_pairs_tbl %>%
  gt() %>%
  fmt_markdown(columns = c(`Group A`, `Group B`)) %>%
  tab_header(
    title = md("**Significant pairwise contrasts (Bonferroni-adjusted, α = 0.05)**"),
    subtitle = "Model: LM on oxygen flux; estimates on response (original) scale"
  ) %>%
  cols_align(columns = c(`Group A`, `Group B`), align = "left") %>%
  cols_align(columns = c(`Δ (response scale)`, SE, df, t, `p (Bonferroni)`), align = "right") %>%
  tab_options(table.font.size = "small")

sig_pairs_gt_ph_surf

# save
gt::gtsave(
  sig_pairs_gt_ph_surf,
  filename = "sig_pairs_gt_ph_surf.docx",  
  vwidth   = 1600,   
  vheight  = 0,      
  zoom     = 2,      
  expand   = 10 ) 

# -------------------------------------------------------------------------------
# Significance letters + scale-aware placement + panel letters
# -------------------------------------------------------------------------------
species_to_lab <- c("m.cap"="italic(M.~capitata)","p.acuta"="italic(P.~acuta)")
.clean_grp <- function(x) gsub("\\s+", "", x)

.compute_panel_ranges <- function(dd) {
  dd %>%
    dplyr::group_by(species_lab) %>%
    dplyr::summarise(
      y_min = min(value, na.rm = TRUE),
      y_max = max(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      y_rng = y_max - y_min,
      y_pad = dplyr::if_else(is.finite(y_rng), 0.035 * y_rng, 0.1)  # ~3.5% of panel height
    )
}

# build sig map 
sig_map_ph <- cld_tbl_ph_surf %>%
  dplyr::mutate(
    species_lab = dplyr::recode(as.character(species), !!!species_to_lab),
    measure = "pH",
    sig = .clean_grp(.group)
  ) %>%
  dplyr::select(species_lab, measure, condition, treatment, sig)

sig_map_o2 <- cld_tbl_o2_surf %>%
  dplyr::mutate(
    species_lab = dplyr::recode(as.character(species), !!!species_to_lab),
    measure = "O2",
    sig = .clean_grp(.group)
  ) %>%
  dplyr::select(species_lab, measure, condition, treatment, sig)

sig_map <- dplyr::bind_rows(sig_map_ph, sig_map_o2)

# join to surf_sum (means +/- SE)
sig_labels <- surf_sum %>%
  dplyr::left_join(sig_map, by = c("species_lab","measure","condition","treatment"))

overrides <- tibble::tribble(
  ~species_lab,            ~measure, ~condition, ~treatment, ~sig_custom, ~pos,    ~y_nudge, ~y_abs,
  "italic(P.~acuta)",      "O2",     "Dark",     "control",  NA,          "above", 0.50,     NA_real_,
  "italic(P.~acuta)",      "pH",     "Dark",     "oa",       NA,          "above", 0.50,     NA_real_
  )

# plotting function
slope_one <- function(data_measure, y_lab) {
  dd     <- surf      %>% dplyr::filter(measure == data_measure) %>% droplevels()
  means  <- surf_sum  %>% dplyr::filter(measure == data_measure) %>% droplevels()
  labs0  <- sig_labels%>% dplyr::filter(measure == data_measure) %>% droplevels()
  ranges <- .compute_panel_ranges(dd)
  
  labs <- labs0 %>%
    dplyr::left_join(ranges, by = "species_lab") %>%
    dplyr::left_join(overrides %>% dplyr::filter(measure == data_measure),
                     by = c("species_lab","measure","condition","treatment")) %>%
    dplyr::mutate(
      sig    = dplyr::coalesce(sig_custom, sig),
      y_auto = dplyr::case_when(
        condition == "Dark"  ~ mean - se - y_pad,   
        condition == "Light" ~ mean + se + y_pad,   
        TRUE ~ mean
      ),
      pos     = dplyr::coalesce(pos, "auto"),
      y_nudge = dplyr::coalesce(y_nudge, 0),
      y_pos   = dplyr::case_when(
        pos == "abs"   ~ dplyr::coalesce(y_abs, y_auto),
        pos == "above" ~ (mean + se + y_pad) + y_nudge * y_pad,
        pos == "below" ~ (mean - se - y_pad) + y_nudge * y_pad,
        TRUE           ~ y_auto + y_nudge * y_pad
      ),
      y_pos = pmax(y_min + 0.02*y_rng, pmin(y_pos, y_max - 0.02*y_rng)),
      vjust = dplyr::case_when(
        pos == "below" ~ 1.05,
        pos == "auto" & condition == "Dark" ~ 1.05,
        TRUE ~ 0
      )
    )
  
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1.5, ymin = -Inf, ymax = Inf, fill = "grey95") +
    geom_line(
      data = dd,
      aes(x = condition, y = value,
          group = interaction(species_lab, treatment, genotype),
          linetype = factor(genotype), color = treatment),
      alpha = 0.5, linewidth = 0.6
    ) +
    geom_errorbar(
      data = means,
      aes(x = condition, ymin = mean - se, ymax = mean + se, color = treatment),
      width = 0.12, position = position_dodge(width = 0.35), linewidth = 0.7
    ) +
    geom_point(
      data = means,
      aes(x = condition, y = mean, fill = treatment),
      position = position_dodge(width = 0.35),
      shape = 21, size = 3.5, color = "black"
    ) +
    geom_text(
      data = labs,
      aes(x = condition, y = y_pos, label = sig, color = treatment, vjust = vjust),
      position = position_dodge(width = 0.35),
      fontface = "bold", size = 4,
      inherit.aes = FALSE, show.legend = FALSE
    ) +
    facet_grid(. ~ species_lab, labeller = labeller(species_lab = label_parsed),
               scales = "free_y") +
    scale_x_discrete(limits = c("Dark","Light"), drop = FALSE) +
    scale_color_manual(
      name = NULL,
      breaks = c("control","oa"),
      labels = c("Control", expression("\u2191 pCO"[2])),
      values = c("control"="#581845","oa"="#FF5733")
    ) +
    scale_fill_manual(
      name = NULL,
      breaks = c("control","oa"),
      labels = c("Control", expression("\u2191 pCO"[2])),
      values = c("control"="#581845","oa"="#FF5733")
    ) +
    labs(x = NULL, y = y_lab, linetype = "Genotype") +
    theme_classic(base_size = 14) +
    theme(
      axis.text.x  = element_text(margin = margin(t = 8), face = "bold"),
      axis.text.y  = element_text(size = 12, face = "bold"),
      axis.title.y = element_text(size = 14, face = "bold"),
      strip.text   = element_text(size = 12, face = "bold"),
      legend.text  = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      strip.background = element_blank()
    )
}


facet_labs_ph <- data.frame(
  species_lab = c("italic(M.~capitata)", "italic(P.~acuta)"),
  lab = c("a", "b"),
  x = factor("Dark", levels = c("Dark","Light")),
  y = Inf
)

facet_labs_o2 <- data.frame(
  species_lab = c("italic(M.~capitata)", "italic(P.~acuta)"),
  lab = c("c", "d"),
  x = factor("Dark", levels = c("Dark","Light")),
  y = Inf
)

# build plots
p_ph_slope <- slope_one("pH", expression(bold("Surface pH"[T]))) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  geom_text(
    data = facet_labs_ph,
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    hjust = 8, vjust = 1.15, fontface = "bold", size = 4
  )

p_o2_slope <- slope_one("O2", expression(bold("Surface [O"[2]*"] (mg L"^-1*")"))) +
  theme(strip.text = element_blank()) +
  geom_text(
    data = facet_labs_o2,
    aes(x = x, y = y, label = lab),
    inherit.aes = FALSE,
    hjust = 8, vjust = 1.15, fontface = "bold", size = 4
  )

# combine
surf_ph_o2_plot <-
  (p_ph_slope / p_o2_slope) +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "right")

surf_ph_o2_plot


# save
ggsave(
  "surf_ph_o2_plot.tif",
  plot   = surf_ph_o2_plot,
  device = "tiff",
  width  = 180,      
  height = 200,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw")

# -------------------------------------------------------------------------------
# Calcification bwt, change overtime (19-days)
# -------------------------------------------------------------------------------

cal <- read_csv("calcification.csv")
glimpse(cal)
hist(cal$value)

# stats for calcification data
# Fit a linear mixed-effects model (o2)
cal_lmm_interact <- lmer(value ~  treatment * species + (1 | genotype), data = cal)
summary(cal_lmm_interact)

cal_lmm_additive <- lmer(value ~ treatment + species + (1 | genotype), data = cal)
summary(cal_lmm_additive)

# all fits singularly, reducing the model
AIC(cal_lmm_interact, cal_lmm_additive)

# using linear model
cal_lm_additive <- lm(value ~ treatment + species, data = cal)
summary(cal_lm_additive)

cal_lm_interact <- lm(value ~ treatment * species, data = cal)
summary(cal_lm_interact)

# additive with lowest AIC
AIC(cal_lm_additive, cal_lm_interact)

# plot
# Summaries (mean ± SE) + factor orders
cal_summary <- cal %>%
  group_by(species, treatment) %>%
  summarise(
    mean_val = mean(value, na.rm = TRUE),
    se_val   = sd(value,  na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  ) %>%
  mutate(
    species   = factor(species, levels = c("mcap","pacuta")),
    treatment = factor(treatment, levels = c("control","oa"))
  )
print(cal_summary)

pd <- position_dodge(width = 0.65)  # gap between treatment bars

cal_plot <-
ggplot(cal_summary, aes(x = species, y = mean_val, fill = treatment)) +
  geom_col(width = 0.62, position = pd, color = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
                position = pd, width = 0.18, linewidth = 0.4) +
  
  scale_x_discrete(
    labels = c(
      mcap   = expression(italic(M.~capitata)),
      pacuta = expression(italic(P.~acuta))
    )
  ) +
  scale_fill_manual(
    name   = NULL,
    breaks = c("control","oa"),
    labels = c("Control", expression("\u2191 pCO"[2])),
    values = c("control" = "white", "oa" = "grey30")
  ) +
  labs(
    x = NULL,
    y = expression(paste("Mean Calcification Rate (g ", CaCO[3], " d"^{-1},")"))
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    axis.text.x  = element_text(size = 11),
    axis.text.y  = element_text(size = 11)
  )
cal_plot

# save
ggsave(
  "cal_plot.tif",
  plot   = cal_plot,
  device = "tiff",
  width  = 90,      
  height = 100,      
  units  = "mm",
  dpi    = 600,      
  compression = "lzw")


#-------------------------------------------------------------------------------
# Seawater chemistry characterization and analysis
#-------------------------------------------------------------------------------
# data load
sw_chem <- read_csv("sw_chem.csv")
glimpse(sw_chem)
print(n=100, sw_chem)

# mean +/- sd (n=samples)
fmt_stats <- function(x, digits_mean = 2, digits_sd = digits_mean) {
  x <- x[is.finite(x)]
  n <- sum(!is.na(x))
  if (n == 0) return("—")
  m <- mean(x, na.rm = TRUE)
  s <- sd(x, na.rm = TRUE)
  sprintf(paste0("%.", digits_mean, "f \u00B1 %.", digits_sd, "f (n=%d)"), m, s, n)
}

chem_in <- sw_chem %>%
  mutate(
    row_id = dplyr::row_number(),
    tank   = as.character(tank),
    # TA: add CRM offset, then convert µmol kg-1 to mol kg-1 for seacarb
    TA_corr_molkg = if_else(is.finite(ta_umol_kg), (ta_umol_kg + crm_205) / 1e6, NA_real_),
    # pH_NBS to pH_T (Total scale)
    pHt = pH_nbs + tris_buffer_41,
    # tank grouping
    tank_group = if_else(tank %in% c("4","5","6","10","11","12"), "holding", "flume")
  ) %>%
  filter(
    treatment %in% c("co2","control"),
    tank %in% c("4","5","6","10","11","12","flume")
  )

# seacarb
valid_rows <- chem_in %>%
  filter(is.finite(pHt), is.finite(TA_corr_molkg), is.finite(salinity), is.finite(temp_c))

carb_out <- seacarb::carb(
  flag    = 8,                        
  var1    = valid_rows$pHt,           # pH on Total scale
  var2    = valid_rows$TA_corr_molkg, # TA in mol kg-1
  S       = valid_rows$salinity,
  T       = valid_rows$temp_c,
  Patm    = 1,
  P       = 0,
  k1k2    = "l",
  pHscale = "T"
)

carb_df <- valid_rows %>%
  dplyr::select(row_id) %>%
  bind_cols(as_tibble(carb_out))

# Join seacarb results back to all rows
carbon_full <- chem_in %>%
  left_join(carb_df, by = "row_id") %>%
  mutate(
    treatment = fct_relevel(treatment, "control", "co2"),
    tod       = fct_relevel(as.factor(tod), "morning", "mid"),
    TA_uM   = ALK   * 1e6,
    HCO3_uM = HCO3 * 1e6,
    CO3_uM  = CO3  * 1e6,
    DIC_uM  = DIC  * 1e6
  )

# make a unified time grouping column
carbon_full2 <- carbon_full %>%
  mutate(
    time_bucket = dplyr::case_when(
      tank_group == "holding" ~ as.character(tod), 
      tank_group == "flume"   ~ "all",
      TRUE                    ~ as.character(tod)
    ),
    time_bucket = forcats::fct_relevel(factor(time_bucket), "morning", "mid", "all"),
    treatment   = forcats::fct_relevel(treatment, "control", "co2")
  )

# build the summary table
tbl <- carbon_full2 %>%
  group_by(tank_group, time_bucket, treatment) %>%
  summarise(
    `Temp (°C)`          = fmt_stats(temp_c, 2),
    `Salinity`           = fmt_stats(salinity, 2),
    `DO (mg/L)`          = fmt_stats(o2_mg_l, 2),
    `pH (total)`         = fmt_stats(pHt, 2),
    `TA (µmol kg⁻¹)`     = fmt_stats(TA_uM, 0),
    `HCO3⁻ (µmol kg⁻¹)`  = fmt_stats(HCO3_uM, 0),
    `CO3²⁻ (µmol kg⁻¹)`  = fmt_stats(CO3_uM,  0),
    `DIC (µmol kg⁻¹)`    = fmt_stats(DIC_uM,  0),
    `pCO2 (µatm)`        = fmt_stats(pCO2, 0),
    `Ω_arag`             = fmt_stats(OmegaAragonite, 2),
    .groups = "drop"
  ) %>%
  arrange(
    factor(tank_group, levels = c("holding","flume")),
    time_bucket, treatment
  )

# display
gt_tbl <- tbl %>%
  rename(Group = tank_group, `Time of Day` = time_bucket, Treatment = treatment) %>%
  gt(groupname_col = "Group") %>%
  tab_header(title = "Carbonate Chemistry — Holding by Time of Day; Flume Collapsed") %>%
  opt_table_outline() %>%
  opt_row_striping()

gt_tbl

# save
gt::gtsave(
  gt_tbl,
  filename = "sw_chem.docx",  
  vwidth   = 1600,   
  vheight  = 0,      
  zoom     = 2,      
  expand   = 10 ) 
