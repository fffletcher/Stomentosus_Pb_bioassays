library(ggplot2)
library(dplyr)
library(tibble)
library(scales)
library(rstatix)
library(tidyr)
library(multcompView)

setwd("~/Desktop/")
dir.create("figures", showWarnings = FALSE)

trt_name <- "Pb"

fungus_cols   <- c(none = "grey40", tolerant = "brown4")
fungus_shapes <- c(none = 16,       tolerant = 17)
fungus_labs   <- c(none = "Control", tolerant = "Tolerant")

p_fmt   <- function(p) ifelse(is.na(p), "= NA", ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p)))
sig_lab <- function(p) ifelse(is.na(p), "ns",
                       ifelse(p < 0.001, "***",
                       ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", "ns"))))


plot_styled <- function(df, y, ylab, title = NULL, log_y = FALSE,
                        xlab = paste0(trt_name, " treatment (mM)"),
                        fungus_levels = c("none", "tolerant"),
                        dodge = 0.6) {

  d <- df %>%
    transmute(Fungus = as.character(Fungus),
              Treatment = as.character(Treatment),
              val = .data[[y]]) %>%
    filter(!is.na(val), Fungus %in% fungus_levels)
  if (log_y) d <- filter(d, val > 0)

  lv  <- unique(d$Treatment)
  num <- suppressWarnings(as.numeric(lv))
  if (!anyNA(num)) lv <- lv[order(num)]
  stopifnot("plot_styled expects exactly two treatment levels" = length(lv) == 2)

  fl <- fungus_levels[fungus_levels %in% d$Fungus]
  d$Treatment <- factor(d$Treatment, levels = lv)
  d$Fungus    <- factor(d$Fungus, levels = fl)
  d$tv   <- if (log_y) log10(d$val) else d$val
  back   <- function(t) if (log_y) 10^t else t
  two_way <- length(fl) > 1

  # stats shown on the figure
  fit <- if (two_way) aov(tv ~ Fungus * Treatment, data = d) else aov(tv ~ Treatment, data = d)
  tab <- summary(fit)[[1]]
  pv  <- setNames(tab[["Pr(>F)"]], trimws(rownames(tab)))

  subtitle <- if (two_way) {
    paste0("Isolate p ", p_fmt(pv["Fungus"]), " · ", trt_name, " p ", p_fmt(pv["Treatment"]),
           "\nIsolate × ", trt_name, " p ", p_fmt(pv["Fungus:Treatment"]))
  } else {
    paste0(trt_name, " p ", p_fmt(pv["Treatment"]))
  }

  tt <- function(a, b) tryCatch(t.test(a, b)$p.value, error = function(e) NA_real_)
  p_within <- lapply(fl, function(f) {
    x <- d[d$Fungus == f, ]
    tt(x$tv[x$Treatment == lv[1]], x$tv[x$Treatment == lv[2]])
  })

  rng <- diff(range(d$tv)); if (rng == 0) rng <- 1
  top <- max(d$tv)
  off <- if (two_way) c(-1, 1) * dodge / 4 else 0
  start <- if (two_way) 0.22 else 0.12
  step  <- 0.17

  br <- bind_rows(lapply(seq_along(fl), function(i) {
    yt <- top + (start + step * (i - 1)) * rng
    tibble(Fungus = factor(fl[i], levels = fl),
           x1 = 1 + off[i], x2 = 2 + off[i],
           y = back(yt), ytick = back(yt - 0.03 * rng), ylab_ = back(yt + 0.005 * rng),
           lab = sig_lab(p_within[[i]]))
  }))

  p <- ggplot(d, aes(Treatment, val, colour = Fungus, shape = Fungus)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = dodge, seed = 1),
               size = 5) +
    stat_summary(aes(group = Fungus),
                 fun.data = function(x) data.frame(y = mean(x), ymin = mean(x), ymax = mean(x)),
                 geom = "errorbar", width = 0.25, linewidth = 1,
                 position = position_dodge(dodge), show.legend = FALSE) +
    geom_segment(data = br, aes(x = x1, xend = x2, y = y, yend = y, colour = Fungus),
                 inherit.aes = FALSE, linewidth = 1, show.legend = FALSE) +
    geom_segment(data = br, aes(x = x1, xend = x1, y = y, yend = ytick, colour = Fungus),
                 inherit.aes = FALSE, linewidth = 1, show.legend = FALSE) +
    geom_segment(data = br, aes(x = x2, xend = x2, y = y, yend = ytick, colour = Fungus),
                 inherit.aes = FALSE, linewidth = 1, show.legend = FALSE) +
    geom_text(data = br, aes(x = (x1 + x2) / 2, y = ylab_, label = lab, colour = Fungus),
              inherit.aes = FALSE, vjust = 0, size = 4.6, show.legend = FALSE)

  if (two_way) {
    grp <- d %>%
      group_by(Treatment) %>%
      summarise(m = max(tv),
                p = tt(tv[Fungus == fl[1]], tv[Fungus == fl[2]]),
                .groups = "drop") %>%
      mutate(x = as.numeric(Treatment), y = back(m + 0.07 * rng), lab = sig_lab(p))
    p <- p + geom_text(data = grp, aes(x = x, y = y, label = lab),
                       inherit.aes = FALSE, size = 4, colour = "black")
  }

  p <- p +
    scale_colour_manual(name = "Fungal isolate", values = fungus_cols[fl], labels = fungus_labs[fl]) +
    scale_shape_manual(name = "Fungal isolate",  values = fungus_shapes[fl], labels = fungus_labs[fl]) +
    labs(x = xlab, y = ylab, title = title, subtitle = subtitle) +
    theme_classic(base_size = 14) +
    theme(plot.title    = element_text(face = "bold", hjust = 0.5, size = 15),
          plot.subtitle = element_text(hjust = 0.5, size = 10),
          legend.position = "bottom",
          legend.title = element_text(size = 11),
          legend.text  = element_text(size = 11))

  if (log_y) {
    p + scale_y_log10(labels = scales::label_comma(), expand = expansion(mult = c(0.05, 0.08)))
  } else {
    p + scale_y_continuous(expand = expansion(mult = c(0.05, 0.08)))
  }
}

# draw a plot and save it to figures/<name>.png
show_save <- function(p, name, w = 3.5, h = 4.4) {
  print(p)
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  invisible(p)
}

##
# DATA
##
Pbdata <- read.csv("stomentous_plant_data.csv", header = TRUE)
Pbdata$Treatment <- as.character(Pbdata$Treatment)
Pbdata <- Pbdata[!Pbdata$Fungus == "sensitive",]

# Template to put data back into
PbdataFrame <- Pbdata %>%
  select(Seedling, Fungus, Treatment)

# function to do ANOVA + Tukey + letters, printed
run_anova <- function(formula, data) {
  fit <- aov(formula, data = data)
  print(summary(fit))
  tk <- TukeyHSD(fit)
  print(tk)
  print(multcompLetters4(fit, tk))
  invisible(fit)
}

# function to check assumptions (Shapiro on residuals, Levene) -- p should be ns
check_assumptions <- function(response, data) {
  f_lm <- as.formula(paste(response, "~ interaction(Fungus, Treatment)"))
  f_lv <- as.formula(paste(response, "~ Fungus * Treatment"))
  print(shapiro_test(residuals(lm(f_lm, data = data))))
  print(levene_test(data, f_lv))
}

# LENGTH

shootdata <- Pbdata %>% select(Seedling, Shoot_length_cm)
rootdata  <- Pbdata %>% select(Seedling, Root_length_cm)

# remove outliers (repeat until none remain)
shoot_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Shoot_length_cm)
root_outliers  <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Root_length_cm)
shootdata <- shootdata[!(shootdata$Seedling %in% shoot_outliers$Seedling),]
rootdata  <- rootdata[!(rootdata$Seedling %in% root_outliers$Seedling),]

repeat {
  o <- shootdata %>% identify_outliers(Shoot_length_cm)
  if (nrow(o) == 0) break
  shootdata <- shootdata[!(shootdata$Seedling %in% o$Seedling),]
}
repeat {
  o <- rootdata %>% identify_outliers(Root_length_cm)
  if (nrow(o) == 0) break
  rootdata <- rootdata[!(rootdata$Seedling %in% o$Seedling),]
}

merge1 <- merge(PbdataFrame, shootdata, by = "Seedling", all = TRUE)
merge2 <- merge(merge1, rootdata, by = "Seedling", all = TRUE)

# SHOOT LENGTH
check_assumptions("Shoot_length_cm", merge2)
run_anova(Shoot_length_cm ~ Fungus * Treatment, merge2)
show_save(plot_styled(merge2, "Shoot_length_cm", "Shoot length (cm)", title = "Shoot length"),
          "shoot_length")

# ROOT LENGTH
check_assumptions("Root_length_cm", merge2)
run_anova(Root_length_cm ~ Fungus * Treatment, merge2)
show_save(plot_styled(merge2, "Root_length_cm", "Root length (cm)", title = "Root length"),
          "root_length")

# TOTAL LENGTH
Pbdata$totalLength <- Pbdata$Shoot_length_cm + Pbdata$Root_length_cm
totalLength <- Pbdata %>% select(Seedling, totalLength)

tl_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(totalLength)
totalLength <- totalLength[!(totalLength$Seedling %in% tl_outliers$Seedling),]
repeat {
  o <- totalLength %>% identify_outliers(totalLength)
  if (nrow(o) == 0) break
  totalLength <- totalLength[!(totalLength$Seedling %in% o$Seedling),]
}

merge1 <- merge(PbdataFrame, totalLength, by = "Seedling", all = TRUE)
merge1 <- na.omit(merge1)

check_assumptions("totalLength", merge1)
run_anova(totalLength ~ Fungus * Treatment, merge1)
show_save(plot_styled(merge1, "totalLength", "Total length (cm)", title = "Total length"),
          "total_length")

# WET BIOMASS
shootWBdata <- Pbdata %>% select(Seedling, Shoot_biomass_wet_g)
rootWBdata  <- Pbdata %>% select(Seedling, Root_biomass_wet_g)

shootWB_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Shoot_biomass_wet_g)
rootWB_outliers  <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Root_biomass_wet_g)
shootWBdata <- shootWBdata[!(shootWBdata$Seedling %in% shootWB_outliers$Seedling),]
rootWBdata  <- rootWBdata[!(rootWBdata$Seedling %in% rootWB_outliers$Seedling),]

repeat {
  o <- shootWBdata %>% identify_outliers(Shoot_biomass_wet_g)
  if (nrow(o) == 0) break
  shootWBdata <- shootWBdata[!(shootWBdata$Seedling %in% o$Seedling),]
}
repeat {
  o <- rootWBdata %>% identify_outliers(Root_biomass_wet_g)
  if (nrow(o) == 0) break
  rootWBdata <- rootWBdata[!(rootWBdata$Seedling %in% o$Seedling),]
}

merge1 <- merge(PbdataFrame, shootWBdata, by = "Seedling", all = TRUE)
merge2 <- merge(merge1, rootWBdata, by = "Seedling", all = TRUE)
merge2$Shoot_biomass_wet_mg <- merge2$Shoot_biomass_wet_g * 1000
merge2$Root_biomass_wet_mg  <- merge2$Root_biomass_wet_g  * 1000

# SHOOT WET BIOMASS
check_assumptions("Shoot_biomass_wet_g", na.omit(merge2))
run_anova(Shoot_biomass_wet_g ~ Fungus * Treatment, na.omit(merge2))
show_save(plot_styled(merge2, "Shoot_biomass_wet_mg", "Shoot wet biomass (mg)", title = "Shoot wet biomass"),
          "shoot_wet_biomass")

# ROOT WET BIOMASS
check_assumptions("Root_biomass_wet_g", na.omit(merge2))
run_anova(Root_biomass_wet_g ~ Fungus * Treatment, na.omit(merge2))
show_save(plot_styled(merge2, "Root_biomass_wet_mg", "Root wet biomass (mg)", title = "Root wet biomass"),
          "root_wet_biomass")

# TOTAL WET BIOMASS
Pbdata$totalBiomassWet <- Pbdata$Shoot_biomass_wet_g + Pbdata$Root_biomass_wet_g
totalBiomassWet <- Pbdata %>% select(Seedling, totalBiomassWet)

tbw_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(totalBiomassWet)
totalBiomassWet <- totalBiomassWet[!(totalBiomassWet$Seedling %in% tbw_outliers$Seedling),]
repeat {
  o <- totalBiomassWet %>% identify_outliers(totalBiomassWet)
  if (nrow(o) == 0) break
  totalBiomassWet <- totalBiomassWet[!(totalBiomassWet$Seedling %in% o$Seedling),]
}

merge1 <- merge(PbdataFrame, totalBiomassWet, by = "Seedling", all = TRUE)
merge1 <- na.omit(merge1)
merge1$totalBiomassWet_mg <- merge1$totalBiomassWet * 1000

check_assumptions("totalBiomassWet", merge1)
run_anova(totalBiomassWet ~ Fungus * Treatment, merge1)
show_save(plot_styled(merge1, "totalBiomassWet_mg", "Total wet biomass (mg)", title = "Total wet biomass"),
          "total_wet_biomass")

# DRY BIOMASS
shootDBdata <- Pbdata %>% select(Seedling, Shoot_biomass_dry_g)
rootDBdata  <- Pbdata %>% select(Seedling, Root_biomass_dry_mg)

shootDB_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Shoot_biomass_dry_g)
rootDB_outliers  <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(Root_biomass_dry_mg)
shootDBdata <- shootDBdata[!(shootDBdata$Seedling %in% shootDB_outliers$Seedling),]
rootDBdata  <- rootDBdata[!(rootDBdata$Seedling %in% rootDB_outliers$Seedling),]

merge1 <- merge(PbdataFrame, shootDBdata, by = "Seedling", all = TRUE)
merge2 <- merge(merge1, rootDBdata, by = "Seedling", all = TRUE)
merge2$Shoot_biomass_dry_mg <- merge2$Shoot_biomass_dry_g * 1000

# SHOOT DRY BIOMASS
check_assumptions("Shoot_biomass_dry_mg", na.omit(merge2))
run_anova(Shoot_biomass_dry_mg ~ Fungus * Treatment, na.omit(merge2))
show_save(plot_styled(merge2, "Shoot_biomass_dry_mg", "Shoot dry biomass (mg)", title = "Shoot dry biomass"),
          "shoot_dry_biomass")

# ROOT DRY BIOMASS
check_assumptions("Root_biomass_dry_mg", na.omit(merge2))
run_anova(Root_biomass_dry_mg ~ Fungus * Treatment, na.omit(merge2))
show_save(plot_styled(merge2, "Root_biomass_dry_mg", "Root dry biomass (mg)", title = "Root dry biomass"),
          "root_dry_biomass")

# TOTAL DRY BIOMASS (no outliers in the original run)
Pbdata$totalBiomassDry <- Pbdata$Shoot_biomass_dry_g * 1000 + Pbdata$Root_biomass_dry_mg
totalBiomassDry <- Pbdata %>% select(Seedling, totalBiomassDry)

tbd_outliers <- Pbdata %>% group_by(Fungus, Treatment) %>% identify_outliers(totalBiomassDry)
if (nrow(tbd_outliers) > 0) {
  totalBiomassDry <- totalBiomassDry[!(totalBiomassDry$Seedling %in% tbd_outliers$Seedling),]
}

merge1 <- merge(PbdataFrame, totalBiomassDry, by = "Seedling", all = TRUE)
merge1 <- na.omit(merge1)

check_assumptions("totalBiomassDry", merge1)
run_anova(totalBiomassDry ~ Fungus * Treatment, merge1)
show_save(plot_styled(merge1, "totalBiomassDry", "Total dry biomass (mg)", title = "Total dry biomass"),
          "total_dry_biomass")

# ROOT:SHOOT RATIO (dry biomass)
Pbdata$root_shoot_ratio <- Pbdata$Root_biomass_dry_mg / (Pbdata$Shoot_biomass_dry_g * 1000)

ratio <- Pbdata %>% select(Seedling, Fungus, Treatment, root_shoot_ratio)
ratio_outliers <- ratio %>% identify_outliers(root_shoot_ratio)
ratio <- ratio[!(ratio$Seedling %in% ratio_outliers$Seedling),]
repeat {
  o <- ratio %>% identify_outliers(root_shoot_ratio)
  if (nrow(o) == 0) break
  ratio <- ratio[!(ratio$Seedling %in% o$Seedling),]
}
ratio <- na.omit(ratio)

check_assumptions("root_shoot_ratio", ratio)
run_anova(root_shoot_ratio ~ Fungus * Treatment, ratio)
show_save(plot_styled(ratio, "root_shoot_ratio", "Root:shoot ratio (dry)", title = "Root:shoot ratio (dry)"),
          "root_shoot_ratio_dry")

# ROOT:SHOOT RATIO (wet biomass)
Pbdata$root_shoot_ratio <- Pbdata$Root_biomass_wet_g / Pbdata$Shoot_biomass_wet_g

ratio <- Pbdata %>% select(Seedling, Fungus, Treatment, root_shoot_ratio)
ratio_outliers <- ratio %>% identify_outliers(root_shoot_ratio)
ratio <- ratio[!(ratio$Seedling %in% ratio_outliers$Seedling),]
repeat {
  o <- ratio %>% identify_outliers(root_shoot_ratio)
  if (nrow(o) == 0) break
  ratio <- ratio[!(ratio$Seedling %in% o$Seedling),]
}
ratio <- na.omit(ratio)

check_assumptions("root_shoot_ratio", ratio)
run_anova(root_shoot_ratio ~ Fungus * Treatment, ratio)
show_save(plot_styled(ratio, "root_shoot_ratio", "Root:shoot ratio (wet)", title = "Root:shoot ratio (wet)"),
          "root_shoot_ratio_wet")

# COLONIZATION %
colonization <- Pbdata[!Pbdata$Root_colinization_percent == "n/a",]
colonization <- colonization[!colonization$Fungus == "none",]
colonization$Root_colinization_percent <- as.numeric(colonization$Root_colinization_percent)

colonization %>%
  group_by(Fungus, Treatment) %>%
  get_summary_stats(Root_colinization_percent, type = "mean_sd")

col_outliers <- colonization %>%
  group_by(Fungus, Treatment) %>%
  identify_outliers(Root_colinization_percent)
colonization <- colonization[!(colonization$Seedling %in% col_outliers$Seedling),]

# assumptions
model_col <- lm(Root_colinization_percent ~ interaction(Fungus, Treatment), data = colonization)
print(shapiro_test(residuals(model_col)))
print(levene_test(colonization, Root_colinization_percent ~ Fungus * Treatment))

# only two groups = t test
print(t.test(Root_colinization_percent ~ Treatment, data = colonization))

show_save(plot_styled(colonization, "Root_colinization_percent", "Root colonization (%)",
                      title = "Root colonization"),
          "root_colonization")

# Pb CONTENT OF SHOOTS
content <- read.csv("seedlingPb.csv", header = TRUE)
content <- content[!content$Fungus == "sensitive",]
content$Treatment <- as.character(content$Treatment)

content %>%
  group_by(Fungus, Treatment) %>%
  get_summary_stats(Pb_measure, type = "mean_sd")

content_outliers <- content %>%
  group_by(Fungus, Treatment) %>%
  identify_outliers(Pb_measure)

# assumptions on raw data
model_con <- lm(Pb_measure ~ interaction(Fungus, Treatment), data = content)
print(shapiro_test(residuals(model_con)))
# not normal = transform
# log transform (zeros become 0 after log)
Pb_trans <- content
Pb_trans$trans <- log(Pb_trans$Pb_measure)
Pb_trans <- Pb_trans %>% mutate(trans = if_else(trans == -Inf, 0, trans))

model_con_trans <- lm(trans ~ interaction(Fungus, Treatment), data = Pb_trans)
print(shapiro_test(residuals(model_con_trans)))
print(levene_test(Pb_trans, trans ~ Fungus * Treatment))

run_anova(trans ~ Fungus * Treatment, Pb_trans)

show_save(plot_styled(Pb_trans, "trans", "log(Pb content)", title = "Shoot Pb content"),
          "shoot_Pb_content")
