library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(stringr)
library(tibble)
library(ggplot2)

setwd("~/Desktop/")
dir.create("R_output", showWarnings = FALSE)

keep_isolates <- c("Control", "St133")
pb_levels     <- c("0", "17.4")
elements      <- c("Ca", "Mn", "Fe", "Cu", "Zn", "Pb", "Mg", "S", "K")
levels_order  <- c("Whole root", "Mantle", "Cortex", "Vascular")
comp_names    <- c("Mantle", "Cortex", "Vascular")

simple_adjust         <- "holm"
run_mixed_sensitivity <- TRUE

cols <- setNames(c("grey40", "brown4"), keep_isolates)
shps <- setNames(c(16, 17), keep_isolates)

stopifnot(length(keep_isolates) == 2, length(pb_levels) == 2)

fmt_p <- function(p) ifelse(p < 0.001, "&lt; 0.001", paste("=", formatC(p, format = "f", digits = 3)))
star  <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

# log10 that adds half the smallest positive value if any are <= 0
safe_log10 <- function(x) {
  if (any(x <= 0, na.rm = TRUE)) {
    warning("zero/negative values found, adding half the smallest positive value before log10")
    x <- x + min(x[x > 0], na.rm = TRUE) / 2
  }
  log10(x)
}
gmean <- function(x) 10^mean(log10(x))

term_lab <- function(x) factor(x, levels = c("Suillus", "Pb_trt", "Suillus:Pb_trt"),
                               labels = c("Isolate", "Pb treatment", "Isolate x Pb"))

# save a figure to R_output as pdf and png
save_fig <- function(p, name, w, h) {
  ggsave(file.path("R_output", paste0(name, ".pdf")), p, width = w, height = h, units = "in")
  ggsave(file.path("R_output", paste0(name, ".png")), p, width = w, height = h, units = "in", dpi = 300)
}

##
# DATA
##
pix <- suppressMessages(read_csv("stomentosus_xray_intensity.csv", show_col_types = FALSE)) %>%
  mutate(isolate     = str_match(FileName, "^Suillus_(Ctl|St[0-9]+)-[0-9]+(no)?Pb")[, 2],
         Suillus     = if_else(isolate == "Ctl", "Control", isolate),
         Pb_trt      = if_else(str_detect(FileName, "noPb"), pb_levels[1], pb_levels[2]),
         Compartment = if_else(Compartment == "Vescular", "Vascular", Compartment))

if (anyNA(pix$isolate)) {
  stop("Could not parse isolate from FileName for: ",
       paste(unique(pix$FileName[is.na(pix$isolate)]), collapse = ", "))
}

pix <- pix %>%
  filter(Suillus %in% keep_isolates) %>%
  mutate(Suillus = factor(Suillus, levels = keep_isolates),
         Pb_trt  = factor(Pb_trt,  levels = pb_levels))

design <- pix %>%
  distinct(FileName, Suillus, Pb_trt) %>%
  count(Suillus, Pb_trt, name = "n_roots")
print(design)

# ROI level
roi <- pix %>%
  group_by(FileName, Suillus, Pb_trt, Compartment, Compartment_id) %>%
  summarise(n_pixels = n(), across(all_of(elements), mean), .groups = "drop")

# root x compartment level (mean of ROI means)
comp_root <- roi %>%
  group_by(FileName, Suillus, Pb_trt, Compartment) %>%
  summarise(n_roi = n(), across(all_of(elements), mean), .groups = "drop") %>%
  rename(Level = Compartment)

# whole root (mean of all selected pixels)
whole_root <- pix %>%
  group_by(FileName, Suillus, Pb_trt) %>%
  summarise(n_pixels = n(), across(all_of(elements), mean), .groups = "drop") %>%
  mutate(Level = "Whole root")

img_long <- bind_rows(whole_root, comp_root) %>%
  pivot_longer(all_of(elements), names_to = "Element", values_to = "value") %>%
  mutate(Level   = factor(Level, levels = levels_order),
         Element = factor(Element, levels = elements))

# check recomputed means against the summary files
check_against_file <- function(calc, file, keys) {
  if (!file.exists(file)) return(message("check skipped: ", file, " not found"))
  ref <- suppressMessages(read_csv(file, show_col_types = FALSE)) %>% select(all_of(c(keys, elements)))
  m   <- inner_join(ref, select(calc, all_of(c(keys, elements))), by = keys,
                    suffix = c("_file", "_calc"))
  ok  <- map_lgl(elements, ~ isTRUE(all.equal(m[[paste0(.x, "_file")]],
                                              m[[paste0(.x, "_calc")]], tolerance = 1e-6)))
  message(sprintf("  %-45s %d rows matched; all elements identical: %s",
                  file, nrow(m), if (all(ok)) "YES" else "NO"))
}
check_against_file(whole_root, "Xray_data_intensity_mean.csv", "FileName")
check_against_file(roi, "Xray_data_intensity_Compartments_mean.csv", c("FileName", "Compartment_id"))

##
# ANOVA PER ELEMENT AND LEVEL
##
analyse_one <- function(d) {
  d <- mutate(d, logv = safe_log10(value))
  # need all 4 cells
  if (n_distinct(interaction(d$Suillus, d$Pb_trt, drop = TRUE)) < 4) return(NULL)

  fit <- lm(logv ~ Suillus * Pb_trt, data = d,
            contrasts = list(Suillus = "contr.sum", Pb_trt = "contr.sum"))

  # type III anova
  a3     <- car::Anova(fit, type = 3)
  ss_res <- a3["Residuals", "Sum Sq"]
  anova_df <- as.data.frame(a3) %>%
    rownames_to_column("term") %>%
    filter(term %in% c("Suillus", "Pb_trt", "Suillus:Pb_trt")) %>%
    transmute(term = term_lab(term), df1 = Df, df2 = df.residual(fit),
              F_value = `F value`, p = `Pr(>F)`,
              partial_eta2 = `Sum Sq` / (`Sum Sq` + ss_res))

  # simple effects (differences in log10 intensity)
  iso <- as.data.frame(emmeans::contrast(emmeans::emmeans(fit, ~ Suillus | Pb_trt),
                                         "revpairwise", adjust = "none")) %>%
    transmute(contrast_type = "Isolate",
              comparison    = paste(keep_isolates[2], "vs", keep_isolates[1]),
              stratum       = as.character(Pb_trt),
              at            = paste0("at Pb ", Pb_trt, " mM"),
              log10_diff = estimate, SE, df, t_ratio = t.ratio, p = p.value)
  pb <- as.data.frame(emmeans::contrast(emmeans::emmeans(fit, ~ Pb_trt | Suillus),
                                        "revpairwise", adjust = "none")) %>%
    transmute(contrast_type = "Pb",
              comparison    = paste0("Pb ", pb_levels[2], " vs ", pb_levels[1], " mM"),
              stratum       = as.character(Suillus),
              at            = paste0("in ", Suillus),
              log10_diff = estimate, SE, df, t_ratio = t.ratio, p = p.value)
  simple_df <- bind_rows(iso, pb) %>% mutate(fold_change = 10^log10_diff)

  list(anova = anova_df, simple = simple_df, model = fit, n = nrow(d),
       shapiro_p = shapiro.test(residuals(fit))$p.value)
}

nested <- img_long %>%
  nest(data = -c(Element, Level)) %>%
  mutate(res = map(data, analyse_one)) %>%
  filter(!map_lgl(res, is.null))

# p-values are not corrected across elements
anova_tab <- nested %>%
  transmute(Element, Level, a = map(res, "anova")) %>%
  unnest(a)

# holm within each pair of comparisons
simple_tab <- nested %>%
  transmute(Element, Level, s = map(res, "simple")) %>%
  unnest(s) %>%
  group_by(Element, Level, contrast_type) %>%
  mutate(p_adj = p.adjust(p, method = simple_adjust)) %>%
  ungroup()

diag_tab <- nested %>%
  transmute(Element, Level, n_roots = map_int(res, "n"),
            shapiro_p_residuals = map_dbl(res, "shapiro_p"))

write_csv(anova_tab,  "R_output/anova_results.csv")
write_csv(simple_tab, "R_output/simple_effects_results.csv")
write_csv(diag_tab,   "R_output/model_diagnostics.csv")
write_csv(img_long,   "R_output/image_level_data.csv")
write_csv(roi,        "R_output/roi_level_data.csv")

# residual plots for every model
pdf("R_output/model_diagnostics.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
for (i in seq_len(nrow(nested))) {
  lab <- paste(nested$Element[i], "-", nested$Level[i])
  plot(nested$res[[i]]$model, which = 1, sub.caption = lab)
  plot(nested$res[[i]]$model, which = 2, sub.caption = lab)
}
invisible(dev.off())

##
# MIXED MODEL CHECK
##
if (run_mixed_sensitivity) {
  fit_mixed <- function(d) {
    d <- mutate(d, logv = safe_log10(value))
    if (n_distinct(d$FileName) < 6 ||
        n_distinct(interaction(d$Suillus, d$Pb_trt, drop = TRUE)) < 4) return(NULL)
    m <- suppressMessages(lmerTest::lmer(
      logv ~ Suillus * Pb_trt + (1 | FileName), data = d,
      contrasts = list(Suillus = "contr.sum", Pb_trt = "contr.sum")))
    as.data.frame(anova(m, type = 3, ddf = "Satterthwaite")) %>%
      rownames_to_column("term") %>%
      transmute(term = term_lab(term), df1_lmm = NumDF, df2_lmm = DenDF,
                p_lmm = `Pr(>F)`, singular_fit = lme4::isSingular(m))
  }

  roi_long <- roi %>%
    rename(Level = Compartment) %>%
    pivot_longer(all_of(elements), names_to = "Element", values_to = "value") %>%
    mutate(Level   = factor(Level, levels = levels_order),
           Element = factor(Element, levels = elements))

  mixed_tab <- roi_long %>%
    nest(data = -c(Element, Level)) %>%
    mutate(res = map(data, possibly(fit_mixed, NULL))) %>%
    filter(!map_lgl(res, is.null)) %>%
    select(Element, Level, res) %>%
    unnest(res)

  lm_vs_lmm <- anova_tab %>%
    select(Element, Level, term, p_root_level_lm = p) %>%
    inner_join(mixed_tab, by = c("Element", "Level", "term"))
  write_csv(lm_vs_lmm, "R_output/lm_vs_lmm_comparison.csv")
}

##
# FIGURES
##
make_fig <- function(elems, levs, panel_by = c("Element", "Level"), ncol = 3, show_ns = TRUE) {
  panel_by <- match.arg(panel_by)

  # strip label = panel title + anova p-values
  strips <- anova_tab %>%
    filter(Element %in% elems, Level %in% levs) %>%
    mutate(pp = fmt_p(p)) %>%
    select(Element, Level, term, pp) %>%
    pivot_wider(names_from = term, values_from = pp) %>%
    arrange(Element, Level) %>%
    mutate(ttl = if (panel_by == "Element") as.character(Element) else as.character(Level),
           panel = sprintf(paste0("<b>%s</b><br><span style='font-size:6.5pt'>",
                                  "Isolate p %s &middot; Pb p %s<br>",
                                  "Isolate × Pb p %s</span>"),
                           ttl, Isolate, `Pb treatment`, `Isolate x Pb`),
           panel = factor(panel, levels = unique(panel)))
  keys <- select(strips, Element, Level, panel)

  d <- img_long %>%
    filter(Element %in% elems, Level %in% levs) %>%
    left_join(keys, by = c("Element", "Level"))

  # stars: isolate vs control within each Pb level
  ymax  <- d %>% group_by(panel) %>% mutate(lrange = log10(max(value)) - log10(min(value))) %>%
    group_by(panel, Pb_trt) %>% summarise(ymax = max(value), lrange = first(lrange), .groups = "drop")
  stars <- simple_tab %>%
    filter(Element %in% elems, Level %in% levs, contrast_type == "Isolate") %>%
    left_join(keys, by = c("Element", "Level")) %>%
    mutate(Pb_trt = factor(stratum, levels = pb_levels)) %>%
    left_join(ymax, by = c("panel", "Pb_trt")) %>%
    mutate(label = star(p_adj),
           y = ymax * 10^(0.07 * lrange + 0.04),
           txt_size = if_else(label == "ns", 2.4, 4))
  if (!show_ns) stars <- filter(stars, label != "ns")

  # brackets: Pb vs no Pb within each isolate
  geo <- d %>% group_by(panel) %>%
    summarise(top = max(value), lr = log10(max(value)) - log10(min(value)), .groups = "drop") %>%
    mutate(u = 0.07 * lr + 0.04)
  dodge_off <- 0.7 / 4
  brk <- simple_tab %>%
    filter(Element %in% elems, Level %in% levs, contrast_type == "Pb") %>%
    left_join(keys, by = c("Element", "Level")) %>%
    left_join(geo, by = "panel") %>%
    mutate(Suillus = factor(stratum, levels = keep_isolates),
           tier  = as.integer(Suillus),
           x0    = 1 + c(-1, 1)[tier] * dodge_off,
           x1    = 2 + c(-1, 1)[tier] * dodge_off,
           ybr   = top * 10^((2.6 + 2 * (tier - 1)) * u),
           ytick = ybr * 10^(-0.7 * u),
           ylab  = ybr * 10^(0.2 * u),
           label = star(p_adj))
  blank <- geo %>% mutate(y = top * 10^(6.4 * u))

  cap <- paste0(
    "Points: individual roots (n = ", min(design$n_roots), "-", max(design$n_roots),
    " per group); bars: geometric mean. p-values: Type III ANOVA on log10 intensity, not corrected ",
    "across elements. Stars: isolate vs control within each Pb level (", simple_adjust, "-adjusted; ",
    "* p<0.05, ** p<0.01, *** p<0.001, ns not significant). Brackets: 17.4 vs 0 mM Pb within each isolate ",
    "(", simple_adjust, "-adjusted across the two isolates).",
    if (any(levs != "Whole root")) " Compartment values are the mean of ROI means per root." else "")

  ggplot(d, aes(Pb_trt, value, colour = Suillus, shape = Suillus)) +
    stat_summary(fun = gmean, fun.min = gmean, fun.max = gmean, geom = "errorbar",
                 width = 0.38, linewidth = 0.7, position = position_dodge(width = 0.7)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.7, seed = 42),
               size = 1.8, alpha = 0.9) +
    geom_text(data = stars, aes(x = Pb_trt, y = y, label = label, size = txt_size),
              inherit.aes = FALSE, colour = "black") +
    geom_blank(data = blank, aes(x = 1, y = y), inherit.aes = FALSE) +
    geom_segment(data = brk, aes(x = x0, xend = x1, y = ybr, yend = ybr, colour = Suillus),
                 inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE) +
    geom_segment(data = brk, aes(x = x0, xend = x0, y = ytick, yend = ybr, colour = Suillus),
                 inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE) +
    geom_segment(data = brk, aes(x = x1, xend = x1, y = ytick, yend = ybr, colour = Suillus),
                 inherit.aes = FALSE, linewidth = 0.35, show.legend = FALSE) +
    geom_text(data = brk, aes(x = (x0 + x1) / 2, y = ylab, label = label, colour = Suillus),
              inherit.aes = FALSE, vjust = 0, size = 2.9, show.legend = FALSE) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    scale_y_log10(labels = scales::label_number(big.mark = ","),
                  expand = expansion(mult = c(0.08, 0.03))) +
    scale_colour_manual(values = cols, name = "Fungal isolate") +
    scale_shape_manual(values = shps, name = "Fungal isolate") +
    scale_size_identity() +
    labs(x = "Pb treatment (mM)", y = "Mean X-ray intensity (log scale)",
         caption = str_wrap(cap, 120)) +
    theme_classic(base_size = 9) +
    theme(strip.text       = ggtext::element_markdown(size = 9, lineheight = 1.15),
          strip.background = element_blank(),
          legend.position  = "bottom",
          panel.spacing    = unit(0.9, "lines"),
          plot.caption     = element_text(size = 6.5, hjust = 0, colour = "grey30"))
}

# all nine elements, whole root
save_fig(make_fig(elements, "Whole root", "Element", ncol = 3),
         "Fig1_whole_root_all_elements", 7.2, 8)

# Pb, whole root and each compartment
save_fig(make_fig("Pb", levels_order, "Level", ncol = 4),
         "Fig2_Pb_by_compartment", 8.5, 3.6)

# all nine elements within each compartment
for (lv in comp_names) {
  save_fig(make_fig(elements, lv, "Element", ncol = 3),
           paste0("FigS_", lv, "_all_elements"), 7.2, 8)
}

##
# COMPARTMENT RATIOS
##
ratio_defs <- tibble(ratio = c("Mantle : Vascular", "Mantle : Cortex", "Cortex : Vascular"),
                     num   = c("Mantle", "Mantle", "Cortex"),
                     den   = c("Vascular", "Cortex", "Vascular"))

comp_log <- comp_root %>%
  select(FileName, Suillus, Pb_trt, Level, all_of(elements)) %>%
  pivot_longer(all_of(elements), names_to = "Element", values_to = "value") %>%
  mutate(logv = safe_log10(value)) %>%
  select(-value) %>%
  pivot_wider(names_from = Level, values_from = logv)

make_ratio <- function(num, den) {
  transmute(comp_log, FileName, Suillus, Pb_trt, Element,
            logratio = .data[[num]] - .data[[den]])
}

ratio_root <- ratio_defs %>%
  mutate(d = map2(num, den, make_ratio)) %>%
  select(ratio, d) %>%
  unnest(d) %>%
  mutate(Element = factor(Element, levels = elements),
         ratio   = factor(ratio, levels = ratio_defs$ratio),
         fold    = 10^logratio)

analyse_ratio <- function(d) {
  d <- filter(d, is.finite(logratio))
  if (n_distinct(d$Suillus) < 2 || nrow(d) < 4) return(NULL)
  fit <- lm(logratio ~ Suillus, data = d)
  emm <- emmeans::emmeans(fit, ~ Suillus)
  s1  <- as.data.frame(summary(emm, infer = c(TRUE, TRUE), null = 0))
  s2  <- as.data.frame(summary(emmeans::emmeans(fit, ~ 1), infer = c(TRUE, TRUE), null = 0))
  s3  <- as.data.frame(summary(emmeans::contrast(emm, "revpairwise"), infer = c(TRUE, TRUE), null = 0))
  bind_rows(
    transmute(s1, type = "Within isolate", group = as.character(Suillus),
              fold = 10^emmean, lo = 10^lower.CL, hi = 10^upper.CL, p = p.value),
    transmute(s2, type = "Both isolates", group = "Average of isolates",
              fold = 10^emmean, lo = 10^lower.CL, hi = 10^upper.CL, p = p.value),
    transmute(s3, type = "Isolate difference", group = paste(keep_isolates[2], "vs", keep_isolates[1]),
              fold = 10^estimate, lo = 10^lower.CL, hi = 10^upper.CL, p = p.value)
  ) %>% mutate(n_roots = nrow(d), df = df.residual(fit))
}

# p-values not corrected across elements
ratio_tab <- ratio_root %>%
  nest(data = -c(Element, Pb_trt, ratio)) %>%
  mutate(res = map(data, analyse_ratio)) %>%
  filter(!map_lgl(res, is.null)) %>%
  select(-data) %>%
  unnest(res)

write_csv(ratio_tab,  "R_output/compartment_ratio_results.csv")
write_csv(ratio_root, "R_output/compartment_ratio_root_data.csv")

# one line per root across compartments
plot_profile <- function(element, pb) {
  d <- img_long %>%
    filter(Element == element, Pb_trt == pb, Level %in% comp_names) %>%
    mutate(Level = factor(as.character(Level), levels = comp_names))
  ggplot(d, aes(Level, value, colour = Suillus, group = FileName)) +
    geom_line(alpha = 0.5, linewidth = 0.4) +
    geom_point(aes(shape = Suillus), size = 1.8) +
    stat_summary(aes(group = Level), fun = gmean, fun.min = gmean, fun.max = gmean,
                 geom = "errorbar", width = 0.4, linewidth = 0.8, colour = "black") +
    facet_wrap(~ Suillus) +
    scale_y_log10(labels = scales::label_number(big.mark = ",")) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_shape_manual(values = shps, guide = "none") +
    labs(x = "Root compartment (outer to inner)",
         y = paste0("Mean ", element, " intensity (log scale)"),
         title = paste0(element, " across compartments, ", pb, " mM Pb roots"),
         caption = str_wrap("Each line is one root; black bars: geometric mean.", 100)) +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          plot.title = element_text(size = 9, face = "bold"),
          plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
}

# per-root ratios with model estimates and stars
plot_ratios <- function(elems, pb, ncol = 3, wrap = 120) {
  pts <- ratio_root %>% filter(Element %in% elems, Pb_trt == pb)
  est <- ratio_tab %>%
    filter(Element %in% elems, Pb_trt == pb, type == "Within isolate") %>%
    mutate(Suillus = factor(group, levels = keep_isolates))
  dif <- ratio_tab %>% filter(Element %in% elems, Pb_trt == pb, type == "Isolate difference")

  geo <- bind_rows(transmute(pts, Element, y = fold), transmute(est, Element, y = lo),
                   transmute(est, Element, y = hi), tibble(Element = factor(elems, levels = elements), y = 1)) %>%
    group_by(Element) %>%
    summarise(lr = log10(max(y)) - log10(min(y)), ymaxall = max(y), .groups = "drop") %>%
    mutate(u = 0.07 * lr + 0.04)
  off <- 0.7 / 4
  est_st <- est %>%
    left_join(pts %>% group_by(Element, ratio, Suillus) %>% summarise(ptop = max(fold), .groups = "drop"),
              by = c("Element", "ratio", "Suillus")) %>%
    left_join(geo, by = "Element") %>%
    mutate(x = as.numeric(ratio) + c(-1, 1)[as.integer(Suillus)] * off,
           y = pmax(hi, ptop) * 10^u, label = star(p),
           txt_size = if_else(label == "ns", 2.4, 4))
  top_r <- bind_rows(transmute(pts, Element, ratio, y = fold), transmute(est, Element, ratio, y = hi)) %>%
    group_by(Element, ratio) %>% summarise(ytop = max(y), .groups = "drop")
  dif_st <- dif %>%
    left_join(top_r, by = c("Element", "ratio")) %>%
    left_join(geo, by = "Element") %>%
    mutate(x = as.numeric(ratio), y = ytop * 10^(2.6 * u), label = star(p),
           txt_size = if_else(label == "ns", 2.4, 4))
  blank <- geo %>% mutate(y = ymaxall * 10^(6 * u))

  cap <- paste0(
    "Points: ratio in individual roots (n = ", min(design$n_roots), "-", max(design$n_roots),
    " per group); large symbols: geometric mean ratio with 95% CI (pooled-variance model). ",
    "Dashed line: ratio = 1 (equal intensity in both compartments). Coloured stars: ratio differs from 1 ",
    "within an isolate; black stars: ratio differs between St133 and Control. ",
    "p-values not corrected across elements.")

  ggplot(pts, aes(ratio, fold, colour = Suillus, shape = Suillus)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.7, seed = 42),
               size = 1.5, alpha = 0.55) +
    geom_pointrange(data = est, aes(y = fold, ymin = lo, ymax = hi),
                    position = position_dodge(width = 0.7), size = 0.35, linewidth = 0.6) +
    geom_text(data = est_st, aes(x = x, y = y, label = label, size = txt_size, colour = Suillus),
              inherit.aes = FALSE, show.legend = FALSE) +
    geom_text(data = dif_st, aes(x = x, y = y, label = label, size = txt_size),
              inherit.aes = FALSE, colour = "black") +
    geom_blank(data = blank, aes(x = 1, y = y), inherit.aes = FALSE) +
    facet_wrap(~ Element, ncol = ncol, scales = "free_y") +
    scale_y_log10(labels = scales::label_number(big.mark = ",", drop0trailing = TRUE),
                  expand = expansion(mult = c(0.05, 0.03))) +
    scale_x_discrete(labels = function(x) str_replace(x, " : ", ":\n")) +
    scale_colour_manual(values = cols, name = "Fungal isolate") +
    scale_shape_manual(values = shps, name = "Fungal isolate") +
    scale_size_identity() +
    labs(x = NULL, y = "Ratio between compartments (fold; log scale)",
         title = paste0("Compartment ratios, ", pb, " mM Pb roots"),
         caption = str_wrap(cap, wrap)) +
    theme_classic(base_size = 9) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
          legend.position = "bottom", panel.spacing = unit(0.9, "lines"),
          plot.title = element_text(size = 9, face = "bold"),
          plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
}

save_fig(plot_profile("Pb", "17.4"), "Fig3a_Pb_compartment_profile", 6, 3.4)
save_fig(plot_ratios("Pb", "17.4", ncol = 1, wrap = 85), "Fig3b_Pb_compartment_ratios", 5.5, 4.4)
save_fig(plot_ratios(elements, "17.4", ncol = 3), "FigS_compartment_ratios_all_elements_Pb17.4mM", 7.2, 8.5)
save_fig(plot_ratios(setdiff(elements, "Pb"), "0", ncol = 3), "FigS_compartment_ratios_all_elements_noPb", 7.2, 8.5)

##
# PB EFFECT ON RATIOS
##
analyse_ratio_pb <- function(d) {
  d <- filter(d, is.finite(logratio))
  if (n_distinct(interaction(d$Suillus, d$Pb_trt, drop = TRUE)) < 4) return(NULL)
  fit <- lm(logratio ~ Suillus * Pb_trt, data = d,
            contrasts = list(Suillus = "contr.sum", Pb_trt = "contr.sum"))
  a3 <- car::Anova(fit, type = 3)
  as.data.frame(a3) %>%
    rownames_to_column("term") %>%
    filter(term %in% c("Suillus", "Pb_trt", "Suillus:Pb_trt")) %>%
    transmute(term = term_lab(term), df1 = Df, df2 = df.residual(fit),
              F_value = `F value`, p = `Pr(>F)`, n_roots = nrow(d))
}

# p-values not corrected across elements
ratio_pb_tab <- ratio_root %>%
  nest(data = -c(Element, ratio)) %>%
  mutate(res = map(data, analyse_ratio_pb)) %>%
  filter(!map_lgl(res, is.null)) %>%
  select(-data) %>%
  unnest(res)

write_csv(ratio_pb_tab, "R_output/compartment_ratio_pb_effect_results.csv")

plot_ratio_by_pb <- function(elems, ratio_name = "Mantle : Cortex", ncol = 4) {
  d <- ratio_root %>% filter(Element %in% elems, ratio == ratio_name) %>%
    mutate(Element = factor(Element, levels = elements))
  strips <- ratio_pb_tab %>% filter(Element %in% elems, ratio == ratio_name) %>%
    mutate(pp = fmt_p(p)) %>% select(Element, term, pp) %>%
    pivot_wider(names_from = term, values_from = pp) %>%
    mutate(panel = sprintf(paste0("<b>%s</b><br><span style='font-size:6.5pt'>",
                                  "Pb p %s &middot; Isolate p %s<br>Isolate × Pb p %s</span>"),
                           Element, `Pb treatment`, Isolate, `Isolate x Pb`))
  d <- left_join(d, select(strips, Element, panel), by = "Element") %>%
    mutate(panel = factor(panel, levels = strips$panel[order(strips$Element)]))

  # y is already logged by scale_y_log10, so plain mean = geometric mean (don't use gmean here)
  ggplot(d, aes(Pb_trt, fold, colour = Suillus, shape = Suillus, group = Suillus)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    stat_summary(fun = mean, geom = "line", linewidth = 0.6,
                 position = position_dodge(width = 0.15)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.06, dodge.width = 0.15, seed = 42),
               size = 1.6, alpha = 0.7) +
    stat_summary(fun = mean, fun.min = min, fun.max = max, geom = "errorbar",
                 width = 0.12, linewidth = 0.7, position = position_dodge(width = 0.15)) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    scale_y_log10(labels = scales::label_number(big.mark = ",", drop0trailing = TRUE)) +
    scale_colour_manual(values = cols, name = "Fungal isolate") +
    scale_shape_manual(values = shps, name = "Fungal isolate") +
    labs(x = "Pb treatment (mM)", y = paste0(ratio_name, " ratio (fold; log scale)"),
         title = paste0("Does Pb treatment shift the ", ratio_name, " distribution?"),
         caption = str_wrap(paste0(
           "Points: individual roots; lines/error bars: geometric mean ± range across ",
           "isolate. Dashed line: ratio = 1. p-values: Type III ANOVA on log10(ratio) ~ ",
           "Isolate * Pb, not corrected across elements."), 120)) +
    theme_classic(base_size = 9) +
    theme(strip.text = ggtext::element_markdown(size = 9, lineheight = 1.15),
          strip.background = element_blank(), legend.position = "bottom",
          panel.spacing = unit(0.9, "lines"),
          plot.title = element_text(size = 9.5, face = "bold"),
          plot.caption = element_text(size = 6.5, hjust = 0, colour = "grey30"))
}

save_fig(plot_ratio_by_pb(c("Pb", "Ca", "Mn", "Fe"), "Mantle : Cortex", ncol = 4),
         "Fig3c_MantleCortex_ratio_by_Pb_treatment", 8.5, 3.2)
save_fig(plot_ratio_by_pb(elements, "Mantle : Cortex", ncol = 3),
         "FigS_MantleCortex_ratio_by_Pb_treatment_all_elements", 7.2, 8.5)

writeLines(capture.output(sessionInfo()), "R_output/sessionInfo.txt")
