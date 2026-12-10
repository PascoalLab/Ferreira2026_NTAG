## =============================================================================
## Plasma p-tau217 and tau PET tracers across the Alzheimer's disease continuum
## Head-to-head comparison of [18F]Flortaucipir and [18F]MK6240
##
## Fill in the three file paths in block 0, then run with source("analysis.R").
## Figures and tables are written to output/.
## =============================================================================

library(tidyverse)
library(tools)        # file_path_sans_ext()
library(ggpubr)
library(boot)
library(psych)

set.seed(20261113)

OUT <- "output"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## -----------------------------------------------------------------------------
## 0. DATA
##    Load a participant-level table into `dat`. One row per participant, with
##    the columns listed in block 2.
## -----------------------------------------------------------------------------
dat <- read.csv("")   # <- add path here

## -----------------------------------------------------------------------------
## 1. ASSUMPTIONS (thresholds, categories, Abeta positivity, model adjustment)
## -----------------------------------------------------------------------------

## Young reference group and positivity thresholds (mean + 2.5 SD)
YOUNG_AGE_MAX <- 30
SD_MULTIPLE   <- 2.5

young <- dat %>% filter(AGE <= YOUNG_AGE_MAX)
thr   <- function(x, k = SD_MULTIPLE) mean(x, na.rm = TRUE) + k * sd(x, na.rm = TRUE)

THRESHOLDS <- c(ptau217          = thr(young$PTAU_217),
                mtl_mk6240       = thr(young$MTL_MK6240_SUVR),
                mtl_flortaucipir = thr(young$MTL_AV1451_SUVR))

## Plasma p-tau217 category boundaries: mean + 2.5, 4.5 and 6.5 SD
PTAU_CATEGORIES <- c(negative_low      = thr(young$PTAU_217, 2.5),
                     low_intermediate  = thr(young$PTAU_217, 4.5),
                     intermediate_high = thr(young$PTAU_217, 6.5))

## Young reference group means, for the fold-change calculation
REFERENCE_MEAN <- c(mtl_mk6240       = mean(young$MTL_MK6240_SUVR, na.rm = TRUE),
                    mtl_flortaucipir = mean(young$MTL_AV1451_SUVR, na.rm = TRUE))

cat("young reference group, n =", nrow(young), "\n")
cat(sprintf("  p-tau217 threshold      %.3f pg/mL\n", THRESHOLDS[["ptau217"]]))
cat(sprintf("  MTL MK6240 threshold    %.3f SUVR\n",  THRESHOLDS[["mtl_mk6240"]]))
cat(sprintf("  MTL Flortaucipir thresh %.3f SUVR\n",  THRESHOLDS[["mtl_flortaucipir"]]))

## Abeta PET positivity: Centiloid cut-off, or a positive visual read below it
CENTILOID_CUTOFF <- 20
USE_VISUAL_READ  <- TRUE

## Published plasma p-tau217 cut-off, for the sensitivity analysis
PUBLISHED_CUTOFF <- 0.42

## Model adjustment (age, sex and site)
COVARIATES <- c("AGE", "SEX", "CNO")   # CNO = study site

## Bootstrap resamples
N_BOOT <- 10000

## Colours
TRACER_COLOURS <- c(Flortaucipir = "#97bf9c", MK6240 = "#6e9cd0",
                    `p-tau217`   = "#b3b3b3")
STATUS_COLOURS <- c(Positive = "#7A90A8", Negative = "#F2F4F7")

## -----------------------------------------------------------------------------
## 2. DERIVED VARIABLES
##    Required columns: SUBJECT_ID, AGE, SEX, CNO (site), CLINICAL_CLASS,
##    CDRSUM, PTAU_217, CENTILOID, AMYLOID_POSITIVITY, MEMORY_COMPOSITE_SCORE,
##    MTL_*_SUVR, NEO_TEMPORAL_*_SUVR, BRAAKI_II_*_SUVR, BRAAKIII_IV_*_SUVR,
##    BRAAKV_VI_*_SUVR, BRAAK_STAGE_AV1451_YOUNG, BRAAK_STAGE_MK6240_YOUNG
## -----------------------------------------------------------------------------
## Collapse the precalculated Braak stage into the four groups used in Figure 5
braak_group <- function(x) {
  factor(case_when(x == "Negative"                     ~ "Braak 0",
                   x %in% c("BraakI",   "BraakII")     ~ "Braak I-II",
                   x %in% c("BraakIII", "BraakIV")     ~ "Braak III-IV",
                   x %in% c("BraakV",   "BraakVI")     ~ "Braak V-VI"),
         levels = c("Braak 0", "Braak I-II", "Braak III-IV", "Braak V-VI"))
}

dat <- dat %>%
  mutate(
    SEX            = factor(SEX),
    CNO            = factor(CNO),
    CLINICAL_CLASS = factor(CLINICAL_CLASS, levels = c("CU", "MCI", "Dementia")),

    amyloid_pos = CENTILOID >= CENTILOID_CUTOFF |
                  (USE_VISUAL_READ & CENTILOID < CENTILOID_CUTOFF &
                   AMYLOID_POSITIVITY == 1),

    amyloid_status = factor(ifelse(amyloid_pos, "Ab+", "Ab-"), levels = c("Ab-", "Ab+")),

    ptau217_pos      = PTAU_217        > THRESHOLDS[["ptau217"]],
    mk6240_pos       = MTL_MK6240_SUVR > THRESHOLDS[["mtl_mk6240"]],
    flortaucipir_pos = MTL_AV1451_SUVR > THRESHOLDS[["mtl_flortaucipir"]],

    ptau217_category = factor(case_when(
      PTAU_217 <= PTAU_CATEGORIES[["negative_low"]]      ~ "Negative",
      PTAU_217 <= PTAU_CATEGORIES[["low_intermediate"]]  ~ "Low",
      PTAU_217 <= PTAU_CATEGORIES[["intermediate_high"]] ~ "Intermediate",
      PTAU_217 >  PTAU_CATEGORIES[["intermediate_high"]] ~ "High"
    ), levels = c("Negative", "Low", "Intermediate", "High")),

    tau_concordance = factor(paste0(
      ifelse(flortaucipir_pos, "Flortaucipir+", "Flortaucipir-"), "/",
      ifelse(mk6240_pos, "MK6240+", "MK6240-"))),

    fc_mk6240       = MTL_MK6240_SUVR / REFERENCE_MEAN[["mtl_mk6240"]],
    fc_flortaucipir = MTL_AV1451_SUVR / REFERENCE_MEAN[["mtl_flortaucipir"]],

    cdrsb_group   = cut(CDRSUM, c(-Inf, 0, 2, 4, Inf),
                        labels = c("0", "0.5-2", "2.5-4", ">= 4.5")),
    age_group     = cut(AGE, c(50, 60, 70, 80, Inf), right = FALSE,
                        labels = c("50-60", "60-70", "70-80", "> 80")),
    centiloid_bin = cut(CENTILOID, c(-Inf, 20, 60, 100, Inf),
                        labels = c("< 20", "20-60", "60-100", "> 100")),

    ## Braak stage comes precalculated, one column per tracer
    braak_flortaucipir = braak_group(BRAAK_STAGE_AV1451_YOUNG),
    braak_mk6240       = braak_group(BRAAK_STAGE_MK6240_YOUNG)
  )

## Analysis sample: age >= 50 (QC filters already applied in block 0)
df <- dat %>%
  filter(AGE >= 50,
         !is.na(CENTILOID), !is.na(PTAU_217),
         !is.na(MTL_MK6240_SUVR), !is.na(MTL_AV1451_SUVR)) %>%
  as.data.frame()

cat("analysis sample (age >= 50, complete biomarkers), n =", nrow(df), "\n")
print(table(df$ptau217_category))

## Exact McNemar test for two paired binary vectors
mcnemar_exact <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  b <- sum(x & !y); c_ <- sum(!x & y)
  if (b + c_ == 0) return(NA_real_)
  binom.test(b, b + c_, p = 0.5)$p.value
}

## Newcombe confidence interval for the difference between paired proportions
newcombe_ci <- function(x, y, conf = 0.95) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n == 0) return(c(diff = NA_real_, lower = NA_real_, upper = NA_real_))
  a <- sum(x & y); b <- sum(x & !y); c_ <- sum(!x & y); d <- sum(!x & !y)
  p1 <- (a + b) / n; p2 <- (a + c_) / n
  z  <- qnorm(1 - (1 - conf) / 2)
  wilson <- function(p) {
    den <- 1 + z^2 / n
    ctr <- (p + z^2 / (2 * n)) / den
    h   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
    c(ctr - h, ctr + h)
  }
  w1 <- wilson(p1); w2 <- wilson(p2)
  den <- sqrt((a + b) * (c_ + d) * (a + c_) * (b + d))
  phi <- if (!is.na(den) && den > 0) (a * d - b * c_) / den else 0
  c(diff  = p1 - p2,
    lower = (p1 - p2) - sqrt((p1 - w1[1])^2 - 2 * phi * (p1 - w1[1]) * (w2[2] - p2) + (w2[2] - p2)^2),
    upper = (p1 - p2) + sqrt((w1[2] - p1)^2 - 2 * phi * (w1[2] - p1) * (p2 - w2[1]) + (p2 - w2[1])^2))
}

stars <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***",
                               p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")

## -----------------------------------------------------------------------------
## 3. FIGURE 1. Voxelwise association between plasma p-tau217 and tau PET
##
## Voxelwise linear models were fitted in R with the RMINC package on the
## normalised, masked and smoothed parametric images, adjusted for age, sex and
## site, and corrected with mincFDR. The difference between tracers was tested
## in the same framework with a participant random intercept. Panel b reports
## the proportion of voxels reaching significance within each regional mask.
##
## This step is not reproduced here because it requires the image files and the
## regional masks, which are not distributed with this code; see the Data
## availability statement.
## -----------------------------------------------------------------------------

## -----------------------------------------------------------------------------
## 4. FIGURE 2. Tau PET burden and positivity across plasma p-tau217 categories
## -----------------------------------------------------------------------------
fold_change <- df %>%
  group_by(ptau217_category, .drop = FALSE) %>%
  summarise(across(c(fc_mk6240, fc_flortaucipir),
                   list(mean = ~mean(.x), se = ~sd(.x) / sqrt(length(.x)))),
            n = n(), .groups = "drop") %>%
  pivot_longer(-c(ptau217_category, n), names_to = c("tracer", ".value"),
               names_pattern = "fc_(.*)_(.*)") %>%
  mutate(tracer = factor(recode(tracer, mk6240 = "MK6240",
                                flortaucipir = "Flortaucipir"),
                         levels = c("Flortaucipir", "MK6240")))

p2a <- ggplot(fold_change, aes(ptau217_category, mean, colour = tracer, group = tracer)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1.1) + geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.12) +
  scale_colour_manual(values = TRACER_COLOURS) +
  scale_x_discrete(drop = FALSE) +
  labs(x = "Plasma p-tau217 categories", y = "MTL SUVR fold change") +
  theme_classic(base_size = 10) +
  theme(aspect.ratio = 1, legend.position = "top", legend.title = element_blank())

positivity_by_category <- df %>%
  pivot_longer(c(flortaucipir_pos, mk6240_pos),
               names_to = "tracer", values_to = "positive") %>%
  mutate(tracer = factor(recode(sub("_pos", "", tracer), mk6240 = "MK6240",
                                flortaucipir = "Flortaucipir"),
                         levels = c("Flortaucipir", "MK6240"))) %>%
  group_by(ptau217_category, tracer, .drop = FALSE) %>%
  summarise(n = n(), Positive = mean(positive) * 100, .groups = "drop") %>%
  mutate(Negative = 100 - Positive) %>%
  pivot_longer(c(Positive, Negative), names_to = "status", values_to = "pct") %>%
  mutate(status = factor(status, levels = c("Positive", "Negative")))

p2b <- ggplot(positivity_by_category, aes(tracer, pct, fill = status)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = ifelse(pct >= 3, paste0(round(pct), "%"), "")),
            position = position_stack(vjust = 0.5), size = 2.4) +
  facet_wrap(~ptau217_category, nrow = 1, strip.position = "bottom", drop = FALSE) +
  scale_fill_manual(values = STATUS_COLOURS, name = "MTL status") +
  scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
  labs(x = "Plasma p-tau217 categories",
       y = "Proportion of tau PET positivity (%)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", strip.placement = "outside",
        strip.background = element_blank())

## Plasma concentration at 50% predicted probability of tau PET positivity
ed50 <- function(fit) unname(exp(-coef(fit)[1] / coef(fit)[2]))

ed50_ci <- function(outcome, data, R = 2000) {
  quantile(replicate(R, {
    d <- data[sample(nrow(data), replace = TRUE), ]
    f <- try(glm(reformulate("log(PTAU_217)", outcome), d, family = binomial),
             silent = TRUE)
    if (inherits(f, "try-error")) NA_real_ else ed50(f)
  }), c(0.025, 0.975), na.rm = TRUE)
}

fit_flor <- glm(flortaucipir_pos ~ log(PTAU_217), df, family = binomial)
fit_mk   <- glm(mk6240_pos       ~ log(PTAU_217), df, family = binomial)
ci_flor  <- ed50_ci("flortaucipir_pos", df)
ci_mk    <- ed50_ci("mk6240_pos", df)

cat("50% probability of tau PET positivity (pg/mL):\n")
cat(sprintf("  MK6240       %.2f (95%% CI %.2f-%.2f)\n", ed50(fit_mk), ci_mk[1], ci_mk[2]))
cat(sprintf("  Flortaucipir %.2f (95%% CI %.2f-%.2f)\n", ed50(fit_flor), ci_flor[1], ci_flor[2]))

grid <- seq(0.001, 3, length.out = 300)
curves <- bind_rows(
  tibble(PTAU_217 = grid, tracer = "Flortaucipir",
         p = predict(fit_flor, tibble(PTAU_217 = grid), type = "response")),
  tibble(PTAU_217 = grid, tracer = "MK6240",
         p = predict(fit_mk, tibble(PTAU_217 = grid), type = "response"))
) %>% mutate(tracer = factor(tracer, levels = c("Flortaucipir", "MK6240")))

marks <- tibble(tracer = factor(c("Flortaucipir", "MK6240"),
                                levels = c("Flortaucipir", "MK6240")),
                PTAU_217 = c(ed50(fit_flor), ed50(fit_mk)))

p2c <- ggplot(curves, aes(PTAU_217, p, colour = tracer)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_segment(data = marks, aes(x = PTAU_217, xend = PTAU_217, y = 0, yend = 0.5),
               linetype = "dotted", colour = "grey40", inherit.aes = FALSE) +
  geom_line(linewidth = 1) +
  geom_point(data = marks, aes(y = 0.5), size = 2.5) +
  geom_text(data = marks, aes(y = 0.55, label = sprintf("%.2f", PTAU_217)), size = 2.6) +
  scale_colour_manual(values = TRACER_COLOURS) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Plasma p-tau217 (pg/mL)", y = "Probability of tau PET positive") +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.title = element_blank())

ggsave(file.path(OUT, "Figure_2.pdf"),
       ggarrange(p2a, p2b, p2c, ncol = 3, widths = c(0.85, 1, 0.8),
                 labels = c("a", "b", "c")),
       width = 15, height = 5)

## -----------------------------------------------------------------------------
## 5. FIGURE 3. Biomarker positivity across clinical and biological groups
##    Paired proportions compared with the exact McNemar test; 95% CI for the
##    difference by Newcombe's method.
## -----------------------------------------------------------------------------
positivity_stats <- function(data, group_var) {
  data %>%
    filter(!is.na(.data[[group_var]])) %>%
    group_by(group = .data[[group_var]]) %>%
    group_modify(~{
      f <- .x$flortaucipir_pos; m <- .x$mk6240_pos; p <- .x$ptau217_pos
      cf <- newcombe_ci(f, p); cm <- newcombe_ci(m, p)
      tibble(n = nrow(.x),
             Flortaucipir = mean(f) * 100, MK6240 = mean(m) * 100,
             `p-tau217`   = mean(p) * 100,
             diff_flor = cf[[1]] * 100, lo_flor = cf[[2]] * 100, hi_flor = cf[[3]] * 100,
             diff_mk   = cm[[1]] * 100, lo_mk   = cm[[2]] * 100, hi_mk   = cm[[3]] * 100,
             p_flor = mcnemar_exact(f, p), p_mk = mcnemar_exact(m, p))
    }) %>% ungroup()
}

STRATA <- c(`Clinical diagnosis` = "CLINICAL_CLASS", `CDR-SB` = "cdrsb_group",
            Centiloid = "centiloid_bin", `Age (years)` = "age_group")

fig3 <- lapply(STRATA, function(v) positivity_stats(df, v))

plot_rates <- function(s, xlab, show_y) {
  s %>%
    select(group, Flortaucipir, MK6240, `p-tau217`) %>%
    pivot_longer(-group, names_to = "Biomarker", values_to = "pct") %>%
    mutate(Biomarker = factor(Biomarker, names(TRACER_COLOURS))) %>%
    ggplot(aes(group, pct, fill = Biomarker)) +
    geom_col(position = position_dodge(0.8), width = 0.7,
             colour = "black", linewidth = 0.3) +
    scale_fill_manual(values = TRACER_COLOURS) +
    scale_y_continuous(limits = c(0, 100), expand = c(0, 0),
                       labels = function(x) paste0(x, "%")) +
    labs(x = xlab, y = if (show_y) "Proportion positive (%)" else "") +
    theme_classic(base_size = 11) + theme(legend.position = "none")
}

plot_differences <- function(s, xlab, show_y) {
  s %>%
    pivot_longer(c(diff_flor, diff_mk), names_to = "which", values_to = "diff") %>%
    mutate(which = sub("diff_", "", which),
           lo = if_else(which == "flor", lo_flor, lo_mk),
           hi = if_else(which == "flor", hi_flor, hi_mk),
           p  = if_else(which == "flor", p_flor,  p_mk),
           Comparison = factor(if_else(which == "flor",
                                       "Flortaucipir \u2212 p-tau217",
                                       "MK6240 \u2212 p-tau217")),
           label = paste0(round(diff), "%", stars(p))) %>%
    ggplot(aes(group, diff, colour = Comparison)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(0.5),
                    size = 0.4, linewidth = 0.8, fatten = 3) +
    geom_text(aes(label = label, y = if_else(diff >= 0, hi + 2, lo - 2)),
              position = position_dodge(0.5), size = 2.6, show.legend = FALSE) +
    scale_colour_manual(values = unname(TRACER_COLOURS[1:2])) +
    scale_y_continuous(limits = c(-50, 15), expand = c(0, 0),
                       labels = function(x) paste0(x, "%")) +
    labs(x = xlab, y = if (show_y) "Difference in positivity (%)" else "") +
    theme_classic(base_size = 11) + theme(legend.position = "none")
}

first <- c(TRUE, FALSE, FALSE, FALSE)
ggsave(file.path(OUT, "Figure_3.pdf"),
       ggarrange(
         ggarrange(plotlist = Map(plot_rates, fig3, names(STRATA), first),
                   ncol = 4, labels = c("a", "b", "c", "d")),
         ggarrange(plotlist = Map(plot_differences, fig3, names(STRATA), first),
                   ncol = 4, labels = c("e", "f", "g", "h")),
         nrow = 2),
       width = 14, height = 9)

bind_rows(Map(function(s, nm) mutate(s, stratum = nm, .before = 1),
              fig3, names(STRATA))) %>%
  write.csv(file.path(OUT, "figure3_positivity.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## 6. FIGURE 4. Concordance between plasma p-tau217 and tau PET positivity
## -----------------------------------------------------------------------------
concordance <- df %>%
  count(ptau217_pos, tau_concordance) %>%
  group_by(ptau217_pos) %>% mutate(pct = n / sum(n) * 100) %>% ungroup()

composition <- function(var, labels = NULL) {
  df %>%
    mutate(level = as.character(.data[[var]]),
           level = if (is.null(labels)) level else recode(level, !!!labels)) %>%
    count(ptau217_pos, tau_concordance, level) %>%
    group_by(ptau217_pos, tau_concordance) %>%
    mutate(pct = n / sum(n) * 100) %>% ungroup() %>%
    mutate(variable = var, .before = 1)
}

fig4 <- bind_rows(
  composition("amyloid_pos", c(`TRUE` = "Positive", `FALSE` = "Negative")),
  composition("CLINICAL_CLASS")
) %>%
  mutate(level = factor(level, levels = c("Positive", "Negative",
                                          "CU", "MCI", "Dementia")))

plot_donut <- function(pos) {
  concordance %>% filter(ptau217_pos == pos) %>%
    ggplot(aes(2, pct, fill = tau_concordance)) +
    geom_col(width = 1) + coord_polar("y") + xlim(0.5, 2.5) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              position = position_stack(vjust = 0.5), size = 2.6) +
    theme_void() + theme(legend.position = "bottom", legend.title = element_blank())
}

plot_composition <- function(var, pos, ylab) {
  fig4 %>% filter(variable == var, ptau217_pos == pos) %>%
    ggplot(aes(tau_concordance, pct, fill = droplevels(level))) +
    geom_col(width = 0.75) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              position = position_stack(vjust = 0.5), size = 2.4) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6))
}

ggsave(file.path(OUT, "Figure_4.pdf"),
       ggarrange(
         ggarrange(plot_donut(FALSE),
                   plot_composition("amyloid_pos", FALSE, "Percentage (%)"),
                   plot_composition("CLINICAL_CLASS", FALSE, ""),
                   ncol = 3, labels = c("a", "b", "c")),
         ggarrange(plot_donut(TRUE),
                   plot_composition("amyloid_pos", TRUE, "Percentage (%)"),
                   plot_composition("CLINICAL_CLASS", TRUE, ""),
                   ncol = 3, labels = c("e", "f", "g")),
         nrow = 2),
       width = 12, height = 9)

write.csv(fig4, file.path(OUT, "figure4_composition.csv"), row.names = FALSE)

## Association within the largest discordant subgroup, before and after
## adjustment for Abeta burden
df %>%
  filter(tau_concordance == "Flortaucipir-/MK6240+") %>%
  group_by(ptau217_pos) %>%
  group_modify(~tibble(
    n        = nrow(.x),
    r_flor   = cor(.x$PTAU_217, .x$MTL_AV1451_SUVR),
    r_mk     = cor(.x$PTAU_217, .x$MTL_MK6240_SUVR),
    r_mk_adj = cor(resid(lm(PTAU_217 ~ CENTILOID, .x)),
                   resid(lm(MTL_MK6240_SUVR ~ CENTILOID, .x)))
  )) %>% print()

## -----------------------------------------------------------------------------
## 7. FIGURE 5. Memory performance and biomarker discrimination
##    a  memory composite across Braak stages for each tracer and across plasma
##       p-tau217 categories, with ANOVA and Tukey post-hoc comparisons between
##       consecutive stages
##    b  Cohen's d and -log10(p) for Ab- vs Ab+, CU Ab+ vs MCI Ab+ and
##       MCI Ab+ vs dementia Ab+, by Braak region and for plasma p-tau217
## -----------------------------------------------------------------------------
BRAAK_COLOURS <- c("Braak 0" = "#bdbdbd", "Braak I-II" = "#dcd4e8",
                   "Braak III-IV" = "#b3a3cf", "Braak V-VI" = "#6f5ba6")
PTAU_COLOURS  <- c("Negative" = "#f6ddc3", "Low" = "#f2c08a",
                   "Intermediate" = "#e8a06a", "High" = "#c98a68")

BIOMARKER_COLOURS <- c(`P-tau217` = "#d6417f", Flortaucipir = "#8fae9d",
                       `MK-6240`  = "#5b7f95")
BIOMARKER_SHAPES  <- c(`P-tau217` = 23, Flortaucipir = 21, `MK-6240` = 24)

## Figure 5 sample: memory composite available and no discordant Braak staging
df5 <- df %>%
  filter(!is.na(MEMORY_COMPOSITE_SCORE),
         BRAAK_STAGE_AV1451_YOUNG != "Discordant",
         BRAAK_STAGE_MK6240_YOUNG != "Discordant")

## Braak 0 participants are kept regardless of Ab status; Braak-positive groups
## include Ab-positive participants only
df5_flor <- df5 %>% filter(braak_flortaucipir == "Braak 0" | amyloid_pos)
df5_mk   <- df5 %>% filter(braak_mk6240       == "Braak 0" | amyloid_pos)

## Panel a --------------------------------------------------------------------
memory_panel <- function(data, stage_var, colours, title, show_y = TRUE) {
  d <- data %>% filter(!is.na(.data[[stage_var]])) %>% droplevels()
  lv <- levels(d[[stage_var]])

  ## Tukey post-hoc P values for consecutive stages
  tk <- TukeyHSD(aov(reformulate(stage_var, "MEMORY_COMPOSITE_SCORE"), d))[[stage_var]]
  consecutive <- data.frame(
    i = seq_len(length(lv) - 1),
    p = sapply(seq_len(length(lv) - 1), function(k) {
      nm <- c(paste(lv[k + 1], lv[k], sep = "-"), paste(lv[k], lv[k + 1], sep = "-"))
      tk[rownames(tk) %in% nm, "p adj"][1]
    })
  ) %>%
    mutate(label = ifelse(p < 0.001, "< 0.001", sprintf("%.2f", p)),
           y = max(d$MEMORY_COMPOSITE_SCORE) + 0.35 + 0.55 * (i %% 2))

  ggplot(d, aes(.data[[stage_var]], MEMORY_COMPOSITE_SCORE)) +
    geom_boxplot(aes(fill = .data[[stage_var]]), outlier.shape = NA,
                 width = 0.7, linewidth = 0.4, colour = "black") +
    geom_point(aes(fill = .data[[stage_var]]), shape = 21, size = 1.8,
               colour = "black", stroke = 0.3, alpha = 0.75,
               position = position_jitter(width = 0.2, seed = 1)) +
    geom_segment(data = consecutive, inherit.aes = FALSE,
                 aes(x = i, xend = i + 1, y = y, yend = y), linewidth = 0.4) +
    geom_text(data = consecutive, inherit.aes = FALSE,
              aes(x = i + 0.5, y = y + 0.2, label = label), size = 2.6) +
    scale_fill_manual(values = colours) +
    labs(x = NULL, y = if (show_y) "Memory Composite" else "", title = title) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0, face = "bold", size = 10))
}

p5a <- ggarrange(
  memory_panel(df5_flor, "braak_flortaucipir", BRAAK_COLOURS, "Flortaucipir"),
  memory_panel(df5_mk,   "braak_mk6240",       BRAAK_COLOURS, "MK-6240",  FALSE),
  memory_panel(df5,      "ptau217_category",   PTAU_COLOURS,  "P-tau217", FALSE),
  ncol = 3)

## Panel b --------------------------------------------------------------------
BIOMARKERS <- list(
  list(label = "P-tau217",     var = "PTAU_217",                group = "P-tau217"),
  list(label = "Braak I-II",   var = "BRAAKI_II_AV1451_SUVR",   group = "Flortaucipir"),
  list(label = "Braak III-IV", var = "BRAAKIII_IV_AV1451_SUVR", group = "Flortaucipir"),
  list(label = "Braak V-VI",   var = "BRAAKV_VI_AV1451_SUVR",   group = "Flortaucipir"),
  list(label = "Braak I-II",   var = "BRAAKI_II_MK6240_SUVR",   group = "MK-6240"),
  list(label = "Braak III-IV", var = "BRAAKIII_IV_MK6240_SUVR", group = "MK-6240"),
  list(label = "Braak V-VI",   var = "BRAAKV_VI_MK6240_SUVR",   group = "MK-6240")
)

## -log10(P) of the Wilcoxon rank-sum test, computed in log space so that very
## small P values do not underflow to zero
wilcox_neg_log10p <- function(a, b) {
  r  <- rank(c(a, b))
  n1 <- length(a); n2 <- length(b); n <- n1 + n2
  W  <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  ties  <- table(r)
  sigma <- sqrt(n1 * n2 / 12 *
                ((n + 1) - sum(ties^3 - ties) / (n * (n - 1))))
  z <- (W - n1 * n2 / 2) / sigma
  -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
}

## Cohen's d and Wilcoxon P for one biomarker between two groups
effect_size <- function(data, var, group_var, pos, neg) {
  if (!var %in% names(data)) {
    warning("column not found: ", var, call. = FALSE)
    return(NULL)
  }
  a <- na.omit(data[[var]][data[[group_var]] == pos])
  b <- na.omit(data[[var]][data[[group_var]] == neg])
  if (length(a) < 5 || length(b) < 5) {
    warning(sprintf("too few observations for %s (%s: n=%d, %s: n=%d)",
                    var, pos, length(a), neg, length(b)), call. = FALSE)
    return(NULL)
  }
  nlp <- wilcox_neg_log10p(a, b)
  data.frame(d = (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2),
             neg_log10_p = nlp,
             p = 10^(-nlp),
             n_pos = length(a), n_neg = length(b))
}

discrimination <- function(data, group_var, pos, neg, contrast) {
  bind_rows(lapply(BIOMARKERS, function(b) {
    e <- effect_size(data, b$var, group_var, pos, neg)
    if (is.null(e)) return(NULL)
    cbind(contrast = contrast, label = b$label, Biomarker = b$group, e)
  }))
}

df5_pos <- df5 %>% filter(amyloid_pos)

fig5b <- bind_rows(
  discrimination(df5,     "amyloid_status", "Ab+", "Ab-",      "Ab- vs Ab+"),
  discrimination(df5_pos, "CLINICAL_CLASS", "MCI", "CU",       "CU Ab+ vs MCI Ab+"),
  discrimination(df5_pos, "CLINICAL_CLASS", "Dementia", "MCI", "MCI Ab+ vs Dementia Ab+")
) %>%
  mutate(Biomarker = factor(Biomarker, levels = names(BIOMARKER_COLOURS)),
         contrast  = factor(contrast, levels = c("Ab- vs Ab+", "CU Ab+ vs MCI Ab+",
                                                 "MCI Ab+ vs Dementia Ab+")))
## Each contrast keeps its own y range, with headroom for the labels; the
## x axis is shared so effect sizes are comparable across panels.
volcano_panel <- function(data, title) {
  ggplot(data, aes(d, neg_log10_p, fill = Biomarker, shape = Biomarker)) +
    geom_point(size = 3, colour = "black", stroke = 0.3) +
    geom_text(aes(label = label, colour = Biomarker), vjust = 1.9, size = 2.4,
              show.legend = FALSE) +
    scale_fill_manual(values = BIOMARKER_COLOURS) +
    scale_colour_manual(values = BIOMARKER_COLOURS) +
    scale_shape_manual(values = BIOMARKER_SHAPES) +
    scale_x_continuous(limits = c(0, 2), breaks = seq(0, 2, 0.5)) +
    scale_y_continuous(
      limits = c(0, max(data$neg_log10_p[is.finite(data$neg_log10_p)]) * 1.15),
      expand = c(0, 0)) +
    labs(x = "Effect size (Cohen's d)", y = "-log10(p value)", title = title) +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(hjust = 0, size = 10),
          legend.position = "none")
}

p5b <- ggarrange(
  plotlist = lapply(levels(fig5b$contrast),
                    function(k) volcano_panel(filter(fig5b, contrast == k), k)),
  ncol = 3)

legend_src <- ggplot(fig5b, aes(d, neg_log10_p, fill = Biomarker, shape = Biomarker)) +
  geom_point(size = 3, colour = "black") +
  scale_fill_manual(values = BIOMARKER_COLOURS, name = NULL) +
  scale_shape_manual(values = BIOMARKER_SHAPES, name = NULL) +
  theme_void() + theme(legend.position = "bottom")

ggsave(file.path(OUT, "Figure_5.pdf"),
       ggarrange(p5a, p5b, get_legend(legend_src), nrow = 3,
                 heights = c(1, 1, 0.1), labels = c("a", "b", "")),
       width = 13, height = 9)

write.csv(fig5b, file.path(OUT, "figure5_discrimination.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## 8. TABLE 2. Correlations of plasma p-tau217 with Abeta PET and tau PET
##    Partial Spearman correlations on residuals of age, sex and site.
##    Bootstrap confidence intervals and P values; Steiger's test reported for
##    reference; FDR across the nine comparisons by Benjamini-Hochberg.
## -----------------------------------------------------------------------------
PET_MEASURES <- c(`Ab PET`               = "CENTILOID",
                  `MK6240 tau PET`       = "NEO_TEMPORAL_MK6240_SUVR",
                  `Flortaucipir tau PET` = "NEO_TEMPORAL_AV1451_SUVR")

residualise <- function(data, vars) {
  X <- model.matrix(reformulate(COVARIATES), data = data)
  for (v in vars) data[[paste0(v, "_r")]] <- qr.resid(qr(X), data[[v]])
  data
}

partial_rho <- function(data, a, b) {
  s  <- na.omit(data[, paste0(c("PTAU_217", a, b), "_r")])
  rA <- cor(s[[1]], s[[2]], method = "spearman")
  rB <- cor(s[[1]], s[[3]], method = "spearman")
  c(rA = rA, rB = rB, rAB = cor(s[[2]], s[[3]], method = "spearman"),
    diff = rA - rB, n = nrow(s))
}

table2 <- function(data) {
  vars  <- c("PTAU_217", unname(PET_MEASURES))
  pairs <- combn(names(PET_MEASURES), 2, simplify = FALSE)

  out <- bind_rows(lapply(levels(data$CLINICAL_CLASS), function(g) {
    d <- residualise(droplevels(data[data$CLINICAL_CLASS == g, ]), vars)
    bind_rows(lapply(pairs, function(pr) {
      a <- PET_MEASURES[[pr[1]]]; b <- PET_MEASURES[[pr[2]]]
      est <- partial_rho(d, a, b)
      bt  <- boot(d, function(x, i) partial_rho(residualise(droplevels(x[i, ]), vars),
                                                a, b)[["diff"]], R = N_BOOT)
      ci  <- tryCatch(boot.ci(bt, type = "bca")$bca[4:5],
                      error   = function(e) quantile(bt$t, c(.025, .975), na.rm = TRUE),
                      warning = function(w) quantile(bt$t, c(.025, .975), na.rm = TRUE))
      z <- psych::r.test(n = est[["n"]], r12 = est[["rA"]],
                         r13 = est[["rB"]], r23 = est[["rAB"]])
      data.frame(stage = g, A = pr[1], B = pr[2], n = est[["n"]],
                 rho_A = est[["rA"]], rho_B = est[["rB"]], diff = est[["diff"]],
                 lower = ci[1], upper = ci[2],
                 p_boot = max(2 * min(mean(bt$t <= 0), mean(bt$t >= 0)),
                              1 / (N_BOOT + 1)),
                 p_steiger = as.numeric(z$p)[1])
    }))
  }))

  out$p_fdr <- p.adjust(out$p_boot, method = "BH")
  out
}

tab2 <- table2(df)
print(tab2)
write.csv(tab2, file.path(OUT, "table2_correlations.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## 9. SUPPLEMENTARY. Regional regressions, sex effects, threshold sensitivity
## -----------------------------------------------------------------------------
REGIONS <- c(Early = "MTL", Intermediate = "NEO_TEMPORAL", Late = "BRAAKV_VI")
TRACER_SUFFIX <- c(Flortaucipir = "AV1451", MK6240 = "MK6240")

## Partial R2 of plasma p-tau217, adjusted for age, sex and site
partial_r2 <- function(data, outcome) {
  full <- lm(reformulate(c("PTAU_217", COVARIATES), outcome), data)
  red  <- lm(reformulate(COVARIATES, outcome), data)
  (summary(full)$r.squared - summary(red)$r.squared) /
    (1 - summary(red)$r.squared)
}

## Main effect of sex, and the plasma p-tau217 x sex interaction
sex_effects <- function(data, outcome) {
  m <- summary(lm(reformulate(c("PTAU_217", COVARIATES), outcome), data))$coefficients
  i <- summary(lm(reformulate(c("PTAU_217 * SEX", setdiff(COVARIATES, "SEX")),
                              outcome), data))$coefficients
  data.frame(
    sex_beta = m[grep("^SEX", rownames(m))[1], "Estimate"],
    sex_p    = m[grep("^SEX", rownames(m))[1], "Pr(>|t|)"],
    int_beta = i[grep("^PTAU_217:SEX", rownames(i))[1], "Estimate"],
    int_p    = i[grep("^PTAU_217:SEX", rownames(i))[1], "Pr(>|t|)"]
  )
}

## Agreement between the primary threshold and an alternative definition
cohens_kappa <- function(a, b) {
  po <- mean(a == b)
  pe <- mean(a) * mean(b) + mean(!a) * mean(!b)
  (po - pe) / (1 - pe)
}

threshold_agreement <- function(values, primary, alternative) {
  a <- values > primary; b <- values > alternative
  data.frame(threshold      = alternative,
             positive_pct   = mean(b) * 100,
             discordant_pct = mean(a != b) * 100,
             kappa          = cohens_kappa(a, b))
}
