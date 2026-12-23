# Adapted from the August 2026 trial script. Default: original digitized data.
library(ggplot2); library(dplyr); library(patchwork)
library(IPDfromKM); library(survival)
library(readxl)
library(cowplot); library(magick)

source(file.path("..", "EDB1_reference.R"), local = TRUE, encoding = "UTF-8")
PARENT <- "original_points"
OUT <- "results"
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
use_new <- isTRUE(getOption("km.redigitized", FALSE))
if (use_new) {
  OUT <- "results/redigitized"
  dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
}
set.seed(20261213)
read_km <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE))
    as.data.frame(read_excel(path))
  else
    read.csv(path, stringsAsFactors = FALSE)
}

plot_km <- function(csv_path, arms, hr_label, title = "",
                    y_percent = TRUE, palette = c("#3B6FB6", "#9E2B33"),
                    x_breaks = 6, lwd = 1.1, ci_df = NULL, risk = NULL, trunc_t = NULL,
                    disp_arms = arms) {   # disp_arms = pretty legend/risk-table labels
  dat <- read_km(csv_path)
  dat$arm <- factor(dat$arm, levels = arms)
  if (!is.null(trunc_t)) dat <- dat[dat$time <= trunc_t, ]
  maxt <- max(dat$time)
  if (!is.null(risk)) maxt <- max(maxt, vapply(risk, function(r) max(r$trisk), numeric(1)))
  if (!is.null(trunc_t)) maxt <- trunc_t
  xbrk   <- seq(0, maxt, x_breaks)
  xscale <- scale_x_continuous(breaks = xbrk, limits = c(0, maxt),
                               expand = expansion(mult = c(0.035, 0.03)))

  p <- ggplot(dat, aes(time, surv, colour = arm))
  if (!is.null(ci_df)) {
    if (!is.null(trunc_t)) ci_df <- ci_df[ci_df$time <= trunc_t, ]
    ci_df$arm <- factor(ci_df$arm, levels = arms)
    ci_df <- do.call(rbind, lapply(levels(ci_df$arm), function(a) {
      s <- ci_df[ci_df$arm == a, ]; s <- s[order(s$time), ]
      if (nrow(s) && s$time[nrow(s)] < maxt) {
        last <- s[nrow(s), ]; last$time <- maxt; s <- rbind(s, last)
      }
      s
    }))
    p <- p +
      geom_ribbon(data = ci_df, inherit.aes = FALSE,
                  aes(x = time, ymin = lower, ymax = upper, fill = arm), alpha = 0.18) +
      scale_fill_manual(values = palette, guide = "none")
  }
  p <- p +
    geom_line(linewidth = lwd) +
    scale_colour_manual(values = palette, labels = disp_arms, name = NULL) +
    xscale +
    # MATCH EMULATION: y tick labels are plain numbers (no "%"); axis title stays "OS (%)"
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0),
                       breaks = c(0, .25, .5, .75, 1),
                       labels = if (y_percent) function(x) x * 100 else waiver()) +
    labs(x = "Months",
         y = if (y_percent) "OS (%)" else "Probability of overall survival",
         title = title) +
    annotate("text", x = maxt, y = 0.97, hjust = 1, vjust = 1,
             size = 4.3, label = hr_label) +
    guides(colour = guide_legend(override.aes = list(linewidth = 2), reverse = TRUE)) +
    theme_classic(base_size = 13) +
    theme(legend.position  = "top",
          legend.direction = "horizontal",
          legend.text      = element_text(size = 12),
          legend.key.width = unit(28, "pt"),
          plot.title       = element_text(face = "bold", size = 18))

  if (is.null(risk)) return(p)

  tab <- do.call(rbind, lapply(arms, function(a) {
    keep <- risk[[a]]$trisk <= maxt
    data.frame(time = risk[[a]]$trisk[keep], n = risk[[a]]$nrisk[keep], arm = a)
  }))
  tab$arm <- factor(tab$arm, levels = arms)
  ptab <- ggplot(tab, aes(time, arm, colour = arm, label = n)) +
    geom_text(size = 3.3) +
    scale_colour_manual(values = palette, guide = "none") +
    xscale +
    scale_y_discrete(limits = arms, labels = disp_arms) +
    labs(x = NULL, y = NULL, title = "Number at risk") +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.line   = element_blank(),
          axis.ticks  = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_text(colour = palette, hjust = 0, size = 11),
          plot.title  = element_text(size = 11))

  p / ptab + plot_layout(heights = c(4, 1))
}

build_ipd <- function(csv_path, arms, risk) {
  dat <- read_km(csv_path); ipd <- list()
  for (i in seq_along(arms)) {
    a <- arms[i]; sub <- dat[dat$arm == a, c("time", "surv")]
    sub <- sub[order(sub$time), ]; r <- risk[[a]]
    pre <- preprocess(sub, trisk = r$trisk, nrisk = r$nrisk, maxy = 1)
    d <- getIPD(pre, armID = i - 1L, tot.events = r$events)$IPD; d$arm <- a; ipd[[a]] <- d
  }
  bind_rows(ipd)
}

# Pointwise 95% CI for S(t) per arm (survfit default confidence type), from reconstructed IPD
km_ci <- function(ipd, arms) {
  d <- ipd; d$arm <- factor(d$arm, levels = arms)
  fit <- survfit(Surv(time, status) ~ arm, data = d)
  s <- summary(fit, censored = TRUE)
  data.frame(time  = s$time,
             lower = s$lower,
             upper = s$upper,
             arm   = factor(sub("arm=", "", as.character(s$strata)), levels = arms))
}

cfg <- list(
  checkmate = list(
    csv = file.path(PARENT, "checkmate5y_nivo_vs_doce.csv"), arms = c("Nivolumab", "Docetaxel"),
    pub_hr = "HR, 0.68 (95% CI 0.59–0.78)",
    title = "CheckMate 017/057", yp = TRUE, xb = 6, pal = c("#1F76B4", "#D52628"),
    trunc = floor(edb1_reference$CheckMate$t_cut),
    risk = list(
      Nivolumab = list(trisk = c(0,6,12,18,24,30,36,42,48,54,60,66,72),
                       nrisk = c(427,280,205,150,113,84,70,64,55,54,50,30,6), events = NULL),
      Docetaxel = list(trisk = c(0,6,12,18,24,30,36,42,48,54,60,66),
                       nrisk = c(427,264,145,84,57,45,34,26,19,12,9,4), events = NULL))),
  flaura = list(
    csv = file.path(PARENT, "flaura5y_osi_vs_comparator.csv"), arms = c("Osimertinib", "Comparator_EGFR_TKI"),
    disp = c("Osimertinib", "Comparator EGFR-TKI"),   # match emulation label (space + hyphen)
    pub_hr = "HR, 0.799 (95.05% CI 0.641–0.997)",
    title = "FLAURA", yp = TRUE, xb = 6, pal = c("#1F76B4", "#D52628"),
    trunc = NULL,
    risk = list(
      Osimertinib         = list(trisk = c(0,6,12,18,24,30,36,42,48),
        nrisk = c(279,270,245,217,193,166,138,86,17), events = NULL),
      Comparator_EGFR_TKI = list(trisk = c(0,6,12,18,24,30,36,42,48),
        nrisk = c(277,252,219,182,148,131,110,72,17), events = NULL))),
  keynote = list(
    csv = file.path(PARENT, "keynote_pembro_vs_chemo.xlsx"), arms = c("Pembrolizumab", "Chemotherapy"),
    pub_hr = "HR, 0.68 (95% CI 0.57–0.81)",
    title = "KEYNOTE-042 (PD-L1 TPS ≥50%)", yp = TRUE, xb = 6, pal = c("#1F76B4", "#D52628"), # match other trial panels

    trunc = floor(edb1_reference$KEYNOTE$t_cut),
    risk = list(
      Pembrolizumab = list(trisk = c(0,6,12,18,24,30,36,42,48,54,60,66,72,78),
                           nrisk = c(299,224,190,157,132,109,93,82,75,56,37,16,2,0), events = 234),
      Chemotherapy  = list(trisk = c(0,6,12,18,24,30,36,42,48,54,60,66,72,78),
                           nrisk = c(300,231,151,113,87,66,53,44,38,25,17,9,2,0), events = 268)))
)

# ---- generate the restyled trial plots (smooth curve + 95% CI band) ----
for (k in names(cfg)) {
  c0  <- cfg[[k]]
  if (use_new) c0$csv <- file.path("results", "digitized", paste0(k,".csv"))
  stopifnot(file.exists(c0$csv))
  ipd <- build_ipd(c0$csv, c0$arms, c0$risk)
  ci  <- km_ci(ipd, c0$arms)
  write.csv(ci, file.path(OUT, paste0(k,"_ci.csv")), row.names=FALSE)
  pC  <- plot_km(c0$csv, c0$arms, c0$pub_hr, c0$title, c0$yp, c0$pal, c0$xb,
                 ci_df = ci, risk = c0$risk, trunc_t = c0$trunc,
                 disp_arms = if (!is.null(c0$disp)) c0$disp else c0$arms)
  ggsave(file.path(OUT, sprintf("%s_trial.png", k)), pC, width = 10, height = 6, dpi = 300)
  cat("wrote", sprintf("%s_trial.png", k), "\n")
}


