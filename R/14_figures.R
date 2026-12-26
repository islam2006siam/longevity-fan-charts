CODE <- Sys.getenv("LFC_CODE")
source(file.path(CODE, "config.R"))

suppressMessages({
  library(ggplot2)
  library(patchwork)
})

OUT <- file.path(ROOT, "figures")
B <- "#257de0"
O <- "#b0307a"
A <- "#00b894"
INK <- "#191919"
SEC <- "#555555"
GRID <- "#e7e7e7"
GREY <- "#9a9a9a"
th <- theme_minimal(base_size = 9) + theme(text = element_text(colour = INK),
  axis.text = element_text(colour = SEC, size = 7.5), axis.title = element_text(colour = SEC,
    size = 8.5), panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = .3), strip.text = element_text(face = "bold", size = 8.5, hjust = 0), legend.position = "top", legend.justification = "left", legend.title = element_blank(), legend.text = element_text(size = 8), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 8, 4, 4))
theme_set(th)
sv <- function(p, f, w = 6.5, h = 4) {
  ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}
SRC <- c(wpp = "UN data, 41 populations", hmd = "HMD, 58 populations")
MN <- c(LC = "Lee-Carter", APC = "APC", RH = "Renshaw-Haberman", PLAT = "Plat", CBD = "CBD", M7 = "M7")
g <- CJ(t = 1978:2008, h = 1:15)
g[, y := t + h]
g[, k := fifelse(t <= 1993, "Calibration only", "Test")]

sv(ggplot(g, aes(t, y, fill = k)) +
  geom_tile(colour = "white", linewidth = .25) +
  geom_abline(slope = 1, intercept = 0, colour = INK, linetype = "22", linewidth = .4) +
  annotate("segment", x = 2000, xend = 2000, y = 2001, yend = 2015, colour = INK, linewidth = .6) +
  annotate("segment", x = 1977.5, xend = 2000, y = 2000, yend = 2000, colour = INK, linewidth = .4,
    linetype = "12") +
  annotate("text", x = 1977.6, y = 2012.5,
    label = "Forecasts made in 2000 are calibrated only with\nerrors whose target year is 2000 or earlier", hjust = 0, vjust = 0, size = 2.7, colour = INK) +
  annotate("text", x = 2004.2, y = 2002, label = "target = origin", angle = 38, size = 2.5, colour = SEC) +
  scale_fill_manual(values = c("Calibration only" = "#e3bfd3", Test = "#84b9f3")) +
  scale_x_continuous(breaks = seq(1978, 2008, 5)) +
  scale_y_continuous(breaks = seq(1980, 2023, 10)) +
  labs(x = "Forecast origin", y = "Target year"), "fig_design", 5.6, 3.8)

R <- rbindlist(lapply(names(SRC),
  function(s) readRDS(file.path(WORK, sprintf("art/raw_main_%s.rds", s)))[level == 95 & t %in% ORIGINS_TEST &
    fan %in% c("F1", "F3")][, .(cov = sum(cov) / sum(n)), by = .(model, h, fan)][, src := s]))

R[, `:=`(model = factor(MN[model], MN),
  fan = factor(fifelse(fan == "F1", "Process risk only", "Observed starting rates and death-count noise"),
    c("Process risk only", "Observed starting rates and death-count noise")), src = factor(c(wpp = "UN data",
    hmd = "HMD")[src], c("UN data", "HMD")))]

sv(ggplot(R, aes(h, cov, colour = fan, linetype = src)) +
  geom_hline(yintercept = .95, colour = INK, linewidth = .3) +
  geom_line(linewidth = .7) +
  facet_wrap(~model, ncol = 3) +
  scale_colour_manual(values = c(GREY, B)) +
  scale_linetype_manual(values = c("UN data" = "solid", HMD = "22")) +
  scale_x_continuous(breaks = c(1, 5, 10, 15)) +
  scale_y_continuous(limits = c(.5, 1), breaks = seq(.5, 1, .1)) +
  labs(x = "Horizon (years)", y = "Coverage of 95% intervals") +
  guides(colour = guide_legend(order = 1, nrow = 2),
    linetype = guide_legend(order = 2, nrow = 2)), "fig_raw_coverage", 6.5, 4.4)

MC <- c(raw = "Raw", own = "Own history", all = "All-country pool", blend = "Blend")
C <- rbindlist(lapply(names(SRC),
  function(s) readRDS(file.path(WORK, sprintf("art/calib_main_%s.rds", s)))[fan == "F3" & level == 95 &
    t0cal == 1978 & method %in% names(MC)][, src := s]))
ok <- C[, .(g = all(is.finite(q))), by = .(src, id, model, band, t, h)][g == TRUE]
C <- C[ok, on = .(src, id, model, band, t, h)]

f3 <- function(D) {
  S <- D[, .(Coverage = sum(cov) / sum(n), `Mean width` = sum(w) / sum(n),
    `Interval score` = sum(is) / sum(n)),
  by = .(src, h, method)]
  S <- melt(S, id.vars = c("src", "h", "method"))
  S[, `:=`(method = factor(MC[method], MC), src = factor(SRC[src], SRC))]
  ggplot(S, aes(h, value, colour = method, linetype = method)) +
    geom_hline(data = data.frame(variable = factor("Coverage", levels(S$variable)), v = .95),
      aes(yintercept = v), colour = INK, linewidth = .3) +
    geom_line(linewidth = .75) +
    facet_grid(variable ~ src, scales = "free_y", switch = "y") +
    scale_colour_manual(values = setNames(c(GREY, O, B, A), MC)) +
    scale_linetype_manual(values = setNames(c("solid", "42", "solid", "12"), MC)) +
    scale_x_continuous(breaks = c(1, 5, 10, 15)) +
    labs(x = "Horizon (years)", y = NULL) +
    theme(strip.placement = "outside", legend.key.width = unit(1.6, "lines"))
}

sv(f3(C[model != "M7"]), "fig_methods_five", 6.5, 5.4)
sv(f3(C), "fig_methods_six", 6.5, 5.4)
PC <- C[src == "hmd" & model != "M7" & method %in% c("raw", "all"), .(cov = sum(cov) / sum(n)),
  by = .(id, method)]
P <- readRDS(file.path(WORK, "hmd.rds"))
PC[, `:=`(country = sapply(P[id], `[[`, "country"),
  sex = c(F = "Women", M = "Men")[sapply(P[id], `[[`, "sex")])]
W <- dcast(PC, country + sex ~ method, value.var = "cov")
o <- W[, .(m = mean(raw)), by = country][order(m)]$country
W[, country := factor(country, o)]
L <- melt(W, id.vars = c("country", "sex"))
L[, variable := factor(c(raw = "Raw", all = "All-country pool")[as.character(variable)],
  c("Raw", "All-country pool"))]

sv(ggplot(W) +
  geom_vline(xintercept = .95, colour = INK, linewidth = .3) +
  geom_segment(aes(y = country, yend = country, x = raw, xend = all), colour = "#c2c2c2", linewidth = .6) +
  geom_point(data = L, aes(value, country, fill = variable, shape = variable), size = 2, colour = "white",
    stroke = .3) +
  facet_wrap(~sex) +
  scale_shape_manual(values = c(21, 23)) +
  scale_fill_manual(values = c(GREY, B)) +
  scale_x_continuous(breaks = seq(.5, 1, .1), expand = expansion(add = .025)) +
  labs(x = "Coverage of 95% intervals, all horizons", y = NULL), "fig_countries", 6.5, 5.2)

E <- rbindlist(lapply(names(SRC),
  function(s) fread(file.path(ROOT, sprintf("results/followup_%s_early.csv", s)))[, src := s]))
E[, `:=`(src = factor(SRC[src], SRC), sex = c(F = "Women", M = "Men")[sex], lab = sub("_", " ", id))]
E[, lab := gsub("([a-z])([A-Z])", "\\1 \\2", lab)]
print(E[order(-ratio), head(.SD, 5), by = src, .SDcols = c("id", "early", "ratio")])
pick <- rbind(E[order(ratio), head(.SD, 3), by = src], E[order(-ratio), head(.SD, 3), by = src])
pick[, lab := sub(" [FM]$", "", lab)]

sv(ggplot(E, aes(early, ratio)) +
  geom_hline(yintercept = 1, colour = INK, linewidth = .3) +
  geom_vline(xintercept = .95, colour = INK, linewidth = .3, linetype = "22") +
  geom_point(aes(fill = sex, shape = sex), size = 2.3, colour = "white", stroke = .35) +
  geom_text(data = pick[ratio < 1], aes(label = lab), size = 2.5, colour = SEC, hjust = -.15, vjust = 1.1) +
  geom_text(data = unique(pick[, .(src)]),
    aes(x = .94, y = 1.49,
      label = fifelse(grepl("^UN", src), "Men in France, Greece,\nJapan, Portugal, Spain",
        "Men in France, Japan,\nPortugal, Spain")), size = 2.5, colour = SEC, hjust = 1, vjust = 1, lineheight = .95) +
  facet_wrap(~src) +
  scale_fill_manual(values = c(Men = B, Women = O)) +
  scale_shape_manual(values = c(Men = 21, Women = 24)) +
  scale_x_continuous(breaks = seq(.5, 1, .1)) +
  labs(x = "Raw coverage of 95% intervals for outcomes up to 1993",
    y = "Score, pool / raw (below 1: the pool is better)"), "fig_where", 6.5, 3.6)

Ar <- readRDS(file.path(WORK, "art/archive_main_wpp.rds"))
K <- readRDS(file.path(WORK, "art/calib_main_wpp.rds"))[fan == "F3" & level == 95 & t0cal == 1978 &
  method == "all"]

F <- rbindlist(lapply(c("Canada_M", "France_M"), function(i) {
  d <- Ar[id == i & model == "LC" & t == 2000 & age == 70,
    .(id, h, band, y = y / 1e4, l = F3_l95 / 1e4, u = F3_u95 / 1e4, m = F3_med / 1e4)]
  d[K[id == i & model == "LC" & t == 2000], q := i.q, on = .(band, h)]
  d
}))

F[, `:=`(L = l - q * (u - l), U = u + q * (u - l),
  who = factor(c(Canada_M = "Canada, men", France_M = "France, men")[id],
    c("Canada, men", "France, men")), year = 2000 + h)]
pw <- readRDS(file.path(WORK, "wpp.rds"))

H0 <- rbindlist(lapply(c("Canada_M", "France_M"), function(i) {
  p <- pw[[i]]
  y <- as.character(1985:2000)
  data.table(who = c(Canada_M = "Canada, men", France_M = "France, men")[i], year = 1985:2000,
    m = (p$D / p$E)["70", y])
}))

H0[, who := factor(who, levels(F$who))]

sv(ggplot(F, aes(year)) +
  geom_ribbon(aes(ymin = 1e3 * exp(L), ymax = 1e3 * exp(U), fill = "All-country pool")) +
  geom_ribbon(aes(ymin = 1e3 * exp(l), ymax = 1e3 * exp(u), fill = "Raw 95% interval")) +
  geom_line(aes(y = 1e3 * exp(m)), colour = INK, linewidth = .4, linetype = "22") +
  geom_line(data = H0, aes(y = 1e3 * m), colour = INK, linewidth = .5) +
  geom_point(aes(y = 1e3 * exp(y)), size = 1.2, colour = INK) +
  facet_wrap(~who, scales = "free_y") +
  scale_fill_manual(values = c("Raw 95% interval" = "#84b9f3", "All-country pool" = "#dbeafc"),
    breaks = c("Raw 95% interval", "All-country pool")) +
  scale_y_log10() +
  labs(x = NULL, y = "Death rate at age 70, per 1,000"), "fig_fans", 6.5, 3.1)

F2 <- F[, .(who, h, q, in_raw = y >= l & y <= u, in_pool = y >= L & y <= U)]
print(F2[, .(raw = sum(in_raw), pool = sum(in_pool), q15 = round(q[h == 15], 2)), by = who])
