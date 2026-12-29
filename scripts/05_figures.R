# =============================================================================
# 05_figures.R  - publication figures from the saved results of reports 02 and 03
#   Figure 1: crude cumulative incidence by modal profile
#             A) mortality (1 - Kaplan-Meier); B) disability with death as a competing risk (Aalen-Johansen)
#   Figure 2: association by continuous age at T1 on the relative (HR) and absolute (risk difference) scales,
#             BCH (solid line + 95% CI band) and modal assignment (dashed line)
# Language of the labels: IC_LANG=en (default, paper) or IC_LANG=es (Spanish, thesis).
# Output: output/<source>/figures/Figure1_<lang>.png/.pdf and Figure2_<lang>.png/.pdf
# =============================================================================

source("R/setup.R")
library(patchwork)
lang <- Sys.getenv("IC_LANG", "en"); stopifnot(lang %in% c("en", "es"))
fig_dir <- file.path(out_dir, "figures"); dir.create(fig_dir, showWarnings = FALSE)

txt <- list(
  en = list(mort = "A. Mortality", dis = "B. Incident disability", years = "Years since T1", cum = "Cumulative incidence (%)",
            at_risk = "Number at risk", rel = "A. Relative scale", abs = "B. Absolute scale", hr = "HR vs High IC\n(log scale)",
            rd = "Extra events per 100\nvs High IC", age = "Age at T1 (years)", bch = "BCH", modal = "Modal assignment",
            p_mort = "Mortality", p_dis = "Disability", dec = "."),
  es = list(mort = "A. Mortalidad", dis = "B. Discapacidad incidente", years = "A\u00f1os desde T1", cum = "Incidencia acumulada (%)",
            at_risk = "N\u00famero en riesgo", rel = "A. Escala relativa", abs = "B. Escala absoluta", hr = "HR frente a High IC\n(escala log)",
            rd = "Eventos de m\u00e1s por 100\nfrente a High IC", age = "Edad en T1 (a\u00f1os)", bch = "BCH", modal = "Asignaci\u00f3n modal",
            p_mort = "Mortalidad", p_dis = "Discapacidad", dec = ","))[[lang]]
num <- function(x) format(x, decimal.mark = txt$dec, trim = TRUE, drop0trailing = TRUE)

e_m <- new.env(); load(file.path(out_dir, "results_mortality.RData"), envir = e_m)
e_d <- new.env(); load(file.path(out_dir, "results_disability.RData"), envir = e_d)

prof <- c("High IC", "Intermediate IC", "Low IC")          # profile names are kept in English in both languages
cols <- ic_colours[prof]
ltys <- c(`High IC` = "solid", `Intermediate IC` = "longdash", `Low IC` = "dotted")   # readable in black and white
base_theme <- theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.title = element_blank(), plot.title = element_text(face = "bold", size = 10),
        legend.key.width = unit(0.9, "cm"), legend.text = element_text(size = 8))
risk_table <- function(df, xscale) ggplot(df, aes(x, profile, label = n, colour = profile)) +
  geom_text(size = 3, show.legend = FALSE) + coord_cartesian(clip = "off") + scale_colour_manual(values = cols) + xscale +
  labs(x = NULL, y = NULL, subtitle = txt$at_risk) +
  theme_classic(base_size = 9) + theme(axis.line = element_blank(), axis.ticks = element_blank(),
                                       axis.text.x = element_blank(), plot.subtitle = element_text(size = 8.5))

# ==== Figure 1A: cumulative mortality (1 - Kaplan-Meier) =========================================
mort <- e_m$mort_fig %>% mutate(profile = factor(as.character(class_H), levels = prof))
km <- survfit(Surv(time, died) ~ profile, data = mort)
km_df <- tibble(time = km$time, surv = km$surv, profile = factor(rep(sub("profile=", "", names(km$strata)), km$strata), levels = prof)) %>%
  group_by(profile) %>% group_modify(~ bind_rows(tibble(time = 0, surv = 1), .x)) %>% ungroup() %>% mutate(cum = 1 - surv)
brk <- seq(0, 14, 2); xs_a <- scale_x_continuous(breaks = brk, limits = c(-0.6, 14.2), expand = c(0, 0))
risk <- summary(km, times = seq(0, 12, 2), extend = TRUE)
risk_a <- tibble(x = risk$time, n = risk$n.risk, profile = factor(sub("profile=", "", as.character(risk$strata)), levels = rev(prof)))
p1a <- ggplot(km_df, aes(time, cum, colour = profile, linetype = profile)) + geom_step(linewidth = 0.7) +
  scale_colour_manual(values = cols) + scale_linetype_manual(values = ltys) + xs_a +
  scale_y_continuous(limits = c(0, 1), labels = function(x) num(x * 100), expand = c(0, 0.01)) +
  labs(title = txt$mort, x = txt$years, y = txt$cum) + base_theme

# ==== Figure 1B: cumulative incidence of disability (Aalen-Johansen, death as competing risk) ==========
pp <- e_d$pp_fig %>% mutate(k = as.integer(factor(as.character(period), levels = waves_fu)))
prof_d <- e_d$at_risk_fig %>% transmute(RespNr, profile = factor(as.character(class_H), levels = prof[1:2]))
person <- pp %>% arrange(RespNr, k) %>% group_by(RespNr) %>% slice_tail(n = 1) %>% ungroup() %>% left_join(prof_d, by = "RespNr") %>%
  mutate(status = factor(case_when(state == "Disability" ~ "disab", state == "Death" ~ "death", TRUE ~ "cens"), levels = c("cens", "disab", "death")))
aj <- survfit(Surv(k, status) ~ profile, data = person); st <- which(aj$states == "disab")
aj_df <- tibble(k = aj$time, cif = aj$pstate[, st], lo = aj$lower[, st], hi = aj$upper[, st],
                profile = factor(rep(sub("profile=", "", names(aj$strata)), aj$strata), levels = prof)) %>%
  group_by(profile) %>% group_modify(~ bind_rows(tibble(k = 0, cif = 0, lo = 0, hi = 0), .x)) %>% ungroup()
t_lab <- c("T1\n(2011-12)", "T2\n(2015-16)", "T3\n(2018-19)", "T4\n(2021-22)")
xs_b <- scale_x_continuous(breaks = 0:3, labels = t_lab, limits = c(-0.05, 3.15))
p1b <- ggplot(aj_df, aes(k, cif, colour = profile, linetype = profile)) + geom_step(linewidth = 0.7) +
  geom_pointrange(data = filter(aj_df, k > 0), aes(ymin = lo, ymax = hi), linetype = "solid", size = 0.25, show.legend = FALSE) +
  scale_colour_manual(values = cols, drop = TRUE) + scale_linetype_manual(values = ltys, drop = TRUE) + xs_b +
  scale_y_continuous(limits = c(0, 1), labels = function(x) num(x * 100), expand = c(0, 0.01)) +
  labs(title = txt$dis, x = NULL, y = txt$cum) + base_theme
risk_b <- bind_rows(person %>% count(profile) %>% mutate(x = 0),
                    pp %>% filter(state != "Death") %>% left_join(prof_d, by = "RespNr") %>% mutate(x = k) %>% count(profile, x)) %>%
  mutate(profile = factor(profile, levels = rev(prof[1:2])))

fig1 <- ((p1a / risk_table(risk_a, xs_a) + plot_layout(heights = c(4, 1))) |
         (p1b / risk_table(risk_b, xs_b) + plot_layout(heights = c(4, 1)))) + plot_layout(widths = c(1.15, 1))

# ==== Figure 2: association by continuous age =====================================================
pan <- c(paste(txt$p_mort, "\u00b7", c("Intermediate IC", "Low IC")), paste(txt$p_dis, "\u00b7 Intermediate IC"))
met <- c(BCH = txt$bch, Modal = txt$modal)
prep <- function(m, d) bind_rows(m %>% mutate(panel = paste(txt$p_mort, "\u00b7", profile)),
                                 d %>% mutate(panel = paste(txt$p_dis, "\u00b7", profile))) %>%
  mutate(panel = factor(panel, levels = pan), method = factor(met[method], levels = met))
hr <- prep(e_m$cont_hr, e_d$cont_hr); rd <- prep(e_m$cont_rd, e_d$cont_rd)
s_theme <- theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.title = element_blank(), legend.key.width = unit(1.4, "cm"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9),
        plot.title = element_text(face = "bold", size = 10), panel.spacing = unit(0.8, "cm"))
layers <- function(df, h0) list(
  geom_hline(yintercept = h0, linewidth = 0.4), geom_vline(xintercept = 75, linetype = "dotted", colour = "grey50"),
  geom_ribbon(data = filter(df, method == txt$bch), aes(ymin = lo, ymax = hi), fill = "grey75", alpha = 0.6),
  geom_line(aes(linetype = method), linewidth = 0.7), scale_linetype_manual(values = setNames(c("solid", "dashed"), met)),
  facet_wrap(~ panel, nrow = 1, scales = "free_x"))
pA <- ggplot(hr, aes(age, value)) + layers(hr, 1) + scale_y_log10(breaks = c(0.5, 1, 2, 4, 8, 16), labels = num) +
  labs(title = txt$rel, x = NULL, y = txt$hr) + s_theme
pB <- ggplot(rd, aes(age, value)) + layers(rd, 0) + scale_y_continuous(labels = num) +
  labs(title = txt$abs, x = txt$age, y = txt$rd) + s_theme + theme(legend.position = "none")
fig2 <- pA / pB

save_fig <- function(p, name, h) {
  ggsave(file.path(fig_dir, paste0(name, "_", lang, ".png")), p, width = 17, height = h, units = "cm", dpi = 300, scale = 1.25)
  ggsave(file.path(fig_dir, paste0(name, "_", lang, ".pdf")), p, width = 17, height = h, units = "cm", scale = 1.25)
}
save_fig(fig1, "Figure1_cumulative_incidence", 9.5)
save_fig(fig2, "Figure2_continuous_age", 13)
cat("Figures saved in", fig_dir, "\n")
