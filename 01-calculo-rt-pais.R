# Pacotes a serem usados #######################################################
library(tidyverse)
library(dplyr)
library(scales)
library(EpiEstim)
library(patchwork)
#remotes::install_github("mrc-ide/EpiEstim")
#packageVersion("EpiEstim") 

# Definindo estados para o cálculo #############################################
#lista_estados <- c('MS', 'DF', 'MG', 'SP', 'RJ', 'ES', 'PR', 'SC', 'RS')
lista_estados_40 <- c('DF', 'MG', 'SP', 'RJ', 'PR')
lista_estados_42 <- c('MS', 'ES', 'SC', 'RS')
lista_estados <- c(lista_estados_40, lista_estados_42)

# Carregando os dados epidemiológicos - baixados 11/12/2026 ####################
df <- read.csv2('estados_e_pais_serie_estimativas_virus_sem_filtro_febre.csv')
df <- df %>% filter(virus == 'SARS2') %>% filter(Ano.epidemiológico == 2026) %>%
  filter(Semana.epidemiológica >= 40) %>% filter(DS_UF_SIGLA %in% lista_estados) %>%
  select(Ano.epidemiológico, Semana.epidemiológica, DS_UF_SIGLA, casos.estimados)

df_40 <- df %>% 
  mutate(keep = ifelse(DS_UF_SIGLA %in% lista_estados_42 & Semana.epidemiológica < 42, F, T)) %>%
  filter(keep == TRUE) %>%
  select(!keep)

# Plotando series de casos #####################################################

pal <- c("#257de0", "#f47230", "#00b894", "#f2a600",
         "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", "#7a3e8a")

cores_uf <- setNames(pal[seq_along(lista_estados)], lista_estados)

tema <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "top",
        legend.title     = element_blank(),
        plot.caption     = element_text(hjust = 0, colour = "grey35"))

camadas <- list(
  geom_line(linewidth = 0.8),
  geom_point(aes(fill = DS_UF_SIGLA), shape = 21, colour = "white",
             stroke = 0.8, size = 2.6),
  scale_colour_manual(values = cores_uf),
  scale_fill_manual(values = cores_uf),
  labs(x = "Epidemiological week (2026)"),
  tema
)

# Casos
p_casos <- ggplot(df_40, aes(Semana.epidemiológica, casos.estimados,
                             colour = DS_UF_SIGLA)) +
  camadas +
  scale_y_continuous(labels = label_number(big.mark = "."),
                     limits = c(0, NA)) +
  labs(y = "Estimated cases (SARS-CoV-2)")
p_casos

ggsave("figs/casos_estados.png", p_casos, width = 12, height = 8,
       dpi = 300, bg = "white")

# Log-casos
p_log <- ggplot(df_40, aes(Semana.epidemiológica, casos.estimados,
                           colour = DS_UF_SIGLA)) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed",
              linewidth = 0.5, show.legend = FALSE) +
  camadas +
  scale_y_log10(labels = label_number(big.mark = ".")) +
  labs(y = "Estimated cases (log scale)",
       caption = "Dashed: Fit")
p_log

ggsave("figs/casos_fit_estados.png", p_log, width = 12, height = 8,
       dpi = 300, bg = "white")


# Calculando o R0 - modelo exponencial #########################################
# log(I_t) = log(I_0) + r*t
# R_0 = (1 + r*shape)**scale, onde shape, scale são derivados da distribuição gamma

## Definindo parâmetros Covid-19 (Nishiura, 2020, serial interval) #############
## Aproximamos logico serial interval ~ generation time

g_mean <- 4.7 / 7
g_sd   <- 2.9 / 7
shape  <- (g_mean / g_sd)^2   
scale  <- g_sd^2 / g_mean     

R_gamma <- function(r) (1 + r * scale)^shape

## Fitando usando a partir da semana 40 ########################################

df_40 <- df_40 %>% mutate(log_I = log(casos.estimados),
                          t = Semana.epidemiológica - min(Semana.epidemiológica))

res <- df_40 %>%
  group_by(DS_UF_SIGLA) %>%
  group_modify(~ {
    fit <- lm(log_I ~ t, data = .x)
    ci  <- confint(fit)["t", ]
    tibble(r = coef(fit)["t"], r_lo = ci[1], r_hi = ci[2])
  }) %>%
  ungroup() %>%
  mutate(R = R_gamma(r), R_lo = R_gamma(r_lo), R_hi = R_gamma(r_hi))

## Graficando resultados #######################################################

p_r0_all <- ggplot(res, aes(y = reorder(DS_UF_SIGLA, R))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_pointrange(aes(x = R, xmin = R_lo, xmax = R_hi),
                  colour = "#2A6FBB", linewidth = 0.8, size = 0.5) +
  labs(x = "Obtained R_0 value", y = 'State') +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        plot.caption       = element_text(hjust = 0, colour = "grey35"))

ggsave("figs/rt_estados.png", p_r0_all, width = 12, height = 8,
       dpi = 300, bg = "white")

## Cenários de S0, já que Rt = S0*R0 ###########################################

S0_grid <- c(0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50)

curve <- res %>%
  tidyr::expand_grid(S0 = seq(0.08, 0.55, by = 0.005)) %>%
  mutate(R0 = R / S0, R0_lo = R_lo / S0, R0_hi = R_hi / S0)

p_curve <- ggplot(curve, aes(S0, R0, colour = DS_UF_SIGLA, fill = DS_UF_SIGLA)) +
  geom_ribbon(aes(ymin = R0_lo, ymax = R0_hi), colour = NA, alpha = 0.12) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = cores_uf) +
  scale_fill_manual(values = cores_uf) +
  scale_x_continuous(labels = label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.03, 0.02))) +
  scale_y_log10(breaks = c(1, 2, 3, 5, 7, 10, 15, 20),
                labels = label_number(accuracy = 1)) +
  tema

ggsave("figs/r0_curvas_s0.png", p_curve, width = 12, height = 8,
       dpi = 300, bg = "white")

## Heatmap dos cenários (sem incerteza) ########################################

heat <- res %>%
  tidyr::expand_grid(S0 = S0_grid) %>%
  mutate(R0  = R / S0,
         uf  = factor(DS_UF_SIGLA, levels = res$DS_UF_SIGLA[order(res$R)]),
         S0f = factor(S0, levels = sort(S0_grid, decreasing = TRUE),
                      labels = percent(sort(S0_grid, decreasing = TRUE), accuracy = 1)))

corte <- quantile(heat$R0, 0.55)

p_heat <- ggplot(heat, aes(uf, S0f, fill = R0)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.1f", R0), colour = R0 > corte),
            size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = "white")) +
  scale_fill_gradient(low = "#eaf2fd", high = "#0b3f7a", trans = "log10",
                      breaks = c(2, 3, 5, 8, 12),
                      labels = label_number(accuracy = 1)) +
  labs(x = "State", y = expression(S[0]), fill = expression(R[0]),
       caption = "R0 = Rt / S0, point estimates only.") +
  tema +
  theme(panel.grid = element_blank(), legend.position = "right",
        legend.title = element_text())

ggsave("figs/r0_heatmap_s0.png", p_heat, width = 12, height = 6,
       dpi = 300, bg = "white")


# Calculando Rt usando o EpiEstim ##############################################
list_figures <- list()

for(ds_uf_sigla_estado in lista_estados){
  
  sem_ini <- ifelse(ds_uf_sigla_estado %in% lista_estados_42, 42, 40)
  
  incid <- df_40 %>%
    filter(DS_UF_SIGLA == ds_uf_sigla_estado) %>%
    arrange(Semana.epidemiológica) %>%
    pull(casos.estimados) %>%
    round()
  
  config <- make_config(list(mean_si = 4.7, std_si = 2.9))
  
  output <- estimate_R(incid     = incid,
                       dt        = 7L,
                       dt_out    = 7L,
                       recon_opt = "match",
                       method    = "parametric_si",
                       config    = config)
  
  res <- output$R %>%
    transmute(DS_UF_SIGLA = ds_uf_sigla_estado,
              t_start, t_end,
              semana = sem_ini + ceiling(t_end / 7) - 1,
              R      = `Mean(R)`,
              R_lo   = `Quantile.0.025(R)`,
              R_hi   = `Quantile.0.975(R)`)
  
  n_sem <- ceiling(max(res$t_end) / 7)
  
  p_tmp <- ggplot(res) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_ribbon(aes(x = t_end, ymin = R_lo, ymax = R_hi),
                fill = "#2A6FBB", alpha = 0.2) +
    geom_line(aes(x = t_end, y = R), colour = "#2A6FBB", linewidth = 0.8) +
    geom_point(aes(x = t_end, y = R), shape = 21, fill = "#2A6FBB",
               colour = "white", stroke = 0.8, size = 2.4) +
    scale_x_continuous(breaks = seq(1, by = 7, length.out = n_sem + 1),
                       labels = sem_ini + 0:n_sem,
                       minor_breaks = NULL) +
    labs(x = "Epidemiological week (days)",
         y = expression(R[t]),
         title = ds_uf_sigla_estado) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          plot.caption     = element_text(hjust = 0, colour = "grey35"))
  
  list_figures[[ds_uf_sigla_estado]] <- p_tmp
  
}

p_all <- wrap_plots(list_figures, ncol = 3) +
  plot_layout(axis_titles = "collect") +
  plot_annotation(
    caption = paste0("EpiEstim (weekly data reconstructed to daily, 7-day windows); ",
                     "serial interval gamma, mean 4.7 days, SD 2.9 days. ",
                     "Shaded: 95% credible interval."),
    theme = theme(plot.caption = element_text(hjust = 0, colour = "grey35"))
  )

p_all

ggsave("rt_series_estados.png", p_all, width = 12, height = 3 * ceiling(length(list_figures) / 3),
       dpi = 300, bg = "white")
