# Pacotes a serem usados #######################################################
library(tidyverse)
library(scales)

# Carregando os dados epidemiológicos - baixados 11/12/2026 ####################
df_sp <- read.csv2('estados_e_pais_serie_estimativas_virus_sem_filtro_febre.csv')
df_sp <- df_sp %>% filter(virus == 'SARS2') %>% filter(Ano.epidemiológico == 2026) %>%
  filter(Semana.epidemiológica >= 40) %>% filter(DS_UF_SIGLA == 'SP') %>%
  select(Ano.epidemiológico, Semana.epidemiológica, DS_UF_SIGLA, casos.estimados) %>%
  arrange(Semana.epidemiológica) %>%
  mutate(log_I = log(casos.estimados),
         t = Semana.epidemiológica - min(Semana.epidemiológica))

# Taxa de crescimento r - modelo exponencial ###################################
# log(I_t) = log(I_0) + r*t   (t em semanas, então r é por semana)

fit  <- lm(log_I ~ t, data = df_sp)
r    <- coef(fit)[["t"]]
r_ci <- confint(fit)["t", ]

cat(sprintf("\nSP, semanas %d-%d: r = %.3f /semana (IC95%%: %.3f, %.3f)\n\n",
            min(df_sp$Semana.epidemiológica), max(df_sp$Semana.epidemiológica),
            r, r_ci[1], r_ci[2]))

# R a partir de r, com intervalo gamma (Wallinga & Lipsitch, 2007) ############
# R = (1 + r*scale)^shape, com shape e scale da distribuição gamma
# mean_d e sd_d em dias; convertidos para semanas (unidade de r)
# Aproximamos serial interval ~ generation time

R_gamma <- function(r, mean_d, sd_d) {
  m     <- mean_d / 7
  s     <- sd_d / 7
  shape <- (m / s)^2
  scale <- s^2 / m
  (1 + r * scale)^shape
}

# Intervalos seriais por variante ##############################################
# Tabela S1 da revisão (Delta/Omicron), sem an der Heiden et al.
# (o SD reportado parece ser erro padrão da média, não SD da distribuição)
# Inclui Nishiura et al. (2020) como referência (cepa ancestral)

si <- read.csv('serial_interval_delta_omicron.csv') %>%
  filter(!str_detect(Study, 'an der Heiden'))

si <- bind_rows(
  tibble(Study = 'Nishiura et al. (2020)', Variant = 'Ancestral',
         Subvariant = 'Ancestral', Interval = 'SI', Mean = 4.7, SD = 2.9),
  si
)

# R para cada estimativa ######################################################

res_est <- si %>%
  mutate(R    = R_gamma(r,       Mean, SD),
         R_lo = R_gamma(r_ci[1], Mean, SD),
         R_hi = R_gamma(r_ci[2], Mean, SD))

# Resumo por grupo ############################################################
# SI_mean, SI_sd: média simples das médias e dos SDs dos estudos do grupo
# R (R_lo, R_hi): R com esse SI médio; IC só da incerteza do ajuste de r
# R_min, R_max: amplitude de R entre os estudos do grupo

resumo <- function(d, ...) {
  d %>%
    group_by(...) %>%
    summarise(n_estimativas = n(),
              SI_mean = mean(Mean),
              SI_sd   = mean(SD),
              R_min   = min(R),
              R_max   = max(R),
              .groups = 'drop') %>%
    mutate(R    = R_gamma(r,       SI_mean, SI_sd),
           R_lo = R_gamma(r_ci[1], SI_mean, SI_sd),
           R_hi = R_gamma(r_ci[2], SI_mean, SI_sd)) %>%
    relocate(R, R_lo, R_hi, .after = SI_sd)
}

res_var <- resumo(res_est, Variant)
res_sub <- resumo(res_est, Variant, Subvariant)

cat("R por variante:\n")
print(res_var %>% mutate(across(where(is.double), ~ round(.x, 2))), width = Inf)

cat("\nR por variante/subvariante:\n")
print(res_sub %>% mutate(across(where(is.double), ~ round(.x, 2))), width = Inf)

cat("\nR por estimativa:\n")
print(res_est %>% mutate(across(where(is.double), ~ round(.x, 2))), n = Inf, width = Inf)

# Graficando resultados #######################################################

cores_var <- c(Ancestral = "#257de0", Delta = "#f47230", Omicron = "#00b894")

tema <- theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        plot.caption       = element_text(hjust = 0, colour = "grey35"))

legenda <- sprintf(paste0("SP, weeks %d-%d: r = %.2f/week (95%% CI %.2f-%.2f). ",
                          "R = (1 + r*scale)^shape, gamma interval with the study's mean and SD.\n",
                          "Intervals: uncertainty from the growth-rate fit only. ",
                          "GT: generation time; all others serial interval."),
                   min(df_sp$Semana.epidemiológica), max(df_sp$Semana.epidemiológica),
                   r, r_ci[1], r_ci[2])

## Por estimativa (um ponto por estudo), separado por variante ################

res_est_plot <- res_est %>%
  mutate(label = paste0(Study, ' - ', Subvariant,
                        ifelse(Interval == 'GT', ' (GT)', '')),
         label = make.unique(label, sep = ' #'))

p_est <- ggplot(res_est_plot, aes(y = reorder(label, R))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_pointrange(aes(x = R, xmin = R_lo, xmax = R_hi, colour = Variant),
                  linewidth = 0.7, size = 0.4, show.legend = FALSE) +
  facet_grid(Variant ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = cores_var) +
  labs(x = "Obtained R value", y = NULL, #caption = legenda
       ) +
  tema

p_est

ggsave("figs/r_sp_por_estimativa.png", p_est, width = 12, height = 14,
       dpi = 300, bg = "white")

## Por variante/subvariante ####################################################
# Linha grossa: IC do ajuste de r (com SI médio do grupo)
# Linha fina: amplitude de R entre os estudos do grupo

res_grupos <- bind_rows(
  res_var %>% mutate(Grupo = paste0(Variant, ' (all)')),
  res_sub %>% filter(Subvariant != Variant) %>%
    mutate(Grupo = paste0(Variant, ' - ', Subvariant))
) %>%
  mutate(Grupo = paste0(Grupo, '  [n = ', n_estimativas, ']'))

p_grupos <- ggplot(res_grupos, aes(y = reorder(Grupo, R))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_linerange(aes(xmin = R_min, xmax = R_max, colour = Variant),
                 linewidth = 0.5, alpha = 0.6) +
  geom_linerange(aes(xmin = R_lo, xmax = R_hi, colour = Variant),
                 linewidth = 1.8) +
  geom_point(aes(x = R, colour = Variant), size = 2.6) +
  facet_grid(Variant ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = cores_var, guide = "none") +
  labs(x = "Obtained R value", y = NULL,
       #caption = paste0(legenda, "\nGroups: R with the group's average SI mean and SD ",
        #                "(thick: fit CI); thin line: range of R across studies.")
       ) +
  tema

p_grupos

ggsave("figs/r_sp_por_variante.png", p_grupos, width = 12, height = 8,
       dpi = 300, bg = "white")

# Salvando tabelas ############################################################
#write.csv(res_est, "r_sp_por_estimativa.csv", row.names = FALSE)
#write.csv(res_var, "r_sp_por_variante.csv", row.names = FALSE)
#write.csv(res_sub, "r_sp_por_subvariante.csv", row.names = FALSE)