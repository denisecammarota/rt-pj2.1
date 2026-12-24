# Script seguindo Campbell et al., 2021 'Increased transmissibility and global spread of SARSCoV-2 variants of concern as at June 2021'
# Step 1: fazendo o fit para obter os parametros relativos a strain anterior
# Step 2: (a ser feito) relacionando com Rt relativo, usando o SI/GI

library(tidyverse)
library(ggplot2)
library(EpiEstim)

# Carregando os dados, filtrando para SP #####################################

## Dados genomicos ###########################################################
df <- read.csv('dados-gen-state.csv')
df <- df %>% filter(State == 'SAO PAULO')
df <- df %>% filter(epiyear == 2026) %>% filter(epiweek >= 35)

## Dados epidemiologicos #####################################################
df_epi <- read.csv2('estados_e_pais_serie_estimativas_virus_sem_filtro_febre.csv')
df_epi <- df_epi %>% filter(virus == 'SARS2') %>% filter(Ano.epidemiológico == 2026) %>%
  filter(Semana.epidemiológica >= 35) %>% filter(DS_UF_SIGLA == 'SP') %>%
  select(Ano.epidemiológico, Semana.epidemiológica, DS_UF_SIGLA, casos.estimados)

## Juntando tudo #############################################################
df_epi <- df_epi %>% left_join(df, by = join_by(Semana.epidemiológica == epiweek))
df_epi <- df_epi %>% select(Ano.epidemiológico, Semana.epidemiológica, casos.estimados,
                            total_pj21, prop_pj21, n)
df_epi <- df_epi %>% mutate(total_pj21 = ifelse(is.na(total_pj21), 0, total_pj21),
                            prop_pj21 = ifelse(is.na(prop_pj21), 0, prop_pj21),
                            n = ifelse(is.na(n), 0, n))
rm(df)

# Step 1: fit do modelo ######################################################
model <- glm(
  cbind(total_pj21, n - total_pj21) ~ Semana.epidemiológica,
  data = df_epi,
  family = binomial(link = "logit")
)

summary(model)

beta <- coef(model)["Semana.epidemiológica"]
ci <- confint(model)["Semana.epidemiológica", ]
results <- data.frame(
  delta = beta,
  lower_CI = ci[1],
  upper_CI = ci[2],
  relative_increase = (exp(beta) - 1) * 100
)

df_epi$predicted <- predict(model, type = "response")

ggplot(df_epi, aes(x = Semana.epidemiológica)) +
  geom_point(aes(y = total_pj21 / n), size = 2) +
  geom_line(aes(y = predicted), linewidth = 1) +
  labs(
    x = "Time (epiweeks)",
    y = "Variant frequency",
    title = "Variant frequency over time"
  ) +
  theme_classic()


# Step 2: relacionar com as quantidades epidemiologicas ##################

## Calculamos o Rtot com EpiEstim ########################################
incid <- df_epi %>%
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

sem_ini <- 35
res <- output$R %>%
  transmute(DS_UF_SIGLA = 'SP',
            t_start, t_end,
            semana = sem_ini + ceiling(t_end / 7) - 1,
            R      = `Mean(R)`,
            R_lo   = `Quantile.0.025(R)`,
            R_hi   = `Quantile.0.975(R)`)
