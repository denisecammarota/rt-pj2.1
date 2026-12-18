# Pacotes a serem usados #######################################################
library(tidyverse)
library(dplyr)
library(scales)
library(EpiEstim)
library(patchwork)
library(openxlsx)
library(lubridate)
#remotes::install_github("mrc-ide/EpiEstim")
#packageVersion("EpiEstim") 

# Carregando dados ############################################################
df <- read.xlsx('dado-gen.xlsx')
df <- df %>% mutate(State = str_to_upper(str_squish(State))) %>%
  mutate(Municipality = str_to_upper(str_squish(Municipality)))

# Processando segundo gráfico da Paola #######################################

## Processando por Estado do Brasil ##########################################
df_backup <- df

df_state <- df %>% select(State, Collection.date, nc_Nextclade_pango) %>%
  mutate(pj21_variant = ifelse(nc_Nextclade_pango == 'PJ.2.1', 1, 0)) %>%
  mutate(Collection.date = as.Date(Collection.date)) %>%
  mutate(epiweek = epiweek(Collection.date),
         epiyear = epiyear(Collection.date))
  
df_state <- df_state %>% group_by(epiyear, epiweek, State) %>%
  summarise(total_pj21 = sum(pj21_variant), n = n(), .groups = "drop") %>%
  mutate(prop_pj21 = total_pj21/n) %>%
  select(epiyear, epiweek, State, total_pj21, prop_pj21, n)


write.csv(df_state, 'dados-gen-state.csv')

## Processando por Municipio ##################################################

df <- df_backup

df_mun <- df %>% 
  select(State, Municipality, Collection.date, nc_Nextclade_pango) %>%
  mutate(pj21_variant = ifelse(nc_Nextclade_pango == 'PJ.2.1', 1, 0)) %>%
  mutate(Collection.date = as.Date(Collection.date)) %>%
  mutate(epiweek = epiweek(Collection.date),
         epiyear = epiyear(Collection.date))

df_mun <- df_mun %>% group_by(epiyear, epiweek, State, Municipality) %>%
  summarise(total_pj21 = sum(pj21_variant), n = n(), .groups = "drop") %>%
  mutate(prop_pj21 = total_pj21/n) %>%
  select(epiyear, epiweek, State, Municipality, total_pj21, prop_pj21, n)


write.csv(df_mun, 'dados-gen-mun.csv')

rm(df_backup)

# Explorando um pouco os dados ###############################################

table(df_state$State)

table(df_mun$Municipality)


## Plotando por State a proporcao pj21 #######################################

df_state <- df_state %>% filter(epiyear == 2026) %>% filter(epiweek >= 30)

for(estado in unique(df_state$State)){
  
  #estado <- "SAO PAULO"
  azul   <- "#2A6FBB"
  brk    <- seq(min(df_state$epiweek), max(df_state$epiweek), by = 2)
  df_tmp <- df_state %>% filter(State == estado)
  
  p_top <- ggplot(df_tmp, aes(epiweek, prop_pj21)) +
    geom_area(fill = azul, alpha = 0.25) +
    geom_line(colour = azul, linewidth = 0.9) +
    geom_point(shape = 21, fill = azul, colour = "white", stroke = 0.8, size = 2.4) +
    scale_x_continuous(breaks = brk) +
    scale_y_continuous(labels = label_percent(accuracy = 1), limits = c(0, 1),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(y = "Share of sequences", title = estado) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), axis.title.x = element_blank())
  
  p_bot <- ggplot(df_tmp, aes(epiweek, n)) +
    geom_col(fill = "grey70", width = 0.75) +
    scale_x_continuous(breaks = brk) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = "Epidemiological week (2026)", y = "Sequences") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank())
  
  p_prop <- p_top / p_bot + plot_layout(heights = c(3, 1))
  p_prop
  ggsave(file.path("figs/gen_estados", paste0("p_prop_", estado, ".png")),
         p_prop, width = 12, height = 8, dpi = 300, bg = "white")
  
}

