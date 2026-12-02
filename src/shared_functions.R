library(tidyverse)
library(rstatix)

## Functions shared by 4_cluster_analysis.R and 6_env_statistics_all_Welch.R

#### Statistics Functions ####
## Welch's ANOVA with post-hoc Games-Howell test of metric ~ group
## Returns the Games-Howell table with the Welch's ANOVA p-value appended as welch_p
get_welch_table_with_gh <- function(metric, data, group = "group"){
  data <- drop_na(data, metric)%>%
    ungroup()

  formula <- as.formula(paste(metric, '~', group))

  welch_p_value <- welch_anova_test(data, formula)$p

  games_howell <- games_howell_test(data, formula) %>%
    mutate(metric = `.y.`,
           p_adj = `p.adj`,
           welch_p = welch_p_value,
           .keep = 'unused')

  return(games_howell)
}
