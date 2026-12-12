# install.packages("ggpattern")
sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_all_samples_with_clusters.rds")
library(dplyr)
library(ggplot2)
library(ggpattern)

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  dplyr::count(cluster1) %>% 
  mutate(
    total = sum(n),
    freq = (n / total) * 100,
    highlight = cluster1 == 7
  )



ggplot(plot_df)

ggplot(plot_df) +
  geom_col_pattern(
    aes(
      x = 1,
      y = freq,
      fill = cluster1,
      pattern = highlight
    ),
    pattern_fill = "black",
    pattern_colour = "black",
    pattern_density = 0.15,
    pattern_spacing = 0.03
  ) +
  scale_fill_manual(values = cluster_colors) +
  scale_pattern_manual(
    values = c(
      "FALSE" = "none",
      "TRUE" = "stripe"
    ),
    guide = "none"
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        pattern = "none"
      )
    )
  ) +
  labs(
    x = "",
    y = "Percentage",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    plot.margin = margin(30, 30, 0, 30)
  )


###################


plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(condition == "cancer") %>% 
  dplyr::count(cluster1) %>% 
  mutate(
    total = sum(n),
    freq = (n / total) * 100,
    highlight = cluster1 == 7
  )

ggplot(plot_df) +
  geom_col_pattern(
    aes(
      x = 1,
      y = freq,
      fill = cluster1,
      pattern = highlight
    ),
    pattern_fill = "black",
    pattern_colour = "black",
    pattern_density = 0.15,
    pattern_spacing = 0.03
  ) +
  scale_fill_manual(values = cluster_colors) +
  scale_pattern_manual(
    values = c(
      "FALSE" = "none",
      "TRUE" = "stripe"
    ),
    guide = "none"
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        pattern = "none"
      )
    )
  ) +
  labs(
    title="SCLC Only",
    x = "",
    y = "Percentage",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    plot.margin = margin(30, 30, 0, 30)
  )




######################################

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(condition == "normal") %>% 
  dplyr::count(cluster1) %>% 
  mutate(
    total = sum(n),
    freq = (n / total) * 100,
    highlight = cluster1 == 7
  )

ggplot(plot_df) +
  geom_col_pattern(
    aes(
      x = 1,
      y = freq,
      fill = cluster1,
      pattern = highlight
    ),
    pattern_fill = "black",
    pattern_colour = "black",
    pattern_density = 0.15,
    pattern_spacing = 0.03
  ) +
  scale_fill_manual(values = cluster_colors) +
  scale_pattern_manual(
    values = c(
      "FALSE" = "none",
      "TRUE" = "stripe"
    ),
    guide = "none"
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        pattern = "none"
      )
    )
  ) +
  labs(
    title="Normal Only",
    x = "",
    y = "Percentage",
    fill = "Cluster"
  ) +
  theme_classic() +
  theme(
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    plot.margin = margin(30, 30, 0, 30)
  )

