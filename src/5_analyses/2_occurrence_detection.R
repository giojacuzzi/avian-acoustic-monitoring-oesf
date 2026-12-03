################################################################################
# Species- and guild-specific occurrence and detection parameter estimates and marginal responses
# Generates figures: 4, 5, S3, S4
#
# INPUT:
path_trait_data = "data/cache/2_traits/1_agg_traits/trait_data.csv"
models = data.frame(
  model = c(
    "All species",
    "Nesting guild",
    "Foraging guild"
  ),
  path = c(
    "data/cache/models/msom_jags_nofp_all.rds",
    "data/cache/models/msom_jags_nofp_nest_ps.rds",
    "data/cache/models/msom_jags_nofp_forage_substrate.rds"
  )
)
################################################################################

source("src/global.R")

species_traits = read_csv(path_trait_data, show_col_types = FALSE) %>% mutate(species = common_name)

results = setNames(
  lapply(models$model, function(x) list()),
  models$model
)
for (m in seq_along(models$model)) {
  
  model = models[m, "model"]
  path = models[m, "path"]
  
  message("Retrieving data for model '", model, "' from ", path)
  
  model_data = read_rds(path)
  msom_summary = summary(model_data$msom)
  stages = model_data$stages
  groups = model_data$groups
  species = model_data$species
  param_alpha_stage = model_data$param_alpha_data$param_alpha_stage
  param_alpha_season = model_data$param_alpha_data$param_alpha_season
  param_alpha_point_data = model_data$param_alpha_data$param_alpha_point_data
  param_alpha_plot_data = model_data$param_alpha_data$param_alpha_plot_data
  param_alpha_homerange_data = model_data$param_alpha_data$param_alpha_homerange_data
  param_beta_point_data = model_data$param_beta_data$param_beta_point_data
  rm(model_data)
  
  match_s = stages %>% distinct() %>% arrange(stage_idx)
  match_g = groups %>% select(group, group_idx) %>% distinct() %>% arrange(group_idx)
  match_i = tibble(species = species, species_idx = 1:length(species))
  
  mu_alpha_homerange = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "mu.alpha_homerange")) %>%
    mutate(param = str_extract(parameter, "alpha_homerange\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "mu\\.alpha_homerange(\\d+)\\[(\\d+)\\]")[,2]),
      g = as.integer(str_match(parameter, "mu\\.alpha_homerange(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_alpha_homerange_data %>% select(param, name), by = c("param")) %>%
    left_join(match_g, by = c("g" = "group_idx"))
  results[[model]][["mu_alpha_homerange"]] = mu_alpha_homerange
  
  alpha_homerange = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "alpha_homerange")) %>%
    mutate(param = str_extract(parameter, "alpha_homerange\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "alpha_homerange(\\d+)\\[(\\d+)\\]")[,2]),
      i = as.integer(str_match(parameter, "alpha_homerange(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_alpha_homerange_data %>% select(param, name), by = c("param")) %>% left_join(match_i, by = c("i" = "species_idx")) %>% left_join(groups, by = c("species" = "common_name"))
  results[[model]][["alpha_homerange"]] = alpha_homerange  
  
  alpha_plot = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "alpha_plot")) %>%
    mutate(param = str_extract(parameter, "alpha_plot\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,2]),
      s = as.integer(str_match(parameter, "alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,3]),
      i = as.integer(str_match(parameter, "alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,4])
    ) %>% left_join(param_alpha_plot_data %>% select(param, name), by = c("param")) %>%
    left_join(match_s, by = c("s" = "stage_idx")) %>% left_join(match_i, by = c("i" = "species_idx")) %>% left_join(groups, by = c("species" = "common_name"))
  results[[model]][["alpha_plot"]] = alpha_plot  
  
  mu_alpha_point = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "mu.alpha_point")) %>%
    mutate(param = str_extract(parameter, "alpha_point\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "mu\\.alpha_point(\\d+)\\[(\\d+)\\]")[,2]),
      g = as.integer(str_match(parameter, "mu\\.alpha_point(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_alpha_point_data %>% select(param, name), by = c("param")) %>%
    left_join(match_g, by = c("g" = "group_idx"))
  results[[model]][["mu_alpha_point"]] = mu_alpha_point  
  
  mu_alpha_season = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "mu.alpha_season")) %>%
    mutate(param = str_extract(parameter, "alpha_season"), name = "season") %>%
    mutate(
      p = NA,
      g = as.integer(str_match(parameter, "mu\\.alpha_season\\[(\\d+)\\]")[,2])
    ) %>% left_join(match_g, by = c("g" = "group_idx"))
  results[[model]][["mu_alpha_season"]] = mu_alpha_season  
  
  alpha_season = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "alpha_season")) %>%
    mutate(
      i = as.integer(str_match(parameter, "alpha_season\\[(\\d+)\\]")[,2])
    ) %>% left_join(match_i, by = c("i" = "species_idx")) %>% left_join(groups, by = c("species" = "common_name"))
  results[[model]][["alpha_season"]] = alpha_season
  
  alpha_point = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "alpha_point")) %>%
    mutate(param = str_extract(parameter, "alpha_point\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "alpha_point(\\d+)\\[(\\d+)\\]")[,2]),
      i = as.integer(str_match(parameter, "alpha_point(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_alpha_point_data %>% select(param, name), by = c("param")) %>% left_join(match_i, by = c("i" = "species_idx")) %>% left_join(groups, by = c("species" = "common_name"))
  results[[model]][["alpha_point"]] = alpha_point
  
  # ggplot(alpha_season %>% mutate(species = fct_reorder(species, mean)), aes(x = mean, y = species, color = group)) +
  #   geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  #   geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), height = 0.1, position = position_dodge(width = 0.5)) +
  #   labs(title = "season") + theme(legend.position = "bottom")
  
  mu_alpha_plot = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "mu.alpha_plot")) %>%
    mutate(param = str_extract(parameter, "alpha_plot\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "mu\\.alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,2]),
      s = as.integer(str_match(parameter, "mu\\.alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,3]),
      g = as.integer(str_match(parameter, "mu\\.alpha_plot(\\d+)\\[(\\d+),(\\d+)\\]")[,4])
    ) %>% left_join(param_alpha_plot_data %>% select(param, name), by = c("param")) %>%
    left_join(match_s, by = c("s" = "stage_idx")) %>% left_join(match_g, by = c("g" = "group_idx"))
  results[[model]][["mu_alpha_plot"]] = mu_alpha_plot
  
  mu_beta_point = msom_summary %>% as.data.frame() %>% rownames_to_column("parameter") %>%
    filter(str_starts(parameter, "mu.beta_point")) %>%
    mutate(param = str_extract(parameter, "beta_point\\d+")) %>%
    mutate(
      p = as.integer(str_match(parameter, "mu\\.beta_point(\\d+)\\[(\\d+)\\]")[,2]),
      g = as.integer(str_match(parameter, "mu\\.beta_point(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_beta_point_data %>% select(param, name), by = c("param")) %>% left_join(match_g, by = c("g" = "group_idx"))
  results[[model]][["mu_beta_point"]] = mu_beta_point
}

# Guild coefficients ─────────────────────────────────────────────────────────────

mu_alpha_site_all = rbind(
  results[["All species"]][["mu_alpha_homerange"]],
  results[["All species"]][["mu_alpha_point"]],
  results[["All species"]][["mu_alpha_season"]]
)
mu_alpha_site_all$group = "All species"
mu_alpha_site_all$model = "All species"

mu_alpha_site_nesting = rbind(
  results[["Nesting guild"]][["mu_alpha_homerange"]],
  results[["Nesting guild"]][["mu_alpha_point"]],
  results[["Nesting guild"]][["mu_alpha_season"]]
)
mu_alpha_site_nesting$group = str_to_sentence(mu_alpha_site_nesting$group)
mu_alpha_site_nesting$model = "Nesting guild"

mu_alpha_site_foraging = rbind(
  results[["Foraging guild"]][["mu_alpha_homerange"]],
  results[["Foraging guild"]][["mu_alpha_point"]],
  results[["Foraging guild"]][["mu_alpha_season"]]
)
mu_alpha_site_foraging$group = str_to_sentence(mu_alpha_site_foraging$group)
mu_alpha_site_foraging$model = "Foraging guild"

mu_alpha_site = bind_rows(mu_alpha_site_all, mu_alpha_site_nesting, mu_alpha_site_foraging)
mu_alpha_site$model = factor(mu_alpha_site$model, levels = c("Foraging guild", "Nesting guild", "All species"))
mu_alpha_site$name = factor(mu_alpha_site$name,
                             levels = c("pcnt_standinit", "pcnt_thin", "pcnt_mature", 
                                        "season", "elevation", "dist_road_paved", "dist_watercourse_major"),
                             labels = c("Stand Initiation", "Thinned", "Mature", 
                                        "Season", "Elevation", "Distance Road", "Distance Watercourse")
)
mu_alpha_site$group = factor(mu_alpha_site$group,
                             levels = c("All species",
                                        "Cavity_p", "Cavity_s", "Tree", "Shrub", "Ground",
                                        "Aerial forager", "Bark forager", "Foliage gleaner", "Ground forager"),
                             labels = c("All species",
                                        "Cavity, primary", "Cavity, secondary", "Tree", "Shrub", "Ground",
                                        "Aerial forager", "Bark forager", "Foliage gleaner", "Ground forager"))
mu_alpha_site = mu_alpha_site %>%
  mutate(pt_alpha = ifelse(`25%` < 0 & `75%` > 0, 0.3, 1))

fig_4A = ggplot(mu_alpha_site %>% filter(name %in% c("Stand Initiation", "Thinned", "Mature")) %>% filter(!is.na(group)),
       aes(x = mean, y = (model), color = group, alpha = pt_alpha)) +
  facet_wrap(~name) +
  geom_vline(xintercept = 0, color = "gray70", linetype = "solid") +
  geom_point(position = position_dodge(width = 0.5, reverse = TRUE), size = 1.25) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0, linewidth = 0.4, position = position_dodge(width = 0.5, reverse = TRUE)) +
  geom_errorbarh(aes(xmin = `25%`, xmax = `75%`), width = 0, linewidth = 0.8, position = position_dodge(width = 0.5, reverse = TRUE)) +
  scale_x_continuous(breaks = c(-2,-1,0,1,2), expand = expansion(mult = 0.02)) +
  scale_alpha_identity(guide = "none") +
  scale_color_manual(values = c(
    "grey30",
    hue_pal()(9)
  )) +
  labs(x = "Standardized coefficient estimate", y = "", color = "Guild") +
  theme(
    panel.border = element_blank(),
    axis.line.x  = element_line(color = "gray70"),
    axis.line.y  = element_line(color = "gray70"),
    legend.position = "left",
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3)
  ); print(fig_4A)

ggsave("data/cache/figures/fig_4A.pdf", fig_4A, width = 12, height = 3.5)

# Species coefficients ─────────────────────────────────────────────────────────────

alpha_homerange = results[["All species"]][["alpha_homerange"]]
alpha_homerange$name = factor(alpha_homerange$name,
                            levels = c("pcnt_standinit", "pcnt_thin", "pcnt_mature"),
                            labels = c("Stand Initiation", "Thinned", "Mature")
)

alpha_homerange$sp_name = str_to_sentence(alpha_homerange$species)

sp_order = alpha_homerange |>
  filter(name == "Stand Initiation") |>
  arrange(mean) |>
  pull(sp_name)
alpha_homerange = alpha_homerange %>%  mutate(
  sp_name = factor(sp_name, levels = sp_order),
  pt_alpha = if_else(overlap0 == "1", 0.45, 1.0))
fig_4B = ggplot(alpha_homerange, aes(y = sp_name, color = name)) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "gray70") +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, alpha = pt_alpha), width = 0, linewidth = 0.4) +
  geom_point(aes(x = mean, alpha = pt_alpha), shape = 16, size  = 1.2) +
  scale_x_continuous(expand = expansion(mult = 0.01), breaks = c(-1, 0, 1)) +
  scale_y_discrete(expand = expansion(add = c(0.8, 0.5))) +
  scale_alpha_identity() +
  scale_color_manual(values = colors_stats[c(1,3,4)]) +
  facet_wrap(~ name, nrow = 1) +
  labs(x = "Standardized coefficient estimate", y = NULL) +
  theme(
    panel.border = element_blank(),
    axis.line.x  = element_line(color = "gray70"),
    axis.line.y  = element_line(color = "gray70"),
    axis.text.y = element_text(size = 7),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "none"
  ); print(fig_4B)
ggsave("data/cache/figures/fig_4B.pdf", fig_4B, width = 7, height = 7)

## Figure 4
fig_4 = (
  fig_4A + theme(
    legend.position = "right",
    axis.title.x = element_blank()
  )
) / (
  fig_4B
) + plot_layout(heights = c(1, 2)) + plot_annotation(tag_levels = "A")

ggsave("data/cache/figures/fig_4.pdf", fig_4, width = 9, height = 11)

## Individual stage plots
{
  fig_species_standinit = ggplot(alpha_homerange %>% filter(name == "Stand Initiation"),
                              aes(y = factor(sp_name, levels = alpha_homerange |>
                                               filter(name == "Stand Initiation") |> arrange(mean) |> pull(sp_name)), color = name)) +
    geom_vline(xintercept = 0, linewidth = 0.4, color = "grey70") +
    geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, alpha = pt_alpha), width = 0, linewidth = 0.4) +
    geom_point(aes(x = mean, alpha = pt_alpha), shape = 16, size  = 1.2) +
    scale_x_continuous(expand = expansion(mult = 0.01), breaks = c(-1, 0, 1)) +
    scale_y_discrete(expand = expansion(add = c(0.8, 0.5))) +
    scale_alpha_identity() +
    scale_color_manual(values = colors_stats[1]) +
    facet_wrap(~ name, nrow = 1) +
    labs(x = "Standardized coefficient estimate", y = NULL) +
    theme(
      panel.border = element_blank(), axis.line.x  = element_line(color = "grey70"),
      axis.line.y  = element_line(color = "grey70"), axis.text.y = element_text(size = 7),
      panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
      legend.position = "none"
    ); print(fig_species_standinit)
  ggsave("data/cache/figures/fig_species_coefs_standinit.pdf", fig_species_standinit,
         width = 4, height = 7)
  
  fig_species_thinned = ggplot(alpha_homerange %>% filter(name == "Thinned"),
                              aes(y = factor(sp_name, levels = alpha_homerange |>
                                               filter(name == "Thinned") |> arrange(mean) |> pull(sp_name)), color = name)) +
    geom_vline(xintercept = 0, linewidth = 0.4, color = "grey70") +
    geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, alpha = pt_alpha), width = 0, linewidth = 0.4) +
    geom_point(aes(x = mean, alpha = pt_alpha), shape = 16, size  = 1.2) +
    scale_x_continuous(expand = expansion(mult = 0.01), breaks = c(-1, 0, 1)) +
    scale_y_discrete(expand = expansion(add = c(0.8, 0.5))) +
    scale_alpha_identity() +
    scale_color_manual(values = colors_stats[3]) +
    facet_wrap(~ name, nrow = 1) +
    labs(x = "Standardized coefficient estimate", y = NULL) +
    theme(
      panel.border = element_blank(), axis.line.x  = element_line(color = "grey70"),
      axis.line.y  = element_line(color = "grey70"), axis.text.y = element_text(size = 7),
      panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
      legend.position = "none"
    ); print(fig_species_thinned)
  ggsave("data/cache/figures/fig_species_coefs_thinned.pdf", fig_species_thinned,
         width = 4, height = 7)
  
  fig_species_mature = ggplot(alpha_homerange %>% filter(name == "Mature"),
         aes(y = factor(sp_name, levels = alpha_homerange |>
             filter(name == "Mature") |> arrange(mean) |> pull(sp_name)), color = name)) +
    geom_vline(xintercept = 0, linewidth = 0.4, color = "grey70") +
    geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, alpha = pt_alpha), width = 0, linewidth = 0.4) +
    geom_point(aes(x = mean, alpha = pt_alpha), shape = 16, size  = 1.2) +
    scale_x_continuous(expand = expansion(mult = 0.01), breaks = c(-1, 0, 1)) +
    scale_y_discrete(expand = expansion(add = c(0.8, 0.5))) +
    scale_alpha_identity() +
    scale_color_manual(values = colors_stats[4]) +
    facet_wrap(~ name, nrow = 1) +
    labs(x = "Standardized coefficient estimate", y = NULL) +
    theme(
      panel.border = element_blank(), axis.line.x  = element_line(color = "grey70"),
      axis.line.y  = element_line(color = "grey70"), axis.text.y = element_text(size = 7),
      panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
      legend.position = "none"
    ); print(fig_species_mature)
  ggsave("data/cache/figures/fig_species_coefs_mature.pdf", fig_species_mature,
         width = 4, height = 7)
}

# Species-specific season effect
ggplot(results[["All species"]][["alpha_season"]] %>% mutate(species = fct_reorder(species, mean)), aes(x = mean, y = species)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), height = 0.1, position = position_dodge(width = 0.5)) +
  labs(title = "season") + theme(legend.position = "bottom")

# Species-specific point level effects
ggplot(results[["All species"]][["alpha_point"]], aes(x = mean, y = species)) +
  facet_wrap(~name) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), height = 0.1, position = position_dodge(width = 0.5)) +
  labs(title = "point") + theme(legend.position = "bottom")

# Plot-level effects
mu_alpha_plot = results[["All species"]][["mu_alpha_plot"]]
mu_alpha_plot$group = "All species"
mu_alpha_plot$stage = factor(mu_alpha_plot$stratum_4, levels = c("standinit", "compex", "thin", "mature"),
                             labels = c("Stand Initiation", "Competitive Exclusion", "Thinned", "Mature"))
mu_alpha_plot$name = factor(mu_alpha_plot$name, levels = c("bap_hwd_mean", "qmd_6_mean", "tree_acre_6_mean"),
                            labels = c("Proportion hardwood", "Quadratic mean diameter", "Tree density"))
mu_alpha_plot = mu_alpha_plot %>%
  mutate(pt_alpha = ifelse(`25%` < 0 & `75%` > 0, 0.3, 1))

fig_5 = ggplot(mu_alpha_plot, aes(x = mean, y = fct_rev(name), color = stage, alpha = pt_alpha)) +
  geom_vline(xintercept = 0, color = "gray") +
  geom_point(position = position_dodge(width = 0.5, reverse = TRUE), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0, linewidth = 0.4, position = position_dodge(width = 0.5, reverse = TRUE)) +
  geom_errorbarh(aes(xmin = `25%`, xmax = `75%`), width = 0, linewidth = 0.8, position = position_dodge(width = 0.5, reverse = TRUE)) +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  scale_color_manual(values = colors_stats) +
  scale_alpha_identity(guide = "none") +
  labs(x = "Standardized coefficient estimate", y = "", color = "Management stage") +
  theme(
    panel.border = element_blank(),
    axis.line.x  = element_line(color = "grey70"),
    axis.line.y  = element_line(color = "grey70"),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
  ); print(fig_5)

ggsave("data/cache/figures/fig_5.pdf", fig_5, width = 7, height = 5)

# Guild-specific within-stage habitat effects
ggplot(results[["Nesting guild"]][["mu_alpha_plot"]], aes(x = mean, y = name, color = group, shape = stratum_4)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5))

ggplot(results[["Foraging guild"]][["mu_alpha_plot"]], aes(x = mean, y = name, color = group, shape = stratum_4)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5))

# Species-specific within-stage habitat effects
ggplot(results[["All species"]][["alpha_plot"]] %>%
         filter(stratum_4 == "mature", name == "bap_hwd_mean") %>% mutate(species = fct_reorder(species, mean)),
       aes(x = mean, y = species, color = group, shape = stratum_4)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5))
ggplot(results[["All species"]][["alpha_plot"]] %>%
         filter(stratum_4 == "thin", name == "qmd_6_mean") %>% mutate(species = fct_reorder(species, mean)),
       aes(x = mean, y = species, color = group, shape = stratum_4)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5)) +
  labs(title = "qmd_6_mean")
ggplot(results[["All species"]][["alpha_plot"]] %>%
         filter(stratum_4 == "mature", name == "tree_acre_6_mean") %>% mutate(species = fct_reorder(species, mean)),
       aes(x = mean, y = species, color = group, shape = stratum_4)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5))
ggplot(results[["All species"]][["alpha_point"]] %>%
         filter(name == "dist_road_paved") %>% mutate(species = fct_reorder(species, mean)),
       aes(x = mean, y = species, color = group)) +
  geom_vline(xintercept = 0) + geom_point(position = position_dodge(width = 0.5), size = 2) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0.1, position = position_dodge(width = 0.5))

# Other occurrence effects
fig_S4C = ggplot(mu_alpha_site %>% filter(name %in% c("Season", "Elevation", "Distance Road", "Distance Watercourse")),
                 aes(x = mean, y = (model), color = group, alpha = pt_alpha)) +
  facet_wrap(~name) +
  geom_vline(xintercept = 0, color = "gray70", linetype = "solid") +
  geom_point(position = position_dodge(width = 0.5, reverse = TRUE), size = 1.25) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), height = 0, linewidth = 0.4, position = position_dodge(width = 0.5, reverse = TRUE)) +
  geom_errorbarh(aes(xmin = `25%`, xmax = `75%`), height = 0, linewidth = 0.8, position = position_dodge(width = 0.5, reverse = TRUE)) +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  scale_alpha_identity(guide = "none") +
  scale_color_manual(values = c(
    "grey30",
    hue_pal()(9)
  )) +
  labs(x = "Standardized coefficient estimate", y = "", color = "Guild") +
  theme(
    legend.position = "left",
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3)
  ); print(fig_S4C)

ggsave("data/cache/figures/fig_S4C.pdf", fig_S4C, width = 7, height = 5)

# Detection effects ============================================================
mu_beta_point_all = rbind(
  results[["All species"]][["mu_beta_point"]]
)
mu_beta_point_all$group = "All species"
mu_beta_point_all$model = "All species"

mu_beta_point_nesting = rbind(
  results[["Nesting guild"]][["mu_beta_point"]]
)
mu_beta_point_nesting$group = str_to_sentence(mu_beta_point_nesting$group)
mu_beta_point_nesting$model = "Nesting guild"

mu_beta_point_foraging = rbind(
  results[["Foraging guild"]][["mu_beta_point"]]
)
mu_beta_point_foraging$group = str_to_sentence(mu_beta_point_foraging$group)
mu_beta_point_foraging$model = "Foraging guild"

mu_beta_point = bind_rows(mu_beta_point_all, mu_beta_point_nesting, mu_beta_point_foraging)
mu_beta_point$model = factor(mu_beta_point$model, levels = c("Foraging guild", "Nesting guild", "All species"))

mu_beta_point = mu_beta_point %>%
  mutate(pt_alpha = ifelse(`25%` < 0 & `75%` > 0, 0.3, 1))
mu_beta_point = mu_beta_point %>%
  mutate(name_alt = ifelse(grepl("_sq", parameter), paste0(name, "_sq"), name))

nesting_groups  = c("Cavity_p", "Cavity_s", "Ground", "Shrub", "Tree")
foraging_groups = c("Aerial forager", "Bark forager", "Foliage gleaner", "Ground forager")

mu_beta_point = mu_beta_point %>%
  mutate(
    g     = as.integer(str_extract(parameter, "(?<=\\[)\\d+(?=\\])")),
    group = case_when(
      !is.na(group)             ~ group,
      model == "Nesting guild"  ~ nesting_groups[g],
      model == "Foraging guild" ~ foraging_groups[g],
      TRUE                      ~ group
    )
  )

mu_beta_point$group = factor(mu_beta_point$group,
                             levels = c("All species",
                                        "Cavity_p", "Cavity_s", "Tree", "Shrub", "Ground",
                                        "Aerial forager", "Bark forager", "Foliage gleaner", "Ground forager"),
                             labels = c("All species",
                                        "Cavity, primary", "Cavity, secondary", "Tree", "Shrub", "Ground",
                                        "Aerial forager", "Bark forager", "Foliage gleaner", "Ground forager"))

fig_S4A = ggplot(mu_beta_point %>% filter(!is.na(group)),
                    aes(x = mean, y = (model), color = group, alpha = pt_alpha)) +
  facet_wrap(~name_alt) +
  geom_vline(xintercept = 0, color = "gray70", linetype = "solid") +
  geom_point(position = position_dodge(width = 0.5, reverse = TRUE), size = 1.25) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), width = 0, linewidth = 0.4, position = position_dodge(width = 0.5, reverse = TRUE)) +
  geom_errorbarh(aes(xmin = `25%`, xmax = `75%`), width = 0, linewidth = 0.8, position = position_dodge(width = 0.5, reverse = TRUE)) +
  scale_x_continuous(expand = expansion(mult = 0.02)) +
  scale_alpha_identity(guide = "none") +
  scale_color_manual(values = c(
    "grey30",
    hue_pal()(9)
  )) +
  labs(x = "Standardized coefficient estimate", y = "", color = "Guild") +
  theme(
    panel.border = element_blank(),
    axis.line.x  = element_line(color = "gray70"),
    axis.line.y  = element_line(color = "gray70"),
    legend.position = "left",
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3)
  ); print(fig_S4A)

ggsave("data/cache/figures/fig_S4A.pdf", fig_S4A, width = 7, height = 5)

# Marginal detection probability vs yday
{
  path_msom = models[1,"path"]
  message("Loading data for multi-species occupancy model ", path_msom)
  model_data = readRDS(path_msom)
  
  msom_summary = model_data$msom_summary
  msom = model_data$msom
  groups = model_data$groups %>% arrange(common_name)
  sites = model_data$sites
  species = model_data$species
  seasons = model_data$seasons
  stages = model_data$stages
  strata = factor(stages$stratum_4, levels = c("standinit", "compex", "thin", "mature"))
  
  z = msom$sims.list$z
  str(z)
  n_iter    = dim(z)[1]
  n_sites   = dim(z)[2]
  n_seasons = dim(z)[3]
  n_species = dim(z)[4]
  
  match_s = stages %>% distinct() %>% arrange(stage_idx)
  match_g = groups %>% select(group, group_idx) %>% distinct() %>% arrange(group_idx)
  match_i = tibble(species = species, species_idx = 1:length(species))
  
  param_beta_point_data = model_data$param_beta_data$param_beta_point_data
  
  mu_v = msom_summary %>%
    filter(str_starts(param, "mu.v")) %>%
    mutate(
      s = as.integer(str_match(param, "mu\\.v\\[(\\d+),(\\d+)\\]")[,2]),
      g = as.integer(str_match(param, "mu\\.v\\[(\\d+),(\\d+)\\]")[,3])
    ) %>%
    left_join(match_s, by = c("s" = "stage_idx"))
  
  v = msom_summary %>%
    filter(str_starts(param, "v")) %>%
    mutate(
      s = as.integer(str_match(param, "v\\[(\\d+),(\\d+)\\]")[,2]),
      i = as.integer(str_match(param, "v\\[(\\d+),(\\d+)\\]")[,3])
    ) %>%
    left_join(match_s, by = c("s" = "stage_idx")) %>% left_join(match_i, by = c("i" = "species_idx"))
  
  mu_beta_point = msom_summary %>%
    filter(str_starts(param, "mu.beta_point")) %>%
    mutate(param = str_extract(param, "beta_point\\d+")) %>%
    mutate(
      p = as.integer(str_match(param, "mu\\.beta_point(\\d+)\\[(\\d+)\\]")[,2]),
      g = as.integer(str_match(param, "mu\\.beta_point(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_beta_point_data %>% select(param, name), by = c("param")) %>% left_join(match_g, by = c("g" = "group_idx"))
  
  beta_point = msom_summary %>% mutate(full_param = param) %>%
    filter(str_starts(full_param, "beta_point")) %>%
    mutate(param = str_extract(full_param, "^[^\\[]+")) %>%
    mutate(
      p = as.integer(str_match(full_param, "beta_point(\\d+)\\[(\\d+)\\]")[,2]),
      i = as.integer(str_match(full_param, "beta_point(\\d+)\\[(\\d+)\\]")[,3])
    ) %>% left_join(param_beta_point_data %>% select(param, name), by = c("param")) %>% left_join(match_i, by = c("i" = "species_idx")) %>% left_join(groups, by = c("species" = "common_name"))
  
  beta_point %>% filter(param %in% c("beta_point3", "beta_point3_sq"))
  param_beta_point_data
  
  # Species-specific marginal detection probability vs yday (quadratic)
  
  yday_mat      = param_beta_point_data$data[[3]]
  yday_mean_raw = attr(yday_mat, "scaled:center")  # 159.2048
  yday_sd_raw   = attr(yday_mat, "scaled:scale")   # 30.22745
  yday_std_vals = yday_mat[is.finite(yday_mat)]
  
  beta3_sims    = msom$sims.list$beta_point3     # [n_iter, n_species]
  beta3_sq_sims = msom$sims.list$beta_point3_sq  # [n_iter, n_species]
  v_sims        = msom$sims.list$v               # [n_iter, n_stages, n_species]
  
  v_marg_sims = apply(v_sims, c(1, 3), mean)    # [n_iter, n_species]
  
  n_grid       = 200
  yday_std_seq = seq(min(yday_std_vals), max(yday_std_vals), length.out = n_grid)
  yday_raw_seq = yday_std_seq * yday_sd_raw + yday_mean_raw
  
  pred_df = map_dfr(seq_len(n_species), function(i) {
    
    # logit(p) posterior matrix: [n_iter x n_grid]
    logit_p =
      v_marg_sims[, i]    %o% rep(1, n_grid) +   # intercept
      beta3_sims[, i]     %o% yday_std_seq    +   # linear yday
      beta3_sq_sims[, i]  %o% yday_std_seq^2      # quadratic yday
    
    p_mat = plogis(logit_p)  # [n_iter x n_grid]
    
    tibble(
      species_idx = i,
      yday_std    = yday_std_seq,
      yday        = yday_raw_seq,
      p_mean      = colMeans(p_mat),
      p_lo        = apply(p_mat, 2, quantile, 0.025),
      p_hi        = apply(p_mat, 2, quantile, 0.975)
    )
  }) %>%
    left_join(match_i, by = "species_idx") %>%
    left_join(groups %>% select(common_name, group, grouping),
              by = c("species" = "common_name"))
  
  # Marginal detection per species
  ggplot(pred_df, aes(x = yday)) +
    geom_ribbon(aes(ymin = p_lo, ymax = p_hi), fill = "blue", alpha = 0.25) +
    geom_line(aes(y = p_mean), color = "blue", linewidth = 0.8) +
    facet_wrap(~ species, ncol = 8) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_x_continuous(
      breaks = c(121, 182),
      labels = c("May", "Jul")
    ) +
    labs(
      x     = NULL,
      y     = "p(detection | present)",
      title = "Species-specific marginal detection probability vs. yday"
    ) +
    theme_bw(base_size = 9) +
    theme(
      strip.text = element_text(size = 7),
      axis.text  = element_text(size = 6)
    )
  
  mu_v_sims        = msom$sims.list$mu.v
  mu_beta3_sims    = msom$sims.list$mu.beta_point3
  mu_beta3_sq_sims = msom$sims.list$mu.beta_point3_sq
  
  mu_v_marg = apply(mu_v_sims[, , 1], 1, mean)
  
  logit_p_mu = outer(mu_v_marg, rep(1, n_grid)) +
    outer(mu_beta3_sims, yday_std_seq) +
    outer(mu_beta3_sq_sims, yday_std_seq^2)
  
  p_mat_mu = plogis(logit_p_mu)
  
  mu_curve = tibble(
    yday   = yday_raw_seq,
    p_mean = colMeans(p_mat_mu),
    p_lo   = apply(p_mat_mu, 2, quantile, 0.025),
    p_hi   = apply(p_mat_mu, 2, quantile, 0.975)
  )
  
  fig_S4B = ggplot() +
    geom_line(data = pred_df,
              aes(x = yday, y = p_mean, group = species),
              color = "black", linewidth = 0.4, alpha = 0.15) +
    geom_ribbon(data = mu_curve,
                aes(x = yday, ymin = p_lo, ymax = p_hi),
                fill = "black", alpha = 0.20) +
    geom_line(data = mu_curve,
              aes(x = yday, y = p_mean),
              color = "black", linewidth = 1.2) +
    scale_y_continuous(limits = c(0, 1),
                       labels = scales::percent_format(accuracy = 1),
                       expand = c(0, 0)) +
    scale_x_continuous(
      breaks = c(91, 121, 152, 182, 213),
      labels = c("April", "May", "June", "July", "August"),
      expand = c(0, 0)
    ) +
    labs(
      x = "Day of year",
      y = "Marginal detection probability"
    ) +
    theme(panel.grid.minor = element_blank()); print(fig_S4B)
  
}

fig_S4 = fig_S4A + theme(legend.position = "none") + fig_S4B + plot_layout(widths = c(3,2))
fig_S4 = fig_S4 / fig_S4C

ggsave("data/cache/figures/fig_S4.pdf", fig_S4, width = 10, height = 5)

## Tables ======================================================================

# Table S5
table_S5 = do.call(rbind, lapply(names(results), function(grp) {
  mu_tabs = results[[grp]][startsWith(names(results[[grp]]), "mu_beta")]
  cols = c("group", "parameter", "name", "mean", "sd", "2.5%", "97.5%")
  df = do.call(rbind, lapply(mu_tabs, function(x) x[, cols]))
  df$grouping = grp  # or adjust if grouping differs from group name
  df %>%
    mutate(across(where(is.numeric), ~round(., 2)),
           estimate = sprintf("%.2f (%.2f, %.2f)", mean, `2.5%`, `97.5%`)) %>%
    rename(variable = name) %>%
    select(grouping, group, parameter, variable, estimate, sd)
}))
table_S5
write.csv(table_S5, "data/cache/figures/table_S5.csv", row.names = FALSE)

# Table S6
table_S6 = do.call(rbind, lapply(names(results), function(grp) {
  mu_tabs = results[[grp]][startsWith(names(results[[grp]]), "mu_alpha")]
  cols = c("group", "parameter", "name", "mean", "sd", "2.5%", "97.5%")
  df = do.call(rbind, lapply(mu_tabs, function(x) x[, cols]))
  df$grouping = grp  # or adjust if grouping differs from group name
  df %>%
    mutate(across(where(is.numeric), ~round(., 2)),
           estimate = sprintf("%.2f (%.2f, %.2f)", mean, `2.5%`, `97.5%`)) %>%
    rename(variable = name) %>%
    select(grouping, group, parameter, variable, estimate, sd)
}))
table_S6
write.csv(table_S6, "data/cache/figures/table_S6.csv", row.names = FALSE)

# Build cross-model alpha_homerange ──────────────────────────────────────────
alpha_homerange_combined = bind_rows(
  results[["All species"]][["alpha_homerange"]]   %>% mutate(model = "All species"),
  results[["Nesting guild"]][["alpha_homerange"]] %>% mutate(model = "Nesting guild"),
  results[["Foraging guild"]][["alpha_homerange"]] %>% mutate(model = "Foraging guild")
) %>%
  mutate(
    name = factor(name,
                  levels = c("pcnt_standinit", "pcnt_thin", "pcnt_mature"),
                  labels = c("Stand Initiation", "Thinned", "Mature")
    ),
    sp_name  = str_to_sentence(species),
    model    = factor(model, levels = c("All species", "Nesting guild", "Foraging guild")),
    pt_alpha = if_else(overlap0 == "1", 0.45, 1.0)
  )

# Order species by All-species Stand Initiation mean (consistent with fig_species)
sp_order_combined = alpha_homerange_combined %>%
  filter(name == "Stand Initiation", model == "All species") %>%
  arrange(mean) %>%
  pull(sp_name)

alpha_homerange_combined = alpha_homerange_combined %>%
  mutate(sp_name = factor(sp_name, levels = sp_order_combined))

# Plot ─────────────────────────────────────────────────────────────────────────
fig_S3 = ggplot(
  alpha_homerange_combined,
  aes(y = sp_name, color = model, alpha = pt_alpha)
) +
  facet_wrap(~name, nrow = 1) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "gray70") +
  geom_errorbarh(
    aes(xmin = `2.5%`, xmax = `97.5%`),
    width = 0, linewidth = 0.35,
    position = position_dodge(width = 0.6, reverse = TRUE)
  ) +
  geom_errorbarh(
    aes(xmin = `25%`, xmax = `75%`),
    width = 0, linewidth = 0.75,
    position = position_dodge(width = 0.6, reverse = TRUE)
  ) +
  geom_point(
    aes(x = mean),
    shape = 16, size = 1.2,
    position = position_dodge(width = 0.6, reverse = TRUE)
  ) +
  scale_x_continuous(expand = expansion(mult = 0.01), breaks = c(-3,-2,-1,0,1,2,3)) +
  scale_y_discrete(expand = expansion(add = c(0.8, 0.5))) +
  scale_alpha_identity() +
  scale_color_manual(
    values = c("All species" = "grey30", "Nesting guild" = "#fc6964", "Foraging guild" = "#4893fb")
  ) +
  labs(
    x     = "Coefficient estimate",
    y     = NULL,
    color = "Model"
  ) +
  theme(
    panel.border          = element_blank(),
    axis.line.x           = element_line(color = "gray70"),
    axis.line.y           = element_line(color = "gray70"),
    axis.text.y           = element_text(size = 7),
    panel.grid.major.x    = element_line(color = "gray90", linewidth = 0.3),
    legend.position       = "bottom"
  )

print(fig_S3)

ggsave("data/cache/figures/fig_S3.pdf", fig_S3,
       width = 9, height = 10)

alpha_homerange_combined %>%
  select(sp_name, name, model, mean) %>%
  pivot_wider(names_from = model, values_from = mean) %>%
  mutate(
    across(c(`All species`, `Nesting guild`, `Foraging guild`), sign),
    n_pos     = rowSums(across(c(`All species`, `Nesting guild`, `Foraging guild`), ~ . > 0), na.rm = TRUE),
    n_neg     = rowSums(across(c(`All species`, `Nesting guild`, `Foraging guild`), ~ . < 0), na.rm = TRUE),
    n_agree   = pmax(n_pos, n_neg),
    n_models  = n_pos + n_neg,
    pct_agree = n_agree / n_models
  ) %>% print(n = Inf)

alpha_homerange_combined %>%
  select(sp_name, name, model, mean) %>%
  pivot_wider(names_from = model, values_from = mean) %>%
  mutate(
    across(c(`All species`, `Nesting guild`, `Foraging guild`), sign),
    n_pos     = rowSums(across(c(`All species`, `Nesting guild`, `Foraging guild`), ~ . > 0), na.rm = TRUE),
    n_neg     = rowSums(across(c(`All species`, `Nesting guild`, `Foraging guild`), ~ . < 0), na.rm = TRUE),
    n_agree   = pmax(n_pos, n_neg),
    n_models  = n_pos + n_neg,
    pct_agree = n_agree / n_models
  ) %>%
  summarise(
    n_total      = n(),
    n_full_agree = sum(pct_agree == 1, na.rm = TRUE)
  )

alpha_homerange_combined %>%
  select(sp_name, name, model, mean, overlap0) %>%
  pivot_wider(names_from = model, values_from = c(mean, overlap0)) %>%
  mutate(
    across(starts_with("mean_"), sign),
    n_pos    = rowSums(across(starts_with("mean_"), ~ . > 0), na.rm = TRUE),
    n_neg    = rowSums(across(starts_with("mean_"), ~ . < 0), na.rm = TRUE),
    n_agree  = pmax(n_pos, n_neg),
    n_models = n_pos + n_neg,
    pct_agree = n_agree / n_models
  ) %>%
  filter(
    if_any(starts_with("overlap0_"), ~ . == "0")
  ) %>%
  summarise(
    n_combos       = n(),
    n_full_agree   = sum(pct_agree == 1,   na.rm = TRUE),
    n_majority     = sum(pct_agree >= 2/3, na.rm = TRUE),
    pct_full_agree = round(100 * n_full_agree / n_combos)
  )
