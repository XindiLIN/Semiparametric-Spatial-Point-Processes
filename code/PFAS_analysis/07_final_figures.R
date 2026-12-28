#### Figures 1 and 2 of the paper as single multi-panel files with panel letters (A-D)
#### Requires output/PFAS/prepared_data.RData, national_grid.RData and cov_extrapolation_im.RData
library(ggplot2)
library(sf)
library(gratia)
library(patchwork)
library(ragg)

load("output/PFAS/prepared_data.RData")
load("output/PFAS/national_grid.RData")

us_mainland    <- usa_states[!usa_states$name %in% c("Alaska", "Hawaii"), ]
us_mainland_ll <- st_transform(us_mainland, crs = 4326)
grid_sf_ll     <- st_transform(grid_sf, crs = 4326)

quantile_fill <- scale_fill_manual(values = my_custom_palette, name = "Quantiles", labels = qt_labels,
                                   na.value = "transparent", drop = FALSE)

##### Figure 1
# (A) parametric and (B) semiparametric quantile maps
p_para <- ggplot() +
  geom_sf(data = grid_sf_ll, aes(fill = pred_intensity_qt_para), color = NA, lwd = 0.1) +
  geom_sf(data = us_mainland_ll, color = "grey", fill = NA) +
  quantile_fill +
  theme_void()

p_semi <- ggplot() +
  geom_sf(data = grid_sf_ll, aes(fill = pred_intensity_qt), color = NA, lwd = 0.1) +
  geom_sf(data = us_mainland_ll, color = "grey90", fill = NA) +
  quantile_fill +
  theme_void()

# (C) PFAS measurement locations
p_locations <- ggplot() +
  geom_sf(data = us_mainland_ll, fill = "ivory", color = "grey80") +
  geom_sf(data = PA_states_geometry, fill = NA, color = "green", linewidth = 0.6) +
  geom_sf(data = sf_PFAS[sf_PFAS$Concentration < 8, ], color = "grey", size = 0.05) +
  geom_sf(data = sf_PFAS[sf_PFAS$Concentration >= 8, ], color = "darkred", size = 0.05) +
  theme_void()

# (D) estimated nuisance function of median earnings
source("code/PFAS_analysis/03_fit_ipp.R")
p_nuisance <- draw(gamfit_semi, select = "s(Median.Earnings.Inflation.Adj.2020)", rug = FALSE, ci_alpha = 0) +
  geom_line(color = "#0479A8", linewidth = 1.0) +
  coord_cartesian(xlim = c(15000, 66000)) +
  labs(title = NULL, caption = NULL,
       x = "Median Earnings Per Year ($)",
       y = "Estimated Nuisance Function") +
  theme_bw() +
  theme(panel.grid.major = element_blank())

fig1 <- (p_para | p_semi) / (p_locations | p_nuisance) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 16))

agg_tiff("output/PFAS/fig1.tiff", width = 10, height = 6.2, units = "in", res = 600, compression = "lzw")
print(fig1)
dev.off()

##### Figure 2: Alabama and California quantile maps
zoom_maps <- function(state, cellsize = 3000) {
  us_state <- st_transform(usa_states[usa_states$name == state, ], crs = target_epsg_code)
  grid_state <- st_as_sf(st_make_grid(us_state, cellsize = cellsize, square = TRUE))
  grid_state <- grid_state[us_state, ]
  centroid   <- st_centroid(grid_state)
  semi <- gstat::idw(intensity ~ 1, locations = st_filter(sf_pred_projected, grid_state),
                     newdata = centroid, idp = 2)
  para <- gstat::idw(intensity ~ 1, locations = st_filter(sf_pred_para_projected, grid_state),
                     newdata = centroid, idp = 2)
  grid_state$qt      <- cut(semi$var1.pred, breaks = quartile_breaks, include.lowest = TRUE)
  grid_state$qt_para <- cut(para$var1.pred, breaks = quartile_breaks, include.lowest = TRUE)
  grid_ll  <- st_transform(grid_state, crs = 4326)
  state_ll <- st_transform(us_state, crs = 4326)
  one_map <- function(column) {
    ggplot() +
      geom_sf(data = grid_ll, aes(fill = .data[[column]]), color = NA, lwd = 0.1) +
      geom_sf(data = state_ll, color = "grey", fill = NA) +
      quantile_fill +
      theme_void()
  }
  list(para = one_map("qt_para"), semi = one_map("qt"))
}

maps_AL <- zoom_maps("Alabama")
maps_CA <- zoom_maps("California")

fig2 <- (maps_AL$para | maps_AL$semi | maps_CA$para | maps_CA$semi) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 16))

agg_tiff("output/PFAS/fig2.tiff", width = 10, height = 3.6, units = "in", res = 600, compression = "lzw")
print(fig2)
dev.off()
