#### Libraries ####
library(cowplot)
library(htmlwidgets)
library(leaflet)
library(sf)
library(ggplot2)
library(patchwork)
library(tibble)

#### Load data ####
eDNA_temp = readRDS("FaF_data_long.rData")

eDNA_s = eDNA_temp |> 
  dplyr::select(Sample, Lat, Lon, Paper, Depth, Distance, temp) |> 
  unique() |> 
  dplyr::mutate(temp = ifelse(temp < 0, 0, temp)) |> 
  dplyr::filter(!is.na(temp))

eDNA_sf = st_as_sf(eDNA_s, coords = c("Lon", "Lat"), crs = 4326)
eDNA_plot <- sf::st_as_sf(as.data.frame(eDNA_sf))

#### Map ####
## Main map ##
map_main <- ggplot() +
  geom_sf(data = spData::world, fill = "gray95", color = "gray60", linewidth = 0.2) +
  geom_sf(data = eDNA_plot, aes(color = temp), size = 2, stroke = 0.3) +
  scale_color_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = median(eDNA_s$temp, na.rm = TRUE) - 1, name = "Temperature") +
  coord_sf(xlim = c(-40, 50), ylim = c(35, 82), expand = TRUE) +
  theme_minimal() +
  theme(panel.grid = element_line(color = "gray80"), legend.position = "right")

## Add squares on the map ##
lat_split <- median(eDNA_s$Lat)
north_box <- c(xmin = -40, ymin = lat_split, xmax = 40, ymax = 82)
south_box <- c(xmin = -14, ymin = 35,        xmax = 5,  ymax = lat_split)

map_main_rect <- map_main +
  geom_rect(aes(xmin = north_box["xmin"], xmax = north_box["xmax"],
                ymin = north_box["ymin"], ymax = north_box["ymax"]),
            fill = NA, color = "black", linewidth = 0.8) +
  geom_rect(aes(xmin = south_box["xmin"], xmax = south_box["xmax"],
                ymin = south_box["ymin"], ymax = south_box["ymax"]),
            fill = NA, color = "black", linewidth = 0.8)

## Zoomed maps ##
distinct_43_manual <- c("red", "blue", "green", "yellow", "purple",
                        "orange", "brown", "cyan", "magenta", "limegreen",
                        "maroon", "navy", "black", "gray", "violet",
                        "skyblue", "salmon", "tan", "turquoise", "wheat",
                        "steelblue", "springgreen", "sienna", "gold",
                        "rosybrown", "royalblue", "plum", "palevioletred",
                        "orchid", "mistyrose", "moccasin", "mediumvioletred",
                        "mediumturquoise", "mediumspringgreen", "mediumseagreen",
                        "mediumpurple", "mediumorchid", "mediumblue",
                        "lightsalmon", "lightseagreen", "lightskyblue",
                        "lightcoral", "darkgreen")

color_scale <- scale_fill_manual(values = distinct_43_manual, name = "Paper")

map_north <- ggplot() +
  geom_sf(data = spData::world, fill = "gray95", color = "gray60", linewidth = 0.2) +
  geom_sf(data = eDNA_plot, aes(fill = Paper), shape = 21, color = "black", size = 2, stroke = 0.3) +
  coord_sf(xlim = c(north_box["xmin"], north_box["xmax"]),
           ylim = c(north_box["ymin"], north_box["ymax"])) +
  color_scale +
  theme_minimal() +
  labs(title = "Northern sites") +
  theme(axis.title = element_blank(), axis.text = element_blank(),
    axis.ticks = element_blank(), panel.grid = element_blank(), plot.margin = margin(0, 0, 0, 0))

map_south <- ggplot() +
  geom_sf(data = spData::world, fill = "gray95", color = "gray60", linewidth = 0.2) +
  geom_sf(data = eDNA_plot, aes(fill = Paper), shape = 21, color = "black", size = 2, stroke = 0.3) +
  coord_sf(xlim = c(south_box["xmin"], south_box["xmax"]),
           ylim = c(south_box["ymin"], south_box["ymax"])) +
  color_scale +
  theme_minimal() +
  labs(title = "Southern sites") +
  theme(axis.title = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), panel.grid = element_blank(), plot.margin = margin(0, 0, 0, 0))

legend_plot <- ggplot(eDNA_plot) +
  geom_sf(aes(fill = Paper), shape = 21) +
  color_scale +
  theme_void() +
  theme(legend.position = "right") +
  guides(fill = guide_legend(ncol = 2))

legend <- cowplot::get_legend(legend_plot)

final_map <- (map_main_rect |
             ((map_north + theme(legend.position = "none")) /
              (map_south + theme(legend.position = "none"))) |
              wrap_elements(legend)) + 
  plot_layout(widths = c(3, 2, 0.8))

#### Histo temperature ####
histo_temp <- eDNA_s |>
  ggplot(aes(x = temp)) +
  geom_histogram(aes(fill = after_stat(x)), bins = 20, color = "gray30") +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = median(eDNA_s$temp, na.rm = TRUE) - 1, name = "Temperature") +
  theme_minimal() +
  theme(legend.position = "none")

temp <- eDNA_s$temp
temp <- temp[is.finite(temp)]

q <- quantile(
  temp,
  probs = c(0, 0.05, 0.25, 0.50, 0.75, 0.95, 1),
  na.rm = TRUE
)

percentile_counts <- tibble(
  interval = c("0–5%", "5–25%", "25–50%",
               "50–75%", "75–95%", "95–100%"),
  lower = q[-length(q)],
  upper = q[-1],
  n_observations = diff(
    findInterval(q, sort(temp))
  )
)


#### Interactive map (leaflet) ####
papers <- sort(unique(as.character(eDNA_plot$Paper)))

paper_cols <- setNames(distinct_43_manual[seq_along(papers)], papers)
pal_paper  <- colorFactor(palette = paper_cols, domain = papers)

map_leaf <- leaflet(eDNA_plot) %>%
  addTiles() %>%
  addCircleMarkers(
    color = ~pal_paper(as.character(Paper)),
    radius = 5,
    stroke = FALSE,
    fillOpacity = 0.8,
    popup = ~paste0("Paper: ", Paper, "<br>Sample: ", Sample,
                    "<br>Temperature: ", round(temp, 1))
  ) %>%
  addLegend(
    "bottomright",
    pal = pal_paper,
    values = ~as.character(Paper),
    title = "Paper",
    opacity = 1
  )

map_leaf 