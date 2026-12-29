# map.R -- Figure 1, the detection sites. Run:  source("map.R")
# The rivers are USGS NHDPlus flowlines in gis/ (public data, kept in git). Packages: sf, maps, ggplot2.
if (!exists("paper_git")) paper_git <- TRUE
source("git_run.R")
if (paper_git && git_pull("map.R")) invokeRestart("abort")
source("paper_names.R"); library(ggplot2); sf::sf_use_s2(FALSE)

river_files <- file.path("gis", c("entiat_to_ocean_dm.gpkg", "columbia_vantage_um.gpkg", "snake_clarkston_dm.gpkg"))
if (any(!file.exists(river_files))) stop("Not found: ", paste(river_files[!file.exists(river_files)], collapse = ", "), ". Run source(\"get_real_data.R\") first.")
read <- function(f) sf::st_geometry(sf::st_read(f, quiet = TRUE))
columbia <- read(river_files[1])
# the first file starts on the Entiat River: leave that part out
entiat <- file.path("gis", c("entiat_upper_um.gpkg", "entiat_dm45.gpkg")); entiat <- entiat[file.exists(entiat)]
same <- function(g) sf::st_as_text(g, digits = 7)
upper <- read(river_files[2])
on_entiat <- setdiff(unlist(lapply(entiat, function(f) same(read(f)))), same(upper))
columbia <- columbia[!same(columbia) %in% on_entiat]
rivers <- c(columbia, upper, read(river_files[3]))

sites <- data.frame(                                                 # approximate positions; hj, vj place the labels
  name = c("BOJ / BOA", "TDA", "JDJ", "MCJ", "TWX", "PD", "ESANDI"),
  lon  = c(-121.940, -121.134, -120.693, -119.297, -123.30, -123.60, -123.97),
  lat  = c(45.644, 45.614, 45.716, 45.936, 46.19, 46.24, 46.262),
  type = c("dam", "dam", "dam", "dam", "estuary array", "estuary array", "bird colony"),
  hj   = c(0.5, 0.5, 0.5, 0, 0.3, 0.5, 1.1), vj = c(-0.7, 1.9, -0.9, -0.9, 1.9, -0.9, 0.5))
cities <- data.frame(name = c("Seattle", "Portland"), lon = c(-122.332, -122.679), lat = c(47.606, 45.515), hj = c(-0.2, 1.2), vj = 0.5)
states <- sf::st_as_sf(maps::map("state", regions = c("washington", "oregon", "idaho"), fill = TRUE, plot = FALSE))
xl <- c(-126, -116.9); yl <- c(44.5, 49.05); text14 <- 14 / .pt

g <- ggplot() + geom_sf(data = states, fill = "grey96", colour = "grey55", linewidth = 0.3) + geom_sf(data = rivers, colour = "#2b6cb0", linewidth = 0.7) +
  geom_point(data = sites, aes(lon, lat, shape = type, fill = type), size = 3) + geom_text(data = sites, aes(lon, lat, label = name, hjust = hj, vjust = vj), size = text14) +
  geom_point(data = cities, aes(lon, lat), size = 4.5) + geom_text(data = cities, aes(lon, lat, label = name, hjust = hj, vjust = vj), size = text14) +
  scale_shape_manual(values = c(dam = 21, "estuary array" = 22, "bird colony" = 23), name = NULL) +
  scale_fill_manual(values = c(dam = "#e53e3e", "estuary array" = "#f6ad55", "bird colony" = "white"), name = NULL) +
  coord_sf(xlim = xl, ylim = yl, expand = FALSE) + labs(x = "Longitude", y = "Latitude") +
  theme_bw(base_size = 12) + theme(panel.grid = element_blank(), legend.position = "bottom", axis.text = element_text(size = 12), legend.text = element_text(size = 12))

# inset, upper right: the lower 48 states with the mapped area in red
us <- sf::st_as_sf(maps::map("state", fill = TRUE, plot = FALSE)); ux <- c(-127, -66); uy <- c(24, 50)
box <- sf::st_as_sfc(sf::st_bbox(c(xmin = xl[1], xmax = xl[2], ymin = yl[1], ymax = yl[2]), crs = sf::st_crs(4326)))
inset <- ggplot() + geom_sf(data = us, fill = "grey90", colour = "grey60", linewidth = 0.15) + geom_sf(data = box, fill = NA, colour = "red", linewidth = 0.7) +
  coord_sf(xlim = ux, ylim = uy, expand = FALSE) + theme_void() + theme(panel.background = element_rect(fill = "white", colour = NA), panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.5))
height <- 1.5; width <- height * diff(ux) * cos(mean(uy) * pi / 180) / diff(uy) / cos(mean(yl) * pi / 180)
g <- g + annotation_custom(ggplotGrob(inset), xmin = xl[2] - width, xmax = xl[2], ymin = yl[2] - height, ymax = yl[2])
dir.create("figures", showWarnings = FALSE)
ggsave(paper_figure("map"), g, width = 9, height = 6.4, dpi = 300); cat("Written:", paper_figure("map"), "\n")
if (paper_git) git_push(c("gis", "figures"), "Figure 1, map")
