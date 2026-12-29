# paper_names.R -- file names of the outputs, the same as in the paper. If the numbering in the paper
# changes, change it here only. Tables go to tables/, figures to figures/.
paper_names <- c(models    = "Table_7",    # comparison of model fits
                 map       = "Figure_1",   # map of the detection sites
                 responses = "Figure_2",   # travel time and detection against flow, date and spill
                 estimates = "Figure_3",   # estimates from the four models
                 travel    = "Figure_4",   # daily mean travel time, observed and simulated
                 daily     = "Figure_5",   # daily detections, observed and simulated
                 colony    = "Figure_6",   # colony tags and adults, observed and simulated
                 cjs       = "Figure_7",   # CJS + yr against CTMC + yr
                 recovery  = "Figure_S14", # estimates from data simulated from the selected model
                 periods   = "Figure_S15") # travel time by period of entry
model_names <- c(CJS  = "CJS + yr",
                 Y2   = "CTMC + yr",
                 Y12  = "CTMC + yr + flow + predation",
                 Y12h = "CTMC + yr + flow + predation + seasonal")
model_colours <- c(CJS = "grey30", Y2 = "#e7298a", Y12 = "#33a02c", Y12h = "#1f78b4")
names(model_colours) <- model_names[names(model_colours)]
paper_table  <- function(x) file.path("tables",  paste0(paper_names[[x]], ".csv"))
paper_figure <- function(x) file.path("figures", paste0(paper_names[[x]], ".png"))
# all figures: 14 pt text, no grid lines, panels labelled inside
paper_theme <- function() ggplot2::theme_bw(base_size = 14) + ggplot2::theme(
  panel.grid = ggplot2::element_blank(), strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_blank(),
  legend.position = "bottom", axis.text = ggplot2::element_text(size = 14), legend.text = ggplot2::element_text(size = 13))
panel_label <- function(data, x = -Inf, size = 4.6) ggplot2::geom_text(data = data, ggplot2::aes(label = label), x = x, y = Inf, hjust = if (identical(x, -Inf)) -0.04 else 0,
                                                                        vjust = 1.4, size = size, inherit.aes = FALSE)
legend_inside <- function(x, y) if (utils::packageVersion("ggplot2") >= "3.5.0")      # ggplot2 changed how this is written
  ggplot2::theme(legend.position = "inside", legend.position.inside = c(x, y)) else ggplot2::theme(legend.position = c(x, y))
