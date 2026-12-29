# paper_names.R -- file names of the outputs, the same as in the paper. If the numbering in the paper
# changes, change it here only. Tables go to tables/, figures to figures/.
paper_names <- c(models = "Table_7",       # comparison of model fits
                 cjs    = "Figure_7")      # CJS + yr against CTMC + yr
model_names <- c(CJS  = "CJS + yr",
                 Y2   = "CTMC + yr",
                 Y12  = "CTMC + yr + flow + predation",
                 Y12h = "CTMC + yr + flow + predation + seasonal")
paper_table  <- function(x) file.path("tables",  paste0(paper_names[[x]], ".csv"))
paper_figure <- function(x) file.path("figures", paste0(paper_names[[x]], ".png"))
