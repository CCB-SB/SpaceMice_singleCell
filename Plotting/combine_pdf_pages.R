library(ggplot2)
library(cowplot)
library(grid)
library(rsvg)
library(png)
source("Scripts/Functions/Plots_theme.R")

W_CM <- 7.25 * 2.54
H_CM <- 9.00 * 2.54

inputs    <- snakemake@params$inputs
ncol_grid <- as.integer(snakemake@params$ncol)
labels    <- if (!is.null(snakemake@params$labels)) snakemake@params$labels else "AUTO"
heights   <- if (!is.null(snakemake@params$heights)) snakemake@params$heights else NULL
widths    <- if (!is.null(snakemake@params$widths))  snakemake@params$widths  else NULL

pdf_to_panel <- function(pdf_path) {
  if (!file.exists(pdf_path)) {
    message("Missing input: ", pdf_path, " — blank panel")
    return(ggplot() + theme_void())
  }

  svg_path <- sub("\\.pdf$", ".svg", pdf_path)
  if (file.exists(svg_path)) {
    img <- tryCatch({
      raw_png <- rsvg::rsvg_png(svg_path, width = 2000)
      img_arr <- png::readPNG(raw_png)
      ggdraw() + draw_grob(rasterGrob(img_arr, interpolate = TRUE))
    }, error = function(e) NULL)
    if (!is.null(img)) return(img)
    message("rsvg failed for ", svg_path, " — trying ghostscript fallback")
  }

  tmp_png <- tempfile(fileext = ".png")
  ret <- system(
    sprintf("gs -dBATCH -dNOPAUSE -q -sDEVICE=png16m -r300 -dFirstPage=1 -dLastPage=1 -sOutputFile=%s %s",
            tmp_png, shQuote(pdf_path)),
    ignore.stdout = TRUE, ignore.stderr = FALSE
  )
  if (ret != 0 || !file.exists(tmp_png)) {
    message("gs failed for: ", pdf_path, " — blank panel")
    return(ggplot() + theme_void())
  }
  img <- png::readPNG(tmp_png)
  ggdraw() + draw_grob(rasterGrob(img, interpolate = TRUE))
}

panels <- lapply(inputs, pdf_to_panel)

plot_args <- list(
  plotlist   = panels,
  ncol       = ncol_grid,
  labels     = labels,
  label_size = 9
)
if (!is.null(heights)) plot_args$rel_heights <- unlist(heights)
if (!is.null(widths))  plot_args$rel_widths  <- unlist(widths)
plot <- do.call(plot_grid, plot_args)

save_plot(snakemake@output[[1]], plot,
          width = W_CM, height = H_CM, units = "cm")
