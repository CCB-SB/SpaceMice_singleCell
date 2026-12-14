suppressPackageStartupMessages(library(cowplot))

truncate_labels <- function(x, width, group = NULL) {
  from <- as.character(x)
  to   <- stringr::str_trunc(from, width)
  g    <- if (is.null(group)) rep("", length(from)) else as.character(group)

  for (gi in unique(g)) {
    pairs <- unique(data.frame(from = from[g == gi], to = to[g == gi],
                               stringsAsFactors = FALSE))
    clash <- pairs$to[duplicated(pairs$to)]
    if (length(clash))
      stop("truncate_labels(): width ", width,
           " merges distinct labels in group '", gi, "': ",
           paste(unique(clash), collapse = ", "))
  }
  to
}

save_plot <- function(path, plot, ...) {
  base <- sub("\\.[^.]+$", "", path)
  ggsave(paste0(base, ".pdf"), plot, ..., device = grDevices::cairo_pdf)
  ggsave(paste0(base, ".png"), plot, ...)
  ggsave(paste0(base, ".svg"), plot, ...)
  saveRDS(plot, paste0(base, ".rds"))
  for (i in seq(10)) {
    if (file.exists(paste0(base, ".pdf"))) break
    Sys.sleep(10)
  }
}

save_device_plot <- function(path, draw_fn, width, height) {
  base <- sub("\\.[^.]+$", "", path)
  pdf(paste0(base, ".pdf"), width = width, height = height)
  draw_fn()
  dev.off()
  for (i in seq(10)) {
    if (file.exists(paste0(base, ".pdf"))) break
    Sys.sleep(10)
  }
  png(paste0(base, ".png"), width = width, height = height, units = "in", res = 300)
  draw_fn()
  dev.off()
  svg(paste0(base, ".svg"), width = width, height = height)
  draw_fn()
  dev.off()
}

theme_mouseonaut <- function(){
    font <- "sans"
    
    theme_cowplot(10) %+replace%
    
    theme(
      
      
      
      
      plot.title = element_text(
                   family = font,
                   size = 8,
                   face = 'bold',
                   hjust = 0,
                   vjust = 2),

      plot.subtitle = element_text(
                   family = font,
                   size = 7),
      
      plot.caption = element_text(
                   family = font,
                   size = 9,
                   hjust = 1),
      
      axis.title = element_text(
                   family = font,
                   size = 8),
      
      axis.text = element_text(
                   family = font,
                   size = 6),
      
      
      strip.text.x = element_text( 
                   margin = margin(1,0,1,0, "mm"),
                   family = font,
                   size = 6),
      strip.text.y = element_text( 
                   margin = margin(0,1,0,1, "mm"),
                   family = font,
                   size = 6, angle = -90),
      
      legend.title=element_text(size=8),
      legend.text=element_text(size=6), 
      
      panel.spacing = unit(0.1,"line")
    )
}

panel_letters <- function(first, n) {
  start <- match(toupper(as.character(first)), LETTERS)
  if (is.na(start))
    stop("panel_letters(): 'first' must be a single letter A-Z, got: ", first)
  if (start + n - 1L > 26L)
    stop("panel_letters(): ", n, " letters from '", first, "' runs past Z")
  LETTERS[seq.int(start, length.out = n)]
}

first_panel_label <- function(default = "A") {
  if (!exists("snakemake")) return(default)
  v <- tryCatch(snakemake@params[["first_label"]], error = function(e) NULL)
  if (is.null(v) || !length(v) || !nzchar(as.character(v)[1])) default
  else as.character(v)[1]
}
