# Figure 1. Cohort overview, cell-type annotation and composition of prefrontal cortex nuclei.
#
# Inputs : data/Fig1/  (result tables of the analysis steps in analysis/)
# Outputs: output/Fig1/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla Fig1.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Shared drawing helpers (mm canvas, origin top-left)
suppressPackageStartupMessages({ library(grid); library(ragg); library(jsonlite) })
set.seed(20261206)
options(stringsAsFactors = FALSE)

mm <- new.env(parent = globalenv())
mm$ARIAL <- "Arial"
mm$COL <- list(PD = "#BC3C29", NPH = "#0072B5", NS = "#CFD5D8", INK = "#1A1A1A", MUT = "#5C646C")

mm.copy_plotdata  <- function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(from, to, overwrite = TRUE))
  invisible(to)
}

## Colors: hex + alpha; ramps; diverging lookup by value
mm.col  <- function(hex, alpha = 1) if (length(alpha) == 1L && alpha >= 1) hex else grDevices::adjustcolor(hex, alpha.f = alpha)

## Canvas and panels: native units = mm of the current viewport (top-left origin, y down)
mm.canvas <- function(w, h) {
  grid.newpage()
  pushViewport(viewport(x = 0.5, y = 0.5, width = unit(w, "mm"), height = unit(h, "mm"),
                        just = c("centre", "centre"), xscale = c(0, w), yscale = c(h, 0)))
}
mm.gp <- function(col = "black", fill = NA, lwd = 0.6, lty = 1, fontsize = 7, fontface = "plain",
                    alpha = 1, fontfamily = mm$ARIAL, lineend = "round", linejoin = "round") {
  gpar(col = col, fill = fill, lwd = lwd, lty = lty, fontsize = fontsize, fontface = fontface,
       alpha = alpha, fontfamily = fontfamily, lineend = lineend, linejoin = linejoin)
}

## Primitives: positions = mm of current viewport (x right, y down); rect/text anchors default top-left
mm.seg    <- function(x0, y0, x1, y1, col = "black", lwd = 0.6, lty = 1, alpha = 1)
  grid.segments(x0 = x0, y0 = y0, x1 = x1, y1 = y1, gp = mm.gp(col = col, lwd = lwd, lty = lty, alpha = alpha),
                default.units = "native")
mm.circle <- function(x, y, r, fill = "black", col = NA, lwd = 0.6, alpha = 1)
  grid.circle(x = x, y = y, r = unit(r, "mm"), gp = mm.gp(col = col, fill = fill, lwd = lwd, alpha = alpha),
              default.units = "native")
mm.text   <- function(label, x, y, just = c("left", "centre"), rot = 0, fontsize = 7, col = "black",
                        fontface = "plain", alpha = 1, family = mm$ARIAL)
  grid.text(label = label, x = x, y = y, just = just, rot = rot, default.units = "native",
            gp = mm.gp(col = col, fontsize = fontsize, fontface = fontface, alpha = alpha, fontfamily = family))

## Render: PNG (ragg) and PDF (cairo_pdf, Arial), same mm canvas and coordinate system
mm.render <- function(stem, w, h, dpi = 300, draw) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  devices <- list(
    function() ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "mm", res = dpi, background = "white"),
    function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w / 25.4, height = h / 25.4,
                                    family = mm$ARIAL, bg = "white", onefile = TRUE)
  )
  for (open in devices) {
    open()
    tryCatch({ mm.canvas(w, h); draw() }, finally = grDevices::dev.off())
  }
  invisible(stem)
}

## Panel B: UMAP of all nuclei coloured by donor group
local({
  set.seed(20261206)
  suppressPackageStartupMessages({
    library(data.table)
    library(jsonlite)
    library(ggplot2)
    library(grid)
    library(png)
    library(ragg)
  })

  UM_DIR <- "data/Fig1"
  OUT    <- "output/Fig1"
  DPI    <- 300L
  FONT   <- "Arial"

  ## (digits = NA keeps full double precision through the round trip)
  restore_layout <- function(obj) {
    jsonlite::fromJSON(jsonlite::toJSON(obj, dataframe = "rows", na = "null",
                                        digits = NA),
                       simplifyVector = FALSE)
  }

  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

  df_grp <- fread(file.path(UM_DIR, "Fig1B_UMAP_by_group_plotdata.csv"))

  lay <- restore_layout(readRDS(file.path(UM_DIR, "Fig1B_UMAP_by_group_layout.Rds")))
  el  <- Filter(function(e) identical(e$type, "umap_panel"), lay$elements)[[1]]
  order  <- unlist(el$draw_order)   # PD then NPH (NPH blue on top)
  colors <- unlist(el$colors)       # PD #BC3C29, NPH #0072B5

  # ---- Donor counts per group: computed from the plotdata (not inline) --------
  n_by_grp <- df_grp[, .(n_donors = uniqueN(donor)), by = group]
  leg_lab <- setNames(sprintf("%s (n = %d)", n_by_grp$group, n_by_grp$n_donors),
                      n_by_grp$group)

  render_scatter <- function(df, col, order, colors, w_pt, h_pt, pt_mm, alpha = 0.35, pad = 0.004) {
    d <- df[, c("UMAP1", "UMAP2", col), with = FALSE]
    setnames(d, col, "cat")
    d[, ord := match(cat, order)]
    setorder(d, ord)
    p <- ggplot(d, aes(UMAP1, UMAP2, colour = cat)) +
      geom_point(shape = 16, size = pt_mm, stroke = 0, alpha = alpha) +
      scale_colour_manual(values = colors, guide = "none") +
      scale_x_continuous(limits = range(d$UMAP1), expand = expansion(mult = pad)) +
      scale_y_continuous(limits = range(d$UMAP2), expand = expansion(mult = pad)) +
      theme_void() +
      theme(plot.margin = margin(0, 0, 0, 0),
            plot.background = element_rect(fill = "white", colour = NA),
            panel.background = element_rect(fill = "white", colour = NA))
    tf <- tempfile(fileext = ".png")
    on.exit(unlink(tf), add = TRUE)
    agg_png(tf, width = w_pt / 72, height = h_pt / 72, units = "in", res = DPI, background = "white")
    print(p)
    dev.off()
    readPNG(tf)
  }

  draw_compass <- function(H, ox, oy_td, arm = 18.49, lwd = 0.7, head_l = 2.0, head_hw = 1.0,
                           l1_xy, l2_xy, pt = 6.0) {
    y0 <- H - oy_td
    grid.lines(c(ox, ox + arm - head_l), c(y0, y0), default.units = "native",
               gp = gpar(col = "#000000", lwd = lwd, lineend = "butt"))
    grid.polygon(c(ox + arm, ox + arm - head_l, ox + arm - head_l),
                 c(y0, y0 + head_hw, y0 - head_hw), default.units = "native",
                 gp = gpar(col = "#000000", fill = "#000000", lwd = lwd * 0.4))
    grid.lines(c(ox, ox), c(y0, y0 + arm - head_l), default.units = "native",
               gp = gpar(col = "#000000", lwd = lwd, lineend = "butt"))
    grid.polygon(c(ox, ox - head_hw, ox + head_hw),
                 c(y0 + arm, y0 + arm - head_l, y0 + arm - head_l), default.units = "native",
                 gp = gpar(col = "#000000", fill = "#000000", lwd = lwd * 0.4))
    grid.text("UMAP_1", x = l1_xy[1], y = H - l1_xy[2], default.units = "native",
              just = c("centre", "centre"), gp = gpar(fontfamily = FONT, fontsize = pt, col = "#000000"))
    grid.text("UMAP_2", x = l2_xy[1], y = H - l2_xy[2], rot = 90, default.units = "native",
              just = c("centre", "centre"), gp = gpar(fontfamily = FONT, fontsize = pt, col = "#000000"))
  }

  place_raster <- function(img, H, x0, y0_td, x1, y1_td, interp = FALSE) {
    grid.raster(img, x = (x0 + x1) / 2, y = H - (y0_td + y1_td) / 2,
                width = x1 - x0, height = y1_td - y0_td,
                default.units = "native", interpolate = interp)
  }

  txt <- function(H, label, x, y_td, pt, face = "plain", col = "#1A1A1A", hjust = "centre") {
    grid.text(label, x = x, y = H - y_td, default.units = "native",
              just = c(hjust, "centre"),
              gp = gpar(fontfamily = FONT, fontsize = pt, fontface = face, col = col))
  }

  # ---- Fig1B_UMAP_by_group --------------------------------------------------------
  W1B <- 192.095; H1B <- 177.827
  r_1b <- render_scatter(df_grp, "group", order, colors,
                         w_pt = 180.688 - 10.912, h_pt = 175.831 - 18.583,
                         pt_mm = 0.36, alpha = 0.35)

  png_p <- file.path(OUT, "Fig1B_UMAP_by_group.png")
  pdf_p <- file.path(OUT, "Fig1B_UMAP_by_group.pdf")

  draw_page <- function() {
    grid.newpage()
    grid.rect(gp = gpar(fill = "white", col = NA))
    pushViewport(viewport(xscale = c(0, W1B), yscale = c(0, H1B), clip = "off"))
    place_raster(r_1b, H1B, 10.912, 18.583, 180.688, 175.831)
    txt(H1B, "Group", 87.61, 6.66, 11.0, "bold", "#1A1A1A")
    grid.circle(x = 140.345, y = H1B - 40.365, r = 2.40, default.units = "native",
                gp = gpar(fill = colors[["PD"]], col = NA))
    grid.circle(x = 140.345, y = H1B - 52.265, r = 2.40, default.units = "native",
                gp = gpar(fill = colors[["NPH"]], col = NA))
    txt(H1B, leg_lab[["PD"]], 147.29, 39.12, 8.0, "bold", "#1A1A1A", hjust = "left")
    txt(H1B, leg_lab[["NPH"]], 147.28, 51.02, 8.0, "bold", "#1A1A1A", hjust = "left")
    draw_compass(H1B, ox = 11.37, oy_td = 166.26, l1_xy = c(21.00, 171.12), l2_xy = c(5.22, 156.63))
    popViewport()
  }

  agg_png(png_p, width = W1B / 72, height = H1B / 72, units = "in", res = DPI, background = "white")
  draw_page()
  dev.off()

  cairo_pdf(pdf_p, width = W1B / 72, height = H1B / 72, family = FONT, bg = "white")
  draw_page()
  dev.off()
})

## Panel B: UMAP of all nuclei coloured by cell class
local({
  suppressPackageStartupMessages({ library(jsonlite) })
  set.seed(20261206)

  PD <- "data/Fig1/Fig1B_UMAP_by_class_plotdata.csv"
  DATA_DIR <- "data/Fig1"
  OUT_DIR  <- "output/Fig1"

  PT2MM <- 25.4 / 72
  W_MM <- 182.603 * PT2MM          # 64.44827 mm
  H_MM <- 191.492 * PT2MM          # 67.56318 mm
  DPI  <- 500
  PXMM <- DPI / 25.4               # px per mm

  DOT_R_MM <- 0.335410 * PT2MM     # scatter dot radius (d = sqrt(0.45) pt)
  ALPHA    <- 0.35
  INK      <- "#1A1A1A"

  ## text placement: PDF baseline origins (pt, bottom-up) -> canvas mm (top-left origin, y down)
  ## grid "bottom" justification sits on the font descender line -> subtract descent from baseline.
  DESC_EM <- 376 / 2000

  txt <- list(
    list(text = "Class", pt = c(69.6899, 173.7939), size = 11, bold = TRUE, col = INK),
    list(text = "Astrocytes",     pt = c(43.3652, 14.2383),  size = 10, bold = FALSE, col = INK),
    list(text = "Glutamatergic",  pt = c(92.6352, 145.4783), size = 10, bold = FALSE, col = INK),
    list(text = "GABAergic",      pt = c(10.0952, 103.0983), size = 10, bold = FALSE, col = INK),
    list(text = "Oligos",         pt = c(135.5552, 47.7983), size = 10, bold = FALSE, col = INK),
    list(text = "OPCs",           pt = c(60.8852, 72.7183),  size = 10, bold = FALSE, col = INK),
    list(text = "Immune",         pt = c(31.1752, 146.9083), size = 10, bold = FALSE, col = INK),
    list(text = "Vascular",       pt = c(7.8152, 50.1783),   size = 10, bold = FALSE, col = INK),
    list(text = "UMAP_1",         pt = c(8.5049, 2.0674),    size = 6,  bold = FALSE, col = "#000000"),
    list(text = "UMAP_2",         pt = c(6.8721, 6.6553),    size = 6,  bold = FALSE, col = "#000000")
  )

  ## optional per-text nudges in mm (dx, dy on the canvas)
  nudge_file <- file.path(DATA_DIR, "Fig1B_class_label_nudge.Rds")
  NUDGE <- if (file.exists(nudge_file)) readRDS(nudge_file) else list()

  cols <- c(Glutamatergic = "#3A7D2C", GABAergic = "#2E5FA3", Astrocytes = "#765F98",
            Oligos = "#D9A400", OPCs = "#AC607B", Immune = "#B5762A", Vascular = "#4A7E97")
  draw_order <- c("Glutamatergic", "GABAergic", "Astrocytes", "Oligos", "OPCs", "Immune", "Vascular")

  map <- readRDS(file.path(DATA_DIR, "Fig1B_class_label_fit.Rds"))

  dt <- data.table::fread(PD, stringsAsFactors = FALSE)
  mm.copy_plotdata(PD, file.path(OUT_DIR, "Fig1B_UMAP_by_class_plotdata.csv"))

  draw <- function() {
    ## scatter (draw_order; alpha 0.35 dots over white)
    for (cl in draw_order) {
      m <- which(dt$class_final == cl)
      if (!length(m)) next
      x_mm <- (map$ax + map$bx * dt$UMAP1[m]) / PXMM
      y_mm <- (map$ay + map$by * dt$UMAP2[m]) / PXMM
      mm.circle(x_mm, y_mm, r = DOT_R_MM, fill = mm.col(cols[[cl]], ALPHA), col = NA, lwd = 0.01, alpha = 1)
    }
    ## axes arrows (PDF exact geometry; stroke 0.7pt round cap/join)
    ax0 <- 10.875 * PT2MM; ay0 <- H_MM - 9.0257 * PT2MM
    ax1 <- 29.368 * PT2MM
    mm.seg(ax0, ay0, ax1, ay0, col = INK, lwd = 0.7)
    ## head H triangle (27.368,10.0257) (29.368,9.0257) (27.368,8.0257)
    hx <- c(27.368, 29.368, 27.368) * PT2MM
    hy <- H_MM - c(10.0257, 9.0257, 8.0257) * PT2MM
    grid.polygon(x = unit(hx, "native"), y = unit(hy, "native"),
                 gp = mm.gp(col = "#000000", fill = "#000000", lwd = 0.7))
    mm.seg(ax0, ay0, ax0, H_MM - 27.5187 * PT2MM, col = "#000000", lwd = 0.7)
    ## head V triangle (9.875,25.5187) (10.875,27.5187) (11.875,25.5187)
    vx <- c(9.875, 10.875, 11.875) * PT2MM
    vy <- H_MM - c(25.5187, 27.5187, 25.5187) * PT2MM
    grid.polygon(x = unit(vx, "native"), y = unit(vy, "native"),
                 gp = mm.gp(col = "#000000", fill = "#000000", lwd = 0.7))
    ## texts
    for (t in txt) {
      x_mm <- t$pt[1] * PT2MM
      y_base_mm <- H_MM - t$pt[2] * PT2MM
      desc_mm <- t$size * PT2MM * DESC_EM
      nd <- NUDGE[[t$text]]
      dx <- if (!is.null(nd)) nd[1] else 0
      dy <- if (!is.null(nd)) nd[2] else 0
      if (t$text == "UMAP_2") {
        em <- t$size * PT2MM
        off <- 0.1650 + 0.3628 * em
        ADV <- 4.001 * em
        mm.text(t$text, x_mm - off + dx, y_base_mm - ADV / 2 + dy,
                  just = c("centre", "centre"), rot = 90, fontsize = t$size, col = t$col)
      } else {
        mm.text(t$text, x_mm + dx, y_base_mm - desc_mm + dy,
                  just = c("left", "bottom"), fontsize = t$size, col = t$col,
                  fontface = if (isTRUE(t$bold)) "bold" else "plain")
      }
    }
  }

  stem <- file.path(OUT_DIR, "Fig1B_UMAP_by_class")
  mm.render(stem, W_MM, H_MM, dpi = DPI, draw)
})

## Panel B: marker genes of the cell classes (dot plot)
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(jsonlite)
    library(ragg)
  })

  PANEL_DIR <- "data/Fig1"
  SPEC_RDS  <- "data/Fig1/Fig1B_class_marker_dotplot_spec.Rds"
  OUT_DIR   <- "output/Fig1"
  OUT_DPI   <- 300L
  STEM      <- "Fig1B_class_marker_dotplot"

  # ---- helpers -----------------------------------------------------------------
  lw_pt <- function(pt) pt * 96 / 72

  wcag_text_color <- function(hex) {
    lum <- function(h) {
      rgb <- as.numeric(col2rgb(h)) / 255
      lin <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
      0.2126 * lin[1] + 0.7152 * lin[2] + 0.0722 * lin[3]
    }
    l <- lum(hex)
    cw <- (1.05) / (l + 0.05)
    cb <- (l + 0.05) / 0.05
    if (cw >= cb) "#FFFFFF" else "#000000"
  }

  dot_radius_pt <- function(pct, smap, area_scale = 1.0) {
    p <- pmin(pmax(pct, smap$p_lo), smap$p_hi)
    area <- (smap$s_lo + (p - smap$p_lo) / (smap$p_hi - smap$p_lo) *
               (smap$s_hi - smap$s_lo)) * area_scale
    sqrt(area) / 2.0
  }

  make_color_fn <- function(stops_df, lim) {
    ramp <- colorRamp(stops_df$color, space = "rgb")
    function(z) {
      t <- pmin(pmax((z - lim[1]) / (lim[2] - lim[1]), 0), 1)
      m <- ramp(t)
      rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255)
    }
  }

  draw_dotplot <- function(cfg) {
    W <- cfg$W_pt
    H <- cfg$H_pt
    fy <- function(y) H - y

    ox <- cfg$ox
    oy <- cfg$oy
    cp <- cfg$col_pitch
    rp <- cfg$row_pitch
    sp <- cfg$spec
    nc <- length(cfg$col_labels)
    nr <- length(cfg$row_labels)
    w  <- nc * cp
    h  <- nr * rp
    band_h <- if (!is.null(cfg$band_cells)) sp$band$height else 0

    grid.newpage()
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))

    # matrix background + grid lines
    grid.rect(x = unit(ox, "bigpts"), y = unit(fy(oy), "bigpts"),
              width = unit(w, "bigpts"), height = unit(h, "bigpts"),
              just = c("left", "top"), gp = gpar(fill = "#FFFFFF", col = NA))

    xs <- ox + (0:nc) * cp
    ys <- oy + (0:nr) * rp
    grid.segments(x0 = unit(xs, "bigpts"), y0 = unit(fy(oy), "bigpts"),
                  x1 = unit(xs, "bigpts"), y1 = unit(fy(oy + h), "bigpts"),
                  gp = gpar(col = sp$grid$v, lwd = lw_pt(sp$grid$v_width)))
    grid.segments(x0 = unit(ox, "bigpts"), y0 = unit(fy(ys), "bigpts"),
                  x1 = unit(ox + w, "bigpts"), y1 = unit(fy(ys), "bigpts"),
                  gp = gpar(col = sp$grid$h, lwd = lw_pt(sp$grid$h_width)))

    # dots (z-order 2)
    col_fn <- make_color_fn(sp$gradient_stops, sp$colorbar$lim)
    jj <- rep(seq_len(nc), each = nr)
    ii <- rep(seq_len(nr), times = nc)
    dx <- ox + (jj - 0.5) * cp
    dy <- oy + (ii - 0.5) * rp
    rad <- dot_radius_pt(as.vector(cfg$pct_mat), sp$smap, cfg$area_scale)
    dcol <- col_fn(as.vector(cfg$z_mat))
    grid.circle(x = unit(dx, "bigpts"), y = unit(fy(dy), "bigpts"),
                r = unit(rad, "bigpts"), gp = gpar(fill = dcol, col = NA))

    # matrix outer spine
    grid.rect(x = unit(ox, "bigpts"), y = unit(fy(oy), "bigpts"),
              width = unit(w, "bigpts"), height = unit(h, "bigpts"),
              just = c("left", "top"),
              gp = gpar(fill = NA, col = sp$spine$color, lwd = lw_pt(sp$spine$width)))

    # heavy vertical class block separators (extending through top band)
    if (length(cfg$x_heavy_edges) > 0L) {
      xh <- ox + cfg$x_heavy_edges * cp
      grid.segments(x0 = unit(xh, "bigpts"), y0 = unit(fy(oy - band_h), "bigpts"),
                    x1 = unit(xh, "bigpts"), y1 = unit(fy(oy + h), "bigpts"),
                    gp = gpar(col = sp$separator$color, lwd = lw_pt(sp$separator$width)))
    }

    # top class header bands (B3)
    if (!is.null(cfg$band_cells)) {
      bt <- sp$band_text
      for (cell in cfg$band_cells) {
        grid.rect(x = unit(cell$x0, "bigpts"), y = unit(fy(oy - band_h), "bigpts"),
                  width = unit(cell$x1 - cell$x0, "bigpts"),
                  height = unit(band_h, "bigpts"),
                  just = c("left", "top"),
                  gp = gpar(fill = cell$fill, col = sp$band$stroke_color,
                            lwd = lw_pt(sp$band$stroke_width)))
        grid.text(label = cell$text,
                  x = unit((cell$x0 + cell$x1) / 2, "bigpts"),
                  y = unit(fy(oy - band_h / 2), "bigpts"),
                  just = c("center", "center"),
                  gp = gpar(fontfamily = "Arial", fontface = "bold",
                            fontsize = bt$size, col = cell$text_color))
      }
    }

    # ticks and axis labels
    xt <- sp$xtick
    yt <- sp$ytick
    pad <- yt$label_pad - yt$length
    xt_x <- ox + (seq_len(nc) - 0.5) * cp
    yt_y <- oy + (seq_len(nr) - 0.5) * rp

    grid.segments(x0 = unit(xt_x, "bigpts"), y0 = unit(fy(oy + h), "bigpts"),
                  x1 = unit(xt_x, "bigpts"), y1 = unit(fy(oy + h + xt$length), "bigpts"),
                  gp = gpar(col = xt$color, lwd = lw_pt(xt$width)))
    grid.segments(x0 = unit(ox - yt$length, "bigpts"), y0 = unit(fy(yt_y), "bigpts"),
                  x1 = unit(ox, "bigpts"), y1 = unit(fy(yt_y), "bigpts"),
                  gp = gpar(col = yt$color, lwd = lw_pt(yt$width)))

    grid.text(label = cfg$row_labels,
              x = unit(ox - yt$label_pad, "bigpts"), y = unit(fy(yt_y), "bigpts"),
              just = c("right", "center"),
              gp = gpar(fontfamily = "Arial", fontface = "plain",
                        fontsize = sp$row_label$size, col = sp$row_label$color))

    # slanted italic gene labels (45 deg, anchor top-right)
    grid.text(label = cfg$col_labels,
              x = unit(xt_x, "bigpts"),
              y = unit(fy(oy + h + xt$length + pad), "bigpts"),
              rot = sp$gene_label$rotation, just = c("right", "top"),
              gp = gpar(fontfamily = "Arial", fontface = "italic",
                        fontsize = sp$gene_label$size, col = sp$gene_label$color))

    geom <- sp$geom
    sl   <- sp$size_legend
    cb   <- sp$colorbar
    xc   <- ox + w / 2 + cfg$legend_dx
    yb   <- oy + h

    # size legend
    scx <- xc + geom$size_center_dx
    sl_title_y <- cfg$size_title_base_y
    sl_dot_y   <- sl_title_y + (geom$key_dy - geom$size_title_dy)
    sl_lab_y   <- sl_title_y + (geom$key_label_dy - geom$size_title_dy)

    grid.text(label = sl$title$text,
              x = unit(scx, "bigpts"),
              y = unit(fy(sl_title_y - 0.358 * sl$title$size), "bigpts"),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = sl$title$size, col = "#000000"))

    key_pcts <- c(15, 45, 75)
    key_xs   <- scx + as.numeric(geom$key_dx)
    key_r    <- dot_radius_pt(key_pcts, sp$smap, cfg$area_scale)
    grid.circle(x = unit(key_xs, "bigpts"),
                y = unit(fy(rep(sl_dot_y, 3L)), "bigpts"),
                r = unit(key_r, "bigpts"),
                gp = gpar(fill = sl$fill, col = NA))
    grid.text(label = as.character(key_pcts),
              x = unit(key_xs, "bigpts"),
              y = unit(fy(rep(sl_lab_y - 0.358 * sl$label$size, 3L)), "bigpts"),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = sl$label$size, col = "#000000"))

    # colorbar
    cbx  <- xc + geom$cb_center_dx
    cb_w <- geom$cb_w
    cb_h <- geom$cb_h
    cb_x0 <- cbx - cb_w / 2
    cb_y0 <- cfg$cb_y0
    cb_y1 <- cb_y0 + cb_h

    ramp_cols <- colorRampPalette(sp$gradient_stops$color, space = "rgb")(256L)
    grid.raster(matrix(ramp_cols, nrow = 1L),
                x = unit(cb_x0, "bigpts"), y = unit(fy(cb_y0), "bigpts"),
                width = unit(cb_w, "bigpts"), height = unit(cb_h, "bigpts"),
                just = c("left", "top"), interpolate = TRUE)
    grid.rect(x = unit(cb_x0, "bigpts"), y = unit(fy(cb_y0), "bigpts"),
              width = unit(cb_w, "bigpts"), height = unit(cb_h, "bigpts"),
              just = c("left", "top"),
              gp = gpar(fill = NA, col = cb$outline$color, lwd = lw_pt(cb$outline$width)))

    tk_rel  <- as.numeric(geom$cb_tick_rel)
    tk_x    <- cb_x0 + tk_rel * cb_w
    tk_labs <- c("\u22122", "\u22121", "0", "1", "2")
    grid.segments(x0 = unit(tk_x, "bigpts"), y0 = unit(fy(cb_y1), "bigpts"),
                  x1 = unit(tk_x, "bigpts"), y1 = unit(fy(cb_y1 + cb$tick$length), "bigpts"),
                  gp = gpar(col = cb$tick$color, lwd = lw_pt(cb$tick$width)))

    cb_tick_base_y  <- cfg$cb_tick_base_y
    cb_title_base_y <- cfg$cb_title_base_y
    grid.text(label = tk_labs,
              x = unit(tk_x, "bigpts"),
              y = unit(fy(rep(cb_tick_base_y - 0.358 * cb$tick_label$size, length(tk_labs))), "bigpts"),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = cb$tick_label$size,
                        col = cb$tick_label$color))
    grid.text(label = cb$title$text,
              x = unit(cbx, "bigpts"),
              y = unit(fy(cb_title_base_y - 0.358 * cb$title$size), "bigpts"),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = cb$title$size, col = "#000000"))
  }

  save_both <- function(stem, cfg) {
    W_in <- cfg$W_pt / 72
    H_in <- cfg$H_pt / 72
    pdf_path <- file.path(OUT_DIR, paste0(stem, ".pdf"))
    png_path <- file.path(OUT_DIR, paste0(stem, ".png"))

    cairo_pdf(pdf_path, width = W_in, height = H_in, family = "Arial", bg = "white")
    draw_dotplot(cfg)
    dev.off()

    ragg::agg_png(png_path, width = W_in, height = H_in, units = "in",
                  res = OUT_DPI, background = "white")
    draw_dotplot(cfg)
    dev.off()
  }

  pivot_matrix <- function(df, rows, cols, val_col) {
    m <- matrix(NA_real_, nrow = length(rows), ncol = length(cols),
                dimnames = list(rows, cols))
    idx_r <- match(df$cell_label, rows)
    idx_c <- match(df$gene, cols)
    m[cbind(idx_r, idx_c)] <- as.numeric(df[[val_col]])
    m
  }

  spec_all <- readRDS(SPEC_RDS)
  pal      <- readRDS(file.path(PANEL_DIR, "Fig1_palette.Rds"))

  # ---- Fig1B_class_marker_dotplot --------------------------------------------------
  df <- read.csv(file.path(PANEL_DIR, "Fig1B_class_marker_dotplot_plotdata.csv"),
                 stringsAsFactors = FALSE)
  classes <- unique(df$cell_label)
  genes   <- unique(df$gene)

  b3    <- spec_all$b3
  sp    <- b3$spec
  edges <- as.integer(b3$x_heavy_edges)
  cp    <- sp$col_pitch
  rp    <- sp$row_pitch
  ox    <- 194.782
  oy    <- b3$canvas_pad_pt + sp$band$height

  band_cells <- lapply(seq_along(classes), function(i) {
    c_name <- classes[i]
    fill <- pal$class[[c_name]]
    list(x0 = ox + edges[i] * cp, x1 = ox + edges[i + 1L] * cp,
         fill = fill, text = c_name, text_color = wcag_text_color(fill))
  })

  cfg <- list(
    W_pt = 1806.48, H_pt = 825.84,
    ox = ox, oy = oy, col_pitch = cp, row_pitch = rp,
    col_labels = genes, row_labels = classes,
    z_mat   = pivot_matrix(df, classes, genes, "zscore"),
    pct_mat = pivot_matrix(df, classes, genes, "pct"),
    x_heavy_edges = edges, y_group_edges = integer(0),
    row_group_lw_pt = 0, band_cells = band_cells,
    area_scale = b3$area_scale, spec = sp,
    legend_dx = 0,
    size_title_base_y = 666.38,
    cb_y0 = 653.40,
    cb_tick_base_y = 713.90,
    cb_title_base_y = 747.51
  )
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  save_both(STEM, cfg)
})

## Panel D: marker genes of the cell subclasses (dot plot)
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(jsonlite)
    library(ragg)
  })

  args <- c("output/Fig1", "Fig1D_marker_dotplot")
  OUT_DIR <- args[1]
  STEM    <- args[2]

  DATA_DIR  <- "data/Fig1"
  SPEC_RDS  <- file.path(DATA_DIR, "Fig1B_class_marker_dotplot_spec.Rds")
  PLOT_CSV  <- file.path(DATA_DIR, "Fig1D_marker_dotplot_plotdata.csv")
  OUT_DPI   <- 500L

  SUB24 <- c("L2/3-CUX2", "L3-5-RORB", "L5/6-THEMIS", "L5/6-TLE4",
             "PV", "SST", "VIP", "ID2", "LAMP5-NDNF", "LAMP5-NOS1", "CCK-RELN",
             "Astrocytes", "Astro-SERPINI2", "Oligos-MOL", "Oligos-ENPP6", "OPCs",
             "Microglia-homeostatic", "Microglia-C1q-SPP1", "Microglia-IL1B",
             "BAMs", "T/NK cells", "Pericytes", "Fibroblasts", "Endothelial")
  CLS24 <- c(rep("Glutamatergic", 4), rep("GABAergic", 7), rep("Astrocytes", 2),
             rep("Oligos", 2), "OPCs", rep("Immune", 5), rep("Vascular", 3))
  sub_class <- setNames(CLS24, SUB24)

  read_csv_bom <- function(path) {
    ln <- readLines(file(path, encoding = "utf-8"), warn = FALSE)
    b <- charToRaw(ln[1])
    if (length(b) >= 3L && identical(b[1:3], as.raw(c(0xEF, 0xBB, 0xBF))))
      ln[1] <- rawToChar(b[-(1:3)])
    con <- textConnection(ln)
    on.exit(close(con), add = TRUE)
    read.csv(con, stringsAsFactors = FALSE, check.names = FALSE)
  }

  lw_pt <- function(pt) pt * 96 / 72

  dot_radius_pt <- function(pct, smap, area_scale = 1.0) {
    p <- pmin(pmax(pct, smap$p_lo), smap$p_hi)
    area <- (smap$s_lo + (p - smap$p_lo) / (smap$p_hi - smap$p_lo) *
               (smap$s_hi - smap$s_lo)) * area_scale
    sqrt(area) / 2.0
  }

  make_color_fn <- function(stops_df, lim) {
    ramp <- colorRamp(stops_df$color, space = "rgb")
    function(z) {
      t <- pmin(pmax((z - lim[1]) / (lim[2] - lim[1]), 0), 1)
      m <- ramp(t)
      rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255)
    }
  }

  u <- function(x) unit(as.numeric(x) * SCALE, "bigpts")
  fs <- function(pt) as.numeric(pt) * SCALE
  lw <- function(pt) lw_pt(as.numeric(pt)) * SCALE

  draw_dotplot <- function(cfg) {
    fy <- function(y) cfg$H_pt - y
    ox <- cfg$ox; oy <- cfg$oy
    cp <- cfg$col_pitch; rp <- cfg$row_pitch
    sp <- cfg$spec
    nc <- length(cfg$col_labels); nr <- length(cfg$row_labels)
    w <- nc * cp; h <- nr * rp

    grid.newpage()
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))

    grid.rect(x = u(ox), y = u(fy(oy)), width = u(w), height = u(h),
              just = c("left", "top"), gp = gpar(fill = "#FFFFFF", col = NA))

    xs <- ox + (0:nc) * cp
    ys <- oy + (0:nr) * rp
    grid.segments(x0 = u(xs), y0 = u(fy(oy)), x1 = u(xs), y1 = u(fy(oy + h)),
                  gp = gpar(col = sp$grid$v, lwd = lw(sp$grid$v_width)))
    grid.segments(x0 = u(ox), y0 = u(fy(ys)), x1 = u(ox + w), y1 = u(fy(ys)),
                  gp = gpar(col = sp$grid$h, lwd = lw(sp$grid$h_width)))

    if (length(cfg$y_group_edges) > 0L) {
      yg <- oy + cfg$y_group_edges * rp
      grid.segments(x0 = u(ox), y0 = u(fy(yg)), x1 = u(ox + w), y1 = u(fy(yg)),
                    gp = gpar(col = sp$separator$color, lwd = lw(cfg$row_group_lw_pt)))
    }

    col_fn <- make_color_fn(sp$gradient_stops, sp$colorbar$lim)
    jj <- rep(seq_len(nc), each = nr)
    ii <- rep(seq_len(nr), times = nc)
    dx <- ox + (jj - 0.5) * cp
    dy <- oy + (ii - 0.5) * rp
    rad <- dot_radius_pt(as.vector(cfg$pct_mat), sp$smap, cfg$area_scale)
    dcol <- col_fn(as.vector(cfg$z_mat))
    grid.circle(x = u(dx), y = u(fy(dy)), r = u(rad),
                gp = gpar(fill = dcol, col = NA))

    grid.rect(x = u(ox), y = u(fy(oy)), width = u(w), height = u(h),
              just = c("left", "top"),
              gp = gpar(fill = NA, col = sp$spine$color, lwd = lw(sp$spine$width)))

    if (length(cfg$x_heavy_edges) > 0L) {
      xh <- ox + cfg$x_heavy_edges * cp
      grid.segments(x0 = u(xh), y0 = u(fy(oy)), x1 = u(xh), y1 = u(fy(oy + h)),
                    gp = gpar(col = sp$separator$color, lwd = lw(sp$separator$width)))
    }

    xt <- sp$xtick; yt <- sp$ytick
    pad <- yt$label_pad - yt$length
    xt_x <- ox + (seq_len(nc) - 0.5) * cp
    yt_y <- oy + (seq_len(nr) - 0.5) * rp

    grid.segments(x0 = u(xt_x), y0 = u(fy(oy + h)), x1 = u(xt_x), y1 = u(fy(oy + h + xt$length)),
                  gp = gpar(col = xt$color, lwd = lw(xt$width)))
    grid.segments(x0 = u(ox - yt$length), y0 = u(fy(yt_y)), x1 = u(ox), y1 = u(fy(yt_y)),
                  gp = gpar(col = yt$color, lwd = lw(yt$width)))

    grid.text(label = cfg$row_labels,
              x = u(ox - yt$label_pad), y = u(fy(yt_y)),
              just = c("right", "center"),
              gp = gpar(fontfamily = "Arial", fontface = "plain",
                        fontsize = fs(sp$row_label$size), col = sp$row_label$color))

    grid.text(label = cfg$col_labels,
              x = u(xt_x), y = u(fy(oy + h + xt$length + pad)),
              rot = sp$gene_label$rotation, just = c("right", "top"),
              gp = gpar(fontfamily = "Arial", fontface = "italic",
                        fontsize = fs(sp$gene_label$size), col = sp$gene_label$color))

    geom <- sp$geom; sl <- sp$size_legend; cb <- sp$colorbar
    xc <- ox + w / 2 + cfg$legend_dx

    scx <- xc + geom$size_center_dx
    sl_title_y <- cfg$size_title_base_y
    sl_dot_y   <- sl_title_y + (geom$key_dy - geom$size_title_dy)
    sl_lab_y   <- sl_title_y + (geom$key_label_dy - geom$size_title_dy)

    grid.text(label = sl$title$text, x = u(scx),
              y = u(fy(sl_title_y - 0.358 * sl$title$size)),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = fs(sl$title$size), col = "#000000"))

    key_pcts <- c(15, 45, 75)
    key_xs   <- scx + as.numeric(geom$key_dx)
    key_r    <- dot_radius_pt(key_pcts, sp$smap, cfg$area_scale)
    grid.circle(x = u(key_xs), y = u(fy(rep(sl_dot_y, 3L))), r = u(key_r),
                gp = gpar(fill = sl$fill, col = NA))
    grid.text(label = as.character(key_pcts), x = u(key_xs),
              y = u(fy(rep(sl_lab_y - 0.358 * sl$label$size, 3L))),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = fs(sl$label$size), col = "#000000"))

    cbx  <- xc + geom$cb_center_dx
    cb_w <- geom$cb_w; cb_h <- geom$cb_h
    cb_x0 <- cbx - cb_w / 2
    cb_y0 <- cfg$cb_y0
    cb_y1 <- cb_y0 + cb_h

    ramp_cols <- colorRampPalette(sp$gradient_stops$color, space = "rgb")(256L)
    grid.raster(matrix(ramp_cols, nrow = 1L),
                x = u(cb_x0), y = u(fy(cb_y0)), width = u(cb_w), height = u(cb_h),
                just = c("left", "top"), interpolate = TRUE)
    grid.rect(x = u(cb_x0), y = u(fy(cb_y0)), width = u(cb_w), height = u(cb_h),
              just = c("left", "top"),
              gp = gpar(fill = NA, col = cb$outline$color, lwd = lw(cb$outline$width)))

    tk_rel  <- as.numeric(geom$cb_tick_rel)
    tk_x    <- cb_x0 + tk_rel * cb_w
    tk_labs <- c("\u22122", "\u22121", "0", "1", "2")
    grid.segments(x0 = u(tk_x), y0 = u(fy(cb_y1)), x1 = u(tk_x), y1 = u(fy(cb_y1 + cb$tick$length)),
                  gp = gpar(col = cb$tick$color, lwd = lw(cb$tick$width)))

    cb_tick_base_y  <- cfg$cb_tick_base_y
    cb_title_base_y <- cfg$cb_title_base_y
    grid.text(label = tk_labs, x = u(tk_x),
              y = u(fy(rep(cb_tick_base_y - 0.358 * cb$tick_label$size, length(tk_labs)))),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = fs(cb$tick_label$size),
                        col = cb$tick_label$color))
    grid.text(label = cb$title$text, x = u(cbx),
              y = u(fy(cb_title_base_y - 0.358 * cb$title$size)),
              just = c("center", "center"),
              gp = gpar(fontfamily = "Arial", fontsize = fs(cb$title$size), col = "#000000"))
  }

  pivot_matrix <- function(df, rows, cols, val_col) {
    m <- matrix(NA_real_, nrow = length(rows), ncol = length(cols),
                dimnames = list(rows, cols))
    idx_r <- match(df$cell_label, rows)
    idx_c <- match(df$gene, cols)
    m[cbind(idx_r, idx_c)] <- as.numeric(df[[val_col]])
    m
  }

  spec_all <- readRDS(SPEC_RDS)
  sel  <- read_csv_bom(file.path(DATA_DIR, "marker_gene_selection_notes.csv"))
  df   <- read.csv(PLOT_CSV, stringsAsFactors = FALSE)

  genes <- unlist(lapply(c("Glutamatergic", "GABAergic", "Astrocytes", "Oligos",
                           "OPCs", "Immune", "Vascular"),
                         function(c) sel$gene[sel$class == c]), use.names = FALSE)

  dc_order <- c("Glutamatergic", "GABAergic", "OPCs", "Oligos",
                "Astrocytes", "Immune", "Vascular")
  g_edges <- c(0L, cumsum(vapply(dc_order, function(c) sum(sel$class == c), integer(1))))
  s_edges <- c(0L, cumsum(vapply(dc_order, function(c) sum(sub_class[SUB24] == c), integer(1))))
  disp_rows <- ifelse(SUB24 == "L3-5-RORB", "L3/5-RORB", SUB24)

  c2 <- spec_all$fig1d
  sp <- c2$spec

  ROW_PITCH <- 26.6
  SCALE     <- 0.327313
  RP_REF  <- c2$row_pitch
  W_PT    <- 1539.72
  OX      <- 250.323; OY <- c2$canvas_pad_pt
  GRID_BOT_REF <- OY + 25L * RP_REF
  DELTA   <- GRID_BOT_REF - (OY + 24L * ROW_PITCH)
  legend_y <- function(base) base - DELTA
  SIZE_TITLE_BASE_Y <- legend_y(960.28)
  CB_Y0             <- legend_y(937.58)
  CB_TICK_BASE_Y    <- legend_y(989.40)
  CB_TITLE_BASE_Y   <- legend_y(1018.99)
  BOTTOM_MARGIN     <- 26.0
  H_PT <- CB_TITLE_BASE_Y + BOTTOM_MARGIN

  cfg <- list(
    W_pt = W_PT, H_pt = H_PT,
    ox = OX, oy = OY,
    col_pitch = c2$col_pitch, row_pitch = ROW_PITCH,
    col_labels = genes, row_labels = disp_rows,
    z_mat   = pivot_matrix(df, SUB24, genes, "zscore"),
    pct_mat = pivot_matrix(df, SUB24, genes, "pct"),
    x_heavy_edges = as.integer(g_edges),
    y_group_edges = as.integer(s_edges[-c(1L, length(s_edges))]),
    row_group_lw_pt = c2$row_group_lw_pt,
    band_cells = NULL, area_scale = c2$area_scale, spec = sp,
    legend_dx = 25.0,
    size_title_base_y = SIZE_TITLE_BASE_Y,
    cb_y0 = CB_Y0,
    cb_tick_base_y = CB_TICK_BASE_Y,
    cb_title_base_y = CB_TITLE_BASE_Y
  )

  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  W_in <- cfg$W_pt / 72 * SCALE
  H_in <- cfg$H_pt / 72 * SCALE
  pdf_path <- file.path(OUT_DIR, paste0(STEM, ".pdf"))
  png_path <- file.path(OUT_DIR, paste0(STEM, ".png"))

  cairo_pdf(pdf_path, width = W_in, height = H_in, family = "Arial", bg = "white")
  draw_dotplot(cfg)
  dev.off()

  ragg::agg_png(png_path, width = W_in, height = H_in, units = "in",
                res = OUT_DPI, background = "white")
  draw_dotplot(cfg)
  dev.off()
})

## Panel C: UMAP of all nuclei coloured by cell subclass
local({
  set.seed(20261206)
  library(data.table, quietly = TRUE)
  library(grid, quietly = TRUE)
  library(ragg, quietly = TRUE)

  ## ---- files ----------------------------------------------------------------
  PD_FILE <- "data/Fig1/Fig1C_UMAP_plotdata_25clusters.csv"   # UMAP coordinates
  PAL_FILE <- "data/Fig1/palette_fig1.csv"                  # subclass colours
  OUT_DIR <- "output/Fig1"
  OUT_STEM <- "Fig1C_subclass_UMAP"

  ## ---- board ----------------------------------------------------------------
  ## The page is the layout page (190.286 x 203.922 pt) enlarged to a
  ## width of 177.8 mm. Layout values below are page points with y running
  ## downwards; F converts them to mm on the board.
  DPI <- 500
  SCALE <- 177.8 / (190.28599548339844 * 25.4 / 72)
  F <- 25.4 / 72 * SCALE                 # layout point -> mm
  H_MM <- 203.9219970703125 * 25.4 / 72 * SCALE
  PX_MM <- DPI / 25.4                    # board pixels per mm
  ## raster canvas in pixels (177.8 x 190.5 mm at 500 dpi); the board is 3750.8
  ## pixels tall and its last, blank, row is cut
  W_PX <- 3500L
  H_PX <- 3750L

  ## window of the UMAP on the board (layout points) and the coordinate range
  ## it shows
  IMG <- c(27.85, 18.74, 185.89, 188.62) * F          # x0, y0 (top), x1, y1 (bottom)
  XLIM <- c(-15.550292, 13.146997)
  YLIM <- c(-12.360401, 16.336887)

  ## ---- fixed text (page points; x = left edge, y = baseline) ----------------
  MERGED <- "Microglia-C1q-SPP1"
  MERGED_FROM <- c("Microglia-C1q-APOE", "Microglia-SPP1")
  PAGE_PT <- 1 / SCALE          # page point -> layout units
  ## label origins (page points)
  ANCHOR <- list(
    "Astro-SERPINI2" = c(235.200, 439.940), "Astrocytes" = c(115.249, 408.577),
    "BAMs" = c(213.633, 156.513), "CCK-RELN" = c(213.781, 258.931),
    "Endothelial" = c(43.603, 361.781), "Fibroblasts" = c(136.283, 356.055),
    "ID2" = c(172.775, 305.999), "L2/3-CUX2" = c(354.323, 86.886),
    "L3-5-RORB" = c(326.953, 238.338), "L5/6-THEMIS" = c(364.655, 143.054),
    "L5/6-TLE4" = c(243.177, 176.220), "LAMP5-NDNF" = c(152.475, 213.109),
    "LAMP5-NOS1" = c(123.845, 265.469), "Microglia-C1q-SPP1" = c(60.333, 133.623),
    "Microglia-IL1B" = c(101.661, 99.113),
    "Microglia-homeostatic" = c(65.471, 170.093), "OPCs" = c(226.716, 361.806),
    "Oligos-ENPP6" = c(289.492, 295.852), "Oligos-MOL" = c(339.556, 407.096),
    "PV" = c(107.005, 205.270), "Pericytes" = c(78.841, 323.463), "SST" = c(49.801, 272.806),
    "T/NK cells" = c(178.857, 188.027), "VIP" = c(265.667, 231.492))
  ANCHOR <- lapply(ANCHOR, function(v) v * PAGE_PT)
  ## short grey ticks between a label and its cluster: x, y top, y bottom
  LEADERS <- matrix(c(201.032, 217.156, 230.399, 150.708, 269.897, 282.875,
                      220.004, 166.541, 179.784, 129.892, 324.917, 338.160),
                    ncol = 3, byrow = TRUE) * PAGE_PT * F
  ## compass: corner, end of the x arm, end of the y arm, and its two labels
  COMPASS <- list(corner = c(82.822, 470.394), x_end = 131.822, y_end = 421.394,
                  lab_x = c(85.465, 479.934), lab_y = c(75.400, 435.960))
  COMPASS[] <- lapply(COMPASS, function(v) v * PAGE_PT)
  TITLE <- list(text = "Subclass", x = 203.416 * PAGE_PT, y = 30.724 * PAGE_PT, size = 24.0 / SCALE)
  FONT <- "Arial"
  LAB_PT <- 14.0                         # class label font size (board points)
  COMP_PT <- 10.0                        # compass label font size (board points)
  ## three colours of the panel that differ from the palette table
  COL_MERGED <- "#8A2BD1"
  COL_IL1B <- "#B31230"
  COL_THEMIS <- "#E69100"

  ## ---- read the tables ------------------------------------------------------
  pd <- fread(PD_FILE, colClasses = list(character = "cell_deid"))
  pal <- fread(PAL_FILE)
  pal_sub <- pal[level == "subclass"]
  cols <- setNames(pal_sub$hex, pal_sub$label)

  ## ---- classes as displayed -------------------------------------------------
  label <- pd$subclass_final
  label[label %in% MERGED_FROM] <- MERGED
  ## drawing order, bottom first; the merged class takes the place of its first
  ## source class
  draw_order <- c("L2/3-CUX2", "L3-5-RORB", "L5/6-THEMIS", "L5/6-TLE4", "PV", "SST",
                  "VIP", "ID2", "LAMP5-NDNF", "LAMP5-NOS1", "CCK-RELN", "Astrocytes",
                  "Astro-SERPINI2", "Oligos-MOL", "Oligos-ENPP6", "OPCs",
                  "Microglia-homeostatic", "Microglia-C1q-APOE", "Microglia-SPP1",
                  "Microglia-IL1B", "BAMs", "T/NK cells", "Pericytes", "Fibroblasts",
                  "Endothelial")
  draw_order[draw_order %in% MERGED_FROM] <- MERGED
  draw_order <- draw_order[!duplicated(draw_order)]
  col_of <- cols
  col_of[MERGED] <- COL_MERGED
  col_of["Microglia-IL1B"] <- COL_IL1B
  col_of["L5/6-THEMIS"] <- COL_THEMIS
  col_of <- col_of[draw_order]

  ## ---- point positions on the board -----------------------------------------
  ## mm on the board, y measured downwards from the top edge
  x_mm <- unname(IMG[1] + (pd$UMAP1 - XLIM[1]) * (IMG[3] - IMG[1]) / (XLIM[2] - XLIM[1]))
  y_mm <- unname(IMG[2] + (YLIM[2] - pd$UMAP2) * (IMG[4] - IMG[2]) / (YLIM[2] - YLIM[1]))
  x_px <- x_mm * PX_MM                  # board pixels
  y_px <- y_mm * PX_MM
  ## every dot centre is moved to the centre of the nearest board pixel, so that
  ## all dots are drawn with the same crisp footprint
  x_mm <- (floor(x_px + 0.5) + 0.5) / PX_MM
  y_mm <- (floor(y_px + 0.5) + 0.5) / PX_MM

  R_DOT <- 0.5 * 25.4 / 72              # dot radius: 1 pt diameter
  DOT_ALPHA <- 0.6
  draw_cloud <- function() {
    for (g in draw_order) {
      k <- which(label == g)
      grid.circle(x = unit(x_mm[k], "native"), y = unit(H_MM - y_mm[k], "native"),
                  r = unit(R_DOT, "native"),
                  gp = gpar(fill = col_of[[g]], col = NA, alpha = DOT_ALPHA))
    }
  }

  ## ---- lines, arrow heads and text ------------------------------------------
  LWD_PER_PT <- 4 / 3                   # grid line width of a 1 pt line
  up <- function(y_td) H_MM - y_td      # layout y (downwards) -> board y
  put_text <- function(s, x, y_td, pt, face = "plain", rot = 0,
                       just = c("left", "bottom")) {
    grid.text(s, x = unit(x, "native"), y = unit(up(y_td), "native"),
              just = just, rot = rot,
              gp = gpar(fontfamily = FONT, fontsize = pt, fontface = face,
                        col = "#000000"))
  }
  draw_leaders <- function() {
    for (i in seq_len(nrow(LEADERS))) {
      grid.lines(unit(c(LEADERS[i, 1], LEADERS[i, 1]), "native"),
                 unit(up(LEADERS[i, 2:3]), "native"),
                 gp = gpar(col = "#8D96A0", lwd = 0.4 * SCALE / 2 * LWD_PER_PT,
                           lineend = "butt"))
    }
  }
  draw_compass <- function() {
    cx <- COMPASS$corner[1] * F
    cy <- COMPASS$corner[2] * F
    xe <- COMPASS$x_end * F
    ye <- COMPASS$y_end * F
    hd <- 1.1 * F                       # half height of an arrow head
    gp_line <- gpar(col = "#000000", lwd = 0.7 * SCALE / 2 * LWD_PER_PT,
                    lineend = "butt")
    gp_head <- gpar(col = "#000000", fill = "#000000", lwd = 1.0 * LWD_PER_PT,
                    linejoin = "mitre")
    grid.lines(unit(c(cx, xe), "native"), unit(up(c(cy, cy)), "native"), gp = gp_line)
    grid.lines(unit(c(cx, cx), "native"), unit(up(c(cy, ye)), "native"), gp = gp_line)
    grid.polygon(unit(c(xe, xe - hd, xe - hd), "native"),
                 unit(up(c(cy, cy - hd * 0.9, cy + hd * 0.9)), "native"), gp = gp_head)
    grid.polygon(unit(c(cx, cx - hd * 0.9, cx + hd * 0.9), "native"),
                 unit(up(c(ye, ye + hd, ye + hd)), "native"), gp = gp_head)
    put_text("UMAP_1", COMPASS$lab_x[1] * F, COMPASS$lab_x[2] * F, COMP_PT)
    ## "UMAP_2" is turned by 90 degrees and centred on the ink of the text
    g <- textGrob("UMAP_2", gp = gpar(fontfamily = FONT, fontsize = COMP_PT))
    asc <- convertHeight(grobAscent(g), "native", TRUE)
    des <- convertHeight(grobDescent(g), "native", TRUE)
    hgt <- convertHeight(grobHeight(g), "native", TRUE)
    put_text("UMAP_2", COMPASS$lab_y[1] * F - (hgt / 2 - (asc - des) / 2),
             COMPASS$lab_y[2] * F, COMP_PT, rot = 90, just = c("centre", "centre"))
  }
  draw_labels <- function() {
    for (g in draw_order) put_text(g, ANCHOR[[g]][1] * F, ANCHOR[[g]][2] * F, LAB_PT)
  }
  draw_title <- function() {
    put_text(TITLE$text, TITLE$x * F, TITLE$y * F, TITLE$size * SCALE, face = "bold")
  }
  draw_page <- function(raster = NULL) {
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
    if (is.null(raster)) {
      draw_cloud()
    } else {
      grid.raster(raster$image, x = unit((raster$x0 + raster$x1) / 2, "native"),
                  y = unit((raster$y0 + raster$y1) / 2, "native"),
                  width = unit(raster$x1 - raster$x0, "native"),
                  height = unit(raster$y1 - raster$y0, "native"), interpolate = FALSE)
    }
    draw_leaders()
    draw_compass()
    draw_labels()
    draw_title()
  }
  ## the whole canvas in board mm (y upwards; the top edge is layout y = 0)
  board_viewport <- function() {
    viewport(xscale = c(0, W_PX) / PX_MM, yscale = c(H_MM - H_PX / PX_MM, H_MM))
  }

  ## ---- render ----------------------------------------------------------------
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

  ## PNG: points drawn directly at 500 dpi
  invisible(agg_png(file.path(OUT_DIR, paste0(OUT_STEM, ".png")),
                    width = W_PX / DPI, height = H_PX / DPI, units = "in", res = DPI,
                    background = "white"))
  grid.newpage()
  pushViewport(board_viewport())
  draw_page()
  popViewport()
  invisible(dev.off())

  ## PDF: the points are drawn once into a raster of the board pixels they
  ## cover and placed at the same position, so the page stays small
  r_px <- 0.5 * DPI / 72                # dot radius in pixels
  i0 <- floor(min(x_px) - r_px)
  i1 <- ceiling(max(x_px) + r_px)
  j0 <- floor(min(y_px) - r_px)
  j1 <- ceiling(max(y_px) + r_px)
  cap <- ragg::agg_capture(width = i1 - i0, height = j1 - j0, units = "px", res = DPI,
                           background = "transparent")
  grid.newpage()
  pushViewport(viewport(xscale = c(i0, i1) / PX_MM,
                        yscale = c(H_MM - j1 / PX_MM, H_MM - j0 / PX_MM)))
  draw_cloud()
  popViewport()
  cloud_img <- cap()
  invisible(dev.off())
  cloud <- list(image = cloud_img,
                x0 = i0 / PX_MM, x1 = i1 / PX_MM,
                y0 = H_MM - j1 / PX_MM, y1 = H_MM - j0 / PX_MM)

  invisible(cairo_pdf(file.path(OUT_DIR, paste0(OUT_STEM, ".pdf")),
                      width = W_PX / DPI, height = H_PX / DPI, family = FONT,
                      bg = "white"))
  grid.newpage()
  pushViewport(board_viewport())
  draw_page(raster = cloud)
  popViewport()
  invisible(dev.off())
})

## Panel D: cell-type composition, PD vs NPH (stacked bars and proportion-difference forest)
local({
  set.seed(20261206)

  suppressWarnings(suppressMessages(library(grid)))

  # ---------------- colours, text constants ----------------
  MINUS <- "\u2212"
  COL_PD <- "#BC3C29"
  COL_NPH <- "#0072B5"
  COL_NS <- "#CFD5D8"
  COL_NS_EDGE <- "#8D96A0"
  LEADER <- "#454A4F"
  INK <- "#000000"
  FDR_CUT <- 0.05

  # ---------------- number formatting ----------------
  # Fixed-decimal text of x with d decimals. The rounding is decided on the exact
  # stored binary value (26 significant digits) and an exact tie goes to the even
  # digit; this is the rounding of the standard "%.1f" / "%.3f" conversion.
  fmt_fixed <- function(x, d) {
    s <- sprintf("%.25e", abs(x))
    dig <- sub(".", "", sub("e.*$", "", s), fixed = TRUE)
    ex <- as.integer(sub("^.*e", "", s))
    p <- ex + 1L + d                       # digits of x * 10^d before the point
    int <- if (p <= 0L) "0" else substr(dig, 1L, p)
    drop <- if (p <= 0L) paste0(strrep("0", -p), dig) else substr(dig, p + 1L, nchar(dig))
    int <- sub("^0+", "", int)
    if (int == "") int <- "0"
    half <- paste0("5", strrep("0", max(0L, nchar(drop) - 1L)))
    if (nchar(drop) > 0L &&
        (drop > half || (drop == half && as.numeric(int) %% 2 == 1)))
      int <- as.character(as.numeric(int) + 1)
    if (d == 0L) return(int)
    num <- as.numeric(int)
    paste0(num %/% 10^d, ".", formatC(num %% 10^d, format = "d", flag = "0", width = d))
  }
  # percentage points: one decimal, with a leading minus or plus sign
  fmt_pp <- function(v) vapply(v, function(x) {
    s <- fmt_fixed(x, 1L)
    if (x < 0) paste0(MINUS, s) else if (x > 0) paste0("+", s) else s
  }, "")
  fmt_fdr <- function(v) vapply(v, fmt_fixed, "", d = 3L)

  # ---------------- input tables ----------------
  comp <- read.csv("data/Fig1/Fig1D_composition_bars_plotdata.csv", stringsAsFactors = FALSE)
  est <- read.csv("data/Fig1/Fig1D_composition_estimates.csv", stringsAsFactors = FALSE)
  pal <- read.csv("data/Fig1/palette_fig1.csv", stringsAsFactors = FALSE)

  cls_col <- setNames(pal$hex[pal$level == "class"], pal$label[pal$level == "class"])
  sub_col <- setNames(pal$hex[pal$level == "subclass"], pal$label[pal$level == "subclass"])

  DONORS <- c(paste0("PD", 1:11), paste0("NPH", 1:6))
  CLASSES <- c("GABAergic", "Glutamatergic", "Astrocytes", "Immune", "Oligos", "OPCs",
               "Vascular")                       # top of the class stack first
  NEURONS <- c("L2/3-CUX2", "L3-5-RORB", "L5/6-THEMIS", "L5/6-TLE4", "PV", "SST", "VIP",
               "ID2", "LAMP5-NDNF", "LAMP5-NOS1", "CCK-RELN")   # top of the neuron stack first
  FOREST <- c("Glutamatergic", "GABAergic", "Astrocytes", "Oligos", "OPCs", "Immune",
              "Vascular")                       # forest rows, top to bottom

  tot <- comp[comp$row_kind == "donor_total", ]
  tot <- tot[match(DONORS, tot$donor_label), ]
  donor_group <- tot$group
  n_pd <- sum(donor_group == "PD")
  n_nph <- sum(donor_group == "NPH")

  # share of each donor's nuclei per class / neuronal subtype, as stored in the table
  shares <- function(kind, members, key) {
    d <- comp[comp$row_kind == kind, ]
    m <- matrix(NA_real_, length(DONORS), length(members), dimnames = list(DONORS, members))
    m[cbind(match(d$donor_label, DONORS), match(d[[key]], members))] <- d$share_within_class
    m
  }
  sh_c <- shares("bar_class", CLASSES, "class")
  sh_n <- shares("bar_neuron", NEURONS, "subclass")

  # class differences, credible limits and FDR (proportion scale), as stored
  est <- est[match(FOREST, est$cell_type), ]
  f_diff <- est$c_effect_prop * 100
  f_lo <- est$c_lower_prop * 100
  f_hi <- est$c_upper_prop * 100
  f_fdr <- est$c_FDR
  f_sig <- f_fdr < FDR_CUT
  f_txt <- paste(fmt_pp(f_diff), " (", fmt_pp(f_lo), ", ", fmt_pp(f_hi), ")", sep = "")
  f_fill <- ifelse(f_sig, ifelse(f_diff > 0, COL_PD, COL_NPH), COL_NS)
  f_edge <- ifelse(f_sig, f_fill, COL_NS_EDGE)

  # ---------------- canvas and geometry (mm; y measured from the top) ----------------
  W <- 177.8                               # canvas, 3500 x 2766 px at 500 dpi
  H <- 2766 * 25.4 / 500
  LWD <- 96 / 72                           # line width in points -> R lwd
  PT_MM <- 25.4 / 72                       # mm per point
  X0 <- 20.3947                            # bars, left axis
  X1 <- 136.5521                           # bars, right end
  CW <- (X1 - X0) / 17                     # one donor column
  CLS_TOP <- 2.6966                        # class bar
  NEU_TOP <- 30.7248                       # neuron bar
  BAR_H <- 21.1279
  BAND_GAP <- 2.96                         # group band
  BAND_H <- 5.0401
  LEG_X <- 149.5                           # legend text, left edge
  LEG_PITCH <- 4.7625                      # legend entries, one under the other

  FOR_TOP <- 80.008                        # forest header line
  ROWS_TOP <- FOR_TOP + 7.6                # centre of the first forest row
  ROW_PITCH <- 6.1556
  X_STRIP <- 1.2                           # colour strip at the left of each row
  STRIP_W <- 1.2
  X_NAME <- 3.49                           # class names
  X_ZERO <- 52.335                         # forest x axis: zero
  MM_PP <- 1.265386                        # mm per percentage point
  X_NUM_C <- 113.797                       # "diff (lo, hi)" strings, centred
  X_FDR <- 131.92                          # FDR column, left edge
  AXIS_Y <- 128.053                        # forest x axis line
  ZERO_TOP <- ROWS_TOP - ROW_PITCH / 2     # dashed zero line, top end
  DASH_ON <- 1.54 * PT_MM                  # dash and gap of the zero line
  DASH_OFF <- 1.12 * PT_MM
  X_TICKS <- c(-20, -10, 0, 10, 20, 30)
  X_AXIS_R <- 33                           # axis line ends here (percentage points)
  NOTE_X0 <- 60.0

  xp <- function(v) X_ZERO + v * MM_PP     # percentage point -> x (mm)

  # type sizes (pt)
  PT_TICK <- 9.9851
  PT_YTITLE <- 10.5666
  PT_DONOR <- 10
  PT_BAND <- 10
  PT_LEG_HDR <- 12
  PT_LEG <- 10
  PT_LEG_SMALL <- 9.3953
  PT_CLASS_HDR <- 12
  PT_NAME <- 11
  PT_NUM <- 10
  PT_XAXIS <- 9.9685
  PT_NOTE <- 7.4763

  # ---------------- drawing helpers (y top-down) ----------------
  Y <- function(y) H - y
  mm <- function(v) unit(v, "mm")

  rect_td <- function(xa, ya, xb, yb, fill, edge = NA, lw_pt = 0) {
    grid.rect(x = mm(xa), y = mm(Y(yb)), width = mm(xb - xa), height = mm(yb - ya),
              just = c(0, 0),
              gp = gpar(fill = fill, col = if (is.na(edge)) NA else edge,
                        lwd = if (is.na(edge)) 0 else lw_pt * LWD, linejoin = "mitre"))
  }
  line_td <- function(xa, ya, xb, yb, col, lw_pt, lty = "solid") {
    grid.lines(x = mm(c(xa, xb)), y = mm(Y(c(ya, yb))),
               gp = gpar(col = col, lwd = lw_pt * LWD, lty = lty, lineend = "butt"))
  }
  # text placed by its baseline: (x, y) is the left end / centre / right end of
  # the baseline at height y (mm from the top). With just = "bottom" the graphics
  # devices used here put the anchor on the baseline, also for rot = 90.
  text_td <- function(label, x, y, pt, hjust = "left", face = "plain", col = INK,
                      rot = 0) {
    grid.text(label, x = mm(x), y = mm(Y(y)), just = c(hjust, "bottom"), rot = rot,
              gp = gpar(fontfamily = "Arial", fontsize = pt, fontface = face, col = col))
  }

  # ---------------- the board ----------------
  draw_board <- function() {
    grid.newpage()
    pushViewport(viewport(x = unit(0.5, "npc"), y = unit(0.5, "npc"),
                          width = mm(W), height = mm(H), xscale = c(0, W),
                          yscale = c(0, H)))

    # ---- stacked proportion bars: shares of each donor's nuclei ----
    stack_bar <- function(sh, top, colof) {
      bot <- top + BAR_H
      for (j in seq_along(DONORS)) {
        bx0 <- X0 + (j - 1) * CW + 0.1 * CW
        cum <- 0
        for (s in rev(colnames(sh))) {      # bottom of the stack first
          v <- sh[j, s]
          ylo <- bot - BAR_H * (cum + v)
          yhi <- bot - BAR_H * cum
          if (yhi > ylo) rect_td(bx0, ylo, bx0 + 0.8 * CW, yhi, colof(s), "white", 0.5)
          cum <- cum + v
        }
      }
      line_td(X0, top, X0, bot, INK, 0.8)
      line_td(X0, bot, X1, bot, INK, 0.8)
      for (v in c(0, 25, 50, 75, 100)) {
        yy <- bot - v / 100 * BAR_H
        line_td(X0 - 0.9, yy, X0, yy, INK, 0.8)
        text_td(paste0(v, "%"), X0 - 1.5, yy + 0.91, PT_TICK, "right")
      }
    }
    stack_bar(sh_c, CLS_TOP, function(s) cls_col[[s]])
    stack_bar(sh_n, NEU_TOP, function(s) sub_col[[s]])
    bars_mid <- (CLS_TOP + NEU_TOP + BAR_H) / 2
    text_td("Cell proportion", 3.565, bars_mid, PT_YTITLE, "centre", rot = 90)

    # ---- group band, donor names ----
    band_top <- NEU_TOP + BAR_H + BAND_GAP
    band_bot <- band_top + BAND_H
    bnd <- X0 + 11 * CW
    rect_td(X0, band_top, X1, band_bot, COL_NPH)
    rect_td(X0, band_top, bnd, band_bot, COL_PD)
    band_y <- (band_top + band_bot) / 2 + 0.899
    text_td(sprintf("PD (n=%d)", n_pd), (X0 + bnd) / 2, band_y, PT_BAND, "centre", "bold",
            "white")
    text_td(sprintf("NPH (n=%d)", n_nph), (bnd + X1) / 2, band_y, PT_BAND, "centre", "bold",
            "white")
    names_top <- band_bot + 0.8
    for (j in seq_along(DONORS)) {
      text_td(DONORS[j], 24.62 + (j - 1) * CW, names_top, PT_DONOR, "right", rot = 90)
    }
    text_td("Sample", (X0 + X1) / 2, 73.127, PT_YTITLE, "centre")

    # ---- legends (Class, Neurons) ----
    legend_block <- function(head, members, colof, head_y, swatch_top, base_y, pts) {
      text_td(head, LEG_X, head_y, PT_LEG_HDR, "left", "bold")
      for (i in seq_along(members)) {
        sy <- swatch_top + (i - 1) * LEG_PITCH
        rect_td(LEG_X - 4.0, sy, LEG_X - 4.0 + 2.8, sy + 2.0, colof(members[i]))
        text_td(members[i], LEG_X, base_y + (i - 1) * LEG_PITCH, pts[i], "left")
      }
    }
    legend_block("Class", CLASSES, function(s) cls_col[[s]], 18.227, 22.9303, 24.7644,
                 rep(PT_LEG, length(CLASSES)))
    legend_block("Neurons", NEURONS, function(s) sub_col[[s]], 64.847, 69.5470, 71.3991,
                 c(rep(PT_LEG, 3), rep(PT_LEG_SMALL, 5), rep(PT_LEG, 3)))

    # ---- forest: class header and table headers ----
    text_td("Class", X_NAME, FOR_TOP + 3.302, PT_CLASS_HDR, "left", "bold")
    text_td("Difference (95% CrI)", X_NUM_C, FOR_TOP + 3.530, PT_NUM, "centre")
    text_td("FDR", 132.68, FOR_TOP + 3.530, PT_NUM, "left")

    # ---- forest rows: colour strip, name, numbers, interval, point ----
    for (k in seq_along(FOREST)) {
      yc <- ROWS_TOP + (k - 1) * ROW_PITCH
      rect_td(X_STRIP, yc - ROW_PITCH / 2 + 0.9, X_STRIP + STRIP_W, yc + ROW_PITCH / 2 - 0.9,
              cls_col[[FOREST[k]]])
      text_td(paste0(FOREST[k], if (f_sig[k]) " *" else ""), X_NAME, yc + 0.9405, PT_NAME)
      text_td(f_txt[k], X_NUM_C, yc + 0.9405, PT_NUM, "centre")
      text_td(fmt_fdr(f_fdr[k]), X_FDR, yc + 0.9405, PT_NUM, "left")
      line_td(xp(f_lo[k]), yc, xp(f_hi[k]), yc, if (f_sig[k]) f_fill[k] else COL_NS, 2.0)
      grid.circle(x = mm(xp(f_diff[k])), y = mm(Y(yc)), r = unit(3.75, "pt"),
                  gp = gpar(fill = f_fill[k], col = f_edge[k],
                            lwd = (if (f_sig[k]) 0.4 else 0.5) * LWD))
    }

    # ---- forest x axis ----
    # dashed zero line drawn dash by dash (R's built-in dash lengths are tied to
    # the line width), first dash starting at the top end
    for (ya in seq(ZERO_TOP, AXIS_Y, by = DASH_ON + DASH_OFF)) {
      line_td(xp(0), ya, xp(0), min(ya + DASH_ON, AXIS_Y), COL_NS_EDGE, 0.7)
    }
    line_td(X0, AXIS_Y, xp(X_AXIS_R), AXIS_Y, LEADER, 0.8)
    tick_label <- function(v) if (v == 0) "0" else if (v > 0) paste0("+", v) else paste0(MINUS, -v)
    for (v in X_TICKS) {
      line_td(xp(v), AXIS_Y, xp(v), AXIS_Y + 1.27, LEADER, 0.8)
      text_td(tick_label(v), xp(v), 132.610, PT_XAXIS, "centre")
    }
    text_td("Proportion difference (PD vs NPH)", 57.33, 138.119, PT_XAXIS, "centre")

    # ---- in-plot notes ----
    line_td(NOTE_X0, 121.772, NOTE_X0 + 8.0, 121.772, COL_NS, 1.6)
    text_td("donor-level composition", NOTE_X0 + 9.52, 122.461, PT_NOTE, "left", "italic",
            LEADER)
    text_td("* FDR < 0.05", NOTE_X0 + 9.52, 126.856, PT_NOTE, "left", "italic", LEADER)

    popViewport()
  }

  # ---------------- output ----------------
  out_dir <- file.path("output", "Fig1")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  ragg::agg_png(file.path(out_dir, "Fig1D_composition_forest.png"), width = W, height = H,
                units = "mm", res = 500, background = "white")
  draw_board()
  invisible(dev.off())

  cairo_pdf(file.path(out_dir, "Fig1D_composition_forest.pdf"), width = W / 25.4,
            height = H / 25.4, family = "Arial", bg = "white", onefile = TRUE)
  draw_board()
  invisible(dev.off())
})

## Panel E: nuclei per subclass and sample (heatmap)
local({
  set.seed(20261206)

  suppressWarnings(suppressMessages(library(grid)))
  suppressWarnings(suppressMessages(library(ragg)))

  # ---- files, relative to the project root ----
  IN_CSV <- file.path("data", "Fig1", "Fig1E_heatmap_plotdata.csv")
  OUT_DIR <- file.path("output", "Fig1")
  OUT_PNG <- file.path(OUT_DIR, "Fig1E_nuclei_heatmap.png")
  OUT_PDF <- file.path(OUT_DIR, "Fig1E_nuclei_heatmap.pdf")

  # ---- canvas ----
  W_MM <- 167.183
  H_MM <- 142.600
  DPI <- 500
  W_PX <- as.integer(W_MM / 25.4 * DPI)   # 3291
  H_PX <- as.integer(H_MM / 25.4 * DPI)   # 2807
  PX_MM <- 25.4 / DPI                     # 0.0508 mm per pixel
  PT_TO_LWD <- 4 / 3                      # R line widths are multiples of 1/96 inch

  # ---- colours ----
  COL_PD <- "#BC3C29"
  COL_NPH <- "#0072B5"
  INK <- "#000000"
  LEADER <- "#454A4F"
  BELOW_FILL <- "#E6E6E6"
  HATCH_LWD_PT <- 0.45     # stroke width of the hatch lines
  RAMP_STOPS <- c("#F1F4F3", "#DDE3E3", "#A6C9C0", "#6FA69A", "#2A8172", "#1B5E51")

  # ---- layout in mm; y grows downward ----
  GRID_X0 <- 45.943        # left edge of the first heatmap column
  ROW1_Y0 <- 5.126         # top of the first heatmap row
  CELL_W <- 5.8
  CELL_H <- 4.5
  GAP_CLASS <- 1.1         # extra space between cell-class blocks
  CHIP_X <- 43.043         # class chip column
  CHIP_W <- 1.1
  # label positions in mm (alignment points)
  LABEL_X <- 42.0          # right-aligned subclass labels
  LABEL_DY <- -0.2238      # small upward shift of the labels
  BAND_TOP <- 122.225      # PD / NPH sample band
  BAND_H <- 4.6
  NAMES_TOP <- 127.4484    # upper end of the rotated donor names
  DONOR_DX <- -0.2579
  SUBCL_X <- 2.2970        # rotated "Subclasses" label
  SUBCL_Y <- 61.5190
  PD_TXT_X <- 79.0581
  NPH_TXT_X <- 128.4130
  BAND_TXT_Y <- 124.4174
  SAMPLE_X <- 95.8438      # "Sample" axis title
  SAMPLE_Y <- 140.2853
  LEG_X <- 146.443         # legend column
  HDR_Y <- 43.9718         # top of the "Nuclei" header
  RAMP_W <- 2.4
  RAMP_H <- 32.0
  RAMP_TOP <- 48.543
  TICK_GAP <- 1.2
  TICK_DY <- -0.1494
  BOX_Y0 <- 82.734         # hatched-box key
  BOX_W <- 2.8
  BOX_H <- 2.0
  NOTE_DY <- -0.095
  VMAX <- log10(10001)     # colour scale maximum: 10,000 nuclei

  PT_MAIN <- 10            # labels, donors, band, titles
  PT_LEG <- 9              # legend header, ticks, note

  # Vertical text box, taken from the string "lp" at the same
  # font size (ascent and descent in device pixels): centre and top alignment refer to it.
  LP_ASC <- c("9" = 45, "10" = 50) * PX_MM
  LP_DESC <- c("9" = 13, "10" = 14) * PX_MM

  # subclass labels drawn in bold (the ten highlighted subclasses)
  BOLD_LABELS <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB", "OPCs", "PV",
                   "Microglia-homeostatic", "ID2", "VIP")

  # ---- precomputed cell table ----
  # columns 1-10: subclass, cell class, chip colour, donor, group, column number,
  # nuclei count, below-20 flag, colour value, hatch flag (then two bookkeeping columns)
  pd <- read.csv(IN_CSV, stringsAsFactors = FALSE, check.names = FALSE)
  names(pd)[1:10] <- c("subclass", "cls", "chip", "donor", "group", "col", "n",
                       "below", "cval", "hatched")
  pd$below <- as.logical(pd$below)
  pd$hatched <- as.logical(pd$hatched)
  subs <- unique(pd$subclass)
  donors <- unique(pd$donor[order(pd$col)])
  pd <- pd[order(match(pd$subclass, subs), match(pd$donor, donors)), ]
  cls_of <- setNames(pd$cls[match(subs, pd$subclass)], subs)
  chip_of <- setNames(pd$chip[match(subs, pd$subclass)], subs)
  group_of <- setNames(pd$group[match(donors, pd$donor)], donors)

  N_ROW <- length(subs)
  N_COL <- length(donors)
  pd$row_i <- match(pd$subclass, subs)
  pd$col_j <- match(pd$donor, donors)
  cell_x0 <- GRID_X0 + (seq_len(N_COL) - 1) * CELL_W

  # row tops: one block per cell class, GAP_CLASS between blocks
  row_top <- numeric(N_ROW)
  y <- ROW1_Y0
  for (i in seq_len(N_ROW)) {
    if (i > 1 && cls_of[i] != cls_of[i - 1]) y <- y + GAP_CLASS
    row_top[i] <- y
    y <- y + CELL_H
  }
  grid_bot <- y
  col_centre <- cell_x0 + CELL_W / 2

  # ---- colour ramp: 256-entry lookup, linear in RGB between the six stops ----
  RAMP_LUT <- local({
    pos <- (0:255) / 255 * (length(RAMP_STOPS) - 1)
    k <- pmin(floor(pos), length(RAMP_STOPS) - 2)
    fr <- pos - k
    stops <- t(col2rgb(RAMP_STOPS))
    v <- round(stops[k + 1, ] + (stops[k + 2, ] - stops[k + 1, ]) * fr)
    rgb(v[, 1], v[, 2], v[, 3], maxColorValue = 255)
  })
  ramp_hex <- function(tt) {
    tt <- pmin(1, pmax(0, tt))
    RAMP_LUT[pmin(floor(tt * 256), 255) + 1L]
  }

  # ---- drawing helpers (mm, y downward) ----
  rect_mm <- function(x0, y0, x1, y1, fill, lwd_pt = 0, edge = "white") {
    grid.rect(x = (x0 + x1) / 2, y = (y0 + y1) / 2, width = x1 - x0, height = y1 - y0,
              default.units = "native", just = c("centre", "centre"),
              gp = gpar(fill = fill, col = if (lwd_pt > 0) edge else NA,
                        lwd = lwd_pt * PT_TO_LWD, linejoin = "mitre"))
  }
  line_mm <- function(x0, y0, x1, y1, col, lwd_pt) {
    grid.segments(x0 = x0, y0 = y0, x1 = x1, y1 = y1, default.units = "native",
                  gp = gpar(col = col, lwd = lwd_pt * PT_TO_LWD, lineend = "butt"))
  }
  # three parallel diagonal strokes inside a box
  hatch_mm <- function(x0, y0, w, h, n = 3) {
    o <- seq_len(n) - 1
    line_mm(x0 + o * w / n, y0 + h, x0 + (o + 1) * w / n, y0, LEADER, HATCH_LWD_PT)
  }
  # Draw one label. (x, y) is the alignment point in mm: ha selects the left edge (0),
  # centre (0.5) or right edge (1) of the string advance; va the centre (0.5) or top (1)
  # of the "lp" box; rot = 90 reads upward.
  put_text <- function(label, x, y, pt, bold = FALSE, ha = 0.5, va = 0.5, rot = 0, col = INK) {
    gp <- gpar(fontfamily = "Arial", fontface = if (bold) "bold" else "plain",
               fontsize = pt, col = col)
    w <- convertWidth(grobWidth(textGrob(label, gp = gp)), "mm", valueOnly = TRUE)
    dy <- va * LP_ASC[as.character(pt)] - (1 - va) * LP_DESC[as.character(pt)]
    if (rot == 0) {
      grid.text(label, x = unit(x - ha * w, "native"), y = unit(y + dy, "native"),
                just = c(0, 0), gp = gp)
    } else {
      grid.text(label, x = unit(x + dy, "native"), y = unit(y + ha * w, "native"),
                just = c(0, 0), rot = 90, gp = gp)
    }
  }

  draw_board <- function(dev_w_mm, dev_h_mm) {
    grid.newpage()
    pushViewport(viewport(x = unit(0, "mm"), y = unit(0, "mm"), just = c("left", "bottom"),
                          width = unit(dev_w_mm, "mm"), height = unit(dev_h_mm, "mm"),
                          xscale = c(0, dev_w_mm), yscale = c(dev_h_mm, 0)))

    # ---- heatmap cells: fill + 0.5 pt white edge; hatched cells grey ----
    cell_fill <- ifelse(pd$hatched, BELOW_FILL, ramp_hex(pd$cval))
    rect_mm(cell_x0[pd$col_j], row_top[pd$row_i], cell_x0[pd$col_j] + CELL_W,
            row_top[pd$row_i] + CELL_H, cell_fill, lwd_pt = 0.5)
    hk <- pd[pd$hatched, ]
    for (o in 0:2) {
      line_mm(cell_x0[hk$col_j] + o * CELL_W / 3, row_top[hk$row_i] + CELL_H,
              cell_x0[hk$col_j] + (o + 1) * CELL_W / 3, row_top[hk$row_i], LEADER, HATCH_LWD_PT)
    }
    # white separator between the PD and the NPH columns
    n_pd <- sum(group_of == "PD")
    n_nph <- sum(group_of == "NPH")
    bnd <- GRID_X0 + n_pd * CELL_W
    line_mm(bnd, row_top[1] + 0.25, bnd, grid_bot - 0.25, "#FFFFFF", 2.0)

    # ---- class chips, subclass labels, rotated "Subclasses" ----
    rect_mm(CHIP_X, row_top, CHIP_X + CHIP_W, row_top + CELL_H, chip_of, edge = NA)
    for (i in seq_len(N_ROW)) {
      put_text(subs[i], LABEL_X, row_top[i] + CELL_H / 2 + LABEL_DY, PT_MAIN,
               bold = subs[i] %in% BOLD_LABELS, ha = 1)
    }
    put_text("Subclasses", SUBCL_X, SUBCL_Y, PT_MAIN, rot = 90)

    # ---- PD / NPH band, donor names, "Sample" ----
    band_bot <- BAND_TOP + BAND_H
    rect_mm(GRID_X0, BAND_TOP, GRID_X0 + N_COL * CELL_W, band_bot, COL_NPH, edge = NA)
    rect_mm(GRID_X0, BAND_TOP, bnd, band_bot, COL_PD, edge = NA)
    put_text(sprintf("PD (n=%d)", n_pd), PD_TXT_X, BAND_TXT_Y, PT_MAIN, bold = TRUE, col = "white")
    put_text(sprintf("NPH (n=%d)", n_nph), NPH_TXT_X, BAND_TXT_Y, PT_MAIN, bold = TRUE, col = "white")
    for (j in seq_len(N_COL)) {
      put_text(donors[j], col_centre[j] + DONOR_DX, NAMES_TOP, PT_MAIN, ha = 1, rot = 90)
    }
    put_text("Sample", SAMPLE_X, SAMPLE_Y, PT_MAIN)

    # ---- legend: header, vertical ramp, ticks, hatched-box key ----
    put_text("Nuclei", LEG_X, HDR_Y, PT_LEG, bold = TRUE, ha = 0, va = 1)
    i <- 0:119
    t0 <- i / 119
    t1 <- (i + 1) / 119
    rect_mm(LEG_X, RAMP_TOP + t0 * RAMP_H, LEG_X + RAMP_W, RAMP_TOP + t1 * RAMP_H + 0.05,
            ramp_hex((t0 + t1) / 2), edge = NA)
    for (v in c(1, 10, 100, 1000, 10000)) {
      yt <- RAMP_TOP + log10(v + 1) / VMAX * RAMP_H + TICK_DY
      put_text(format(v, big.mark = ",", scientific = FALSE, trim = TRUE), LEG_X + RAMP_W + TICK_GAP,
               yt, PT_LEG, ha = 0)
    }
    rect_mm(LEG_X, BOX_Y0, LEG_X + BOX_W, BOX_Y0 + BOX_H, BELOW_FILL, edge = NA)
    hatch_mm(LEG_X, BOX_Y0, BOX_W, BOX_H)
    put_text("< 20 nuclei", LEG_X + BOX_W + 1.4, BOX_Y0 + BOX_H / 2 + NOTE_DY, PT_LEG, ha = 0)

    popViewport()
  }

  # ---- render ----
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  ragg::agg_png(OUT_PNG, width = W_PX, height = H_PX, units = "px", res = DPI, background = "white")
  draw_board(W_PX / DPI * 25.4, H_PX / DPI * 25.4)
  invisible(dev.off())
  # cairo_pdf pages have whole-point sides: take the next whole point so that the whole
  # canvas fits (the board stays anchored at the top-left corner)
  PDF_W_PT <- ceiling(W_MM / 25.4 * 72)   # 474
  PDF_H_PT <- ceiling(H_MM / 25.4 * 72)   # 405
  cairo_pdf(OUT_PDF, width = PDF_W_PT / 72, height = PDF_H_PT / 72, family = "Arial", bg = "white")
  draw_board(PDF_W_PT / 72 * 25.4, PDF_H_PT / 72 * 25.4)
  invisible(dev.off())
})
