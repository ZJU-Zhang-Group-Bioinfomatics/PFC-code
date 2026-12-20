# Figure S2. Annotation and re-clustering of the microglia with marker-gene expression.
#
# Inputs : data/FigS2/  (result tables of the analysis steps in analysis/)
# Outputs: output/FigS2/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla FigS2.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Microglia UMAP (three re-clustered states) and expression of 28 marker genes
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
  })

  IND <- "data/FigS2"
  R3PD <- file.path(IND, "FigS2_microglia_UMAP_plotdata.csv")

  PAGE_W_PT <- 824.737
  PAGE_H_PT <- 576.804
  POSK <- 1.003467
  U <- function(x) unit(x * POSK, "pt")

  ## ---- fonts ------------------------------------------------------------------
  F_MAIN <- "Arial"
  F_DEJA <- "DejaVu Sans"
  deja_ok <- tryCatch(nchar(systemfonts::match_font(F_DEJA)$path) > 0,
                      error = function(e) FALSE)
  F_A <- if (deja_ok) F_DEJA else F_MAIN

  CELL_W <- 78.47; CELL_H <- 66.53
  COL_PITCH <- 92.585; ROW_PITCH <- 104.39
  BLK1_X0 <- 37.44; BLK1_Y0 <- 36.28   # block 1: cols 1-4, rows 1-5
  BLK2_X0 <- 412.22
  cell_rect <- function(r, c) {
    x0 <- if (c <= 4) BLK1_X0 + (c - 1) * COL_PITCH else BLK2_X0 + (c - 5) * COL_PITCH
    y0 <- BLK1_Y0 + (r - 1) * ROW_PITCH
    c(x0, y0, x0 + CELL_W, y0 + CELL_H)
  }

  DISPLAY_GENES <- c(
    "SLC17A7", "SLC17A6", "SATB2", "GAD1", "P2RY12", "CX3CR1", "CD3E", "CLDN5",
    "GAD2", "SLC32A1", "SLC6A1", "PDGFRA", "VWF", "FLT1", "RGS5", "PDGFRB",
    "VCAN", "CSPG4", "OLIG1", "MBP",
    "MOBP", "MOG", "PLP1", "AQP4",
    "GFAP", "FGFR3", "ALDH1L1", "PTPRC")
  CELL_POS <- rbind(expand.grid(row = 1:2, col = 1:8), expand.grid(row = 3:5, col = 1:4))
  CELL_POS <- CELL_POS[order(CELL_POS$row, CELL_POS$col), ]
  rownames(CELL_POS) <- NULL

  B_RECT <- c(487.10, 269.68, 767.43, 492.72)
  LEADER_HOMEO <- c(594.9, 281.0, 590.3, 348.0)
  LEADER_IL1B  <- c(502.4, 365.9, 513.2, 411.3)
  CBAR <- c(780.68, 73.60, 786.44, 175.80)

  SZ_TITLE <- 12.5
  SZ_LAB   <- 7.0
  SZ_TICK  <- 10.0
  SZ_B_HOME  <- 21.5
  SZ_B_OTHER <- 19.1
  FS_BADGE <- (19.11 * 1.25) / 0.716  # drawn glyph height x1.25 -> Arial size

  spans <- readRDS(file.path(IND, "FigS2_text_spans.Rds"))
  spans$font <- as.character(spans$font); spans$text <- as.character(spans$text)
  # flatten bbox (x0, y0, x1, y1 in PDF top-down pt) into numeric columns
  bbm <- do.call(rbind, lapply(spans$bbox, function(x) as.numeric(x)))
  spans$bx0 <- bbm[, 1]; spans$by0 <- bbm[, 2]; spans$bx1 <- bbm[, 3]; spans$by1 <- bbm[, 4]
  a_titles <- spans[spans$font == "DejaVuSans-BoldOblique", ]
  a_labels <- spans[spans$font == "DejaVuSans" & abs(spans$size - 5) < 0.1, ]
  b_labels <- spans[spans$font == "Arial-BoldMT", ]
  badges   <- spans[spans$font == "ArialMT", ]
  cbar_txt <- spans[spans$font == "DejaVuSans" & abs(spans$size - 8) < 0.1, ]

  ## ---- data -------------------------------------------------------------------
  d <- read.csv(file.path(IND, "expr28_umap.csv"), stringsAsFactors = FALSE)
  umap1 <- d$umap1; umap2 <- d$umap2
  r1 <- range(umap1); r2 <- range(umap2)

  lut <- readRDS(file.path(IND, "FigS2_colourbar_lookup.Rds"))
  lut <- lut[-nrow(lut), ]                 # drop stray final white row
  lut <- rbind(lut, c(1.0, 145, 9, 5))     # bar-top sample
  lut_v <- lut[, 1]
  lutfun <- function(v) {
    v <- pmin(1, pmax(0, v))
    rgb(approx(lut_v, lut[, 2], v)$y, approx(lut_v, lut[, 3], v)$y,
        approx(lut_v, lut[, 4], v)$y, maxColorValue = 255)
  }
  b <- read.csv(R3PD, stringsAsFactors = FALSE)
  celltype_col <- c("Microglia-homeostatic" = "#E69F00",
                "Microglia-C1q-SPP1"   = "#56B4E9",
                "Microglia-IL1B"       = "#009E73")
  tab <- table(b$final)
  br1 <- range(b$umap1); br2 <- range(b$umap2)
  b <- b[order(match(b$final, names(celltype_col))), ]   # IL1B drawn last (on top)

  # so we render at RASTER_DPI=150 and composite RGBA onto white before grid.raster.
  RASTER_DPI <- 300   # match page dpi: no downsampling blur on dots
  DOT_R_PT <- 0.30
  TMPD <- file.path(tempdir(), "cell_rasters")
  dir.create(TMPD, showWarnings = FALSE)

  composite_white <- function(arr) {   # arr: [h, w, 4] in [0,1]
    al <- arr[, , 4]
    out <- array(1, dim = dim(arr)[1:3])
    for (ch in 1:3) out[, , ch] <- arr[, , ch] * al + 1 * (1 - al)
    out
  }
  gene_vmax <- numeric(28)
  for (i in seq_len(28)) {
    g <- DISPLAY_GENES[i]
    v <- d[[paste0("g_", g)]]
    vmax <- max(v)
    gene_vmax[i] <- vmax
    vv <- if (vmax > 0) log1p(v) / log1p(vmax) else rep(0, length(v))
    ord <- order(vv)
    cl <- lutfun(vv[ord])
    px_w <- round(CELL_W / 72 * RASTER_DPI); px_h <- round(CELL_H / 72 * RASTER_DPI)
    rfile <- file.path(TMPD, sprintf("cell_%02d.png", i))
    agg_png(rfile, width = px_w, height = px_h, bg = NA)
    x <- (umap1[ord] - r1[1]) / (r1[2] - r1[1])
    y <- (umap2[ord] - r2[1]) / (r2[2] - r2[1])
    grid.circle(x = unit(x, "npc"), y = unit(y, "npc"), r = unit(DOT_R_PT, "pt"),
                gp = gpar(col = NA, fill = cl))
    invisible(dev.off())
  }

  ## ---- page drawing -----------------------------------------------------------
  draw_page <- function() {
    grid.newpage()
    grid.rect(0, 0, unit(1, "npc"), unit(1, "npc"), gp = gpar(fill = "white", col = NA))

    # A cells
    for (i in seq_len(28)) {
      rr <- cell_rect(CELL_POS$row[i], CELL_POS$col[i])
      pushViewport(viewport(x = U(rr[1]), y = U(PAGE_H_PT - rr[4]),
                            width = U(CELL_W), height = U(CELL_H),
                            just = c(0, 0), clip = "on"))
      grid.raster(composite_white(png::readPNG(file.path(TMPD, sprintf("cell_%02d.png", i)))),
                  x = unit(0.5, "npc"), y = unit(0.5, "npc"),
                  width = unit(1, "npc"), height = unit(1, "npc"),
                  interpolate = FALSE)
      popViewport()
    }

    for (i in seq_len(nrow(a_titles))) {
      cx <- (a_titles$bx0[i] + a_titles$bx1[i]) / 2
      yb <- PAGE_H_PT - a_titles$by1[i]
      grid.text(a_titles$text[i], x = U(cx), y = U(yb),
                hjust = 0.5, vjust = 0,
                gp = gpar(fontfamily = F_A, fontface = 4, fontsize = SZ_TITLE))
    }

    # A class labels (left/top anchored)
    for (i in seq_len(nrow(a_labels))) {
      grid.text(a_labels$text[i], x = U(a_labels$bx0[i]),
                y = U(PAGE_H_PT - a_labels$by0[i]),
                hjust = 0, vjust = 0,
                gp = gpar(fontfamily = F_A, fontsize = SZ_LAB, col = "#444444"))
    }

    # colorbar
    pushViewport(viewport(x = U(CBAR[1]), y = U(PAGE_H_PT - CBAR[4]),
                          width = U(CBAR[3] - CBAR[1]),
                          height = U(CBAR[4] - CBAR[2]),
                          just = c(0, 0), clip = "on"))
    grid.raster(as.raster(matrix(rev(lutfun(seq(0, 1, length.out = 256))), ncol = 1)),
                x = unit(0.5, "npc"), y = unit(0.5, "npc"),
                width = unit(1, "npc"), height = unit(1, "npc"),
                interpolate = FALSE)
    popViewport()
    cbar_ticks <- cbar_txt[cbar_txt$text %in% c("0.0", "0.5", "1.0"), ]
    for (i in seq_len(nrow(cbar_ticks))) {
      yv <- PAGE_H_PT - (cbar_ticks$by0[i] + cbar_ticks$by1[i]) / 2
      grid.lines(x = U(c(CBAR[3], CBAR[3] + 2.2)), y = U(rep(yv, 2)),
                 gp = gpar(col = "black", lwd = 0.6))
      grid.text(cbar_ticks$text[i], x = U(cbar_ticks$bx0[i]), y = U(yv),
                hjust = 0, vjust = 0.5,
                gp = gpar(fontfamily = F_A, fontsize = SZ_TICK))
    }
    cax <- cbar_txt[cbar_txt$text == "Scaled expression", ]
    grid.text("Scaled expression",
              x = U((cax$bx0 + cax$bx1) / 2 + 2.8),
              y = U(PAGE_H_PT - (cax$by0 + cax$by1) / 2),
              rot = -90, hjust = 0.5, vjust = 0.5,
              gp = gpar(fontfamily = F_A, fontsize = SZ_TICK))

    # B_RECT is in top-down pt: umap2 min -> bbox bottom; grid y grows upward -> flip
    bx <- B_RECT[1] + (b$umap1 - br1[1]) / (br1[2] - br1[1]) * (B_RECT[3] - B_RECT[1])
    by_td <- B_RECT[4] - (b$umap2 - br2[1]) / (br2[2] - br2[1]) * (B_RECT[4] - B_RECT[2])
    grid.circle(x = U(bx), y = U(PAGE_H_PT - by_td), r = unit(0.5, "pt"),
                gp = gpar(col = NA, fill = unname(celltype_col[b$final]), alpha = 0.6))

    # leader lines
    grid.lines(x = U(LEADER_HOMEO[c(1, 3)]),
               y = U(PAGE_H_PT - LEADER_HOMEO[c(2, 4)]),
               gp = gpar(col = "#111111", lwd = 0.5))
    grid.lines(x = U(LEADER_IL1B[c(1, 3)]),
               y = U(PAGE_H_PT - LEADER_IL1B[c(2, 4)]),
               gp = gpar(col = "#111111", lwd = 0.5))

    # B labels (Arial bold, left/bottom anchored)
    for (i in seq_len(nrow(b_labels))) {
      fs <- if (b_labels$text[i] == "Microglia-homeostatic") SZ_B_HOME else SZ_B_OTHER
      grid.text(b_labels$text[i], x = U(b_labels$bx0[i]),
                y = U(PAGE_H_PT - b_labels$by1[i]),
                hjust = 0, vjust = 0,
                gp = gpar(fontfamily = F_MAIN, fontface = 2, fontsize = fs))
    }

    # panel badges
    for (i in seq_len(nrow(badges))) {
      grid.text(badges$text[i], x = U(badges$bx0[i]),
                y = U(PAGE_H_PT - badges$by1[i]),
                hjust = 0, vjust = 0,
                gp = gpar(fontfamily = F_MAIN, fontsize = FS_BADGE))
    }
  }

  ## ---- output PNG (300 dpi) + PDF pair ----------------------------------------
  OUTDIR <- "output/FigS2"
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
  PNG300 <- file.path(OUTDIR, "FigS2_microglia_UMAP.png")
  PDF    <- file.path(OUTDIR, "FigS2_microglia_UMAP.pdf")
  agg_png(PNG300, width = round(PAGE_W_PT / 72 * 300), height = round(PAGE_H_PT / 72 * 300),
          units = "px", bg = "white", res = 300)
  draw_page()
  invisible(dev.off())
  cairo_pdf(PDF, width = PAGE_W_PT / 72, height = PAGE_H_PT / 72, onefile = TRUE)
  draw_page()
  invisible(dev.off())

  tab_a <- data.frame(
    display_order = seq_len(28),
    gene = DISPLAY_GENES,
    grid_row = CELL_POS$row,
    grid_col = CELL_POS$col,
    expr_vmax_raw = gene_vmax,
    norm = "log1p(v)/log1p(vmax)",
    dot_radius_pt = DOT_R_PT,
    raster_dpi = RASTER_DPI)
  write.csv(tab_a, file.path("output", "FigS2", "FigS2_expression_grid_values.csv"),
            row.names = FALSE)
  tab_b <- data.frame(
    final = names(tab), n_cells = as.integer(tab),
    point_color_hex = unname(celltype_col[names(tab)]),
    umap_bbox_pt = paste("x", B_RECT[1], "-", B_RECT[3], "y", B_RECT[2], "-",
                         B_RECT[4]),
    point_diameter_pt = 1.0, alpha = 0.6)
  write.csv(tab_b, file.path("output", "FigS2", "FigS2_microglia_recluster_counts.csv"),
            row.names = FALSE)
})
