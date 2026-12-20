# Figure 3. Pathway-level alterations in SST neurons and other cell types (mitochondrial genes excluded).
#
# Inputs : data/Fig3/  (result tables of the analysis steps in analysis/)
# Outputs: output/Fig3/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla Fig3.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: gene-set enrichment results across cell types (dot grid)
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
  })

  PD_CSV <- "data/Fig3/Fig3A_dotgrid_plotdata.csv"
  PAL    <- "data/Fig3/palette_subclass.csv"
  OUT_DIR <- "output/Fig3"
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  STEM <- "Fig3A_pathway_dotgrid"

  W_MM <- 186.142
  H_MM <- 160.414
  DPI  <- 500L
  W_PX <- round(W_MM / 25.4 * DPI)   # 3665
  H_PX <- round(H_MM / 25.4 * DPI)   # 3158

  COL_INK   <- "#1A1A1A"
  COL_MUTED <- "#555D66"
  COL_NS    <- "#8D96A0"
  COL_PD    <- "#BC3C29"
  COL_NPH   <- "#0072B5"
  DB_INK <- c(HALLMARK = "#6A3D9A", KEGG_MEDICUS = "#0E7A52",
              REACTOME = "#99580A", GO_BP = "#2D52A8")
  REF_FILL <- "#CFD5D8"; REF_EDGE <- "#8A929A"
  MINUS <- "\u2212"; GEQ <- "\u2265"

  # NEJM diverging 7-stop (blue = PD lower), clipped at +/-3 (nejm_div_cmap)
  cmap_stops <- c("#0072B5", "#67A7CB", "#CFE1EE", "#FFFFFF", "#EFD3CE", "#D8837A", "#BC3C29")
  cmap_vals  <- c(0, 0.25, 0.45, 0.5, 0.55, 0.75, 1.0)
  rgb_mat <- t(col2rgb(cmap_stops)) / 255
  nes_to_col <- function(v) {
    u <- pmin(pmax((v + 3.0) / 6.0, 0.0), 1.0)
    rr <- approx(cmap_vals, rgb_mat[, 1], xout = u)$y
    gg <- approx(cmap_vals, rgb_mat[, 2], xout = u)$y
    bb <- approx(cmap_vals, rgb_mat[, 3], xout = u)$y
    rgb(rr, gg, bb)
  }

  pd   <- read.csv(PD_CSV, stringsAsFactors = FALSE, check.names = FALSE)
  CELLTYPES <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB",
             "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")
  pd$celltype <- factor(pd$celltype, levels = CELLTYPES)
  pd$row_rank <- as.integer(pd$row_rank)

  pal_df <- read.csv(PAL, stringsAsFactors = FALSE)
  celltype_pal <- setNames(pal_df$hex, pal_df$label)

  COL_CX <- c(83.947, 90.322, 96.672, 103.048, 109.398, 115.748, 122.123,
              128.473, 134.849, 141.199)
  ROW_CY <- c(34.900, 41.300, 47.701, 54.077, 60.503, 66.904, 73.279, 79.705,
              86.081, 92.507, 98.882, 105.283, 111.684, 118.085, 124.511,
              130.912, 137.312, 143.688, 150.114, 156.489)
  TILE_Y0 <- 28.143; TILE_Y1 <- 30.836
  TICK_Y0 <- 30.790; TICK_Y1 <- 31.242
  CELLTYPE_ANCH_X_OFF <- 1.60
  CELLTYPE_ANCH_Y <- 26.05
  LBL <- list(
    list(b = 35.591, x = 38.86, s = "Oxidative Phosphorylation", rank = 1),
    list(b = 41.997, x = 54.38, s = "MYC Targets V1", rank = 2),
    list(b = 48.404, x = 40.74, s = "Mitochondrial Translation", rank = 3),
    list(b = 54.807, x = 45.57, s = "Complex IV Assembly", rank = 4),
    list(b = 61.210, x = 27.02, s = "Proton Transmembrane Transport", rank = 5),
    list(b = 67.616, x = 44.70, s = "Midbrain Development", rank = 6),
    list(b = 74.023, x = 22.86, s = "Regulation of Lysosomal Lumen PH", rank = 7),
    list(b = 80.426, x = 27.48, s = "Intracellular Iron Ion Homeostasis", rank = 8),
    list(b = 85.244, x = 1.32, s = "Regulation of MITF M Dependent Genes Involved", rank = 9),
    list(b = 88.419, x = 5.79, s = "in Lysosome Biogenesis and Autophagy", rank = 9),
    list(b = 93.235, x = 19.86, s = "Cellular Response to Unfolded Protein", rank = 10),
    list(b = 99.638, x = 25.30, s = "PINK1 PRKN Mediated Mitophagy", rank = 11),
    list(b = 104.457, x = 37.44, s = "Regulation of Response to", rank = 12),
    list(b = 107.632, x = 32.16, s = "Endoplasmic Reticulum Stress", rank = 12),
    list(b = 112.447, x = 29.26, s = "Chaperone Mediated Autophagy", rank = 13),
    list(b = 118.854, x = 12.50, s = "Regulation of Synaptic Vesicle Endocytosis", rank = 14),
    list(b = 123.673, x = 6.86, s = "HSP90 Chaperone Cycle for Steroid Hormone", rank = 15),
    list(b = 126.848, x = 6.86, s = "Receptors Shr in the Presence of Ligand", rank = 15),
    list(b = 131.663, x = 24.64, s = "Response to Metal Ion", rank = 16),
    list(b = 138.069, x = 33.48, s = "Response to Oxidative Stress", rank = 17),
    list(b = 144.472, x = 45.97, s = "Complex III Assembly", rank = 18),
    list(b = 150.875, x = 13.52, s = "Detoxification of Reactive Oxygen Species", rank = 19),
    list(b = 155.694, x = 13.77, s = "Variant Mutation Caused Aberrant ABETA", rank = 20),
    list(b = 158.869, x = 29.16, s = "to Anterograde Axonal Transport", rank = 20)
  )
  LEG <- list(
    x_title   = 147.884, b_title   = 41.594,   # NES (gsea) bold
    x_pdhigh  = 147.884, b_pdhigh  = 46.449,   # PD higher bold red
    cb_x0 = 147.884, cb_x1 = 151.284, cb_y0 = 48.362, cb_y1 = 69.393,
    tick_len = 1.0,
    b_tick_p3 = 49.059, b_tick_0 = 59.558, b_tick_m3 = 70.057, x_tick = 152.437,
    x_pdlow   = 147.887, b_pdlow   = 72.650,   # PD lower bold blue
    x_sztitle = 147.887, b_sztitle = 81.594,   # -log10(padj): bold
    rcx = 150.650,
    rcy = c(85.319, 89.992, 95.301, 102.032),
    rlab = c("5e-2", "1e-3", "1e-5", "2.9e-11"),
    rblr = c(85.977, 90.673, 95.959, 102.729), x_rlab = 154.189,
    nsx = 150.194, nsy = 108.192, nsr = 0.41,
    x_ns = 154.189, b_ns = 108.744,
    dash_x0 = 149.168, dash_x1 = 151.251, dash_y = 112.592,
    x_nt = 154.189, b_nt = 113.143,
    x_dbt = 147.884, b_dbt = 119.825,
    dbx = 147.880, dbsq = 2.20,
    dblab_x = 151.184
  )
  DBKEY <- list(
    list(key = "HALLMARK",     disp = "HALLMARK", sqy = 123.366, b = 125.428),
    list(key = "REACTOME",     disp = "REACTOME", sqy = 128.802, b = 130.848),
    list(key = "GO_BP",        disp = "GO BP",    sqy = 134.186, b = 136.269),
    list(key = "KEGG_MEDICUS", disp = "KEGG",     sqy = 139.622, b = 141.689)
  )

  rmax_draw <- 63.6 / 10 / 2 * 0.85   # 2.703 mm
  nlp_ref <- 10.544266606
  nlp_of <- function(p) pmax(-log10(pmax(p, 1e-300)), 0)
  ref_p  <- c(5e-2, 1e-3, 1e-5, 2.9e-11)
  ref_r  <- rmax_draw * sqrt(nlp_of(ref_p) / nlp_ref)

  # ---- helpers ----
  mmx <- function(v) unit(v, "mm")
  LW <- function(pt) pt * 96 / 72

  draw_figure <- function() {
    grid.newpage()
    grid.rect(x = unit(0, "npc"), y = unit(0, "npc"), width = unit(1, "npc"),
              height = unit(1, "npc"), gp = gpar(fill = "white", col = NA))

    for (i in seq_along(CELLTYPES)) {
      grid.rect(x = mmx(COL_CX[i] - 3.18), y = mmx(H_MM - TILE_Y1),
                width = mmx(6.36), height = mmx(TILE_Y1 - TILE_Y0),
                just = c("left", "bottom"),
                gp = gpar(fill = celltype_pal[[CELLTYPES[i]]], col = NA))
      grid.lines(x = mmx(c(COL_CX[i], COL_CX[i])),
                 y = mmx(c(H_MM - TICK_Y1, H_MM - TICK_Y0)),
                 gp = gpar(col = COL_MUTED, lwd = LW(0.60), lineend = "butt"))
    }

    for (i in seq_along(CELLTYPES)) {
      ax <- COL_CX[i] - CELLTYPE_ANCH_X_OFF
      ay <- H_MM - CELLTYPE_ANCH_Y
      grid.text(CELLTYPES[i], x = mmx(ax), y = mmx(ay),
                just = c("left", "bottom"), rot = 45,
                gp = gpar(fontfamily = "Arial", fontsize = 10, col = COL_INK))
    }

    db_of_rank <- setNames(pd$database[!duplicated(pd$row_rank)], pd$row_rank[!duplicated(pd$row_rank)])
    for (l in LBL) {
      dbk <- db_of_rank[[as.character(l$rank)]]
      grid.text(l$s, x = mmx(l$x), y = mmx(H_MM - l$b),
                just = c("left", "bottom"),
                gp = gpar(fontfamily = "Arial", fontsize = 10, col = DB_INK[[dbk]]))
    }

    for (i in seq_len(nrow(pd))) {
      ri <- as.integer(pd$row_rank[i]); ci <- which(CELLTYPES == as.character(pd$celltype[i]))
      cx <- COL_CX[ci]; cy <- ROW_CY[ri]
      st <- pd$status[i]
      if (st == "nt") {
        half <- 1.0175
        grid.lines(x = mmx(c(cx - half, cx + half)),
                   y = mmx(c(H_MM - cy, H_MM - cy)),
                   gp = gpar(col = COL_NS, lwd = LW(1.0), lineend = "round"))
      } else {
        d <- as.numeric(pd$dot_diameter_mm[i])
        r_mm <- d / 2
        if (st == "ns") {
          grid.circle(x = mmx(cx), y = mmx(H_MM - cy), r = mmx(r_mm),
                      gp = gpar(fill = NA, col = COL_NS, lwd = LW(0.55)))
        } else {
          grid.circle(x = mmx(cx), y = mmx(H_MM - cy), r = mmx(r_mm),
                      gp = gpar(fill = nes_to_col(as.numeric(pd$value[i])),
                                col = COL_INK, lwd = LW(0.3)))
        }
      }
    }

    # 5. legend column
    grid.text("NES (gsea)", x = mmx(LEG$x_title), y = mmx(H_MM - LEG$b_title),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold", col = COL_INK))
    grid.text("PD higher", x = mmx(LEG$x_pdhigh), y = mmx(H_MM - LEG$b_pdhigh),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold", col = COL_PD))

    # colorbar (raster, top = +3 red -> bottom = -3 blue)
    nstep <- 256
    cb_cols <- nes_to_col(seq(3, -3, length.out = nstep))  # top first
    grid.raster(image = as.raster(matrix(cb_cols, ncol = 1)),
                x = mmx(LEG$cb_x0), y = mmx(H_MM - LEG$cb_y1),
                width = mmx(LEG$cb_x1 - LEG$cb_x0), height = mmx(LEG$cb_y1 - LEG$cb_y0),
                just = c("left", "bottom"), interpolate = TRUE)
    grid.rect(x = mmx(LEG$cb_x0), y = mmx(H_MM - LEG$cb_y1),
              width = mmx(LEG$cb_x1 - LEG$cb_x0), height = mmx(LEG$cb_y1 - LEG$cb_y0),
              just = c("left", "bottom"),
              gp = gpar(fill = NA, col = "#666666", lwd = LW(0.55)))
    # tick marks at bar top/middle/bottom
    cb_mid <- (LEG$cb_y0 + LEG$cb_y1) / 2
    for (ty in c(LEG$cb_y0, cb_mid, LEG$cb_y1)) {
      grid.lines(x = mmx(c(LEG$cb_x1, LEG$cb_x1 + LEG$tick_len)),
                 y = mmx(c(H_MM - ty, H_MM - ty)),
                 gp = gpar(col = COL_INK, lwd = LW(0.55), lineend = "butt"))
    }
    grid.text(paste0("+3"), x = mmx(LEG$x_tick), y = mmx(H_MM - LEG$b_tick_p3),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_INK))
    grid.text("0", x = mmx(LEG$x_tick), y = mmx(H_MM - LEG$b_tick_0),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_INK))
    grid.text(paste0(MINUS, "3"), x = mmx(LEG$x_tick), y = mmx(H_MM - LEG$b_tick_m3),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_INK))
    grid.text("PD lower", x = mmx(LEG$x_pdlow), y = mmx(H_MM - LEG$b_pdlow),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold", col = COL_NPH))

    grid.text(paste0(MINUS, "log10(padj):"), x = mmx(LEG$x_sztitle), y = mmx(H_MM - LEG$b_sztitle),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold", col = COL_INK))

    for (j in seq_along(ref_r)) {
      grid.circle(x = mmx(LEG$rcx), y = mmx(H_MM - LEG$rcy[j]), r = mmx(ref_r[j]),
                  gp = gpar(fill = REF_FILL, col = REF_EDGE, lwd = LW(0.16)))
      grid.text(LEG$rlab[j], x = mmx(LEG$x_rlab), y = mmx(H_MM - LEG$rblr[j]),
                just = c("left", "bottom"),
                gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_INK))
    }
    # ns icon + note
    grid.circle(x = mmx(LEG$nsx), y = mmx(H_MM - LEG$nsy), r = mmx(LEG$nsr),
                gp = gpar(fill = NA, col = COL_NS, lwd = LW(0.55)))
    grid.text(paste0("n.s. (padj ", GEQ, " 0.05)"), x = mmx(LEG$x_ns), y = mmx(H_MM - LEG$b_ns),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_MUTED))
    # not tested dash + note
    grid.lines(x = mmx(c(LEG$dash_x0, LEG$dash_x1)), y = mmx(c(H_MM - LEG$dash_y, H_MM - LEG$dash_y)),
               gp = gpar(col = COL_NS, lwd = LW(1.0), lineend = "round"))
    grid.text("not tested", x = mmx(LEG$x_nt), y = mmx(H_MM - LEG$b_nt),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, col = COL_MUTED))

    # DB key (vertical, in legend column)
    grid.text("Row label color (database):", x = mmx(LEG$x_dbt), y = mmx(H_MM - LEG$b_dbt),
              just = c("left", "bottom"),
              gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold", col = COL_INK))
    for (k in DBKEY) {
      grid.rect(x = mmx(LEG$dbx), y = mmx(H_MM - k$sqy - LEG$dbsq),
                width = mmx(LEG$dbsq), height = mmx(LEG$dbsq),
                just = c("left", "bottom"),
                gp = gpar(fill = DB_INK[[k$key]], col = NA))
      grid.text(k$disp, x = mmx(LEG$dblab_x), y = mmx(H_MM - k$b),
                just = c("left", "bottom"),
                gp = gpar(fontfamily = "Arial", fontsize = 8, fontface = "bold",
                          col = DB_INK[[k$key]]))
    }
  }

  # ---- render PNG (ragg) + PDF (cairo) ----
  png_path <- file.path(OUT_DIR, paste0(STEM, ".png"))
  pdf_path <- file.path(OUT_DIR, paste0(STEM, ".pdf"))

  ragg::agg_png(png_path, width = W_PX, height = H_PX, units = "px",
                background = "white", res = DPI)
  draw_figure()
  invisible(dev.off())

  cairo_pdf(pdf_path, width = W_MM / 25.4, height = H_MM / 25.4, bg = "white")
  draw_figure()
  invisible(dev.off())

  # ---- result table: plotted values per cell ----
  tab <- pd
  tab$celltype <- as.character(tab$celltype)
  tab$fill_hex_drawn <- NA_character_
  idx <- tab$status %in% c("sig", "ns") & !is.na(as.numeric(tab$value))
  tab$fill_hex_drawn[idx] <- nes_to_col(as.numeric(tab$value[idx]))
  tab$dot_radius_mm_drawn <- ifelse(tab$status %in% c("sig", "ns"),
                                    as.numeric(tab$dot_diameter_mm) / 2, NA_real_)
  write.csv(tab, "output/Fig3/Fig3A_dotgrid_values.csv", row.names = FALSE, na = "")
})

## Panel B: pathway-score contrasts across cell types (heatmap)
local({
  set.seed(20261206)
  suppressPackageStartupMessages(library(grid))

  PD_CSV <- "data/Fig3/Fig3B_heatmap_plotdata.csv"
  PAL_CSV <- "data/Fig3/palette_subclass.csv"
  GRAD_CSV <- "data/Fig3/Fig3B_colour_ramp.csv"
  OUT_PNG <- "output/Fig3/Fig3B_specificity_heatmap.png"
  OUT_PDF <- "output/Fig3/Fig3B_specificity_heatmap.pdf"

  W <- 177.944; H <- 171.434                 # canvas mm (PDF mediabox)
  MX0 <- 81.36; MTOP <- 29.336               # matrix top-left (mm, top-left origin)
  COLW <- 5.0; ROWH <- 7.0                   # cell size
  BAND_Y0 <- 26.636; BAND_H <- 2.7           # subclass colour band
  CELLTYPE_ANCH_Y <- 26.136                      # band top - 0.5
  CELLTYPE_DX <- -0.8                            # anchor x offset from column centre
  ROW_RIGHT <- 79.75                         # row-label right edge
  FS_ROW <- 10.0; FS_CELLTYPE <- 10.0; FS_LEG <- 8.0
  L2_PITCH <- 3.17                           # 2-line row-label line pitch (mm)
  BAR_X0 <- 140.03; BAR_Y0 <- 40.69; BAR_W <- 6.5; BAR_H <- 28.8
  TICK_LAB_X <- 147.71                       # = bar right + 1.3
  TITLE_Y <- 37.39                           # scale-title anchor y (= strip top - 3.3)
  SW_X0 <- 140.03; SW_W <- 3.4
  SW_Y0 <- c(72.90, 77.32, 81.74)            # padj / n.s. / effect>=0 swatch top y
  SW_TXT_X <- SW_X0 + SW_W + 1.4
  DOTLEG_X <- 136.36
  DOT_TITLE_Y <- 95.84                       # line-1 anchor y
  DOT_TITLE_PITCH <- 3.36
  DOT_C <- c(x = 137.462, y = 102.608)       # legend dot centre
  DOT_TXT_X <- DOT_C[["x"]] + 1.1 + 1.4
  DB_X0 <- 136.70
  DB_TITLE_Y <- 115.25
  DB_SW_Y0 <- c(119.23, 124.66, 130.05, 135.48)
  DB_TXT_X <- DB_X0 + 2.2 + 1.4

  COL_INK <- "#1A1A1A"; COL_FRAME <- "#666666"
  DB_INK <- c(HALLMARK = "#6A3D9A", REACTOME = "#99580A",
              GO_BP = "#2D52A8", KEGG_MEDICUS = "#0E7A52")
  DB_DISP <- c(HALLMARK = "HALLMARK", REACTOME = "REACTOME",
               GO_BP = "GO BP", KEGG_MEDICUS = "KEGG")
  DOT_COL <- "#D95F02"; SW_POS_EDGE <- "#9AA3AA"
  CELLTYPE_10 <- c("Oligos-MOL", "Astrocytes", "SST", "L2/3-CUX2", "L3-5-RORB",
               "OPCs", "PV", "Microglia-homeostatic", "ID2", "VIP")
  BOLD_ROWS <- c("REACTOME.REACTOME_MITOCHONDRIAL_TRANSLATION",
                 "REACTOME.REACTOME_COMPLEX_IV_ASSEMBLY",
                 "GO_BP.GOBP_PROTON_TRANSMEMBRANE_TRANSPORT")
  MINUS <- "\u2212"; GEQ <- "\u2265"
  TICK_LAB <- c("0", paste0(MINUS, c("0.1", "0.2", "0.3", "0.4", "0.5", "0.7")))

  pd <- read.csv(PD_CSV, colClasses = "character")
  pd$row_index <- as.integer(pd$row_index); pd$celltype_cidx <- as.integer(pd$celltype_cidx)
  pd$fill_hex <- pd$fill_color
  pd$bold <- pd$pathway_id %in% BOLD_ROWS
  pd <- pd[order(pd$celltype_cidx, pd$row_index), ]

  pal <- read.csv(PAL_CSV, colClasses = "character")
  palv <- setNames(pal$hex, pal$label)

  grad <- read.csv(GRAD_CSV, colClasses = "character")
  grad <- grad[grad$type == "gradient_slice", ]
  grad_k <- as.integer(sub("^grad_slice:slash:", "", grad$id))
  grad <- grad[order(grad_k), ]
  GRAD_HEX <- grad$hex

  ## row-label text lines (two lines per long label)
  LAB1 <- c("Oxidative Phosphorylation", "MYC Targets V1", "Mitochondrial Translation",
            "Complex IV Assembly", "Proton Transmembrane Transport", "Midbrain Development",
            "Regulation of Lysosomal Lumen PH", "Intracellular Iron Ion Homeostasis",
            "Regulation of MITF M Dependent Genes Involved",
            "Cellular Response to Unfolded Protein", "PINK1 PRKN Mediated Mitophagy",
            "Regulation of Response to", "Chaperone Mediated Autophagy",
            "Regulation of Synaptic Vesicle Endocytosis",
            "HSP90 Chaperone Cycle for Steroid Hormone", "Response to Metal Ion",
            "Response to Oxidative Stress", "Complex III Assembly",
            "Detoxification of Reactive Oxygen Species",
            "Variant Mutation Caused Aberrant ABETA")
  LAB2 <- c("", "", "", "", "", "", "", "",
            "in Lysosome Biogenesis and Autophagy", "", "", "Endoplasmic Reticulum Stress",
            "", "", "Receptors Shr in the Presence of Ligand", "", "", "", "",
            "to Anterograde Axonal Transport")

  ## ---------------- device helpers ----------------
  draw <- function() {
    grid.newpage()
    vp <- viewport(width = unit(W, "mm"), height = unit(H, "mm"),
                   xscale = c(0, W), yscale = c(H, 0))
    pushViewport(vp)
    # y flip helper: top-left mm -> native y
    yt <- function(y) H - y

    txt <- function(s, x, y, just, size, col = COL_INK, bold = FALSE, rot = 0) {
      grid.text(s, x = unit(x, "mm"), y = unit(yt(y), "mm"), just = just, rot = rot,
                gp = gpar(fontfamily = "Arial", fontsize = size, col = col,
                          fontface = if (bold) "bold" else "plain"))
    }
    rectf <- function(x, y, w, h, fill, col = NA, lwd = 1) {
      grid.rect(x = unit(x, "mm"), y = unit(yt(y + h), "mm"),
                width = unit(w, "mm"), height = unit(h, "mm"),
                gp = gpar(fill = fill, col = col, lwd = lwd))
    }

    # white background
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))

    for (r in seq_len(nrow(pd))) {
      ci <- pd$celltype_cidx[r]; ri <- pd$row_index[r]
      rectf(MX0 + ci * COLW, MTOP + ri * ROWH, COLW, ROWH, pd$fill_hex[r])
    }

    for (k in seq_along(CELLTYPE_10)) {
      rectf(MX0 + (k - 1) * COLW, BAND_Y0, COLW, BAND_H, palv[[CELLTYPE_10[k]]])
    }

    ## 3. S3 below-dots (6, cell centres) + legend dot -- display markers from plotdata
    dotr <- pd[pd$s3_sig %in% "True" & pd$s3_dot_direction %in% "below", ]
    for (r in seq_len(nrow(dotr))) {
      cx <- MX0 + dotr$celltype_cidx[r] * COLW + COLW / 2
      cy <- MTOP + dotr$row_index[r] * ROWH + ROWH / 2
      grid.circle(x = unit(cx, "mm"), y = unit(yt(cy), "mm"), r = unit(1.1, "mm"),
                  gp = gpar(fill = DOT_COL, col = "#FFFFFF", lwd = 0.4))
    }

    ## 4. matrix frame
    rectf(MX0, MTOP, 10 * COLW, 20 * ROWH, NA, COL_FRAME, lwd = 0.3)

    for (k in seq_along(CELLTYPE_10)) {
      xc <- MX0 + (k - 0.5) * COLW
      txt(CELLTYPE_10[k], xc + CELLTYPE_DX, CELLTYPE_ANCH_Y, c("left", "bottom"),
          FS_CELLTYPE, COL_INK, FALSE, rot = 45)
    }

    ## 6. row labels (right-aligned, DB colour, bold rows, 2-line pitch)
    for (i in seq_len(20)) {
      rids <- unique(pd$pathway_id[pd$row_index == i - 1])
      db <- sub("\\..*$", "", rids)
      cy <- MTOP + (i - 0.5) * ROWH
      colr <- DB_INK[[db]]
      boldrow <- (LAB1[i] %in% c("Mitochondrial Translation", "Complex IV Assembly",
                                 "Proton Transmembrane Transport"))
      if (nzchar(LAB2[i])) {
        txt(LAB1[i], ROW_RIGHT, cy - L2_PITCH / 2, c("right", "center"),
            FS_ROW, colr, boldrow)
        txt(LAB2[i], ROW_RIGHT, cy + L2_PITCH / 2, c("right", "center"),
            FS_ROW, colr, boldrow)
      } else {
        txt(LAB1[i], ROW_RIGHT, cy, c("right", "center"), FS_ROW, colr, boldrow)
      }
    }

    ## 7. gradient legend strip (60 slices) + frame-less edges
    sh <- BAR_H / 60
    for (k in seq_len(60)) {
      rectf(BAR_X0, BAR_Y0 + (k - 1) * sh, BAR_W, sh, GRAD_HEX[k])
    }
    ## 8. tick marks + labels
    for (k in 1:7) {
      ty <- BAR_Y0 + (k - 1) * (BAR_H / 6)
      rectf(BAR_X0 + BAR_W, ty - 0.075, 0.8, 0.15, COL_INK)
      txt(TICK_LAB[k], TICK_LAB_X, ty, c("left", "center"), FS_LEG, COL_INK, FALSE)
    }
    ## 9. scale title
    txt("lmer effect (PD \u2212 NPH)", BAR_X0, TITLE_Y, c("left", "center"),
        FS_LEG, COL_INK, TRUE)

    ## 10. status legend (3 rows; no 'not tested' row)
    sw_fill <- c("#39568C", "#C4CCDC", "#FFFFFF")
    sw_txt  <- c("padj < 0.05", "n.s.", paste0("effect ", GEQ, " 0"))
    for (k in 1:3) {
      ec <- if (k == 3) SW_POS_EDGE else NA
      rectf(SW_X0, SW_Y0[k], SW_W, SW_W, sw_fill[k], ec, 0.3)
      txt(sw_txt[k], SW_TXT_X, SW_Y0[k] + SW_W / 2, c("left", "center"),
          FS_LEG, COL_INK, FALSE)
    }

    ## 11. dot legend
    txt("donor-level permutation", DOTLEG_X, DOT_TITLE_Y, c("left", "center"),
        FS_LEG, COL_INK, TRUE)
    txt("padj < 0.05", DOTLEG_X, DOT_TITLE_Y + DOT_TITLE_PITCH, c("left", "center"),
        FS_LEG, COL_INK, TRUE)
    grid.circle(x = unit(DOT_C[["x"]], "mm"), y = unit(yt(DOT_C[["y"]]), "mm"),
                r = unit(1.1, "mm"),
                gp = gpar(fill = DOT_COL, col = "#FFFFFF", lwd = 0.4))
    txt("below than other-subclass", DOT_TXT_X, DOT_C[["y"]], c("left", "center"),
        FS_LEG, COL_INK, FALSE)

    ## 12. db key
    txt("Row label color (database):", DB_X0, DB_TITLE_Y, c("left", "center"),
        FS_LEG, COL_INK, TRUE)
    dbs <- c("HALLMARK", "REACTOME", "GO_BP", "KEGG_MEDICUS")
    for (k in seq_along(dbs)) {
      rectf(DB_X0, DB_SW_Y0[k], 2.2, 2.2, DB_INK[[dbs[k]]])
      txt(DB_DISP[[dbs[k]]], DB_TXT_X, DB_SW_Y0[k] + 1.1, c("left", "center"),
          FS_LEG, DB_INK[[dbs[k]]], TRUE)
    }
    popViewport()
  }

  w_in <- W / 25.4; h_in <- H / 25.4
  png(OUT_PNG, width = w_in, height = h_in, units = "in", res = 300,
      type = "cairo", family = "Arial", bg = "white")
  draw()
  dev.off()
  cairo_pdf(OUT_PDF, width = w_in, height = h_in, family = "Arial")
  draw()
  dev.off()

  # ---- result table: plotted values per cell ----
  tab <- pd[, c("celltype_cidx", "row_index", "celltype", "pathway_id", "pathway_label",
                "database", "fill_status", "fill_color", "s3_sig", "s3_dot_direction")]
  tab$label1_drawn <- LAB1[tab$row_index + 1]
  tab$label2_drawn <- LAB2[tab$row_index + 1]
  tab$bold_drawn <- tab$label1_drawn %in% c("Mitochondrial Translation",
                                            "Complex IV Assembly",
                                            "Proton Transmembrane Transport")
  tab$s3_dot_drawn <- tab$s3_sig %in% "True" & tab$s3_dot_direction %in% "below"
  write.csv(tab, "output/Fig3/Fig3B_heatmap_values.csv", row.names = FALSE, na = "")
})

## Panel C: leading-edge gene network and GSEA running-enrichment curves in SST neurons
local({
  set.seed(20261206)

  suppressPackageStartupMessages({
    library(grid)
    library(jsonlite)
    library(png)
  })

  STEM <- "Fig3C_leading_edge_GSEA"

  # the layout table stores nested lists in columns (as data frames); rebuild the
  # nested list structure here (an absent member becomes NULL).
  renest_value <- function(v) {
    if (is.null(v)) return(NULL)
    if (is.data.frame(v)) return(restore_nested_list(v))
    if (is.list(v)) {
      out <- vector("list", length(v))
      names(out) <- names(v)
      for (k in seq_along(v)) out[k] <- list(renest_value(v[[k]]))
      return(out)
    }
    if (is.matrix(v)) {
      out <- vector("list", nrow(v))
      for (i in seq_len(nrow(v))) {
        r <- v[i, ]
        out[[i]] <- if (anyNA(r)) NULL else as.list(r)
      }
      return(out)
    }
    if (is.atomic(v)) {
      if (length(v) == 1L) {
        if (is.na(v)) return(NULL)
        return(v)
      }
      return(if (anyNA(v)) NULL else as.list(v))
    }
    stop("restore_nested_list: unsupported node class ", class(v)[1])
  }

  restore_nested_list <- function(x) {
    if (is.data.frame(x)) {
      cn_all <- names(x)
      out <- vector("list", nrow(x))
      for (i in seq_len(nrow(x))) {
        obj <- vector("list", length(cn_all))
        names(obj) <- cn_all
        for (k in seq_along(cn_all)) {
          col <- x[[cn_all[k]]]
          v <- if (is.matrix(col)) col[i, , drop = TRUE] else col[[i]]
          obj[k] <- list(renest_value(v))
        }
        out[[i]] <- obj
      }
      return(out)
    }
    if (is.list(x)) {
      out <- vector("list", length(x))
      names(out) <- names(x)
      for (k in seq_along(x)) out[k] <- list(renest_value(x[[k]]))
      return(out)
    }
    renest_value(x)
  }

  inp <- restore_nested_list(readRDS("data/Fig3/Fig3C_plot_coordinates.Rds"))
  WPT <- as.numeric(inp$page$w_pt)
  HPT <- as.numeric(inp$page$h_pt)

  num <- function(v) as.numeric(unlist(v))
  for (i in seq_along(inp$drawings)) {
    d <- inp$drawings[[i]]
    d$rect <- num(d$rect)
    d$width <- if (is.null(d$width)) NULL else num(d$width)
    for (j in seq_along(d$items)) {
      it <- d$items[[j]]
      if (it$k == "l") { it$p0 <- num(it$p0); it$p1 <- num(it$p1) }
      else if (it$k == "c") { it$p <- matrix(num(it$p), ncol = 2, byrow = TRUE) }
      else if (it$k == "re") { it$rect <- num(it$rect) }
      d$items[[j]] <- it
    }
    inp$drawings[[i]] <- d
  }
  for (i in seq_along(inp$text)) {
    t <- inp$text[[i]]
    t$origin <- num(t$origin); t$bbox <- num(t$bbox); t$dir <- num(t$dir)
    inp$text[[i]] <- t
  }
  inp$images[[1]]$rect <- num(inp$images[[1]]$rect)

  # ---------------------------------------------------------------- helpers
  hex6 <- function(s) paste0("#", s)

  bez_pts <- function(p, n = 24) {
    t <- seq(0, 1, length.out = n)
    mt <- 1 - t
    x <- mt^3 * p[1, 1] + 3 * mt^2 * t * p[2, 1] + 3 * mt * t^2 * p[3, 1] + t^3 * p[4, 1]
    y <- mt^3 * p[1, 2] + 3 * mt^2 * t * p[2, 2] + 3 * mt * t^2 * p[3, 2] + t^3 * p[4, 2]
    cbind(x, y)
  }

  # Build subpaths (list of point matrices) from an item list.
  build_subpaths <- function(items) {
    subs <- list()
    curx <- numeric(0)
    cury <- numeric(0)
    opened <- FALSE
    flush <- function() {
      if (opened && length(curx) >= 2) subs[[length(subs) + 1]] <<- cbind(curx, cury)
      curx <<- numeric(0)
      cury <<- numeric(0)
      opened <<- FALSE
    }
    for (it in items) {
      k <- it$k
      if (k == "l") {
        if (!opened) { curx <- c(curx, it$p0[1]); cury <- c(cury, it$p0[2]); opened <- TRUE }
        curx <- c(curx, it$p1[1]); cury <- c(cury, it$p1[2])
      } else if (k == "c") {
        m <- it$p
        if (!opened) {
          opened <- TRUE
        } else {
          curx <- curx[-length(curx)]; cury <- cury[-length(cury)]
        }
        pts <- bez_pts(m)
        curx <- c(curx, pts[, 1]); cury <- c(cury, pts[, 2])
      } else if (k == "re") {
        flush()
        r <- it$rect
        subs[[length(subs) + 1]] <- cbind(r[c(1, 3, 3, 1, 1)], r[c(2, 2, 4, 4, 2)])
      }
    }
    flush()
    subs
  }

  is_circle_drawing <- function(d) {
    it <- d$items
    if (length(it) != 4) return(FALSE)
    if (any(vapply(it, function(x) x$k != "c", logical(1)))) return(FALSE)
    r <- d$rect
    abs((r[3] - r[1]) - (r[4] - r[2])) < 0.35
  }

  parse_dash <- function(s) {
    if (is.null(s) || !is.character(s)) return(NULL)
    nums <- as.numeric(strsplit(gsub("[^0-9.eE+-]+", " ", s), "\\s+")[[1]])
    nums <- nums[!is.na(nums)]
    if (length(nums) >= 2) nums[1:2] else NULL
  }

  FACE <- c(ArialMT = 1, `Arial-BoldMT` = 2, `Arial-ItalicMT` = 3, `Arial-BoldItalicMT` = 4)

  # ---------------------------------------------------------------- drawing
  draw_figure <- function() {
    grid.newpage()
    grid.rect(0, 0, 1, 1, gp = gpar(fill = "white", col = NA))
    pushViewport(viewport(x = 0.5, y = 0.5, width = unit(WPT, "pt"), height = unit(HPT, "pt"),
                          xscale = c(0, WPT), yscale = c(HPT, 0),
                          clip = "on", name = "fig"))

    cb_drawn <- FALSE
    draw_cbar <- function() {
      if (cb_drawn || !length(inp$images)) return()
      im <- readPNG(file.path("data", "Fig3", inp$images[[1]]$png))
      r <- as.numeric(unlist(inp$images[[1]]$rect))
      grid.raster(im, x = unit((r[1] + r[3]) / 2, "native"), y = unit((r[2] + r[4]) / 2, "native"),
                  width = unit(r[3] - r[1], "native"), height = unit(r[4] - r[2], "native"),
                  interpolate = TRUE)
      cb_drawn <<- TRUE
    }

    for (i in seq_along(inp$drawings)) {
      d <- inp$drawings[[i]]
      if (!isTRUE(cb_drawn) && d$type == "s" && !is.null(d$stroke) && d$stroke == "000000"
          && !is.null(d$width) && abs(d$width - 0.6) < 0.02) {
        draw_cbar()   # colorbar gradient goes under its black outline
      }
      st <- if (is.null(d$stroke)) NA else hex6(d$stroke)
      fi <- if (is.null(d$fill)) NA else hex6(d$fill)
      lwd <- if (is.null(d$width)) 1 else d$width
      dash <- parse_dash(d$dash)
      lty <- if (is.null(dash)) "solid" else c(dash[1] / lwd, dash[2] / lwd)

      if (is_circle_drawing(d)) {
        r <- d$rect
        cx <- (r[1] + r[3]) / 2; cy <- (r[2] + r[4]) / 2
        rad <- (r[3] - r[1]) / 2
        if (d$type %in% c("f", "fs"))
          grid.circle(unit(cx, "native"), unit(cy, "native"), r = unit(rad, "native"),
                      gp = gpar(fill = fi, col = if (d$type == "fs") st else NA,
                                lwd = if (d$type == "fs") lwd else 1, lty = lty, alpha = d$alpha))
        else
          grid.circle(unit(cx, "native"), unit(cy, "native"), r = unit(rad, "native"),
                      gp = gpar(fill = NA, col = st, lwd = lwd, lty = lty, alpha = d$alpha))
        next
      }

      subs <- build_subpaths(d$items)
      if (!length(subs)) next

      if (d$type %in% c("f", "fs")) {
        for (s in subs) {
          grid.polygon(unit(s[, 1], "native"), unit(s[, 2], "native"),
                       gp = gpar(fill = fi, col = if (d$type == "fs") st else NA,
                                 lwd = if (d$type == "fs") lwd else 1, lty = lty, alpha = d$alpha))
        }
      }
      if (d$type %in% c("s", "fs")) {
        for (s in subs) {
          grid.polyline(unit(s[, 1], "native"), unit(s[, 2], "native"),
                        gp = gpar(fill = NA, col = st, lwd = lwd, lty = lty,
                                  lineend = "butt", linejoin = "round", alpha = d$alpha))
        }
      }
    }
    draw_cbar()  # safety net

    # ---- texts (painted after all patches, on top of all patches) ----
    rot_sign <- -1  # flipped-y viewport: +90 CCW visual == rot_sign*90 here (empirical)
    for (t in inp$text) {
      t$origin <- as.numeric(unlist(t$origin))
      t$bbox <- as.numeric(unlist(t$bbox))
      t$dir <- as.numeric(unlist(t$dir))
      face <- FACE[[t$font]]; if (is.na(face)) face <- 1
      vertical <- (t$dir[1] == 0)
      if (vertical) {
        bx <- (t$bbox[1] + t$bbox[3]) / 2; by <- (t$bbox[2] + t$bbox[4]) / 2
        grid.text(t$text, x = unit(bx, "native"), y = unit(by, "native"),
                  gp = gpar(fontsize = unit(t$size, "pt"), fontfamily = "Arial",
                            fontface = face, col = hex6(t$color)),
                  just = "center", rot = rot_sign * 90)
      } else {
        # grid has no "baseline" justification: align bbox bottom (baseline - descent)
        y_base <- t$origin[2] - 0.212 * t$size   # Arial descent/em
        grid.text(t$text, x = unit(t$origin[1], "native"), y = unit(y_base, "native"),
                  gp = gpar(fontsize = unit(t$size, "pt"), fontfamily = "Arial",
                            fontface = face, col = hex6(t$color)),
                  just = c("left", "bottom"))
      }
    }
    popViewport()
  }

  # ---------------------------------------------------------------- devices
  OUT_DIR <- "output/Fig3"
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

  png_w <- 4963L
  png_h <- 2673L
  agg_png <- getExportedValue("ragg", "agg_png")
  p500 <- file.path(OUT_DIR, paste0(STEM, ".png"))
  agg_png(p500, width = png_w, height = png_h, units = "px", res = 500, background = "white")
  draw_figure()
  invisible(dev.off())

  p300 <- file.path(OUT_DIR, paste0(STEM, "_300dpi.png"))
  agg_png(p300, width = round(WPT / 72 * 300), height = round(HPT / 72 * 300),
          units = "px", res = 300, background = "white")
  draw_figure()
  invisible(dev.off())

  ppdf <- file.path(OUT_DIR, paste0(STEM, ".pdf"))
  grDevices::cairo_pdf(ppdf, width = WPT / 72, height = HPT / 72, family = "Arial")
  draw_figure()
  invisible(dev.off())

})

## Panel D: expression of the leading-edge genes per donor in three neuronal subtypes
local({
  SEED <- 20261206
  set.seed(SEED)

  OUTDIR <- "output/Fig3"
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
  STEM <- "Fig3D_program_heatmaps"
  SRC <- "data/Fig3/Fig3D_heatmap_plotdata.csv"

  CANVAS_H <- 154.4
  TOP <- 1.0
  HEADER_H <- 3.0
  BOT <- 1.0
  BAR_H <- 6.2
  GAP_LAB <- 2.0
  BAND_H <- 1.5
  HEAT_H <- 32.29996
  GAP_DL <- 0.4
  DONOR_SHIFT <- 3.05
  DONORLAB_H <- 7.00004
  ROWGAP <- 0.6
  ML <- 1.8
  PATH_COL_W <- 9.2
  STRIP_CX <- ML + 4.8
  STRIP_DX <- 3.0
  GENE_COL_W <- 12.783
  GSVAGAP <- 2.4
  GAP1 <- 0.8
  LC_BOX_W <- 6.2
  LC_W <- 6.6
  GAPC <- 0.4
  PADJ_W <- 8.4
  RIGHT_W <- LC_W + GAPC + PADJ_W   # 15.4
  COLGAP <- 1.0
  GSVA_SCALE <- 0.8
  BAR_HALF <- BAR_H / 2 - 0.5       # 2.6
  BAR_W <- 0.8
  LEG_GAP <- 5.0
  W_BAR <- 22.0
  BAR_TH <- 2.4
  LH <- 3.0
  TICK_GAP <- 0.7
  TICK_INK <- 1.676
  UNIT_GAP <- 4.5
  UNIT_H <- 2 * LH + 1.0 + BAR_TH + TICK_GAP + TICK_INK   # 11.776
  MR <- 2.8
  N_TOP <- 14
  CELL_W <- 2.05
  CELL_H <- 2.30714
  ZERO_Y_OFF <- BAR_H / 2           # 3.1 within row
  DON_Y_OFF <- HEAT_H + GAP_DL + DONOR_SHIFT   # 35.75 below heat_top
  ROW_PITCH <- BAR_H + GAP_LAB + BAND_H + HEAT_H + GAP_DL + DONORLAB_H + ROWGAP

  CELLTYPES <- c("SST", "L3-5-RORB", "PV")
  MINUS <- intToUtf8(0x2212)
  DELTA <- intToUtf8(0x0394)

  C_NPH <- "#0072B5"
  C_PD <- "#BC3C29"
  C_NS <- "#555D66"
  Z_STOPS <- c("#0072B5", "#67A7CB", "#CFE1EE", "#FFFFFF",
               "#EFD3CE", "#D8837A", "#BC3C29")
  LFC_STOPS <- c("#7876B1", "#ACAAD0", "#E3E2F1", "#FFFFFF",
                 "#DCEAE3", "#8FC2A9", "#20854E")
  Z_LIM <- 2.5
  LFC_LIM <- 3.0

  ## ---------------- palettes (7-stop linear sRGB, 256 levels) ----------------
  zpal <- grDevices::colorRampPalette(Z_STOPS)(256)
  lfpal <- grDevices::colorRampPalette(LFC_STOPS)(256)

  pd <- utils::read.csv(SRC, stringsAsFactors = FALSE, check.names = FALSE,
                        fileEncoding = "UTF-8-BOM")
  pd$pathway_row <- as.integer(pd$pathway_row)
  pd$donor_col_index <- as.integer(pd$donor_col_index)
  pd$gene_row_index <- as.integer(pd$gene_row_index)
  pd$gene_sig <- as.integer(pd$gene_sig)
  for (cl in c("z", "gene_log2FC_lfcAsh", "gene_FDR_edgeR", "donor_gsva",
               "delta_gsva", "padj_G1_full", "dev_effect", "dev_q")) {
    pd[[cl]] <- as.numeric(pd[[cl]])
  }

  ## ---- ordering tables (display order only, straight from plotdata) --------
  path_labels <- tapply(pd$pathway_label, pd$pathway_row, function(x) x[1])

  gene_rows <- lapply(1:3, function(pr) {
    sub <- pd[pd$pathway_row == pr, c("gene", "gene_row_index")]
    g <- sub[!duplicated(sub$gene), ]
    g <- g[order(g$gene_row_index), ]
    g$gene
  })
  names(gene_rows) <- 1:3

  donor_order <- function(t) {
    sub <- pd[pd$celltype == t & pd$pathway_row == 1, c("donor_label",
                                                    "donor_col_index")]
    d <- sub[!duplicated(sub$donor_label), ]
    d <- d[order(d$donor_col_index), ]
    d$donor_label
  }
  dons_of <- lapply(CELLTYPES, donor_order)
  names(dons_of) <- CELLTYPES
  n_dons <- vapply(dons_of, length, integer(1))
  n_nph_of <- vapply(dons_of, function(d) sum(startsWith(d, "NPH")),
                     integer(1))

  ## ---- per-key display lookups ----------------------------------------------
  gsva_of <- function(t, pr, d) {
    r <- pd[pd$celltype == t & pd$pathway_row == pr & pd$donor_label == d, ]
    r$donor_gsva[1]
  }
  cell_of <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(pd))) {
    key <- paste(pd$celltype[i], pd$pathway_row[i], pd$gene[i], pd$donor_label[i],
                 sep = "|")
    cell_of[[key]] <- pd$z[i]
  }
  gstat_of <- function(t, pr, g, col) {
    r <- pd[pd$celltype == t & pd$pathway_row == pr & pd$gene == g, ]
    r[[col]][1]
  }
  bstat_of <- function(t, pr, col) {
    r <- pd[pd$celltype == t & pd$pathway_row == pr, ]
    r[[col]][1]
  }

  fmtN <- function(v, nd) sub("-", MINUS, sprintf(paste0("%.", nd, "f"), v),
                              fixed = TRUE)
  fmtE <- function(v) {
    t <- sprintf("%.1e", v)
    sub("-", MINUS, t, fixed = TRUE)
  }
  fmtLFC <- function(v) fmtN(v, if (abs(v) < 9.995) 2 else 1)
  fmtPADJ <- function(v) {
    t <- if (v >= 1e-4) sprintf("%.4f", v) else sprintf("%.1e", v)
    sub("-", MINUS, t, fixed = TRUE)
  }

  ## ---------------- x geometry ------------------------------------------------
  heat_w <- n_dons * CELL_W
  x0 <- numeric(3)
  x0[1] <- ML + PATH_COL_W
  x0[2] <- x0[1] + (GENE_COL_W + GSVAGAP + heat_w[1] + GAP1 + RIGHT_W) + COLGAP
  x0[3] <- x0[2] + (GENE_COL_W + GSVAGAP + heat_w[2] + GAP1 + RIGHT_W) + COLGAP
  x_heat <- x0 + GENE_COL_W + GSVAGAP
  x_lc <- x_heat + heat_w + GAP1
  content_right <- x0[3] + GENE_COL_W + GSVAGAP + heat_w[3] + GAP1 + RIGHT_W
  canvas_w <- content_right + LEG_GAP + W_BAR + MR

  em8 <- 8.0 * 0.352778
  maxch <- max(6, as.integer(floor(min(32.0, HEAT_H - 1.0) / (0.52 * em8))))
  wrap21 <- function(label) {
    words <- strsplit(label, " ", fixed = TRUE)[[1]]
    lines <- character(0)
    cur <- ""
    for (w in words) {
      cand <- if (nchar(cur) == 0) w else paste(cur, w)
      if (nchar(cand) <= maxch || nchar(cur) == 0) cur <- cand else {
        lines <- c(lines, cur)
        cur <- w
      }
    }
    if (nchar(cur) > 0) lines <- c(lines, cur)
    lines
  }
  strip_lines <- lapply(path_labels, wrap21)

  ## ---------------- Arial ink metrics (units of em; display-only) -------------
  ## cap/digits/delta/parens-top = 0.7158, lowercase ascenders bdfhklt = 0.7278,
  ## x-height glyphs lower; descenders gjpqy + parens bottom = 0.2105 below.
  ink_asc_mm <- function(s, pt) {
    chs <- utf8ToInt(s)
    asc <- 0
    for (c in chs) {
      v <- if (c == 108 || c == 98 || c == 100 || c == 102 || c == 104 ||
               c == 107) {
        0.7278                      # b d f h k l
      } else if ((c >= 65 && c <= 90) || (c >= 48 && c <= 57) || c == 916 ||
                 c == 40 || c == 41) {
        0.7158                      # A-Z 0-9 Delta ( )
      } else if (c == 116) {
        0.6020                      # t
      } else if (c == 105 || c == 106) {
        0.7158                      # i dot / j dot
      } else if (c == 32) {
        0
      } else {
        0.5186                      # x-height letters and =, - etc.
      }
      if (v > asc) asc <- v
    }
    asc * pt * 0.352778
  }
  ink_desc_mm <- function(s, pt) {
    chs <- utf8ToInt(s)
    d <- 0
    for (c in chs) {
      v <- if (c == 103 || c == 106 || c == 112 || c == 113 || c == 121 ||
               c == 40 || c == 41) {
        0.2105                      # g j p q y ( )
      } else if (c == 44 || c == 59) {
        0.1060
      } else {
        0
      }
      if (v > d) d <- v
    }
    d * pt * 0.352778
  }

  ## ---------------- draw helpers ----------------------------------------------
  VA_C_EM <- 0.2588
  ROT90C_D <- -0.27

  draw_all <- function() {
    par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt",
        ljoin = "mitre", ps = 6)
    plot.new()
    plot.window(xlim = c(0, canvas_w), ylim = c(CANVAS_H, 0))

    rect2 <- function(x, ytop, w, h, col, border = NA) {
      graphics::rect(x, ytop, x + w, ytop + h, col = col, border = border,
                     lwd = 0.1)
    }
    line2 <- function(x1, y1, x2, y2, col, lwd = 0.7, lty = "solid") {
      graphics::segments(x1, y1, x2, y2, col = col, lwd = lwd, lty = lty)
    }
    txt <- function(x, y_anchor, s, pt, ha = "center", va = "center",
                    rot = 0, bold = FALSE, color = "black",
                    baseline_y = NULL, baseline_x = NULL) {
      cex <- pt / 6
      fnt <- if (bold) 2 else 1
      adj_x <- switch(ha, left = 0, center = 0.5, right = 1)
      if (rot == 0) {
        by <- if (!is.null(baseline_y)) baseline_y
              else y_anchor + VA_C_EM * pt * 0.352778
        graphics::text(x, by, s, adj = c(adj_x, 0), cex = cex, font = fnt,
                       col = color, srt = 0)
      } else {
        asc <- ink_asc_mm(s, pt)
        dsc <- ink_desc_mm(s, pt)
        bx <- if (!is.null(baseline_x)) baseline_x
              else if (va == "center") x + ROT90C_D + asc - (asc + dsc) / 2
              else x + asc - (asc + dsc) / 2
        graphics::text(bx, y_anchor, s, srt = 90, adj = c(0.5, 0), cex = cex,
                       font = fnt, col = color)
      }
    }
    grad_bar <- function(x0g, ytopg, w, h, pal) {
      grid_cols <- grDevices::as.raster(matrix(pal, nrow = 1))
      ## flipped usr (y grows downward): pass user coords directly; row 1 of the
      ## raster lands at `ytop` (visually the top of the bar), col 1 at xleft.
      graphics::rasterImage(grid_cols, x0g, ytopg + h, x0g + w, ytopg,
                            interpolate = FALSE)
    }

    for (ci in seq_len(3)) {
      t <- CELLTYPES[ci]
      x_left <- x_heat[ci] - GSVAGAP - GENE_COL_W
      cx_hdr <- (x_left + x_lc[ci] + RIGHT_W) / 2
      txt(cx_hdr, TOP + HEADER_H / 2, t, 9, ha = "center", va = "center",
          bold = TRUE)
    }

    row_y_top <- TOP + HEADER_H
    for (pr in 1:3) {
      genes <- gene_rows[[as.character(pr)]]
      heat_top <- row_y_top + BAR_H + GAP_LAB + BAND_H
      zero_y <- row_y_top + ZERO_Y_OFF
      band_y <- row_y_top + BAR_H + GAP_LAB

      ## rotated pathway strip
      lines_pl <- strip_lines[[as.character(pr)]]
      for (li in seq_along(lines_pl)) {
        xoff <- STRIP_CX - (length(lines_pl) - 1) * (STRIP_DX / 2) +
          (li - 1) * STRIP_DX
        txt(xoff, heat_top + HEAT_H / 2, lines_pl[li], 8, ha = "center",
            va = "center", rot = 90)
      }

      for (ci in seq_len(3)) {
        t <- CELLTYPES[ci]
        dons <- dons_of[[t]]
        nn <- n_nph_of[[t]]
        xh <- x_heat[ci]
        xl <- x_lc[ci]

        ## GSVA bars
        for (di in seq_along(dons)) {
          v <- gsva_of(t, pr, dons[di])
          col <- if (startsWith(dons[di], "NPH")) C_NPH else C_PD
          ln <- abs(v) / GSVA_SCALE * BAR_HALF
          y0b <- if (v >= 0) zero_y - ln else zero_y
          rect2(xh + (di - 1) * CELL_W + (CELL_W - BAR_W) / 2, y0b, BAR_W,
                ln, col)
        }
        line2(xh - 0.2, zero_y, xh + heat_w[ci] + 0.2, zero_y, "#555555",
              lwd = 0.6, lty = "42")
        x_ax <- xh - 0.55
        line2(x_ax, zero_y - BAR_HALF, x_ax, zero_y + BAR_HALF, "#333333",
              lwd = 0.7)
        for (tv in c(0.6, 0.0, -0.6)) {
          ty <- zero_y - tv / GSVA_SCALE * BAR_HALF
          line2(x_ax - 0.5, ty, x_ax, ty, "#333333", lwd = 0.7)
          lab <- if (tv == 0) "0.0" else if (tv > 0) "0.6" else
            paste0(MINUS, "0.6")
          txt(x_ax - 0.65, ty, lab, 6.5, ha = "right", va = "center")
        }
        txt(xh - 6.6, zero_y, "GSVA", 6.5, ha = "center", va = "center",
            rot = 90)

        ## NPH/PD band
        rect2(xh, band_y, nn * CELL_W - 0.12, BAND_H, C_NPH)
        rect2(xh + nn * CELL_W + 0.12, band_y,
              (length(dons) - nn) * CELL_W - 0.12, BAND_H, C_PD)
        txt(xh + nn * CELL_W / 2, band_y - GAP_LAB / 2, "NPH", 6.5,
            bold = TRUE, color = C_NPH)
        txt(xh + nn * CELL_W + (length(dons) - nn) * CELL_W / 2,
            band_y - GAP_LAB / 2, "PD", 6.5, bold = TRUE, color = C_PD)

        ## right info column headers
        txt(xl + LC_BOX_W / 2, band_y + BAND_H / 2, "log2FC", 6.5)
        txt(xl + LC_W + GAPC + 2.6, band_y + BAND_H / 2, "padj", 6.5)

        ## block stats (row+0.492+i*2.184)
        ann <- c(paste0(DELTA, "GSVA=", fmtN(bstat_of(t, pr, "delta_gsva"), 2)),
                 paste0("FDR=", fmtE(bstat_of(t, pr, "padj_G1_full"))),
                 paste0("dev=", fmtN(bstat_of(t, pr, "dev_effect"), 2)),
                 paste0("q=", fmtN(bstat_of(t, pr, "dev_q"), 3)))
        for (li in seq_len(4)) {
          txt(xl + 0.2, row_y_top + 0.95, ann[li], 6.5, ha = "left",
              va = "top",
              baseline_y = row_y_top + 0.492 + (li - 1) * 2.184)
        }

        ## gene rows
        for (gi in seq_len(N_TOP)) {
          g <- genes[gi]
          y_cell <- heat_top + (gi - 1) * CELL_H
          sig <- gstat_of(t, pr, g, "gene_sig") == 1
          lfc <- gstat_of(t, pr, g, "gene_log2FC_lfcAsh")
          fdr <- gstat_of(t, pr, g, "gene_FDR_edgeR")
          gw <- sig
          gcol <- if (sig) "black" else C_NS
          txt(xh - GSVAGAP - 0.5, y_cell + CELL_H / 2, g, 6.5, ha = "right",
              va = "center", bold = gw, color = gcol)
          zn <- (max(-Z_LIM, min(Z_LIM,
                      cell_of[[paste(t, pr, g, dons[1], sep = "|")]])) + Z_LIM)
          lfcn <- (max(-LFC_LIM, min(LFC_LIM, lfc)) + LFC_LIM) / (2 * LFC_LIM)
          rect2(xl, y_cell + 0.25, LC_BOX_W, CELL_H - 0.5,
                lfpal[as.integer(round(lfcn * 255)) + 1])
          txt(xl + LC_BOX_W / 2, y_cell + CELL_H / 2, fmtLFC(lfc), 6.5,
              bold = gw, color = gcol)
          txt(xl + LC_W + GAPC, y_cell + CELL_H / 2, fmtPADJ(fdr), 6.5,
              ha = "left", va = "center", bold = gw, color = gcol)
          for (di in seq_along(dons)) {
            z <- cell_of[[paste(t, pr, g, dons[di], sep = "|")]]
            zn <- (max(-Z_LIM, min(Z_LIM, z)) + Z_LIM) / (2 * Z_LIM)
            rect2(xh + (di - 1) * CELL_W, y_cell, CELL_W, CELL_H,
                  zpal[as.integer(round(zn * 255)) + 1])
          }
        }

        ## donor labels (single row, ink centered on column)
        for (di in seq_along(dons)) {
          cx <- xh + (di - 1) * CELL_W + CELL_W / 2
          txt(cx, heat_top + DON_Y_OFF, dons[di], 6.8, ha = "center",
              va = "top", rot = 90)
        }
      }
      row_y_top <- row_y_top + ROW_PITCH
    }

    ## ---------------- legend  ---------------------
    bar_x0 <- content_right + LEG_GAP
    bar_cx <- bar_x0 + W_BAR / 2
    leg_y0 <- (TOP + HEADER_H + (CANVAS_H - BOT)) / 2 -
      (2 * UNIT_H + 2 * UNIT_GAP + 4.5 + 2 * LH) / 2
    bar1_top <- leg_y0 + 2 * LH + 1.0
    bar2_top <- leg_y0 + UNIT_H + UNIT_GAP + 2 * LH + 1.0
    txt(bar_cx, 0, "Expression", 6.8, baseline_y = 60.30)
    txt(bar_cx, 0, "(PD vs NPH)", 6.8, baseline_y = 63.30)
    grad_bar(bar_x0, bar1_top, W_BAR, BAR_TH, zpal)
    txt(bar_x0, 0, paste0(MINUS, "2.5"), 6.5,
        baseline_y = bar1_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
    txt(bar_cx, 0, "0", 6.5,
        baseline_y = bar1_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
    txt(bar_x0 + W_BAR, 0, "2.5", 6.5,
        baseline_y = bar1_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
    txt(bar_cx, 0, "Gene log2FC", 6.8, baseline_y = 79.03)
    grad_bar(bar_x0, bar2_top, W_BAR, BAR_TH, lfpal)
    txt(bar_x0, 0, paste0(MINUS, "3.0"), 6.5,
        baseline_y = bar2_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
    txt(bar_cx, 0, "0", 6.5,
        baseline_y = bar2_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
    txt(bar_x0 + W_BAR, 0, "3.0", 6.5,
        baseline_y = bar2_top + BAR_TH + TICK_GAP + TICK_INK / 2 +
          VA_C_EM * 6.5 * 0.352778)
  }

  ## ---------------- render PNG (300 dpi) + PDF pair ---------------------------
  png(file.path(OUTDIR, paste0(STEM, ".png")),
      width = canvas_w / 25.4, height = CANVAS_H / 25.4, units = "in",
      res = 300, type = "cairo", family = "Arial", bg = "white")
  draw_all()
  dev.off()

  cairo_pdf(file.path(OUTDIR, paste0(STEM, ".pdf")),
            width = canvas_w / 25.4, height = CANVAS_H / 25.4, family = "Arial")
  draw_all()
  dev.off()
})
