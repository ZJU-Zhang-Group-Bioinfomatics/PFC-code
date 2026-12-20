# Figure 2. Cell-type-specific differential expression and distribution shift (PD vs NPH).
#
# Inputs : data/Fig2/  (result tables of the analysis steps in analysis/)
# Outputs: output/Fig2/  (PNG and PDF of each panel, plus the plotted values as CSV)
# Run    : from the package root,  Rscript --vanilla Fig2.R

set.seed(20261206)

# work from the package root whatever the calling directory
invisible(local({
  f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  setwd(if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]), winslash = "/")) else getwd())
}))

## Panel A: leave-one-donor-out retention of the differentially expressed genes
local({
  set.seed(20261206)

  SUMCSV <- file.path("data", "Fig2", "Fig2A_loo_retention_summary.csv")
  OUTDIR <- "output/Fig2"
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

  s <- read.csv(SUMCSV, stringsAsFactors = FALSE, check.names = FALSE)
  s <- s[order(s$celltype_order), ]
  stopifnot(nrow(s) == 10)

  rowlab <- s$subclass
  fmt_thou <- function(x) formatC(trunc(x), format = "d", big.mark = ",")
  cells_lab <- fmt_thou(s$med_cells)
  samp_lab <- sprintf("%d | %d", s$n_pd, s$n_nph)
  MINUS <- "\u2212"
  DASH  <- "\u2014"
  lfc_lab <- ifelse(is.na(s$med_lfc), DASH, gsub("-", MINUS, sprintf("%.2f", s$med_lfc)))
  has_loo <- !is.na(s$rho_min)

  W <- 10868; H <- 4660
  PXPT <- 500 / 72                     # px per pt
  ROWT <- seq(1007, by = 300.2, length.out = 10)   # row band tops
  BARH <- 166                                       # bar height
  RCEN <- ROWT + BARH / 2                           # row centres

  xA0 <- 1296.5; uAdec <- 464.75                   # col A log scale: x(v)=xA0+uAdec*(log10 v -1)
  x0C <- 5549.5; uC  <- 0.95                       # col C: x(v)=x0C+uC*v
  rB <- function(rho) 9034.5 + 5107.5 * (rho - 0.7)  # col E mapping

  col_blue <- c(0, 114, 181); col_red <- c(188, 60, 41)
  celltype_cols <- rbind(c(240, 210, 132), c(118, 95, 152), c(65, 121, 161),
                     c(131, 169, 93), c(119, 121, 62), c(172, 96, 123),
                     c(159, 184, 219), c(202, 139, 72), c(141, 149, 176),
                     c(26, 28, 147))
  col_ink  <- c(26, 26, 26); col_black <- c(0, 0, 0)
  col_gray <- c(107, 114, 120)      # legend text / dashes
  col_barE <- c(216, 222, 227)      # LOO min-max bars / legend swatch
  col_rule <- c(201, 207, 212)      # zero rule in col C

  hexc <- function(v) sprintf("#%02X%02X%02X", v[1], v[2], v[3])
  BLUE <- hexc(col_blue); RED <- hexc(col_red); INK <- hexc(col_ink)
  BLACK <- hexc(col_black); GRAY <- hexc(col_gray)
  BARE <- hexc(col_barE); RULE <- hexc(col_rule)

  DESC <- 0.212   # Arial/Helvetica descent fraction of em, for baseline anchoring

  draw_board <- function(family) {
    par(family = family)
    plot.new()
    par(usr = c(0, W, 0, H), xaxs = "i", yaxs = "i")
    yu <- function(y_px) H - y_px          # px (top-down) -> user y
    tp  <- function(em_pt) em_pt * PXPT    # em size in px
    txt <- function(s, x_px, baseline_px, em_pt, col = INK, bold = FALSE,
                    adj = c(0, 0), cex_mult = 1) {
      par(ps = em_pt)
      text(x = x_px, y = yu(baseline_px + DESC * em_pt * PXPT), labels = s,
           col = col, adj = adj, cex = cex_mult, font = if (bold) 2L else 1L)
    }
    rct <- function(x0, y0, x1, y1, col) {
      # x0<x1 px, y0<y1 px in top-down coords
      rect(xleft = x0, ybottom = yu(y1), xright = x1, ytop = yu(y0),
           col = col, border = NA)
    }

    # ---- col C zero rule (behind bars) ----
    rct(5548, 940, 5553, 3940, RULE)

    for (i in 1:10) {
      xe <- xA0 + uAdec * (log10(s$med_cells[i]) - 1)
      rct(xA0, ROWT[i], xe, ROWT[i] + BARH, hexc(celltype_cols[i, ]))
      txt(cells_lab[i], xe + 41, ROWT[i] + 119, 20.1)
    }

    # ---- col C diverging DEG bars ----
    for (i in 1:10) {
      if (s$n_dn[i] > 0) {
        bl <- x0C - s$n_dn[i] * uC
        rct(bl, ROWT[i], x0C, ROWT[i] + BARH, BLUE)
        txt(sprintf("%d", s$n_dn[i]), bl - 37, ROWT[i] + 119, 20.1, adj = c(1, 0))
      }
      if (s$n_up[i] > 0) {
        rr <- x0C + s$n_up[i] * uC
        rct(x0C, ROWT[i], rr, ROWT[i] + BARH, RED)
        txt(sprintf("%d", s$n_up[i]), rr + 36, ROWT[i] + 119, 20.1)
      }
      if (s$n_dn[i] == 0 && s$n_up[i] == 0) {
        txt("0", 5586, ROWT[i] + 119, 20.1)
      }
    }

    # ---- col B sample counts ----
    for (i in 1:10) txt(samp_lab[i], 3390, ROWT[i] + 122, 20.5, adj = c(0.5, 0))

    # ---- col D median log2FC ----
    for (i in 1:10) {
      if (is.na(s$med_lfc[i])) {
        rct(8062.5 - 72.5, RCEN[i] - 5.5, 8062.5 + 72.5, RCEN[i] + 5.5, GRAY)
      } else {
        txt(lfc_lab[i], 8062, ROWT[i] + 122, 21.5, adj = c(0.5, 0))
      }
    }

    # ---- col E LOO rho min-max + median tick ----
    for (i in 1:10) {
      if (has_loo[i]) {
        rct(rB(s$rho_min[i]), ROWT[i], rB(s$rho_max[i]), ROWT[i] + BARH, BARE)
        rct(rB(s$rho_median[i]) - 9, RCEN[i] - 89, rB(s$rho_median[i]) + 9, RCEN[i] + 89, INK)
      } else {
        rct(9850.5 - 72.5, RCEN[i] - 5.5, 9850.5 + 72.5, RCEN[i] + 5.5, GRAY)
      }
    }

    # ---- row labels ----
    for (i in 1:10) txt(rowlab[i], 82, ROWT[i] + 112, 18.5, col = BLACK)

    # ---- axes (3 lines + tick marks) ----
    rct(1296, 4056, 2550, 4063.5, INK)
    rct(3850, 4056, 7250, 4063.5, INK)
    rct(9031, 4056, 10585, 4063.5, INK)
    for (tx in c(xA0, 1763, 2226)) rct(tx - 3.5, 4063.5, tx + 3.5, 4094, INK)
    for (tx in c(4124.5, 4837, x0C, 6262, 6974.5)) rct(tx - 3.5, 4063.5, tx + 3.5, 4094, INK)
    for (tx in c(9034.5, 10056)) rct(tx - 3.5, 4063.5, tx + 3.5, 4094, INK)

    # ---- tick labels ----
    tl <- list(c("10", xA0), c("100", 1763), c("1,000", 2226),
               c("1,500", 4124.5), c("750", 4837), c("0", x0C),
               c("750", 6262), c("1,500", 6974.5),
               c("0.70", 9034.5), c("0.90", 10056))
    for (t in tl) txt(t[1], as.numeric(t[2]), 4331, 22.5, adj = c(0.5, 0))

    # ---- axis titles (regular weight) ----
    txt("Median nuclei", 1924.5, 4573, 25.7, adj = c(0.5, 0))
    txt("Number of DEGs", 5552.5, 4573, 25.7, adj = c(0.5, 0))
    txt("Spearman \u03c1", 9810, 4573, 25.7, adj = c(0.5, 0))

    # ---- column headers ----
    txt("Nuclei per donor", 1931, 644, 22.7, bold = TRUE, adj = c(0.5, 0))
    txt("Samples", 3176, 644, 22.7, bold = TRUE)
    txt("PD", 3150, 805, 20.2, col = RED, bold = TRUE)
    txt("|", 3430, 805, 20.2, adj = c(0.5, 0))
    txt("NPH", 3480, 805, 20.2, col = BLUE, bold = TRUE)
    txt("Number of DEGs", 5509, 644, 22.7, bold = TRUE, adj = c(0.5, 0))
    txt("Lower in PD", 4310, 806, 20.2, col = BLUE, bold = TRUE)
    txt("Higher in PD", 6100, 806, 20.2, col = RED, bold = TRUE)
    txt("Median", 8062, 560, 20.5, bold = TRUE, adj = c(0.5, 0))
    txt("log2FC", 8062, 718, 20.5, bold = TRUE, adj = c(0.5, 0))
    txt("LOO log2FC correlation", 9829, 644, 22.2, bold = TRUE, adj = c(0.5, 0))

    # ---- legend ----
    rct(7983, 246, 8158, 365, BARE)
    txt("LOO min\u2013max (Spearman \u03c1)", 8210, 342.5, 20, col = GRAY)
    rct(10190, 233, 10213, 384, INK)
    txt("median", 10265, 345, 20, col = GRAY)
  }

  png(file.path(OUTDIR, "Fig2A_LOO_retention.png"),
      width = W, height = H, res = 500, type = "cairo", bg = "white")
  draw_board("sans")
  dev.off()

  cairo_pdf(file.path(OUTDIR, "Fig2A_LOO_retention.pdf"),
            width = 1565 / 72, height = 670.92 / 72, family = "sans")
  draw_board("sans")
  dev.off()

  ## ---- result table: displayed rows ----
  ## write.csv wrapper: in a C locale write.csv escapes U+2212 / U+2014 as ASCII text
  ## "<U+XXXX>"; those escapes are replaced by the characters themselves.
  raw_replace <- function(raw, pat, rep) {
    n <- length(raw); m <- length(pat)
    out <- raw[0]; i <- 1L
    while (i <= n) {
      if (i + m - 1L <= n && identical(raw[i:(i + m - 1L)], pat)) {
        out <- c(out, rep); i <- i + m
      } else {
        out <- c(out, raw[i]); i <- i + 1L
      }
    }
    out
  }
  write_csv_utf8 <- function(df, path) {
    tmp <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp), add = TRUE)
    utils::write.csv(df, tmp, row.names = FALSE)
    raw <- readBin(tmp, "raw", n = file.info(tmp)$size)
    for (f in list(list("<U+2212>", c(0xE2, 0x88, 0x92)),
                   list("<U+2014>", c(0xE2, 0x80, 0x94)))) {
      raw <- raw_replace(raw, charToRaw(f[[1]]), as.raw(f[[2]]))
    }
    con <- file(path, open = "wb")
    writeBin(raw, con)
    close(con)
  }
  tab <- data.frame(
    celltype_order = s$celltype_order,
    subclass = s$subclass,
    med_cells = s$med_cells,
    med_cells_label = cells_lab,
    n_pd = s$n_pd,
    n_nph = s$n_nph,
    n_dn = s$n_dn,
    n_up = s$n_up,
    med_lfc = s$med_lfc,
    med_lfc_label = lfc_lab,
    rho_min = s$rho_min,
    rho_median = s$rho_median,
    rho_max = s$rho_max,
    has_loo = has_loo,
    stringsAsFactors = FALSE
  )
  write_csv_utf8(tab, file.path("output", "Fig2", "Fig2A_LOO_retention_rows.csv"))
})

## Panel B: scDist distance between PD and NPH per cell type (forest plot)
local({
  set.seed(20261206)

  suppressPackageStartupMessages(library(grid))

  PLOTDATA_CSV <- file.path("data", "Fig2", "Fig2B_scDist_forest_plotdata.csv")
  OUT_DIR <- "output/Fig2"
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  STEM <- "Fig2B_scDist_forest"

  # ---------------------------------------------------------------- inputs
  d_str <- read.csv(PLOTDATA_CSV, colClasses = "character", check.names = FALSE)
  d_num <- read.csv(PLOTDATA_CSV, stringsAsFactors = FALSE, check.names = FALSE)

  row_cols <- toupper(d_str$subclass_hex24)
  names(row_cols) <- d_str$subclass

  # ---------------------------------------------------------------- style
  COL_PD <- "#BC3C29"
  COL_NPH <- "#0072B5"
  COL_GRID <- "#D8DBDD"
  COL_LEADER <- "#454A4F"
  PALE_CONTRAST <- 3.0
  FONT <- "Arial"

  rgb3 <- function(h) col2rgb(h)[, 1] / 255
  to_hex <- function(v) rgb(v[1], v[2], v[3])
  mix_hex <- function(h1, h2, t) {
    a <- rgb3(h1); b <- rgb3(h2)
    to_hex(pmin(pmax(a + (b - a) * t, 0), 1))
  }
  contrast_on_white <- function(h) {
    v <- rgb3(h)
    lin <- ifelse(v <= 0.04045, v / 12.92, ((v + 0.055) / 1.055) ^ 2.4)
    1.05 / (0.2126 * lin[1] + 0.7152 * lin[2] + 0.0722 * lin[3] + 0.05)
  }
  COL_BACKING <- mix_hex(COL_LEADER, "#FFFFFF", 0.35)
  is_pale <- vapply(row_cols, function(h) contrast_on_white(h) < PALE_CONTRAST, logical(1))

  # ---------------------------------------------------------------- geometry (inches; y from canvas TOP)
  W <- 18.30
  H <- 4303 / 500  # 8.606 in = panel canvas
  x_bar <- 0.10; BAR_W <- 0.08
  x_name <- 0.28
  x_plot0 <- 7.0886
  unit_w <- (13.2686 - 7.0886) / 7
  x_plot1 <- 13.2686
  xp <- function(v) x_plot0 + v * unit_w

  y_grid_top <- 1.38
  y_axis <- 7.50
  TICK_LEN <- 0.10
  ROW_PITCH <- 0.60
  yc <- y_grid_top + (seq_len(10) - 0.5) * ROW_PITCH

  x_supp_r <- 5.2033; x_nucl_r <- 6.85; x_eff_r <- 14.07
  x_brkL_l <- 14.2872; x_lo_r <- 14.905; x_com_l <- 14.905
  x_hi_r <- 15.6; x_brkR_l <- 15.62; x_p_r <- 16.92; x_fdr_r <- 18.14
  x_hdr_pd <- 3.9967; x_hdr_bar <- 4.4633; x_hdr_nph <- 4.615
  x_hdr_nuclei_r <- 6.85
  x_hdr_distance_c <- (13.4833 + 15.7433) / 2
  x_hdr_p_c <- (16.3975 + 16.5825) / 2
  x_hdr_fdr_c <- (17.4233 + 17.9967) / 2
  y_head_c <- 1.07
  y_tick_c <- 7.70 + 0.370 * 22 / 72
  y_xlab_c <- 8.16 + 0.370 * 26 / 72

  LEG_DOT_C <- c(11.148, 7.083)     # black circle, d = 15 pt
  LEG_L1_X <- 11.346; LEG_L1_C <- 7.080   # "posterior median;" 18pt, left ink, ink centre y
  LEG_DASH_X <- c(11.0958, 11.2002); LEG_DASH_Y <- 7.358  # 4pt black, round caps
  LEG_L2_X <- 11.340; LEG_L2_C <- 7.355   # "95% CI" 18pt, left ink, ink centre y

  CI_LW <- 4.0; UNDER_LW <- 2.0; MARK_D <- 15.0

  # ---------------------------------------------------------------- draw
  draw_figure <- function() {
    grid.newpage()
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
    pushViewport(viewport(x = 0.5, y = 0.5, width = 1, height = 1,
                          xscale = c(0, W), yscale = c(0, H), clip = "off"))
    yb <- function(y_top) H - y_top

    for (t in 0:7) {
      grid.lines(x = unit(c(xp(t), xp(t)), "native"),
                 y = unit(yb(c(y_grid_top, y_axis)), "native"),
                 gp = gpar(col = COL_GRID, lwd = 1.2, lineend = "butt"))
    }
    grid.lines(x = unit(c(x_plot0, x_plot1), "native"), y = unit(rep(yb(y_axis), 2), "native"),
               gp = gpar(col = COL_LEADER, lwd = 1.6, lineend = "butt"))
    for (t in 0:7) {
      grid.lines(x = unit(c(xp(t), xp(t)), "native"),
                 y = unit(yb(c(y_axis, y_axis + TICK_LEN)), "native"),
                 gp = gpar(col = COL_LEADER, lwd = 1.6, lineend = "butt"))
      grid.text(as.character(t), x = unit(xp(t), "native"), y = unit(yb(y_tick_c), "native"),
                just = c("center", "center"),
                gp = gpar(fontfamily = FONT, fontsize = 22, col = "#000000"))
    }
    grid.text("scDist distance", x = unit(10.1771, "native"), y = unit(yb(y_xlab_c), "native"),
              just = c("center", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 26, col = "#000000"))

    # header band (group header only; this panel carries no title band)
    grid.text("PD", x = unit(x_hdr_pd, "native"), y = unit(yb(y_head_c), "native"),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, fontface = "bold", col = COL_PD))
    grid.text("|", x = unit(x_hdr_bar, "native"), y = unit(yb(y_head_c), "native"),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))
    grid.text("NPH", x = unit(x_hdr_nph, "native"), y = unit(yb(y_head_c), "native"),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, fontface = "bold", col = COL_NPH))
    grid.text("Nuclei", x = unit(x_hdr_nuclei_r, "native"), y = unit(yb(y_head_c), "native"),
              just = c("right", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))
    grid.text("Distance (95% CI)", x = unit(x_hdr_distance_c, "native"),
              y = unit(yb(y_head_c), "native"), just = c("center", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))
    grid.text("P", x = unit(x_hdr_p_c, "native"), y = unit(yb(y_head_c), "native"),
              just = c("center", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))
    grid.text("FDR", x = unit(x_hdr_fdr_c, "native"), y = unit(yb(y_head_c), "native"),
              just = c("center", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))

    # rows
    for (i in seq_len(10)) {
      yy <- yc[i]; col <- row_cols[i]
      grid.rect(x = unit(x_bar + BAR_W / 2, "native"), y = unit(yb(yy), "native"),
                width = unit(BAR_W, "native"), height = unit(ROW_PITCH - 0.14, "native"),
                just = c("center", "center"), gp = gpar(fill = col, col = NA))
      x0 <- xp(d_num$ci_low[i]); x1 <- xp(d_num$ci_high[i]); xm <- xp(d_num$distance[i])
      if (is_pale[i]) {
        grid.lines(x = unit(c(x0, x1), "native"), y = unit(rep(yb(yy), 2), "native"),
                   gp = gpar(col = COL_BACKING, lwd = CI_LW + UNDER_LW, lineend = "round"))
      }
      grid.lines(x = unit(c(x0, x1), "native"), y = unit(rep(yb(yy), 2), "native"),
                 gp = gpar(col = col, lwd = CI_LW, lineend = "round"))
      if (is_pale[i]) {
        grid.circle(x = unit(xm, "native"), y = unit(yb(yy), "native"),
                    r = unit((MARK_D + 2.0) / 2 / 72, "inches"),
                    gp = gpar(fill = COL_BACKING, col = NA))
      }
      grid.circle(x = unit(xm, "native"), y = unit(yb(yy), "native"),
                  r = unit(MARK_D / 2 / 72, "inches"),
                  gp = gpar(fill = col, col = col, lwd = 0.8))

      grid.text(d_str$display_name[i], x = unit(x_name, "native"), y = unit(yb(yy), "native"),
                just = c("left", "center"),
                gp = gpar(fontfamily = FONT, fontsize = 24, col = "#000000"))
      num20 <- function(s, x, ha) {
        grid.text(s, x = unit(x, "native"), y = unit(yb(yy), "native"), just = c(ha, "center"),
                  gp = gpar(fontfamily = FONT, fontsize = 20, col = "#000000"))
      }
      num20(d_str$supp_fmt[i], x_supp_r, "right")
      num20(d_str$nuclei_text[i], x_nucl_r, "right")
      num20(d_str$distance_text[i], x_eff_r, "right")
      num20("[", x_brkL_l, "left")
      num20(d_str$ci_low_fmt[i], x_lo_r, "right")
      num20(",", x_com_l, "left")
      num20(d_str$ci_high_fmt[i], x_hi_r, "right")
      num20("]", x_brkR_l, "left")
      num20(d_str$p_text[i], x_p_r, "right")
      num20(d_str$fdr_text[i], x_fdr_r, "right")
    }

    # in-plot legend (black)
    grid.circle(x = unit(LEG_DOT_C[1], "native"), y = unit(yb(LEG_DOT_C[2]), "native"),
                r = unit(MARK_D / 2 / 72, "inches"),
                gp = gpar(fill = "#000000", col = "#000000", lwd = 0.8))
    grid.text("posterior median;", x = unit(LEG_L1_X, "native"),
              y = unit(yb(LEG_L1_C), "native"), just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 18, col = "#000000"))
    grid.lines(x = unit(LEG_DASH_X, "native"), y = unit(rep(yb(LEG_DASH_Y), 2), "native"),
               gp = gpar(col = "#000000", lwd = CI_LW, lineend = "round"))
    grid.text("95% CI", x = unit(LEG_L2_X, "native"), y = unit(yb(LEG_L2_C), "native"),
              just = c("left", "center"),
              gp = gpar(fontfamily = FONT, fontsize = 18, col = "#000000"))

    popViewport()
  }

  # ---------------------------------------------------------------- save
  pdf_path <- file.path(OUT_DIR, paste0(STEM, ".pdf"))
  png_path <- file.path(OUT_DIR, paste0(STEM, ".png"))
  cairo_pdf(pdf_path, width = W, height = H, family = FONT, bg = "white")
  draw_figure()
  invisible(dev.off())

  png(png_path, width = W, height = H, units = "in", res = 500,
      type = "cairo", family = FONT, bg = "white")
  draw_figure()
  invisible(dev.off())

  # ---------------------------------------------------------------- result table
  tab <- data.frame(
    subclass = d_str$subclass,
    display_name = d_str$display_name,
    subclass_hex24 = row_cols,
    pale_backing = is_pale,
    color_changed_vs_reference = d_str$color_changed_vs_reference,
    donor_support = d_str$supp_fmt,
    nuclei_text = d_str$nuclei_text,
    distance = d_num$distance,
    ci_low = d_num$ci_low,
    ci_high = d_num$ci_high,
    distance_text = d_str$distance_text,
    ci_text = paste0("[", d_str$ci_low_fmt, ", ", d_str$ci_high_fmt, "]"),
    p_text = d_str$p_text,
    fdr_text = d_str$fdr_text,
    stringsAsFactors = FALSE
  )
  write.csv(tab, file.path("output", "Fig2", "Fig2B_scDist_forest_rows.csv"), row.names = FALSE)
})

## Panel C: log2 fold change and FDR of the selected genes across cell types (heatmap)
local({
  set.seed(20261206)
  suppressPackageStartupMessages({
    library(grid); library(ragg); library(jsonlite)
  })

  DATA <- "data/Fig2"
  OUT <- "output/Fig2"
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

  restore_list <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.data.frame(x)) return(lapply(seq_len(nrow(x)), function(i) rellist_row(x, i)))
    if (is.list(x)) return(lapply(x, restore_list))
    if (is.matrix(x)) return(lapply(seq_len(nrow(x)), function(i) rellist_vec(x[i, ])))
    if (is.atomic(x)) {
      if (length(x) == 1L) return(if (is.na(x)) NULL else x)
      return(rellist_vec(x))
    }
    stop("restore_list: unhandled object of class ", paste(class(x), collapse = ","))
  }
  rellist_row <- function(df, i) {
    # out[[j]] <- NULL would delete the element and shift every later column;
    # build cells with lapply, name them afterwards.
    cells <- lapply(seq_along(df), function(j) {
      v <- df[[j]]
      cell <- if (is.list(v) && !is.data.frame(v)) v[[i]]
              else if (is.data.frame(v) || is.matrix(v)) v[i, , drop = FALSE]
              else v[i]
      if (is.atomic(cell) && length(cell) == 1L && is.na(cell)) NULL else
        if (is.data.frame(cell)) rellist_row(cell, 1L) else restore_list(cell)
    })
    setNames(cells, names(df))
  }
  rellist_vec <- function(v) lapply(v, function(x) if (is.na(x)) NULL else x)

  PD_CSV <- file.path(DATA, "Fig2C_heatmap_plotdata.csv")
  STEM <- "Fig2C_heatmap_logFC"
  PT2MM <- 25.4 / 72

  W_PT <- 464.27; H_PT <- 181.35
  W <- W_PT * PT2MM; H <- H_PT * PT2MM        # 163.7756 x 63.9769 mm

  GX0 <- 121.41 * PT2MM; GY0 <- 5.728 * PT2MM
  CELL <- (399.85 - 121.41) / 26 * PT2MM
  NROW <- 10L

  CB_X <- 430.128 * PT2MM; CB_Y <- 30.863 * PT2MM
  CB_W <- (436.953 - 430.128) * PT2MM; CB_H <- (73.380 - 30.863) * PT2MM
  FR_X <- 430.11 * PT2MM; FR_Y <- 30.90 * PT2MM
  FR_W <- (436.97 - 430.11) * PT2MM; FR_H <- (73.43 - 30.90) * PT2MM
  TICK_X0 <- 429.15 * PT2MM; TICK_X1 <- 430.11 * PT2MM
  TICK_YS <- c(30.90, 52.16, 73.43) * PT2MM

  cmap_lsc <- function(t) {                    # t in [0,1]: 0=blue end(-vmax) 1=red end(+vmax)
    anchors <- matrix(c(0x00, 0x72, 0xB5, 255, 255, 255, 0xBC, 0x3C, 0x29),
                      nrow = 3, byrow = TRUE) / 255
    xs <- c(0, 0.5, 1)
    rgb(sapply(1:3, function(k) approx(xs, anchors[, k], xout = t)$y), maxColorValue = 1)
  }

  pd <- utils::read.csv(PD_CSV, check.names = FALSE, stringsAsFactors = FALSE)
  subs <- unique(pd$subclass)
  fills <- pd$cell_color_hex

  spans <- restore_list(readRDS(file.path(DATA, "Fig2C_text_spans.Rds")))

  row_sp <- Filter(function(s) s$font == "ArialMT" && abs(s$size_pt - 11.5) < 0.01 &&
                     s$text %in% subs, spans)
  row_lab <- data.frame(text = vapply(row_sp, `[[`, "", "text"),
                        bx = vapply(row_sp, function(s) s$bbox_pt[[2]], 0),
                        by = vapply(row_sp, function(s) s$origin_pt[[2]], 0))
  row_lab <- row_lab[order(row_lab$by), ]

  gene_sp <- Filter(function(s) s$font == "Arial-ItalicMT", spans)
  gene_lab <- data.frame(text = vapply(gene_sp, `[[`, "", "text"),
                         ox = vapply(gene_sp, function(s) s$origin_pt[[1]], 0),
                         oy = vapply(gene_sp, function(s) s$origin_pt[[2]], 0))
  gene_lab <- gene_lab[order(gene_lab$ox), ]

  star_sp <- Filter(function(s) s$text == "*" && abs(s$size_pt - 12.891) < 0.01, spans)
  star_df <- data.frame(
    ox = vapply(star_sp, function(s) s$origin_pt[[1]], 0),
    oy = vapply(star_sp, function(s) s$origin_pt[[2]], 0),
    col = ifelse(vapply(star_sp, function(s) s$color, 0L) == 16777215L, "#FFFFFF", "#000000"))

  sp7 <- function(txt) Filter(function(s) s$text == txt && abs(s$size_pt - 7) < 0.01, spans)[[1]]
  t_pos  <- sp7("+3.9");  z_pos  <- sp7("0");  n_pos <- Filter(function(s) startsWith(s$text, "\u2212") && abs(s$size_pt - 7) < 0.01, spans)[[1]]
  tt1    <- sp7("log2FC "); tt2   <- sp7("(PD vs NPH)")
  leg1   <- sp7("* padj < 0.05 "); leg2  <- sp7("not tested")

  draw <- function() {
    grid.newpage()
    pushViewport(viewport(x = 0.5, y = 0.5, width = unit(W, "mm"), height = unit(H, "mm"),
                          just = c("centre", "centre"), xscale = c(0, W), yscale = c(H, 0)))
    mmtext <- function(label, x_mm, y_mm, just, fs, face, col = "black", rot = 0)
      grid.text(label, x = unit(x_mm, "native"), y = unit(y_mm, "native"), just = just,
                rot = rot, gp = gpar(col = col, fontsize = fs, fontface = face,
                                     fontfamily = "Arial", lineheight = 1))
    for (i in seq_len(nrow(pd)))
      grid.rect(x = unit(GX0 + (pd$col_index[i] + 0.5) * CELL, "native"),
                y = unit(GY0 + (pd$row_index[i] + 0.5) * CELL, "native"),
                width = unit(CELL, "mm"), height = unit(CELL, "mm"), just = "centre",
                gp = gpar(col = NA, fill = fills[i], lwd = 0.001))
    grid.segments(x0 = unit(271.34 * PT2MM, "native"), y0 = unit(GY0, "native"),
                  x1 = unit(271.34 * PT2MM, "native"), y1 = unit(GY0 + NROW * CELL, "native"),
                  gp = gpar(col = "#FFFFFF", lwd = 2.2))
    for (i in seq_len(nrow(row_lab)))
      mmtext(row_lab$text[i], 115.375 * PT2MM, row_lab$by[i] * PT2MM,
             c("right", "bottom"), 11.5, "plain")
    for (i in seq_len(nrow(gene_lab)))
      mmtext(gene_lab$text[i], gene_lab$ox[i] * PT2MM, gene_lab$oy[i] * PT2MM,
             c("left", "bottom"), 10.908, "italic", rot = 90)
    for (i in seq_len(nrow(star_df)))
      mmtext("*", star_df$ox[i] * PT2MM, star_df$oy[i] * PT2MM,
             c("left", "bottom"), 12.891, "bold", col = star_df$col[i])
    ## colorbar: gradient (top=+vmax red, bottom=-vmax blue) + 0.6pt black frame + left-outward ticks
    grad <- matrix(cmap_lsc(1 - (seq_len(256) - 1) / 255), ncol = 1)
    grid.raster(grad, x = unit(CB_X + CB_W / 2, "native"), y = unit(CB_Y + CB_H / 2, "native"),
                width = unit(CB_W, "mm"), height = unit(CB_H, "mm"),
                just = "centre", interpolate = TRUE, default.units = "native")
    grid.rect(x = unit(FR_X + FR_W / 2, "native"), y = unit(FR_Y + FR_H / 2, "native"),
              width = unit(FR_W, "mm"), height = unit(FR_H, "mm"), just = "centre",
              gp = gpar(col = "#000000", fill = NA, lwd = 0.6))
    for (ty in TICK_YS)
      grid.segments(x0 = unit(TICK_X0, "native"), y0 = unit(ty, "native"),
                    x1 = unit(TICK_X1, "native"), y1 = unit(ty, "native"),
                    gp = gpar(col = "#000000", lwd = 0.6))
    mmtext("+3.9",   t_pos$bbox_pt[[3]] * PT2MM, t_pos$origin_pt[[2]] * PT2MM, c("right", "bottom"), 7, "plain")
    mmtext("0",      z_pos$bbox_pt[[3]] * PT2MM, z_pos$origin_pt[[2]] * PT2MM, c("right", "bottom"), 7, "plain")
    mmtext("\u22123.9", n_pos$bbox_pt[[3]] * PT2MM, n_pos$origin_pt[[2]] * PT2MM, c("right", "bottom"), 7, "plain")
    mmtext("log2FC",     tt1$origin_pt[[1]] * PT2MM, tt1$origin_pt[[2]] * PT2MM, c("left", "bottom"), 7, "plain")
    mmtext("(PD vs NPH)", tt2$origin_pt[[1]] * PT2MM, tt2$origin_pt[[2]] * PT2MM, c("left", "bottom"), 7, "plain")
    mmtext("* padj < 0.05", leg1$origin_pt[[1]] * PT2MM, leg1$origin_pt[[2]] * PT2MM, c("left", "bottom"), 7, "plain")
    grid.rect(x = unit((412.483 + (418.719 - 412.483) / 2) * PT2MM, "native"),
              y = unit((104.004 + (110.24 - 104.004) / 2) * PT2MM, "native"),
              width = unit((418.719 - 412.483) * PT2MM, "mm"),
              height = unit((110.24 - 104.004) * PT2MM, "mm"), just = "centre",
              gp = gpar(col = "#8C96A0", fill = "#E4E7E8", lwd = 0.4))
    mmtext("not tested", leg2$origin_pt[[1]] * PT2MM, leg2$origin_pt[[2]] * PT2MM, c("left", "bottom"), 7, "plain")
    popViewport()
  }

  ragg::agg_png(file.path(OUT, paste0(STEM, ".png")), width = W, height = H,
                units = "mm", res = 300, background = "white")
  draw()
  dev.off()
  grDevices::cairo_pdf(file.path(OUT, paste0(STEM, ".pdf")), width = W / 25.4,
                       height = H / 25.4, family = "Arial", bg = "white", onefile = TRUE)
  draw()
  dev.off()
})

## Panel D: volcano plots of pseudobulk differential expression in four cell types
local({
  set.seed(20261206)
  suppressPackageStartupMessages(library("grid"))
  suppressPackageStartupMessages(library("ragg"))
  suppressPackageStartupMessages(library("jsonlite"))

  DATA <- "data/Fig2"
  OUT <- "output/Fig2"
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

  restore_list <- function(x) {
    if (is.null(x)) return(NULL)
    if (is.data.frame(x)) return(lapply(seq_len(nrow(x)), function(i) rellist_row(x, i)))
    if (is.list(x)) return(lapply(x, restore_list))
    if (is.matrix(x)) return(lapply(seq_len(nrow(x)), function(i) rellist_vec(x[i, ])))
    if (is.atomic(x)) {
      if (length(x) == 1L) return(if (is.na(x)) NULL else x)
      return(rellist_vec(x))
    }
    stop("restore_list: unhandled object of class ", paste(class(x), collapse = ","))
  }
  rellist_row <- function(df, i) {
    # out[[j]] <- NULL would delete the element and shift every later column;
    # build cells with lapply, name them afterwards.
    cells <- lapply(seq_along(df), function(j) {
      v <- df[[j]]
      cell <- if (is.list(v) && !is.data.frame(v)) v[[i]]
              else if (is.data.frame(v) || is.matrix(v)) v[i, , drop = FALSE]
              else v[i]
      if (is.atomic(cell) && length(cell) == 1L && is.na(cell)) NULL else
        if (is.data.frame(cell)) rellist_row(cell, 1L) else restore_list(cell)
    })
    setNames(cells, names(df))
  }
  rellist_vec <- function(v) lapply(v, function(x) if (is.na(x)) NULL else x)

  MM <- 25.4
  DPI <- 300L

  AX_X <- 12.5; AX_Y <- 5.59; AX_W <- 80.0; AX_H <- 64.0
  CANVAS_W <- 94.30; CANVAS_H <- 82.59
  Y0_DATA <- -0.04
  PADJ_CUT <- 0.05
  Y_THRESH <- -log10(PADJ_CUT)
  COL_PD <- "#BC3C29"; COL_NPH <- "#0072B5"; COL_NS <- "#CFD5D8"
  COL_INK <- "#1A1A1A"; COL_LEADER <- "#454A4F"; COL_LINE_LBL <- "#687076"
  COL_THRESH_LBL <- "#4E555B"
  TITLE_FS <- 11.5; TICK_FS <- 9.0; AXIS_FS <- 11.5; LABEL_FS <- 10.5
  THRESH_FS <- 8.0
  R_NS_MM <- sqrt(2.8 / pi) / 72 * MM      # 0.3329 mm radius (s=2.8 pt^2)
  R_DEG_MM <- sqrt(7.0 / pi) / 72 * MM     # 0.5266 mm radius (s=7.0 pt^2)
  LWD_PT <- 4 / 3                          # R grid lwd unit = 1/96 in = 0.75 pt
  DASH_ON_MM <- 3.2 / 72 * MM              # 1.12889 mm
  DASH_OFF_MM <- 2.0 / 72 * MM             # 0.70556 mm
  TICK_LEN_MM <- 3.0 / 72 * MM             # 1.05833 mm
  FAMILY <- "Arial"

  KEYS <- c("SST", "Oligos_MOL", "L3_5_RORB", "Astrocytes")

  contrast_on_white <- function(hexc) {
    h <- substring(hexc, 2)
    r <- strtoi(substr(h, 1, 2), 16L) / 255
    g <- strtoi(substr(h, 3, 4), 16L) / 255
    b <- strtoi(substr(h, 5, 6), 16L) / 255
    lum <- 0.2126 * r + 0.7152 * g + 0.0722 * b
    1.05 / (lum + 0.05)
  }

  dash_segments <- function(x0, x1) {
    xs <- numeric(0); xe <- numeric(0)
    x <- x0
    while (x < x1) {
      e <- min(x + DASH_ON_MM, x1)
      xs <- c(xs, x); xe <- c(xe, e)
      x <- e + DASH_OFF_MM
    }
    list(x0 = xs, x1 = xe)
  }

  render_celltype <- function(key) {
    stem <- sprintf("Fig2D_volcano_%s", key)
    csv <- file.path(DATA, paste0(stem, "_plotdata.csv"))
    lrds <- file.path(DATA, paste0(stem, "_layout.Rds"))
    df <- read.csv(csv, stringsAsFactors = FALSE, fileEncoding = "UTF-8",
                   check.names = FALSE)
    at <- df[df$row_type == "all_tested", ]
    x <- at$logFC
    nl <- at$neglog10_fdr
    pc <- at$point_class
    x_lo <- min(x) * 1.07 - 0.05
    x_hi <- max(x) * 1.07 + 0.05
    y_hi <- max(nl) + 1.30
    mx <- function(v) AX_X + (v - x_lo) / (x_hi - x_lo) * AX_W
    my <- function(v) AX_Y + (y_hi - v) / (y_hi - Y0_DATA) * AX_H
    lay <- restore_list(readRDS(lrds))
    els <- lay$elements
    eby <- function(id) {
      for (e in els) if (identical(e$id, id)) return(e)
      NULL
    }
    labs <- Filter(function(e) identical(e$type, "label"), els)
    thr_el <- eby("threshold_line")
    thr_mm <- my(Y_THRESH)
    thr_ref <- thr_el$bbox_mm$y + thr_el$bbox_mm$h / 2
    thr_diff <- abs(thr_mm - thr_ref)

    png_stem <- stem
    png_path <- file.path(OUT, paste0(png_stem, ".png"))
    pdf_path <- file.path(OUT, paste0(png_stem, ".pdf"))
    agg_png(png_path, width = CANVAS_W / MM, height = CANVAS_H / MM,
            units = "in", res = DPI, background = "white")
    grid.newpage()
    draw_figure(els, labs, eby, mx, my, pc, x, nl)
    dev.off()
    cairo_pdf(pdf_path, width = CANVAS_W / MM, height = CANVAS_H / MM,
              family = "Arial", onefile = TRUE)
    grid.newpage()
    draw_figure(els, labs, eby, mx, my, pc, x, nl)
    dev.off()
    invisible(list(png = png_path, pdf = pdf_path, thr_diff = thr_diff))
  }

  draw_figure <- function(els, labs, eby, mx, my, pc, x, nl) {
    # all layout coordinates are mm from canvas TOP; uy() converts to the
    # bottom-up mm coordinate of a plain viewport
    uy <- function(v) unit(CANVAS_H - v, "mm")
    pushViewport(viewport(width = unit(CANVAS_W, "mm"),
                          height = unit(CANVAS_H, "mm")))
    grid.rect(x = unit(0, "mm"), y = unit(0, "mm"),
              width = unit(CANVAS_W, "mm"), height = unit(CANVAS_H, "mm"),
              just = c("left", "bottom"), gp = gpar(col = NA, fill = "white"))
    bbcx <- function(bb) unit(bb$x + bb$w / 2, "mm")           # centre x
    bbcy <- function(bb) uy(bb$y + bb$h / 2)                    # centre y (conv)

    # ---- ns points (z 1.5)
    m_ns <- pc == "ns"
    grid.circle(x = unit(mx(x[m_ns]), "mm"), y = uy(my(nl[m_ns])),
                r = unit(R_NS_MM, "mm"), gp = gpar(col = NA, fill = COL_NS))
    # ---- threshold dashed line (z 2.0)
    ds <- dash_segments(AX_X, AX_X + AX_W)
    grid.segments(x0 = unit(ds$x0, "mm"), y0 = uy(my(Y_THRESH)),
                  x1 = unit(ds$x1, "mm"), y1 = uy(my(Y_THRESH)),
                  gp = gpar(col = COL_LEADER, lwd = 0.75 * LWD_PT, alpha = 0.85))
    # ---- spines left/bottom (axis z 2.5): left spine at x=AX_X, bottom at y=AX_Y+AX_H
    grid.lines(x = unit(c(AX_X, AX_X), "mm"),
               y = uy(c(AX_Y, AX_Y + AX_H)),
               gp = gpar(col = COL_LEADER, lwd = 0.75 * LWD_PT))
    grid.lines(x = unit(c(AX_X, AX_X + AX_W), "mm"),
               y = uy(c(AX_Y + AX_H, AX_Y + AX_H)),
               gp = gpar(col = COL_LEADER, lwd = 0.75 * LWD_PT))
    # ---- deg points (z 3.0): down then up
    m_dn <- pc == "sig_down"
    if (any(m_dn)) grid.circle(x = unit(mx(x[m_dn]), "mm"), y = uy(my(nl[m_dn])),
                               r = unit(R_DEG_MM, "mm"),
                               gp = gpar(col = NA, fill = COL_NPH))
    m_up <- pc == "sig_up"
    if (any(m_up)) grid.circle(x = unit(mx(x[m_up]), "mm"), y = uy(my(nl[m_up])),
                               r = unit(R_DEG_MM, "mm"),
                               gp = gpar(col = NA, fill = COL_PD))
    # ---- tick marks (outward from axes edges)
    xt_el <- Filter(function(e) grepl("^xtick_", e$id), els)
    yt_el <- Filter(function(e) grepl("^ytick_", e$id), els)
    xtx <- sapply(xt_el, function(e) e$bbox_mm$x + e$bbox_mm$w / 2)
    yty <- sapply(yt_el, function(e) e$bbox_mm$y + e$bbox_mm$h / 2)
    grid.segments(x0 = unit(xtx, "mm"), y0 = uy(rep(AX_Y + AX_H, length(xtx))),
                  x1 = unit(xtx, "mm"),
                  y1 = uy(rep(AX_Y + AX_H + TICK_LEN_MM, length(xtx))),
                  gp = gpar(col = COL_LEADER, lwd = 0.75 * LWD_PT))
    grid.segments(x0 = unit(rep(AX_X, length(yty)), "mm"), y0 = uy(yty),
                  x1 = unit(rep(AX_X - TICK_LEN_MM, length(yty)), "mm"),
                  y1 = uy(yty),
                  gp = gpar(col = COL_LEADER, lwd = 0.75 * LWD_PT))
    for (e in c(xt_el, yt_el)) {
      bb <- e$bbox_mm
      grid.text(e$text, x = bbcx(bb), y = bbcy(bb), just = "centre",
                gp = gpar(fontfamily = FAMILY, fontsize = TICK_FS, col = COL_INK))
    }
    # ---- axis titles (plotmath; ASCII minus only -- plotmath mangles UTF-8)
    xax <- eby("xaxis_title"); yax <- eby("yaxis_title")
    grid.text(expression(log[2] * "FC (PD vs NPH)"),
              x = bbcx(xax$bbox_mm), y = bbcy(xax$bbox_mm),
              just = "centre",
              gp = gpar(fontfamily = FAMILY, fontsize = AXIS_FS, col = COL_INK))
    grid.text(expression(-log[10] * "(padj)"),
              x = bbcx(yax$bbox_mm), y = bbcy(yax$bbox_mm), just = "centre",
              rot = 90,
              gp = gpar(fontfamily = FAMILY, fontsize = AXIS_FS, col = COL_INK))
    # ---- threshold label (z 4.5)
    te <- eby("threshold_label")
    grid.text("padj = 0.05", x = bbcx(te$bbox_mm), y = bbcy(te$bbox_mm),
              just = "centre",
              gp = gpar(fontfamily = FAMILY, fontsize = THRESH_FS,
                        col = COL_THRESH_LBL, fontface = 3))
    # ---- leader lines (z 5.5)
    for (e in labs) {
      lm <- e$leader_mm
      if (!is.null(lm)) {
        grid.lines(x = unit(c(lm[[1]][[1]], lm[[2]][[1]]), "mm"),
                   y = uy(c(lm[[1]][[2]], lm[[2]][[2]])),
                   gp = gpar(col = COL_LINE_LBL, lwd = 0.45 * LWD_PT, alpha = 0.85))
      }
    }
    # ---- gene labels: white halo + coloured bold italic (z 5.6 / 6-7)
    for (e in labs) {
      bb <- e$bbox_mm
      gp <- gpar(fontfamily = FAMILY, fontsize = LABEL_FS, col = e$color,
                 fontface = 4)
      shadowtext::grid.shadowtext(e$text, x = bbcx(bb), y = bbcy(bb),
                                  just = "centre", gp = gp,
                                  bg.colour = "#FFFFFF", bg.r = 0.15)
    }
    sw <- eby("swatch"); ti <- eby("title")
    sw_edge <- if (contrast_on_white(sw$hex) < 3.0) COL_LEADER else NA
    grid.rect(x = unit(sw$bbox_mm$x, "mm"), y = uy(sw$bbox_mm$y),
              width = unit(sw$bbox_mm$w, "mm"), height = unit(sw$bbox_mm$h, "mm"),
              just = c("left", "top"),
              gp = gpar(col = sw_edge, fill = sw$hex,
                        lwd = ifelse(is.na(sw_edge), 0, 0.5 * LWD_PT)))
    grid.text(ti$text, x = bbcx(ti$bbox_mm), y = bbcy(ti$bbox_mm),
              just = "centre",
              gp = gpar(fontfamily = FAMILY, fontsize = TITLE_FS,
                        col = COL_INK, fontface = 2))
    popViewport()
  }

  results <- lapply(KEYS, render_celltype)
  names(results) <- KEYS
})

## Panel E: donor-level expression of the selected PD-linked genes (boxplots)
local({
  set.seed(20261206)
  suppressPackageStartupMessages({
    library(grid)
    library(ragg)
    library(data.table)
  })

  DATA <- "data/Fig2"
  OUT_DIR <- "output/Fig2"
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

  PX2MM <- 25.4 / 500
  FS_PT <- 25.4 / 72           # 1 pt in mm
  PT2LWD <- 96 / 72            # grid lwd unit = 1/96 inch

  GROUPS <- c("NPH", "PD")
  EDGE <- c(NPH = "#0072B5", PD = "#BC3C29")
  FILL <- c(NPH = "#99C7E1", PD = "#E4B1A9")
  SPINE_COL <- "#4D4D4D"
  INK <- "#1A1A1A"
  FONT <- "Arial"
  MINUS <- "\u2212"

  XLIM0_OFF <- 193.5           # px of data x=0 from axes left
  U_X <- 276.0                 # px per data unit (x)
  BOX_W <- 0.75
  BAR_CAP_HALF <- 0.11
  PT_R_PT <- sqrt(27.0) / 2    # scatter s=27 pt^2
  POINT_ALPHA <- 0.68
  BOX_LW <- 1.4
  MED_LW <- 1.5
  BAR_LW <- 1.4
  SPINE_LW <- 0.75
  TICK_LEN_PT <- 2.9
  TICK_PAD_PX <- 40.0          # tick label layout right edge = axes_left - 40
  AX_W_PX <- 686.0
  AX_H_PX <- 630.0
  SIZE_TITLE <- 9.5
  SIZE_SUB <- 8.0
  SIZE_TICK <- 8.0
  SIZE_GROUP <- 8.0
  SIZE_YLABEL <- 8.8
  TITLE_ANCH <- 164.0          # title ink bottom above axes top (px)
  SUB1_ANCH <- 79.0            # logFC ink bottom above axes top (px)
  SUB2_ANCH <- 27.0            # FDR ink bottom above axes top (px)
  GROUP_BASE <- 90.0           # group ink bottom below axes bottom (px)
  YL_ASC <- 0.757              # '(' tops the rotated ink
  YL_DESC <- 0.212
  YL_PAD3 <- -200.0            # ylabel ink-left offset from axes left, 3-char labels
  YL_PAD1 <- -151.0            # 1-char labels
  YL_PAD2 <- -175.0            # 2-char labels (e.g. -2)

  maxnloc_display_ticks <- function(vmin, vmax, nbins = 6, min_n_ticks = 3) {
    steps_base <- c(1, 2, 5, 10)
    ext <- c(0.1 * steps_base[1:3], steps_base, 10 * steps_base[2])
    dv <- vmax - vmin
    meanv <- (vmax + vmin) / 2
    offset <- 0
    if (abs(meanv) / dv >= 100) {
      offset <- sign(meanv) * 10^floor(log10(abs(meanv)))
    }
    scale <- 10^floor(log10(dv / nbins))
    v1 <- vmin - offset
    v2 <- vmax - offset
    st <- ext * scale
    raw_step <- (v2 - v1) / nbins
    large <- which(st >= raw_step)
    istep <- if (length(large)) large[1] else length(st)
    ticks <- NULL
    for (step in rev(st[seq_len(istep)])) {
      best_vmin <- floor(v1 / step) * step
      x <- v1 - best_vmin
      d <- floor(x / step)
      m <- x - d * step
      low <- d
      if (abs(m / step - 1) < 1e-10) low <- d + 1
      y <- v2 - best_vmin
      d2 <- floor(y / step)
      m2 <- y - d2 * step
      high <- d2
      if (abs(m2 / step) >= 1e-10) high <- d2 + 1
      cand <- (low:high) * step + best_vmin
      nt <- sum(cand >= v1 & cand <= v2)
      if (nt >= min_n_ticks) {
        ticks <- cand
        break
      }
    }
    if (is.null(ticks)) stop("tick locator failed for (", vmin, ", ", vmax, ")")
    ticks <- ticks + offset
    ticks[ticks >= vmin - 1e-9 & ticks <= vmax + 1e-9]
  }

  format_ticks <- function(vs) {
    vs <- round(vs, 10)
    fr <- sub("^-?[0-9]+\\.", "", sprintf("%.10f", vs))
    fr <- sub("0+$", "", fr)
    dec <- max(nchar(fr))
    lab <- if (dec == 0) sprintf("%d", as.integer(round(vs))) else
      sprintf(paste0("%.", dec, "f"), vs)
    gsub("-", MINUS, lab, fixed = TRUE)
  }

  format_padj <- function(p) {
    if (p < 1e-3) sprintf("%.1e", p)
    else if (p < 0.1) sprintf("%.3f", p)
    else sprintf("%.2f", p)
  }
  format_logfc <- function(x) {
    s <- sprintf("%+.2f", as.numeric(x))
    gsub("-", MINUS, s, fixed = TRUE)
  }

  BOARDS <- list(
    selected_genes = list(
      stem = "Fig2E_boxplots",
      plotdata = "Fig2E_boxplot_plotdata.csv",
      W = 7175, H = 2128,
      axes_left = c(224, 1087, 1949, 2812, 3720, 4583, 5445, 6308),
      row_top = c(338, 1328), row_bot = c(968, 1958),
      banners = list(
        SST = list(cx = 1750.0, base = 77.7, fs = 10.0),
        `Oligos-MOL` = list(cx = 5245.5, base = 77.7, fs = 10.0))))

  # wide-board cell map: SST slots 1-4 -> row1 col1-4, slots 5-8 -> row2
  # col1-4; Oligos-MOL slots 1-4 -> row1 col5-8, slots 5-8 -> row2 col5-8.
  slot_cells <- function() {
    cells <- vector("list", 16)
    i <- 1
    for (sub in c("SST", "Oligos-MOL")) {
      for (half in 0:1) {
        for (k in 1:4) {
          cells[[i]] <- list(subclass = sub, row = half + 1,
                             col = k + (sub == "Oligos-MOL") * 4)
          i <- i + 1
        }
      }
    }
    cells
  }

  draw_board <- function(bd) {
    df <- data.table::fread(file.path(DATA, bd$plotdata), encoding = "UTF-8")
    pan <- df[df$row_type == "panel", ]
    pan <- pan[order(match(pan$subclass, c("SST", "Oligos-MOL")),
                     as.integer(pan$slot_in_celltype)), ]
    cells <- slot_cells()

    W <- bd$W; H <- bd$H
    grid.newpage()
    grid.rect(gp = gpar(fill = "#FFFFFF", col = NA))
    pushViewport(viewport(x = unit(0, "mm"), y = unit(0, "mm"),
                          width = unit(W * PX2MM, "mm"),
                          height = unit(H * PX2MM, "mm"),
                          just = c("left", "bottom")))
    mm <- function(px) unit(px * PX2MM, "mm")

    for (bn in names(bd$banners)) {
      cfg <- bd$banners[[bn]]
      grid.text(bn, x = mm(cfg$cx),
                y = mm(H - cfg$base),
                just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = cfg$fs,
                          fontface = "bold", col = "#000000"))
    }

    for (k in seq_len(16)) {
      prow <- pan[k]
      pname <- as.character(prow$panel)
      cell <- cells[[k]]
      L <- bd$axes_left[cell$col]
      T_ <- bd$row_top[cell$row]
      B <- bd$row_bot[cell$row]
      b <- df[df$row_type == "box_stat" & df$panel == pname, ]
      d <- df[df$row_type == "donor_value" & df$panel == pname, ]

      lo <- min(min(d$y_log2_cpm_tmm), min(b$ci95_lo))
      hi <- max(max(d$y_log2_cpm_tmm), max(b$ci95_hi))
      span <- if (hi > lo) hi - lo else max(abs(hi) * 0.1, 0.5)
      ylo <- lo - 0.10 * span
      yhi <- hi + 0.10 * span

      x_of <- function(v) L + XLIM0_OFF + as.numeric(v) * U_X
      y_of <- function(v) (H - B) + (as.numeric(v) - ylo) / (yhi - ylo) * AX_H_PX

      # boxes (NPH then PD, locked z order), then medians
      for (grp in GROUPS) {
        br <- b[group == grp][1]
        cx <- x_of(br$box_x_center)
        grid.rect(x = mm(cx - BOX_W / 2 * U_X), y = mm(y_of(br$q1)),
                  width = mm(BOX_W * U_X),
                  height = mm(y_of(br$q3) - y_of(br$q1)),
                  just = c("left", "bottom"),
                  gp = gpar(fill = FILL[[grp]], col = EDGE[[grp]],
                            lwd = BOX_LW * PT2LWD, linejoin = "mitre"))
      }
      for (grp in GROUPS) {
        br <- b[group == grp][1]
        cx <- x_of(br$box_x_center)
        grid.segments(x0 = mm(cx - BOX_W / 2 * U_X),
                      x1 = mm(cx + BOX_W / 2 * U_X),
                      y0 = mm(y_of(br$median)), y1 = mm(y_of(br$median)),
                      gp = gpar(col = EDGE[[grp]], lwd = MED_LW * PT2LWD,
                                lineend = "butt"))
      }
      for (grp in GROUPS) {
        dg <- d[group == grp, ]
        grid.circle(x = mm(x_of(dg$x_jitter)), y = mm(y_of(dg$y_log2_cpm_tmm)),
                    r = unit(PT_R_PT * FS_PT, "mm"),
                    gp = gpar(fill = EDGE[[grp]], col = NA, alpha = POINT_ALPHA))
      }
      # mean +/- 95% t-CI bars + caps (z above dots)
      for (grp in GROUPS) {
        br <- b[group == grp][1]
        cx <- x_of(br$box_x_center)
        grid.segments(x0 = mm(cx), x1 = mm(cx),
                      y0 = mm(y_of(br$ci95_lo)), y1 = mm(y_of(br$ci95_hi)),
                      gp = gpar(col = EDGE[[grp]], lwd = BAR_LW * PT2LWD,
                                lineend = "butt"))
        for (yv in c(br$ci95_lo, br$ci95_hi)) {
          grid.segments(x0 = mm(cx - BAR_CAP_HALF * U_X),
                        x1 = mm(cx + BAR_CAP_HALF * U_X),
                        y0 = mm(y_of(yv)), y1 = mm(y_of(yv)),
                        gp = gpar(col = EDGE[[grp]], lwd = BAR_LW * PT2LWD,
                                  lineend = "butt"))
        }
      }
      # L-spines
      grid.segments(x0 = mm(L), x1 = mm(L), y0 = mm(H - B), y1 = mm(H - T_),
                    gp = gpar(col = SPINE_COL, lwd = SPINE_LW * PT2LWD,
                              lineend = "square"))
      grid.segments(x0 = mm(L), x1 = mm(L + AX_W_PX), y0 = mm(H - B),
                    y1 = mm(H - B),
                    gp = gpar(col = SPINE_COL, lwd = SPINE_LW * PT2LWD,
                              lineend = "square"))

      # y ticks
      tv <- maxnloc_display_ticks(ylo, yhi)
      tl <- format_ticks(tv)
      for (i in seq_along(tv)) {
        ym <- y_of(tv[i])
        grid.segments(x0 = mm(L), x1 = mm(L - TICK_LEN_PT * 500 / 72),
                      y0 = mm(ym), y1 = mm(ym),
                      gp = gpar(col = SPINE_COL, lwd = SPINE_LW * PT2LWD,
                                lineend = "square"))
        base <- ym - 0.3465 * SIZE_TICK * 500 / 72
        grid.text(tl[i], x = mm(L - TICK_PAD_PX), y = mm(base),
                  just = c("right", "bottom"),
                  gp = gpar(fontfamily = FONT, fontsize = SIZE_TICK, col = INK))
      }

      # ylabel (rotated; x offset follows the widest tick label)
      ink_off <- if (max(nchar(tl)) >= 3) YL_PAD3 else
        if (max(nchar(tl)) == 2) YL_PAD2 else YL_PAD1
      yl_cx <- L + ink_off + (YL_ASC + YL_DESC) / 2 * SIZE_YLABEL * 500 / 72
      pushViewport(viewport(x = mm(yl_cx), y = mm((H - T_ + H - B) / 2),
                            width = unit(40, "mm"), height = unit(12, "mm"),
                            angle = 90))
      grid.text("log2 CPM (TMM)", x = unit(0.5, "npc"), y = unit(0.5, "npc"),
                just = c("centre", "centre"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_YLABEL, col = INK))
      popViewport()

      # title + subtitles (centered on the box-pair centre x = L+332)
      cx_text <- L + 332
      grid.text(as.character(prow$gene), x = mm(cx_text),
                y = mm(H - (T_ - TITLE_ANCH)),
                just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_TITLE,
                          fontface = "bold.italic", col = "#000000"))
      grid.text(paste("logFC =", format_logfc(prow$edger_logFC)),
                x = mm(cx_text), y = mm(H - (T_ - SUB1_ANCH)),
                just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_SUB, col = INK))
      star <- if (as.numeric(prow$edger_FDR) < 0.05) " *" else ""
      grid.text(paste0("FDR = ", format_padj(as.numeric(prow$edger_FDR)), star),
                x = mm(cx_text),
                y = mm(H - (T_ - SUB2_ANCH)),
                just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_SUB, col = INK))
      # group labels (centered on the box x positions)
      base_g <- H - B - GROUP_BASE
      grid.text(sprintf("NPH n=%d", as.integer(prow$n_nph)),
                x = mm(x_of(0)), y = mm(base_g), just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_GROUP,
                          col = EDGE[["NPH"]]))
      grid.text(sprintf("PD n=%d", as.integer(prow$n_pd)),
                x = mm(x_of(1)), y = mm(base_g), just = c("centre", "bottom"),
                gp = gpar(fontfamily = FONT, fontsize = SIZE_GROUP,
                          col = EDGE[["PD"]]))
    }
    popViewport()
  }

  for (nm in names(BOARDS)) {
    bd <- BOARDS[[nm]]
    W_in <- bd$W / 500
    H_in <- bd$H / 500
    px_w <- as.integer(round(bd$W * 300 / 500))
    px_h <- as.integer(round(bd$H * 300 / 500))
    png_path <- file.path(OUT_DIR, paste0(bd$stem, ".png"))
    pdf_path <- file.path(OUT_DIR, paste0(bd$stem, ".pdf"))
    agg_png(png_path, width = px_w, height = px_h, units = "px", res = 300,
            background = "#FFFFFF")
    draw_board(bd)
    dev.off()
    cairo_pdf(pdf_path, width = W_in, height = H_in, family = FONT,
              bg = "#FFFFFF")
    draw_board(bd)
    dev.off()
  }
})
